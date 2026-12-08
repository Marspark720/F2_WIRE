# Logistical
import os
import sys
import functools
import subprocess
import traceback
sys.path.append('/usr/local/facet/tools/python')
sys.path.append('/usr/local/facet/tools/python/F2_pytools')
from F2_pytools.mags import set_magnets
from pathlib import Path

# SLAC
from physicselog import submit_entry
from epics import get_pv, caget, caput

# Time
from datetime import datetime
from time import sleep, monotonic

# imports for the QT
from PyQt5 import QtCore, QtWidgets, uic
from PyQt5.QtWidgets import QVBoxLayout
from PyQt5.QtGui import QDoubleValidator, QIntValidator

# Math/Numerical
import numpy as np
import pandas as pd
from numpy.ma.core import shape
from scipy.optimize import curve_fit
from scipy.signal import find_peaks, peak_widths, savgol_filter
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure
import elog_client as ELOG
from tao_model import FacetTaoModel

__version__ = "17.1.0"
__release_date__ = "2026-12-08"


class ScanSetupError(ValueError):
    """User-fixable problem detected before a scan starts (e.g. blank charge PV)."""


def guarded_slot(method):
    """Keep an exception raised inside a Qt button handler from killing the GUI.

    PyQt5 >= 5.5 calls qFatal() when a slot raises, which aborts the whole
    process mid-scan.  This logs the traceback, shows it in a dialog, flags
    abort_requested so Scan-All style loops stop, and returns None.
    """
    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        try:
            return method(self, *args, **kwargs)
        except ScanSetupError as error:
            self.abort_requested = True
            print(f"Scan not started: {error}")
            QtWidgets.QMessageBox.warning(self, "Scan not started", str(error))
            return None
        except Exception as error:  # noqa: BLE001 - last line of defence for a Qt slot
            self.abort_requested = True
            text = traceback.format_exc()
            print(text, file=sys.stderr)
            QtWidgets.QMessageBox.critical(
                self,
                f"{method.__name__} failed",
                f"{type(error).__name__}: {error}\n\nSee the terminal for the full traceback.",
            )
            return None
    return wrapper


def install_excepthook():
    """Log uncaught exceptions instead of letting Qt abort the process."""
    def hook(exc_type, exc_value, exc_tb):
        text = "".join(traceback.format_exception(exc_type, exc_value, exc_tb))
        print(text, file=sys.stderr)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            QtWidgets.QMessageBox.critical(
                None, "Unexpected error",
                f"{exc_type.__name__}: {exc_value}\n\nSee the terminal for the full traceback.",
            )
    sys.excepthook = hook

########################################################################################################################

# ELOG.post(
# title = title
# body=""
# log=""
# logbook
# file_paths)


# SCRIPT_DIR = Path(__file__).resolve().parent
SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
# UI_FILENAME = "WireScanner_FirstPASS_6_gpt_light.ui"
UI_FILENAME = "Ver_17_WIRE_SCANNER.ui"
# "WireScanner_FirstPASS_6_gpt_light.ui"
UI_FALLBACK = Path(
    "/Users/mparker/Library/CloudStorage/OneDrive-SLACNationalAcceleratorLaboratory/ACTIVE WIRE_SCANNER FILE/" + UI_FILENAME)

# UI_FALLBACK = Path("pybox/ProjBox/Rev1_Working Folder")
# UI_FALLBACK = Path("/full/path/to/Rev1_Working Folder/WireScanner_FirstPASS_6_gpt_light.ui")

def find_ui_file():
    """Locate the Qt Designer file without depending on the launch directory."""
    local_ui = SCRIPT_DIR / UI_FILENAME
    if local_ui.is_file():
        return local_ui
    if UI_FALLBACK.is_file():
        return UI_FALLBACK
    raise FileNotFoundError(f"Could not find {UI_FILENAME!r} beside this script or at " f"{UI_FALLBACK}")


########################################################################################################################


class MyGui(QtWidgets.QWidget):
    def __init__(self):
        super().__init__()
        uic.loadUi(str(find_ui_file()), self)
        # Disable Emittance tab temporarily
        #self.tabWidget.removeTab(self.tabWidget.indexOf(self.EmittanceMatching))
        # The last tab is the quadrupole scan tool.
        self.tabWidget.setTabEnabled(self.tabWidget.count() - 1, True)

        # Analysis options shared by all wire-scan tabs.
        self.analysisControls = QtWidgets.QFrame(self)
        analysis_layout = QtWidgets.QHBoxLayout(self.analysisControls)
        analysis_layout.setContentsMargins(12, 2, 12, 2)
        self.twoBunchCheck = QtWidgets.QCheckBox("2-Bunch analysis")
        self.chargeJitterCheck = QtWidgets.QCheckBox("Correct charge jitter")
        self.chargePVEdit = QtWidgets.QLineEdit()
        self.chargePVEdit.setPlaceholderText("Charge BSA history PV (…HSTBR)")
        self.chargePVEdit.setEnabled(False)
        self.chargeJitterCheck.toggled.connect(self.chargePVEdit.setEnabled)
        self.chargeJitterCheck.toggled.connect(self.set_default_charge_pv)
        analysis_layout.addWidget(self.twoBunchCheck)
        analysis_layout.addWidget(self.chargeJitterCheck)
        analysis_layout.addWidget(self.chargePVEdit, 1)

        # IP-only (WIRE:LI20:3179) BPM-trajectory + charge correction.  Applied
        # in PF_FINDER.apply_ip_charge_correction (port of WIRESCANANALYZER2.mlx).
        self.ipChargeCorrButton = QtWidgets.QPushButton("IP BPM+charge corr. (3179)")
        self.ipChargeCorrButton.setCheckable(True)
        self.ipChargeCorrButton.setToolTip(
            f"{IP_CHARGE_CORRECTION_WIRE} only.\n"
            "Shift each shot's wire position by the beam offset interpolated at the\n"
            f"wire from {IP_CORRECTION_BPMS[0]} / {IP_CORRECTION_BPMS[1]} and scale the PMT\n"
            f"by mean(TMIT)/TMIT from {IP_CORRECTION_BPMS[0]}.\n"
            "Supersedes 'Correct charge jitter' for this wire."
        )
        self.ipChargeCorrButton.setEnabled(
            self.WireDropdown.currentText().strip() == IP_CHARGE_CORRECTION_WIRE
        )
        analysis_layout.addWidget(self.ipChargeCorrButton)
        if self.layout() is not None:
            self.layout().insertWidget(1, self.analysisControls)


        # elf.tabWidget.removeTab(self.tabWidget.indexOf(self.AllWirePlots))
        # self.tabWidget.removeTab(self.tabWidget.indexOf(self.L3EnsemblePlots))

        # Quad scan tab: only allow numbers in the boxes
        self.QuadKMinBox.setValidator(QDoubleValidator(-1000.0, 1000.0, 4))
        self.QuadKMaxBox.setValidator(QDoubleValidator(-1000.0, 1000.0, 4))
        self.QuadStepsBox.setValidator(QIntValidator(1, 1000))

        # Quad scan tab: build the k array whenever a value is entered
        self.quad_k_array = None
        self.QuadKMinBox.editingFinished.connect(self.update_quad_k_array)
        self.QuadKMaxBox.editingFinished.connect(self.update_quad_k_array)
        self.QuadStepsBox.editingFinished.connect(self.update_quad_k_array)
        self.quad_scan_fitted_rms_dict = {}
        self.quad_scan_fitted_rms_error_dict = {}

        self.abort_requested = False
        self.axis = None
        self.last_scan = None
        self.last_emittance = None
        self.multi_scan_results = {
            ("L2", "X"): {},
            ("L2", "Y"): {},
            ("L3", "X"): {},
            ("L3", "Y"): {}, }

        for progress_bar in [self.progressBar_1, self.progressBar_2, self.progressBar_3, self.progressBar_4,
                             self.progressBar_5, self.progressBar_6, ]:
            progress_bar.setValue(0)

        # *********
        def make_plot_frame(frame):
            figure = Figure()
            canvas = FigureCanvas(figure)
            axes = figure.add_subplot(111)

            layout = QVBoxLayout(frame)
            layout.setContentsMargins(0, 0, 0, 0)
            layout.setSpacing(0)
            layout.addWidget(canvas)

            return figure, canvas, axes

        def make_1x4_plot_frame(frame):
            figure = Figure()
            canvas = FigureCanvas(figure)
            axes = figure.subplots(1, 4)

            layout = frame.layout()
            if layout is None:
                layout = QVBoxLayout(frame)
                layout.setContentsMargins(0, 0, 0, 0)
                layout.setSpacing(0)

            layout.addWidget(canvas)
            return figure, canvas, axes

        ## Plotting Frames:
        ### L2 X Frames
        self.frame_7_figure, self.frame_7_canvas, self.frame_7_axes = make_plot_frame(self.frame_7)
        ### L2 Y Frames
        self.frame_13_figure, self.frame_13_canvas, self.frame_13_axes = make_plot_frame(self.frame_13)
        ### L3 X Frames
        self.l3XPlot1_figure, self.l3XPlot1_canvas, self.l3XPlot1_axes = make_plot_frame(self.l3XPlot1)
        ### L3 Y Frames
        self.l3YPlot1_figure, self.l3YPlot1_canvas, self.l3YPlot1_axes = make_plot_frame(self.l3YPlot1)

        ### Single wire & IP X|Y Frames
        self.SingleWirePlot_figure, self.SingleWirePlot_canvas, self.SingleWirePlot_axes = make_plot_frame(
            self.SingleWirePlot_X)
        self.single_scan_results = {}
        # self.Xaxis_Label.hide()
        # self.Yaxis_Label.hide()

        # Quad-scan result frame.  frame_10 is the upper plot panel on the
        # Quad Scan tab; the lower panel contains its controls.
        self.QuadScanPlot_figure, self.QuadScanPlot_canvas, self.QuadScanPlot_axes = make_plot_frame(self.frame_10)

        # Emittance phase-space ellipse frames.
        self.emittance_plot_frames = {}
        for section, axis, frame in (
            ("L2", "X", self.l2EmittanceEllipseX),
            ("L2", "Y", self.l2EmittanceEllipseY),
            ("L3", "X", self.l3EmittanceEllipseX),
            ("L3", "Y", self.l3EmittanceEllipseY),
        ):
            self.emittance_plot_frames[(section, axis)] = make_plot_frame(frame)


        ################################################################################################################
        # Single Wire scan Tab
        ################################################################################################################
        # Scan Buttons:
        self.ScanXYpush.clicked.connect(lambda: self.scan_all(area="IP", axis="XY"))
        self.ScanXpush.clicked.connect(lambda: self.singlesscan(axis="X", progressBar=self.progressBar_1, ))
        self.ScanYpush.clicked.connect(lambda: self.singlesscan(axis="Y", progressBar=self.progressBar_1, ))
        self.AbortPush_2.clicked.connect(self.abort_scan)
        self.AbortPush.clicked.connect(self.abort_scan)
        # Park Buttons:
        self.ParkPush.clicked.connect(lambda: self.PARKXY())  # Parks to X or Y whatever is selected.
        self.ParkXpush.clicked.connect(lambda: self.parkFunc(axis="X"))
        self.ParkYpush.clicked.connect(lambda: self.parkFunc(axis="Y"))
        # Elog Button:
        self.ELOG.clicked.connect(lambda: self.elog_plot())
        self.ElogPush.clicked.connect(lambda: self.elog_plot())
        # Clear Buttons
        self.ClearX.clicked.connect(lambda: self.clear_single_plot("X"))
        self.ClearY.clicked.connect(lambda: self.clear_single_plot("Y"))
        self.ClearAll.clicked.connect(self.clear_all_single_plots)

        # Wire Dropdown:
        self.WireDropdown.clear()
        self.WireDropdown.addItems(
            [
                # L2
                "WIRE:LI11:444", "WIRE:LI11:614", "WIRE:LI11:744", "WIRE:LI12:214",
                # L3
                "WIRE:LI18:944", "WIRE:LI19:144", "WIRE:LI19:244", "WIRE:LI19:344",
                # IP
                "WIRE:LI20:3179",
                # "WIRE:LI20:3229",
            ])
        self.rms_axis_indices = {"X": 0, "Y": 1}
        self.rms_wire_indices = {self.WireDropdown.itemText(index): index for index in range(self.WireDropdown.count())}
        self.rms_result_names = ("raw_rms", "fitted_rms", "raw_rms_error", "fitted_rms_error")
        self.RMSdata = np.full((2, self.WireDropdown.count(), 6), np.nan)
        self.emittance_results = {}
        self.tao_model = None

        self.WireDropdown.setCurrentText("WIRE:LI20:3179")
        # self.WireDropdown.currentTextChanged.connect(lambda: self.load_dummy_DATA_PLOTS())
        self.WireDropdown.currentTextChanged.connect(self.wire_selection_changed)

        ################################################################################################################
        # Multi L2 X Wire scan Tab
        # ###############################################################################################################
        # Scan Buttons:
        self.l2XScan1Push.clicked.connect(lambda: self.scan(sec="LI11", loc="444", axis="X", plot_axes=self.frame_7_axes, plot_canvas=self.frame_7_canvas, progressBar=self.progressBar_2))
        self.l2XScan2Push.clicked.connect(lambda: self.scan(sec="LI11", loc="614", axis="X", plot_axes=self.frame_7_axes, plot_canvas=self.frame_7_canvas, progressBar=self.progressBar_2))
        self.l2XScan3Push.clicked.connect(lambda: self.scan(sec="LI11", loc="744", axis="X", plot_axes=self.frame_7_axes, plot_canvas=self.frame_7_canvas, progressBar=self.progressBar_2))
        self.l2XScan4Push.clicked.connect(lambda: self.scan(sec="LI12", loc="214", axis="X", plot_axes=self.frame_7_axes, plot_canvas=self.frame_7_canvas, progressBar=self.progressBar_2))
        # Logistical Buttons
        self.l2XElogPush.clicked.connect(lambda: self.elog_plot())
        self.l2XAbortPush.clicked.connect(self.abort_scan)
        self.l2XScanAllPush.clicked.connect(lambda: self.scan_all(area="L2", axis="X"))
        # CLEAR Buttons

        ################################################################################################################
        # Multi L2 Y Wire scan Tab
        ################################################################################################################
        self.yScan1Push.clicked.connect(lambda: self.scan(sec="LI11", loc="444", axis="Y", plot_axes=self.frame_13_axes, plot_canvas=self.frame_13_canvas, progressBar=self.progressBar_3))
        self.yScan2Push.clicked.connect(lambda: self.scan(sec="LI11", loc="614", axis="Y", plot_axes=self.frame_13_axes, plot_canvas=self.frame_13_canvas, progressBar=self.progressBar_3))
        self.yScan3Push.clicked.connect(lambda: self.scan(sec="LI11", loc="744", axis="Y", plot_axes=self.frame_13_axes, plot_canvas=self.frame_13_canvas, progressBar=self.progressBar_3))
        self.yScan4Push.clicked.connect(lambda: self.scan(sec="LI12", loc="214", axis="Y", plot_axes=self.frame_13_axes, plot_canvas=self.frame_13_canvas, progressBar=self.progressBar_3))
        self.yElogPush.clicked.connect(lambda: self.elog_plot())
        self.yScanAllPush.clicked.connect(lambda: self.scan_all(area="L2", axis="Y"))
        self.yAbortPush.clicked.connect(self.abort_scan)

        ################################################################################################################
        # Multi L3 X Wire scan Tab
        ################################################################################################################
        self.l3XScan1Push.clicked.connect(lambda: self.scan(sec="LI18", loc="944", axis="X", plot_axes=self.l3XPlot1_axes, plot_canvas=self.l3XPlot1_canvas, progressBar=self.progressBar_4))
        self.l3XScan2Push.clicked.connect(lambda: self.scan(sec="LI19", loc="144", axis="X", plot_axes=self.l3XPlot1_axes, plot_canvas=self.l3XPlot1_canvas, progressBar=self.progressBar_4))
        self.l3XScan3Push.clicked.connect(lambda: self.scan(sec="LI19", loc="244", axis="X", plot_axes=self.l3XPlot1_axes, plot_canvas=self.l3XPlot1_canvas, progressBar=self.progressBar_4))
        self.l3XScan4Push.clicked.connect(lambda: self.scan(sec="LI19", loc="344", axis="X", plot_axes=self.l3XPlot1_axes, plot_canvas=self.l3XPlot1_canvas, progressBar=self.progressBar_4))
        self.l3XElogPush.clicked.connect(lambda: self.elog_plot())
        self.l3XScanAllPush.clicked.connect(lambda: self.scan_all(area="L3", axis="X"))
        self.l3XAbortPush.clicked.connect(self.abort_scan)

        ################################################################################################################
        # Multi L3 Y Wire scan Tab
        ################################################################################################################
        self.l3YScan1Push.clicked.connect(lambda: self.scan(sec="LI18", loc="944", axis="Y", plot_axes=self.l3YPlot1_axes, plot_canvas=self.l3YPlot1_canvas, progressBar=self.progressBar_5))
        self.l3YScan2Push.clicked.connect(lambda: self.scan(sec="LI19", loc="144", axis="Y", plot_axes=self.l3YPlot1_axes, plot_canvas=self.l3YPlot1_canvas, progressBar=self.progressBar_5))
        self.l3YScan3Push.clicked.connect(lambda: self.scan(sec="LI19", loc="244", axis="Y", plot_axes=self.l3YPlot1_axes, plot_canvas=self.l3YPlot1_canvas, progressBar=self.progressBar_5))
        self.l3YScan4Push.clicked.connect(lambda: self.scan(sec="LI19", loc="344", axis="Y", plot_axes=self.l3YPlot1_axes, plot_canvas=self.l3YPlot1_canvas, progressBar=self.progressBar_5))
        self.l3YElogPush.clicked.connect(lambda: self.elog_plot())
        self.l3YScanAllPush.clicked.connect(lambda: self.scan_all(area="L3", axis="Y"))
        self.l3YAbortPush.clicked.connect(self.abort_scan)

        ################################################################################################################
        # Emit/Match Tab
        ################################################################################################################
        self.l2CalcEmitXPush.clicked.connect(lambda checked=False: self.run_emittance_calculation("L2", "X"))
        self.l2CalcEmitYPush.clicked.connect(lambda checked=False: self.run_emittance_calculation("L2", "Y"))
        self.l3CalcEmitXPush.clicked.connect(lambda checked=False: self.run_emittance_calculation("L3", "X"))
        self.l3CalcEmitYPush.clicked.connect(lambda checked=False: self.run_emittance_calculation("L3", "Y"))
        ################################################################################################################
        # Quad Scan Wire scan Tab
        ################################################################################################################
        # Scan Buttons:
        self.QuadScanXYpush.clicked.connect(lambda: self.quad_scan_all(axis="XY"))
        self.QuadScanXpush.clicked.connect(lambda: self.quad_scan_all(axis="X"))
        self.QuadScanYpush.clicked.connect(lambda: self.quad_scan_all(axis="Y"))
        self.AbortPush_quad.clicked.connect(self.abort_scan)
        self.ElogPush_2.clicked.connect(self.elog_plot)
        self.ParkPush_2.clicked.connect(self.park_quad_current_axis)
        self.ParkXpush_2.clicked.connect(lambda: self.park_quad_wire("X"))
        self.ParkYpush_2.clicked.connect(lambda: self.park_quad_wire("Y"))
        self.pushButton_3.clicked.connect(self.clear_quad_plot)
        self.pushButton_4.clicked.connect(lambda: self.clear_quad_axis("X"))
        self.pushButton_6.clicked.connect(lambda: self.clear_quad_axis("Y"))

        # Convenient area presets for the quad/wire selectors.
        self.toolButton.clicked.connect(lambda: self.select_quad_area("INJ"))
        self.toolButton_2.clicked.connect(lambda: self.select_quad_area("L3"))
        self.toolButton_3.clicked.connect(lambda: self.select_quad_area("IP"))

        ################################################################################################################



    # Wire scanning Funcitons
    ################################################################################################################
    def clear_single_plot(self, axis):
        self.single_scan_results.pop(axis, None)
        self.update_single_subplots()
        print(f"Cleared {axis} plot")

    def clear_all_single_plots(self):
        self.single_scan_results.clear()
        self.update_single_subplots()
        print("Cleared X and Y plots")

    def abort_scan(self):
        self.abort_requested = True
        print("Scan aborted")

    # Default synchronized charge (TMIT) BSA buffers per wire.  Only the LI20
    # entry is verified (WIRESCANANALYZER.mlx).  Add L2/L3 BPM TMITHSTBR names
    # here once confirmed against the control-room BSA device list; until then
    # those wires require the PV to be typed in.
    DEFAULT_CHARGE_PV = {
        "WIRE:LI20:3179": "BPMS:LI20:3156:TMITHSTBR",
    }

    def ip_charge_correction_requested(self, wire_pv):
        """True when the IP toggle is down and the scan wire is WIRE:LI20:3179."""
        button = getattr(self, "ipChargeCorrButton", None)
        return bool(button is not None and button.isChecked()
                    and wire_pv == IP_CHARGE_CORRECTION_WIRE)

    def make_scan_wire(self, wire_pv, area, axis):
        charge_pv = None
        ip_correction = self.ip_charge_correction_requested(wire_pv)
        if ip_correction and self.chargeJitterCheck.isChecked():
            print("IP BPM+charge correction selected; the generic charge-jitter "
                  "correction is skipped for this scan to avoid normalizing twice.")
        if self.chargeJitterCheck.isChecked() and not ip_correction:
            charge_pv = self.chargePVEdit.text().strip()
            if not charge_pv:
                charge_pv = self.DEFAULT_CHARGE_PV.get(wire_pv)
                if charge_pv:
                    self.chargePVEdit.setText(charge_pv)
                    print(f"Using default charge PV {charge_pv} for {wire_pv}")
                else:
                    raise ScanSetupError(
                        f"Correct charge jitter is ticked but no charge BSA history PV "
                        f"(…TMITHSTBR) is entered and there is no default for {wire_pv}.\n"
                        "Enter one or untick the box."
                    )
            if not charge_pv.upper().endswith("HSTBR"):
                raise ScanSetupError(
                    f"'{charge_pv}' is not a BSA history buffer (…HSTBR). "
                    "Shot-by-shot charge correction needs the TMITHSTBR buffer."
                )
        return wireFunk(wirePV=wire_pv, area=area, axis=axis, charge_pv=charge_pv,
                        ip_bpm_correction=ip_correction)

    def analyze_wire_profile(self, x, pmt_data, wire_pv, n_bootstrap, ip_buffers=None, axis="Y"):
        # Optional WIRE:LI20:3179 BPM-trajectory + charge correction.  Done on the
        # raw shots (before smoothing) through PF_FINDER so the corrected x/y are
        # what every later analysis step sees.
        ip_info = None
        if ip_buffers is not None:
            corrector = PF_FINDER(x, pmt_data, wire_pv)
            x, pmt_data = corrector.apply_ip_charge_correction(axis=axis, **ip_buffers)
            ip_info = corrector.ip_charge_correction
            print(f"IP BPM+charge correction: {ip_info['samples']} shots kept, "
                  f"{ip_info['dropped']} dropped | charge jitter RMS "
                  f"{100 * ip_info['relative_jitter_rms']:.2f}% | BPM offset RMS "
                  f"{ip_info['offset_rms_um']:.2f} um")
        smooth = savgol_filter(pmt_data, 11, 2) if len(pmt_data) >= 11 else pmt_data.copy()
        finder = PF_FINDER(x, smooth, wire_pv)
        finder.ip_charge_correction = ip_info
        finder.find_peaks_and_widths()

        try:
            if self.twoBunchCheck.isChecked():
                bunches = finder.calculate_two_bunch_profiles(
                    raw_y=pmt_data,
                    smoothed_y=smooth,
                    n_bootstrap=min(n_bootstrap, 20),
                )
                # Preserve the existing one-result interface using bunch 1 while
                # retaining both independent analyses in the scan record.
                primary = bunches[0]
                return finder, primary["result"], primary["error_result"], bunches

            result = finder.calculate_beam_rms(raw_y=pmt_data, smoothed_y=smooth)
            error = finder.calculate_single_scan_error(
                raw_y=pmt_data,
                smoothed_y=smooth,
                n_bootstrap=n_bootstrap,
            )
        except RuntimeError as exc:
            print(f"WARNING: Gaussian fit failed: {exc}; using raw beam values")
            result = finder.calculate_beam_rms(
                raw_y=pmt_data, smoothed_y=smooth, fit_asym_gauss=False
            )
            result["fitted_rms"] = result["raw_rms"]
            result["corrected_fitted_rms"] = result["corrected_raw_rms"]
            result["fitted_centroid"] = result["beam_centroid"]
            result["fitted_skew"] = result["beam_skew"]
            result["fitted_kurtosis"] = result["beam_kurtosis"]
            error = {"raw_rms_error": 0.0, "fitted_rms_error": 0.0}
        except (ValueError, IndexError, FloatingPointError) as exc:
            print(f"WARNING: Beam analysis failed: {exc}; displaying acquired raw data")
            saved_results = finder.results
            finder.results = []
            result = finder.calculate_beam_rms(raw_y=pmt_data, smoothed_y=smooth, fit_asym_gauss=False)
            finder.results = saved_results
            result["analysis_error"] = str(exc)
            error = {"raw_rms_error": 0.0, "fitted_rms_error": 0.0}
        return finder, result, error, None

    @staticmethod
    def scan_size_text(result, error_result, bunches=None):
        if bunches:
            return " | ".join(
                f"B{item['bunch']} {item['result']['fitted_rms']:.3f} ± "
                f"{item['error_result']['fitted_rms_error']:.3f}"
                for item in bunches
            )
        return f"{result['fitted_rms']:.3f} ± {error_result['fitted_rms_error']:.3f}"

    def clear_quad_axis(self, axis):
        self.quad_scan_fitted_rms_dict.pop(axis, None)
        self.quad_scan_fitted_rms_error_dict.pop(axis, None)
        if self.quad_k_array is None:
            self.clear_quad_plot()
        else:
            self.quad_scan_plot()
        print(f"Cleared quad-scan {axis} data")

    def clear_quad_plot(self):
        self.quad_scan_fitted_rms_dict.clear()
        self.quad_scan_fitted_rms_error_dict.clear()
        self.QuadScanPlot_figure.clear()
        self.QuadScanPlot_axes = self.QuadScanPlot_figure.add_subplot(111)
        self.QuadScanPlot_canvas.draw_idle()
        self.progressBar_6.setValue(0)
        print("Cleared quad-scan figure")

    def selected_quad_wire(self):
        wire_pv = self.QuadPVDropdown_2.currentText().strip()
        if not wire_pv.startswith("WIRE:"):
            raise ValueError("Select a WIRE entry for a non-injector quad scan.")
        return wire_pv

    @guarded_slot
    def park_quad_wire(self, axis):
        wire_pv = self.selected_quad_wire()
        wireFunk(wirePV=wire_pv, axis=axis).ParkerFunk()

    @guarded_slot
    def park_quad_current_axis(self):
        if self.axis in ("X", "Y"):
            self.park_quad_wire(self.axis)

    def select_quad_area(self, area):
        presets = {
            "INJ": ("QUAD:IN10:525", "QUAD:IN10:525"),
            "L3": ("LI18:QUAD:801", "WIRE:LI18:944"),
            "IP": ("LI20:LGPS:1910", "WIRE:LI20:3179"),
        }
        quad, diagnostic = presets[area]
        self.QuadPVDropdown.setCurrentText(quad)
        self.QuadPVDropdown_2.setCurrentText(diagnostic)
        print(f"Selected {area} quad-scan preset")

    def get_multi_plot(self, area, axis):
        area = area.upper()
        axis = axis.upper()

        plot_map = {
            ("L2", "X"): (
                self.frame_7_figure,
                self.frame_7_canvas,
            ),
            ("L2", "Y"): (
                self.frame_13_figure,
                self.frame_13_canvas,
            ),
            ("L3", "X"): (
                self.l3XPlot1_figure,
                self.l3XPlot1_canvas,
            ),
            ("L3", "Y"): (
                self.l3YPlot1_figure,
                self.l3YPlot1_canvas,
            ),
        }

        key = (area, axis)

        if key not in plot_map:
            raise ValueError(
                f"Unsupported plot selection: area={area}, axis={axis}"
            )

        return plot_map[key]

    def update_multi_subplots(self, area, axis):
        area = area.upper()
        axis = axis.upper()
        key = (area, axis)

        figure, canvas = self.get_multi_plot(area, axis)
        scan_results = self.multi_scan_results[key]
        number_of_plots = len(scan_results)

        figure.clear()

        if number_of_plots == 0:
            canvas.draw_idle()
            return
        elif number_of_plots == 1:
            rows, columns = 1, 1
        elif number_of_plots == 2:
            rows, columns = 1, 2
        elif number_of_plots == 3:
            rows, columns = 1, 3
        else:
            rows, columns = 2, 2

        axes = figure.subplots(rows, columns, squeeze=False, ).flatten()



        for plot_axis, (wire_name, scan_data) in zip(axes, scan_results.items()):
            result = scan_data["result"]
            charge_label = " | charge corrected" if scan_data.get("charge_correction") else ""
            if (scan_data.get("sync_info") or {}).get("charge_correction_warning") and not scan_data.get("charge_correction"):
                charge_label = " | charge corr. SKIPPED"
            if scan_data.get("ip_charge_correction"):
                charge_label += " | IP BPM+charge corr."
            if scan_data.get("bunches"):
                scan_data["finder"].plot_two_bunch_profiles(
                    scan_data["bunches"], show=False, ax=plot_axis
                )
                plot_axis.set_title(f"{wire_name} | {axis} | 2-Bunch{charge_label}", fontsize=10)
            else:
                scan_data["finder"].plot_beam_rms(
                    beam_result=result,
                    error_result=scan_data["error_result"],
                    show=False,
                    ax=plot_axis,
                )
                plot_axis.set_title(
                    f"{wire_name} | {axis}{charge_label}\nRMS: {result['fitted_rms']:.2f} µm | "
                    f"Skew/Kurt: {result['fitted_skew']:.2f} / {result['fitted_kurtosis']:.2f}",
                    fontsize=10,
                )
        
        #for plot_axis, (wire_name, scan_data) in zip(axes, scan_results.items(),):
         #   result = scan_data["result"]
          #  scan_data["finder"].plot_beam_rms(beam_result=scan_data["result"], error_result=scan_data["error_result"], show=False, ax=plot_axis, )
           # plot_axis.set_title( f"{wire_name} | {axis}\n" f"RMS: {result['fitted_rms']:.2f} µm | " f"Skew/Kurt: {result['fitted_skew']:.2f} / " f"{result['fitted_kurtosis']:.2f}", fontsize=10 )

        # Remove any unused subplot positions.
        for unused_axis in axes[number_of_plots:]:
            unused_axis.remove()

        figure.tight_layout()
        canvas.draw_idle()

    def update_single_subplots(self):
        figure = self.SingleWirePlot_figure
        figure.clear()

        scanned_axes = [
            axis for axis in ("X", "Y")
            if axis in self.single_scan_results
        ]

        if len(scanned_axes) == 1:
            plot_axes = [figure.add_subplot(1, 1, 1)]
        else:
            plot_axes = figure.subplots(1, 2, squeeze=False).flatten()

        for axis, ax in zip(scanned_axes, plot_axes):
            scan = self.single_scan_results[axis]

            if scan.get("bunches"):
                scan["finder"].plot_two_bunch_profiles(scan["bunches"], show=False, ax=ax)
            else:
                scan["finder"].plot_beam_rms(
                    beam_result=scan["result"],
                    error_result=scan["error_result"],
                    show=False,
                    ax=ax,
                )

            modes = []
            if scan.get("bunches"):
                modes.append("2-Bunch")
            if scan.get("charge_correction"):
                modes.append("charge corrected")
            elif (scan.get("sync_info") or {}).get("charge_correction_warning"):
                modes.append("charge corr. SKIPPED")
            if scan.get("ip_charge_correction"):
                modes.append("IP BPM+charge corr.")
            suffix = f" | {' | '.join(modes)}" if modes else ""
            ax.set_title(f"{axis}-Axis{suffix}")

        figure.tight_layout()
        self.SingleWirePlot_canvas.draw_idle()
    @guarded_slot
    def singlesscan(self, sec=None, loc=None, axis=None, progressBar=None):
        self.abort_requested = False
        axis = "X" if axis is None else axis.upper()
        self.axis = axis

        if sec is None or loc is None:
            _, selected_sec, selected_loc = (self.WireDropdown.currentText().split(":"))
            sec = selected_sec if sec is None else sec
            loc = selected_loc if loc is None else loc

        if sec == "LI11" or sec == "LI12":
            self.area = "L2"
        elif sec == "LI18" or sec == "LI19":
            self.area = "L3"
        elif sec == "LI20":
            self.area = "IP"

        self.sec = sec
        self.loc = loc
        self.wirePV = f"WIRE:{self.sec}:{self.loc}"
        wire = self.make_scan_wire(self.wirePV, self.area, axis)

        if progressBar is not None:
            progressBar.setValue(0)

        def update_scan_progress(value):
            if progressBar is not None:
                progressBar.setValue(value)
                QtWidgets.QApplication.processEvents()
            return self.abort_requested

        x, PMTdata = wire.scanfunk(progress_callback=update_scan_progress)

        if self.abort_requested:
            print(f"{self.axis} scan aborted")
            return

        finder, result, error_result, bunches = self.analyze_wire_profile(
            x, PMTdata, self.wirePV, n_bootstrap=3,
            ip_buffers=wire.ip_correction_buffers, axis=axis,
        )

        # finder.plot_beam_rms(beam_result=result, error_result=error_result, show=False, ax=plot_axes,)
        self.single_scan_results[axis] = {
            "finder": finder,
            "result": result,
            "error_result": error_result,
            "bunches": bunches,
            "charge_correction": wire.charge_correction,
            "ip_charge_correction": finder.ip_charge_correction,
            "sync_info": wire.sync_info,
        }

        self.update_single_subplots()
        self.SingleWirePlot_canvas.draw_idle()

        # self.show_single_plot(axis)
        # finder.plot_beam_rms(beam_result=result, error_result=error_result, show=False, ax=plot_axes,)
        # plot_canvas.draw_idle()

        # Save the figure from this scan.
        # Save the current single-wire figure.
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        self.outfile = Path(f"WIRE_{sec}_{loc}_{axis}_{timestamp}.png")

        self.SingleWirePlot_figure.savefig(self.outfile, dpi=150, bbox_inches="tight", )

        # Remember the scan for the Elog button.
        self.last_scan = {
            "wire": f"WIRE:{sec}:{loc}",
            "axis": axis,
            "figure": self.SingleWirePlot_figure,
            "outfile": self.outfile,
            "raw_rms": result["raw_rms"],
            "raw_rms_error": error_result["raw_rms_error"],
            "fitted_rms": result["fitted_rms"],
            "fitted_rms_error": error_result["fitted_rms_error"],
            "raw_skew": result["beam_skew"],
            "raw_kurtosis": result["beam_kurtosis"],
            "fitted_skew": result["fitted_skew"],
            "fitted_kurtosis": result["fitted_kurtosis"],
            "bunches": bunches,
            "charge_correction": wire.charge_correction,
            "ip_charge_correction": finder.ip_charge_correction,
            "sync_info": wire.sync_info,
        }

        print(f"Figure saved: {self.outfile.resolve()}")
        # self.elog_plot()
        # print("Sent to Facet Elog")
        if self.axis == "X":
            self.InnerposX.setText(str(wire.OGlower_pv.get()))
            self.OutterposX.setText(str(wire.OGupper_pv.get()))
            self.X_Size.setText(self.scan_size_text(result, error_result, bunches))
            # if self.sec == "LI20" and self.loc == "3179":
            # ep.caput("WIRE:LI20:3179:XRMS", result["raw_rms"], )

        elif self.axis == "Y":
            self.InnerposY.setText(str(wire.OGlower_pv.get()))
            self.OutterposY.setText(str(wire.OGupper_pv.get()))
            self.Y_Size.setText(self.scan_size_text(result, error_result, bunches))
        # if self.sec == "LI20" and self.loc == "3179":
        # ep.caput("WIRE:LI20:3179:YRMS", result["raw_rms"], )

    @guarded_slot
    def scan(self, sec=None, loc=None, axis=None, plot_axes=None, plot_canvas=None, progressBar=None):
        self.abort_requested = False
        axis = "X" if axis is None else axis.upper()
        self.axis = axis

        if sec is None or loc is None:
            _, selected_sec, selected_loc = self.WireDropdown.currentText().split(":")
            sec = selected_sec if sec is None else sec
            loc = selected_loc if loc is None else loc

        if sec in ("LI11", "LI12"):
            self.area = "L2"
        elif sec in ("LI18", "LI19"):
            self.area = "L3"
        elif sec == "LI20":
            self.area = "IP"
        else:
            raise ValueError(f"Unknown wire section: {sec}")

        self.sec = sec
        self.loc = loc
        self.wirePV = f"WIRE:{self.sec}:{self.loc}"

        wire = self.make_scan_wire(self.wirePV, self.area, axis)

        if progressBar is not None:
            progressBar.setValue(0)

        def update_scan_progress(value):
            if progressBar is not None:
                progressBar.setValue(value)
                QtWidgets.QApplication.processEvents()
            return self.abort_requested

        x, PMTdata = wire.scanfunk(progress_callback=update_scan_progress)

        if self.abort_requested:
            return

        finder, result, error_result, bunches = self.analyze_wire_profile(
            x, PMTdata, self.wirePV, n_bootstrap=100,
            ip_buffers=wire.ip_correction_buffers, axis=axis,
        )

        wire_name = f"WIRE:{sec}:{loc}"

        # Multi-wire L2/L3 subplot.
        if self.area in ("L2", "L3"):
            key = (self.area, self.axis)
            self.multi_scan_results[key][wire_name] = {
                "finder": finder,
                "result": result,
                "error_result": error_result,
                "bunches": bunches,
                "charge_correction": wire.charge_correction,
                "ip_charge_correction": finder.ip_charge_correction,
                "sync_info": wire.sync_info,
            }
            self.update_multi_subplots(area=self.area, axis=self.axis)
            active_figure, _ = self.get_multi_plot(self.area, self.axis)

        # Single-wire/IP plot.
        else:
            if bunches:
                finder.plot_two_bunch_profiles(bunches, show=False, ax=plot_axes)
            else:
                finder.plot_beam_rms(beam_result=result, error_result=error_result, show=False, ax=plot_axes)
            plot_canvas.draw_idle()
            active_figure = plot_axes.figure

        # Store results for the emittance calculation.
        if wire_name in self.rms_wire_indices and not bunches:
            axis_index = self.rms_axis_indices[axis]
            wire_index = self.rms_wire_indices[wire_name]

            # Columns: raw, fitted, raw_err, fitted_err, wire-corrected fitted,
            # wire-corrected fitted err.  The emittance fit uses the last two.
            corrected = result.get("corrected_fitted_rms", np.nan)
            corrected_error = error_result.get("corrected_fitted_rms_error")
            if corrected_error is None:
                # Propagate through sqrt(s² - w²): ds_c = (s / s_c) ds
                fitted = result["fitted_rms"]
                corrected_error = (fitted / corrected * error_result["fitted_rms_error"]
                                   if corrected and np.isfinite(corrected) and corrected > 0
                                   else error_result["fitted_rms_error"])
            self.RMSdata[axis_index, wire_index, :] = [
                result["raw_rms"],
                result["fitted_rms"],
                error_result["raw_rms_error"],
                error_result["fitted_rms_error"],
                corrected,
                corrected_error,
            ]

        # Save the active figure.
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        self.outfile = Path(f"WIRE_{sec}_{loc}_{axis}_{timestamp}.png")
        active_figure.savefig(self.outfile, dpi=150, bbox_inches="tight")

        # Remember the most recent scan.
        self.last_scan = {
            "wire": wire_name,
            "axis": axis,
            "figure": active_figure,
            "outfile": self.outfile,
            "raw_rms": result["raw_rms"],
            "fitted_rms": result["fitted_rms"],
            "raw_rms_error": error_result["raw_rms_error"],
            "fitted_rms_error": error_result["fitted_rms_error"],
            "raw_skew": result["beam_skew"],
            "raw_kurtosis": result["beam_kurtosis"],
            "fitted_skew": result["fitted_skew"],
            "fitted_kurtosis": result["fitted_kurtosis"],
            "bunches": bunches,
            "charge_correction": wire.charge_correction,
            "ip_charge_correction": finder.ip_charge_correction,
            "sync_info": wire.sync_info,
        }

        print(f"Figure saved: {self.outfile.resolve()}")
        # self.elog_plot()
        # print("Sent to Facet Elog")

        if self.sec == "LI20" and self.loc == "3179":
            if self.axis == "X":
                caput("WIRE:LI20:3179:XRMS", result["raw_rms"])
            elif self.axis == "Y":
                caput("WIRE:LI20:3179:YRMS", result["raw_rms"])
                
    @guarded_slot
    def scan_all(self, area="L2", axis="X"):
        area = area.upper()
        axis = axis.upper()
        if area == "IP":
            planes = ("X", "Y") if axis == "XY" else (axis,)
            for scan_number, plane in enumerate(planes):
                self.singlesscan(axis=plane, progressBar=self.progressBar_1)
                if self.abort_requested:
                    return
                if scan_number < len(planes) - 1:
                    pause = QtCore.QEventLoop()
                    QtCore.QTimer.singleShot(1000, pause.quit)
                    pause.exec_()
            return

        wires = {
            "L2": (("LI11", "444"), ("LI11", "614"), ("LI11", "744"), ("LI12", "214")),
            "L3": (("LI18", "944"), ("LI19", "144"), ("LI19", "244"), ("LI19", "344")),
        }
        figure, canvas = self.get_multi_plot(area, axis)
        progress = {("L2", "X"): self.progressBar_2, ("L2", "Y"): self.progressBar_3,
                    ("L3", "X"): self.progressBar_4, ("L3", "Y"): self.progressBar_5}[(area, axis)]
        selected_wires = wires[area]
        for scan_number, (sec, loc) in enumerate(selected_wires):
            self.scan(sec=sec, loc=loc, axis=axis, plot_axes=figure.axes[0],
                      plot_canvas=canvas, progressBar=progress)
            if self.abort_requested:
                return
            if scan_number < len(selected_wires) - 1:
                pause = QtCore.QEventLoop()
                QtCore.QTimer.singleShot(1000, pause.quit)
                pause.exec_()
            
    # QUAD Scan Functions: 
    ################################################################################################################
    
    @guarded_slot
    def quad_singlesscan(self, axis=None, progressBar=None):

        ####################
        # init wire object #
        ####################

        self.abort_requested = False
        axis = "X" if axis is None else axis.upper()

        self.axis = axis
        self.wirePV = self.selected_quad_wire()
        _, self.sec, self.loc = self.wirePV.split(":")
        if self.sec in ("LI11", "LI12"):
            self.area = "L2"
        elif self.sec in ("LI18", "LI19"):
            self.area = "L3"
        else:
            self.area = "IP"

        wire = self.make_scan_wire(self.wirePV, self.area, axis)

        #####################
        # init progress bar #
        #####################

        if progressBar is not None:
            progressBar.setValue(0)

        def update_scan_progress(value):
            if progressBar is not None:
                progressBar.setValue(value)
                QtWidgets.QApplication.processEvents()
            return self.abort_requested

        ####################
        # do the wire scan #
        ####################

        x, PMTdata = wire.scanfunk(progress_callback=update_scan_progress)

        if self.abort_requested:
            print(f"{self.axis} scan aborted")
            return

        ################
        # process data #
        ################

        smooth_signal = PMTdata.copy()
        finder = PF_FINDER(x, smooth_signal, self.wirePV)
        finder.find_peaks_and_widths()

        try:
            result = finder.calculate_beam_rms(raw_y=PMTdata, smoothed_y=smooth_signal, )
            error_result = finder.calculate_single_scan_error(raw_y=PMTdata, smoothed_y=smooth_signal, n_bootstrap=3, )
        except RuntimeError:
            print("WARNING: Gaussian fit failed; using raw beam values")

            result = finder.calculate_beam_rms(raw_y=PMTdata, smoothed_y=smooth_signal, fit_asym_gauss=False, )

            result["fitted_rms"] = result["raw_rms"]
            result["corrected_fitted_rms"] = result["corrected_raw_rms"]
            result["fitted_centroid"] = result["beam_centroid"]
            result["fitted_skew"] = result["beam_skew"]
            result["fitted_kurtosis"] = result["beam_kurtosis"]

            error_result = {"raw_rms_error": 0.0, "fitted_rms_error": 0.0, }

        # Remember the measurement.  The completed quad-scan figure is saved
        # and offered to Elog after all k points, not once per wire motion.
        self.last_scan = {
            "wire": f"WIRE:{self.sec}:{self.loc}",
            "axis": axis,
            "figure": self.QuadScanPlot_figure,
            "outfile": None,
            "raw_rms": result["raw_rms"],
            "raw_rms_error": error_result["raw_rms_error"],
            "fitted_rms": result["fitted_rms"],
            "fitted_rms_error": error_result["fitted_rms_error"],
            "raw_skew": result["beam_skew"],
            "raw_kurtosis": result["beam_kurtosis"],
            "fitted_skew": result["fitted_skew"],
            "fitted_kurtosis": result["fitted_kurtosis"],
        }

        if self.axis == "X":
            self.InnerposX_2.setText(str(wire.OGlower_pv.get()))
            self.OutterposX_2.setText(str(wire.OGupper_pv.get()))
            self.X_Size_2.setText(f'{result["fitted_rms"]:.3f} ± {error_result["fitted_rms_error"]:.3f}')
            # if self.sec == "LI20" and self.loc == "3179":
            # ep.caput("WIRE:LI20:3179:XRMS", result["raw_rms"], )

        elif self.axis == "Y":
            self.InnerposY_2.setText(str(wire.OGlower_pv.get()))
            self.OutterposY_2.setText(str(wire.OGupper_pv.get()))
            self.Y_Size_2.setText(f'{result["fitted_rms"]:.3f} ± {error_result["fitted_rms_error"]:.3f}')

        ##################
        # append to dict #
        ##################

        if axis not in self.quad_scan_fitted_rms_dict.keys():
            self.quad_scan_fitted_rms_dict[axis] = [self.last_scan["fitted_rms"]]
            self.quad_scan_fitted_rms_error_dict[axis] = [self.last_scan["fitted_rms_error"]]
        else:
            self.quad_scan_fitted_rms_dict[axis].append(self.last_scan["fitted_rms"])
            self.quad_scan_fitted_rms_error_dict[axis].append(self.last_scan["fitted_rms_error"])

    @guarded_slot
    def INJ_quad_scan(self, axis="XY"):
        """Scan the injector quad through BCTRL and measure PROF:IN10:571."""
        quadSet = get_pv("QUAD:IN10:525:BCTRL")
        quadRbv = get_pv("QUAD:IN10:525:BACT")
        QuadOG_val = quadSet.get()
        Qsteps = len(self.quad_k_array)
        planes = ("X", "Y") if axis == "XY" else (axis,)
        self.quad_scan_fitted_rms_dict = {plane: [] for plane in planes}
        self.quad_scan_fitted_rms_error_dict = {plane: [] for plane in planes}
        self.abort_requested = False

        try:
            for i, ki in enumerate(self.quad_k_array):
                if self.abort_requested:
                    break
                quadSet.put(float(ki), wait=True)
                self.wait_for_quad(quadRbv, ki)
                print(f"Injector quad BCTRL={ki}; BACT={quadRbv.get()}")
                xrms, xerr, yrms, yerr = self.XY_profile()
                measured = {"X": (xrms, xerr), "Y": (yrms, yerr)}
                for plane in planes:
                    rms, error = measured[plane]
                    self.quad_scan_fitted_rms_dict[plane].append(rms)
                    self.quad_scan_fitted_rms_error_dict[plane].append(error)
                self.progressBar_6.setValue(round(100 * (i + 1) / Qsteps))
                QtWidgets.QApplication.processEvents()
                self.quad_scan_plot()
        finally:
            if QuadOG_val is not None:
                quadSet.put(float(QuadOG_val), wait=True)
                print(f"Restored QUAD:IN10:525:BCTRL to {QuadOG_val}")

        self.finish_quad_scan("QUAD:IN10:525", "PROF:IN10:571")
        return self.quad_scan_fitted_rms_dict

    def XY_profile(self, profmon="PROF:IN10:571", nshots=5):
        shutter = get_pv("IOS:SYS1:MP01:MSHUTCTL")
        profmon = get_pv(profmon)
        shutter.put(0, wait=True)
        bg = profmon.get(use_monitor=False)
        shutter.put(1, wait=True)
        x_shots = np.zeros(nshots)
        y_shots = np.zeros(nshots)

        for i in range(nshots):
            pixels = profmon.get(use_monitor=False)
            if pixels is None:
                raise RuntimeError("I Didnt See an Image, Try again...")
            image = np.asarray(pixels, dtype=float)
            bg = np.asarray(bg, dtype=float)
            image = image - bg
            ppum = 0.25  # Pixels per um
            rms = {}

            for plane, axis in [("X", 0), ("Y", 1)]:
                profile = image.sum(axis=axis)
                weights = np.clip(profile, 0, None)
                position = np.arange(profile.size) / ppum
                centroid = np.average(position, weights=weights)
                rms[plane] = np.sqrt(np.average((position - centroid) ** 2, weights=weights))
            x_shots[i] = rms["X"]
            y_shots[i] = rms["Y"]
        self.Xrms = x_shots.mean()
        self.Yrms = y_shots.mean()
        # Uncertainty part requires nshots >= 2 atleast to work
        self.Xrms_error = x_shots.std(ddof=1) / np.sqrt(nshots)
        self.Yrms_error = y_shots.std(ddof=1) / np.sqrt(nshots)

        return self.Xrms, self.Xrms_error, self.Yrms, self.Yrms_error

    
    @guarded_slot
    def quad_scan_all(self, axis="XY"):
        """Run an injector profile scan or a wire-based L3/IP quad scan."""
        axis = axis.upper()
        if axis not in ("X", "Y", "XY"):
            raise ValueError("axis must be X, Y, or XY")

        self.update_quad_k_array()
        if self.quad_k_array is None or len(self.quad_k_array) == 0:
            raise ValueError("Enter k min, k max, and the number of scan steps first.")

        quad_pv_root = self.QuadPVDropdown.currentText()
        if quad_pv_root == "QUAD:IN10:525":
            return self.INJ_quad_scan(axis)

        wire_pv = self.selected_quad_wire()
        quad_set = get_pv(f"{quad_pv_root}:BDES")
        original_k = quad_set.get()
        n_steps = len(self.quad_k_array)
        self.abort_requested = False
        self.quad_scan_fitted_rms_dict = {}
        self.quad_scan_fitted_rms_error_dict = {}

        try:
            for index, ki in enumerate(self.quad_k_array):
                if self.abort_requested:
                    break

                print(f"[quad_scan_all] Setting {quad_pv_root} to {ki}")
                set_magnets([quad_pv_root], [float(ki)])
                self.wait_for_quad(get_pv(f"{quad_pv_root}:BACT"), ki)
                QtWidgets.QApplication.processEvents()

                for plane in (("X", "Y") if axis == "XY" else (axis,)):
                    self.quad_singlesscan(axis=plane, progressBar=self.progressBar_6)
                    if self.abort_requested:
                        break

                self.progressBar_6.setValue(round(100 * (index + 1) / n_steps))
                self.quad_scan_plot()
        finally:
            if original_k is not None:
                set_magnets([quad_pv_root], [float(original_k)])
                print(f"Restored {quad_pv_root} to {original_k}")

        self.finish_quad_scan(quad_pv_root, wire_pv)
        return self.quad_scan_fitted_rms_dict

    def wait_for_quad(self, readback_pv, target, tolerance=0.1, max_wait=15.0):
        """Wait briefly for BACT; warn and continue if no useful readback arrives."""
        deadline = monotonic() + max_wait
        while monotonic() < deadline:
            value = readback_pv.get()
            if value is not None and np.isfinite(value) and abs(float(value) - float(target)) <= tolerance:
                return True
            QtWidgets.QApplication.processEvents()
            if self.abort_requested:
                return False
            sleep(0.1)
        print(f"WARNING: quad readback did not reach {target}; continuing with the scan")
        return False

    def finish_quad_scan(self, quad_pv_root, diagnostic):
        """Save the completed/aborted quad plot and make it available to Elog."""
        self.quad_scan_plot()
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
        self.outfile = Path(f"QUAD_SCAN_{timestamp}.png")
        self.QuadScanPlot_figure.savefig(self.outfile, dpi=150, bbox_inches="tight")
        self.last_scan = {
            "kind": "quad",
            "quad": quad_pv_root,
            "diagnostic": diagnostic,
            "axis": "/".join(self.quad_scan_fitted_rms_dict),
            "figure": self.QuadScanPlot_figure,
            "outfile": self.outfile,
        }
        print(f"Quad-scan figure saved: {self.outfile.resolve()}")


    def quad_scan_plot(self):
        """Plot fitted rms vs k1 on the GUI canvas (self.QuadScanPlot_canvas).
        One subplot for an X or a Y scan, two subplots (X | Y) for an XY scan."""
        if self.quad_k_array is None:
            raise ValueError(f"self.quad_k_array is none: {self.quad_k_array}. Set quad scan points first!")

        assert self.quad_scan_fitted_rms_dict.keys() == self.quad_scan_fitted_rms_error_dict.keys(), "fitted rms and fitted rms error dict keys do not agree!"
        axes_keys = [k for k in ("X", "Y") if k in self.quad_scan_fitted_rms_dict]  # ['X', 'Y'] or ['X'] or ['Y']

        # use the figure that lives inside the GUI frame and start from a blank page
        fig = self.QuadScanPlot_figure
        fig.clear()

        if len(axes_keys) == 0:  # nothing measured yet (e.g. aborted during the first point)
            self.QuadScanPlot_canvas.draw_idle()
            return None

        # squeeze=False always returns a 2D array, so ax[i] works for 1 and for 2 subplots
        ax = fig.subplots(1, len(axes_keys), squeeze=False)[0]

        ######################
        # loop over X Y axes #
        ######################

        for i, ax_key in enumerate(axes_keys):
            rms_list = self.quad_scan_fitted_rms_dict[ax_key]
            rms_error_list = self.quad_scan_fitted_rms_error_dict[ax_key]
            assert len(rms_list) == len(rms_error_list), "rms and rms error lists have different length!"

            ########
            # plot #
            ########

            # n < len(k_array) if the scan was aborted
            n = len(rms_list)
            ax[i].errorbar(self.quad_k_array[:n], rms_list, yerr=rms_error_list, c="b", capsize=3)

            #################
            # plot settings #
            #################

            ax[i].set_xlabel("k1 [kG]")
            ax[i].set_ylabel("fitted rms [um]")

            quad_pv_root = self.QuadPVDropdown.currentText()
            ax[i].set_title(f"{quad_pv_root} quad scan, {ax_key} axis wire scan")

        fig.tight_layout()
        self.QuadScanPlot_canvas.draw_idle()

        return fig, ax


    def update_quad_k_array(self):
        """Make the quad scan array from k min to k max in n steps."""
        try:
            k_min = float(self.QuadKMinBox.text())
            k_max = float(self.QuadKMaxBox.text())
            n_steps = int(self.QuadStepsBox.text())
        except ValueError:
            return  # a box is empty or not a number yet

        if n_steps < 1:
            return

        self.quad_k_array = np.linspace(k_min, k_max, n_steps)
        print("Quad k array:", self.quad_k_array)

    # This selects thet current active wire.
    def wire_selection_changed(self, selected_wire):
        self.current_wire = selected_wire
        button = getattr(self, "ipChargeCorrButton", None)
        if button is not None:
            is_ip_wire = selected_wire.strip() == IP_CHARGE_CORRECTION_WIRE
            button.setEnabled(is_ip_wire)
            if not is_ip_wire:
                button.setChecked(False)
        if self.chargeJitterCheck.isChecked():
            self.set_default_charge_pv(True)
        print(f"Selected wire: {selected_wire}")

    def set_default_charge_pv(self, enabled):
        if not enabled or self.chargePVEdit.text().strip():
            return
        selected = self.WireDropdown.currentText()
        default = self.DEFAULT_CHARGE_PV.get(selected)
        if default:
            self.chargePVEdit.setText(default)

    @guarded_slot
    def elog_plot(self):
        if self.last_scan is None:
            print("No scan available for Elog.")
            return
        thescan = self.last_scan
        if thescan.get("kind") == "quad":
            LogTitle = f"Quad Scan: {thescan['quad']} ({thescan['axis']})"
            entry_text = (
                f"Quad: {thescan['quad']}\n"
                f"Diagnostic: {thescan['diagnostic']}\n"
                f"Planes: {thescan['axis']}\n"
                f"k values: {np.asarray(self.quad_k_array)}"
            )
        else:
            LogTitle = f"Wire Scan: {thescan['wire']} ({thescan['axis']})"
            if thescan.get("bunches"):
                bunch_lines = []
                for bunch in thescan["bunches"]:
                    result = bunch["result"]
                    error = bunch["error_result"]
                    bunch_lines.append(
                        f"Bunch {bunch['bunch']} fitted RMS: "
                        f"{result['fitted_rms']:.3f} ± {error['fitted_rms_error']:.3f} um"
                    )
                measurement_text = "\n".join(bunch_lines)
            else:
                measurement_text = (
                    f"Raw RMS: {thescan['raw_rms']:.3f} ± {thescan['raw_rms_error']:.3f} um\n"
                    f"Fitted RMS: {thescan['fitted_rms']:.3f} ± "
                    f"{thescan['fitted_rms_error']:.3f} um\n"
                    f"Skew: {thescan['fitted_skew']:.3f}\n"
                    f"Kurtosis: {thescan['fitted_kurtosis']:.3f}"
                )
            correction = thescan.get("charge_correction")
            correction_text = ""
            if correction:
                correction_text = (
                    f"\nCharge correction: {correction['pv']}\n"
                    f"Charge jitter RMS: {100 * correction['relative_jitter_rms']:.2f}%\n"
                    f"Synchronized samples: {correction['samples']}"
                    f" (dropped {correction.get('dropped_low_charge', 0)} low-charge shots)"
                )
            ip_corr = thescan.get("ip_charge_correction")
            if ip_corr:
                correction_text += (
                    f"\nIP BPM+charge correction ({ip_corr['axis']} plane): "
                    f"{ip_corr['upstream_bpm']} / {ip_corr['downstream_bpm']} -> wire\n"
                    f"Shots kept: {ip_corr['samples']} (dropped {ip_corr['dropped']})\n"
                    f"Charge jitter RMS: {100 * ip_corr['relative_jitter_rms']:.2f}%\n"
                    f"BPM offset at wire RMS: {ip_corr['offset_rms_um']:.2f} um"
                )
            sync = thescan.get("sync_info") or {}
            if sync.get("method"):
                correction_text += f"\nBSA sync: {sync['method']}"
                if sync.get("last_pulse_id") is not None:
                    correction_text += f" (last pulse ID {sync['last_pulse_id']})"
            if sync.get("charge_correction_warning"):
                correction_text += f"\nWARNING: {sync['charge_correction_warning']}"
            entry_text = (
                f"Wire: {thescan['wire']}\n"
                f"Axis: {thescan['axis']}\n"
                f"{measurement_text}{correction_text}"
            )
        attachment = Path(thescan["outfile"]).resolve()

        try:
            result = ELOG.post(title=LogTitle, body=entry_text, tags=["facet"], logbooks=["facet"], file_paths=[str(attachment)])
            print("Elog response:", result)
        except Exception as exc:
            print("Elog ISSUE heres a vauge reason why:", exc)
            response = getattr(exc, "response", None)
            if response is not None:
                #print("HTTP status:", response.status_code)
                print("Server message:", response.text)
            raise
        
        
        
        
        
        #attachment = Path(thescan["outfile"]).resolve()
        #ELOG.post( title=LogTitle, body=entry_text,tags=["facet"],logbooks=["FACET"],file_paths=[str(attachment)],)
        #print(f"Submitted to FACET with attachment: {attachment}")


    def calculate_emittance_from_rms(self, section="L2", axis="X"):
        section = section.upper()
        axis = axis.upper()
        section_wires = {
            "L2": ["WIRE:LI11:444", "WIRE:LI11:614", "WIRE:LI11:744", "WIRE:LI12:214"],
            "L3": ["WIRE:LI18:944", "WIRE:LI19:144", "WIRE:LI19:244", "WIRE:LI19:344"],
        }

        axis_index = self.rms_axis_indices[axis]
        wire_indices = [self.rms_wire_indices[wire] for wire in section_wires[section]]
        fitted_rms = self.RMSdata[axis_index, wire_indices, 1]
        fitted_rms_error = self.RMSdata[axis_index, wire_indices, 3]
        # Wire-diameter-deconvolved sizes (sqrt(s² - (d/4)²)) are what the beam
        # matrix fit should see; fall back to the raw fit if unavailable.
        corrected_rms = self.RMSdata[axis_index, wire_indices, 4]
        corrected_rms_error = self.RMSdata[axis_index, wire_indices, 5]

        if not np.all(np.isfinite(fitted_rms)):
            raise ValueError(f"Run all four {section} {axis} scans before calculating emittance.")

        use_corrected = np.all(np.isfinite(corrected_rms)) and np.all(corrected_rms > 0)
        size_for_fit = corrected_rms if use_corrected else fitted_rms
        size_error_for_fit = corrected_rms_error if use_corrected else fitted_rms_error
        # A missing bootstrap error should not prevent the central emittance
        # value from being calculated; it contributes zero to propagation and
        # is excluded from the weights (which then fall back to unweighted).
        size_error_for_fit = np.nan_to_num(size_error_for_fit, nan=0.0)

        model_inputs = self.get_tao_model().emittance_inputs(section, axis)
        emittance_calculator = EmittClass(
            M=size_for_fit,
            area=section,
            axis=axis,
            transport_matrices=model_inputs["transport_matrices"],
            reference_twiss=model_inputs["reference_twiss"],
            M_error=size_error_for_fit,
        )

        beam_twiss = emittance_calculator.EmittIT()
        propagated = emittance_calculator.EmittError(size_error_for_fit)

        emittance = propagated["emittance"]
        emittance_error = propagated["emittance_error"]
        match = propagated["bmag"]
        match_error = propagated["bmag_error"]
        matched_emittance = match * emittance
        matched_emittance_variance = (match ** 2 * emittance_error ** 2 + emittance ** 2 * match_error ** 2
                                      + 2.0 * emittance * match * propagated["covariance_emittance_bmag"])
        matched_emittance_error = np.sqrt(max(matched_emittance_variance, 0.0))

        results = {
            "section": section,
            "axis": axis,
            "fitted_rms": fitted_rms.copy(),
            "fitted_rms_error": fitted_rms_error.copy(),
            "size_used": size_for_fit.copy(),
            "size_used_error": size_error_for_fit.copy(),
            "wire_corrected": bool(use_corrected),
            "weighted_fit": bool(emittance_calculator.weighted),
            "chi2": emittance_calculator.chi2,
            "model_source": model_inputs.get("model_source", "unknown"),
            "beam_twiss": beam_twiss.copy(),
            "emittance": emittance,
            "emittance_error": emittance_error,
            "match": match,
            "match_error": match_error,
            "matched_emittance": matched_emittance,
            "matched_emittance_error": matched_emittance_error,
            "wire_elements": model_inputs["wire_elements"],
            "transport_matrices": model_inputs["transport_matrices"].copy(),
        }
        self.emittance_results[(section, axis)] = results
        return results

    def get_tao_model(self):
        """Create Tao only when the first emittance calculation needs it."""
        if self.tao_model is None:
            self.tao_model = FacetTaoModel()
            print(f"Loaded FACET-II Tao model: {self.tao_model.lattice_file}")
        return self.tao_model

    @guarded_slot
    def run_emittance_calculation(self, section="L2", axis="X"):
        section = section.upper()
        axis = axis.upper()

        field_suffix = "" if axis == "X" else "_2"
        emittance_field = getattr(self, f"{section.lower()}EmittanceValue{field_suffix}")
        matching_field = getattr(self, f"{section.lower()}MatchingValue{field_suffix}")
        matched_field = getattr(self, f"{section.lower()}MatchedEmittanceValue{field_suffix}")

        try:
            results = self.calculate_emittance_from_rms(section, axis)
        except (ImportError, FileNotFoundError, KeyError, RuntimeError, ValueError, OSError,
                subprocess.SubprocessError) as error:
            message = f"{axis}: {error}"
            emittance_field.setText(message)
            matching_field.clear()
            matched_field.clear()
            print(message)
            return None

        # EmittClass returns geometric emittance in m·rad. Convert it to
        # mm·mrad for display in the existing GUI fields.
        display_scale = 1e6
        emittance_field.setText(
            f"{axis}: {results['emittance'] * display_scale:.4g} ± "
            f"{results['emittance_error'] * display_scale:.3g} mm·mrad (geometric)"
        )
        matching_field.setText(f"{axis}: {results['match']:.4g} ± " f"{results['match_error']:.3g}")
        matched_field.setText(
            f"{axis}: {results['matched_emittance'] * display_scale:.4g} ± "
            f"{results['matched_emittance_error'] * display_scale:.3g} mm·mrad"
        )
        notes = [
            "wire-corrected σ" if results["wire_corrected"] else "UNCORRECTED σ",
            "1/σ²-weighted" if results["weighted_fit"] else "unweighted",
            f"χ²/ndf={results['chi2']:.2f}" if results["chi2"] is not None else None,
            f"optics: {results['model_source']}",
        ]
        tip = f"{section} {axis}: " + "; ".join(n for n in notes if n)
        for field in (emittance_field, matching_field, matched_field):
            field.setToolTip(tip)
        print(tip)
        self.plot_emittance_ellipse(results)
        self.last_emittance = results
        return results

    def plot_emittance_ellipse(self, results):
        """Draw the reconstructed phase-space ellipse in the matching tab."""
        section = results["section"]
        axis = results["axis"]
        _, canvas, ax = self.emittance_plot_frames[(section, axis)]
        emittance, beta, alpha, _, _ = results["beam_twiss"]
        theta = np.linspace(0.0, 2.0 * np.pi, 361)
        x = np.sqrt(emittance * beta) * np.cos(theta)
        xp = -np.sqrt(emittance / beta) * (alpha * np.cos(theta) + np.sin(theta))

        ax.clear()
        ax.plot(x * 1e6, xp * 1e6, color="tab:blue", linewidth=2)
        ax.axhline(0.0, color="0.7", linewidth=0.8)
        ax.axvline(0.0, color="0.7", linewidth=0.8)
        ax.set_title(f"{section} {axis} phase space\n"
                     f"ε={results['emittance'] * 1e6:.3g} mm·mrad, Bmag={results['match']:.3g} "
                     f"({results.get('model_source', 'design model')})", fontsize=9)
        ax.set_xlabel(f"{axis.lower()} (µm)")
        ax.set_ylabel(f"{axis.lower()}' (µrad)")
        ax.grid(alpha=0.25)
        ax.figure.tight_layout()
        canvas.draw_idle()

    @guarded_slot
    def parkFunc(self, axis):
        _, sec, loc = self.WireDropdown.currentText().split(":")
        wireFunk(wirePV=f"WIRE:{sec}:{loc}", axis=axis).ParkerFunk()

    @guarded_slot
    def PARKXY(self):
        if self.axis is None:
            return
        self.parkFunc(axis=self.axis)


class wireFunk:
    # BSA synchronization / charge-correction settings.
    # FACET-II BSA "BR" (beam-rate) buffers share one pulse-ID history on the
    # SYS1 timing pattern.  Override with WS_PULSE_ID_PV if the name differs;
    # set it to an empty string to disable the pulse-ID check.
    PULSE_ID_PV = os.environ.get("WS_PULSE_ID_PV", "PATT:SYS1:1:PULSEIDHSTBR")
    BUFFER_READ_RETRIES = 4         # re-read if BSA advanced mid-read
    BUFFER_READ_TIMEOUT = 2.0       # s, per CA get
    CHARGE_FLOOR_FRACTION = 0.2     # drop shots with < 20 % of median charge
    MIN_CORRECTED_SAMPLES = 3

    def __init__(self, wirePV, area=None, axis="X", shotnum=200, scanvel=100.0, t_out=60.0,
                 charge_pv=None, ip_bpm_correction=False):
        self.wirePV = wirePV

        # self.pmtPV = pmtPV
        self.dev, self.sec, self.loc = wirePV.split(":")
        self.axis = axis.upper()

        if area is None:
            if self.sec in ("LI11", "LI12"):
                self.area = "L2"
            elif self.sec in ("LI18", "LI19"):
                self.area = "L3"
            else:
                self.area = "IP"
        else:
            self.area = area.upper()

        if self.axis not in ("X", "Y"):
            raise ValueError("axis must be 'X' or 'Y'")
        if not isinstance(shotnum, (int, np.integer)) or shotnum < 3:
            raise ValueError("shotnum must be an integer of at least 3")
        if not np.isfinite(scanvel) or scanvel <= 0:
            raise ValueError("scanvel must be positive")
        if not np.isfinite(t_out) or t_out <= 0:
            raise ValueError("t_out must be positive")

        self.original_scan_limits = None
        self.shotnum = shotnum
        self.scanvel = scanvel
        self.t_out = t_out
        self.pv_x = get_pv(f"{self.wirePV}:USEXWIRE")
        self.pv_y = get_pv(f"{self.wirePV}:USEYWIRE")
        self.OGupper_pv = get_pv(f"{self.wirePV}:{self.axis}WIREOUTER")
        self.OGlower_pv = get_pv(f"{self.wirePV}:{self.axis}WIREINNER")
        self.pv_rate = get_pv("EVNT:SYS1:1:BEAMRATE")
        self.motor_pos = get_pv(f"{self.wirePV}:POSNHSTBR")
        self.lvdt_pos = get_pv(f"{self.wirePV}:LVPOSHSTBR")
        self.pv_startscan = get_pv(f"{self.wirePV}:STARTSCAN")
        self.scanstat_pv = get_pv(f"{self.wirePV}:SCANPROGRESS")
        self.park_pv = get_pv(f"{self.wirePV}:{self.axis}WIREPARKPOSN")
        self.motor_set_pv = get_pv(f"{self.wirePV}:MOTR")
        self.motor_vel_pv = get_pv(f"{self.wirePV}:MOTR.VELO")
        self.charge_pv_name = charge_pv.strip() if charge_pv else None
        if self.charge_pv_name and not self.charge_pv_name.upper().endswith("HSTBR"):
            raise ValueError(
                f"Charge PV '{self.charge_pv_name}' is not a BSA history buffer (…HSTBR); "
                "a scalar or non-BSA PV cannot be synchronized shot-by-shot."
            )
        self.charge_history_pv = get_pv(self.charge_pv_name) if self.charge_pv_name else None
        self.pulse_id_pv_name = self.PULSE_ID_PV
        self.pulse_id_pv = get_pv(self.pulse_id_pv_name) if self.pulse_id_pv_name else None
        self.charge_correction = None
        self.sync_info = None

        # WIRE:LI20:3179 BPM-trajectory + charge correction buffers.  The
        # correction itself is applied later by PF_FINDER.apply_ip_charge_correction;
        # here we only make sure the BPM position / TMIT histories are read in
        # the same pulse-ID-verified BSA read as the PMT and motor buffers.
        self.ip_bpm_correction = bool(ip_bpm_correction) and self.wirePV == IP_CHARGE_CORRECTION_WIRE
        self.ip_bpm_pvs = None
        self.ip_correction_buffers = None
        self._ip_raw_buffers = None
        if self.ip_bpm_correction:
            if self.charge_history_pv is not None:
                print("WARNING: IP BPM+charge correction active; generic charge-jitter "
                      "correction disabled for this scan")
                self.charge_pv_name = None
                self.charge_history_pv = None
            upstream, downstream = IP_CORRECTION_BPMS
            self.ip_bpm_pvs = {
                "upstream_pos_mm": get_pv(f"{upstream}:{self.axis}HSTBR"),
                "downstream_pos_mm": get_pv(f"{downstream}:{self.axis}HSTBR"),
                "upstream_charge": get_pv(f"{upstream}:TMITHSTBR"),
            }

        # Selecting PMT PV configuration:
        if self.sec in ("LI11", "LI12"):
            gateW_pvSet = "QADC:LI11:100:TWID"
            if self.loc == "444" or self.loc == "614":
                gate_val = 151
                self.pv_pmt = get_pv("PMT:LI11:614:QDCRAWHSTBR")
                caput(gateW_pvSet, gate_val)
            # elif
            # gate_val = 200
            # self.pv_pmt = get_pv("PMT:LI11:614:QDCRAWHSTBR")
            # caput(gateW_pvSet, gate_val)
            elif self.loc == "744":
                gate_val = 200
                self.pv_pmt = get_pv("PMT:LI11:614:QDCRAWHSTBR")
                caput(gateW_pvSet, gate_val)

            elif self.loc == "214":
                gate_val = 200
                self.pv_pmt = get_pv("PMT:LI11:614:QDCRAWHSTBR")

        elif self.sec in ("LI18", "LI19"):
            self.pv_pmt = get_pv(f"PMT:{self.sec}:{self.loc}:QDCRAWHSTBR")
            gateW_pvSet = "QADC:LI19:100:TWID"

            if self.loc == "944":
                gate_val = 190
                caput(gateW_pvSet, gate_val)

            elif self.loc == "144":
                gate_val = 200
                caput(gateW_pvSet, gate_val)

            elif self.loc == "244":
                gate_val = 100
                caput(gateW_pvSet, gate_val)

            elif self.loc == "344":
                gate_val = 150
                caput(gateW_pvSet, gate_val)

        elif self.sec == "LI20":
            gate_val = 100
            self.pv_pmt = get_pv("PMT:LI20:3350:QDCRAWHSTBR")
            gateW_pvSet = "QADC:LI20:100:TWID"
            caput(gateW_pvSet, gate_val)

    def _read_buffer(self, pv):
        """Return a 1-D float array for a BSA history PV (None if pv is None)."""
        if pv is None:
            return None
        values = pv.get(use_monitor=False, timeout=self.BUFFER_READ_TIMEOUT)
        if values is None:
            return np.zeros(0)
        return np.asarray(values, dtype=float).reshape(-1)

    def _read_bsa_buffers(self):
        """Read PMT, motor and charge BSA buffers from one consistent BSA update.

        The buffers are fetched with separate CA gets several ms apart, and at
        10-30 Hz BSA can advance by a shot in between, which would pair PMT shot
        n with charge shot n+1.  The pulse-ID history is read immediately before
        and after the device buffers; if both reads are identical, every device
        buffer in between came from the same BSA update and the tails line up.
        Otherwise the read is retried.  If the pulse-ID PV is unavailable the
        code falls back to the old tail alignment and says so in sync_info.

        Returns (pmt, motor, charge_or_None, pulse_ids_or_None, method, attempts).
        """
        pmt = mtr = chg = pid_after = None
        method = "aligned BSA history-buffer tails (pulse-ID check disabled)"
        attempts = 0
        for attempts in range(1, self.BUFFER_READ_RETRIES + 1):
            pid_before = self._read_buffer(self.pulse_id_pv)
            pmt = self._read_buffer(self.pv_pmt)
            mtr = self._read_buffer(self.motor_pos)
            chg = self._read_buffer(self.charge_history_pv)
            ip_pvs = getattr(self, "ip_bpm_pvs", None)
            ip_raw = ({k: self._read_buffer(pv) for k, pv in ip_pvs.items()}
                      if ip_pvs else None)
            self._ip_raw_buffers = ip_raw
            pid_after = self._read_buffer(self.pulse_id_pv)

            if pid_before is None:
                break
            if pid_before.size == 0 or pid_after.size == 0:
                method = (f"aligned BSA history-buffer tails "
                          f"(pulse-ID PV {self.pulse_id_pv_name} unavailable)")
                print(f"WARNING: {method}")
                pid_after = None
                break

            sizes = {pmt.size, mtr.size, pid_before.size}
            if chg is not None:
                sizes.add(chg.size)
            if ip_raw is not None:
                sizes.update(buf.size for buf in ip_raw.values())
            stable = (pid_before.size == pid_after.size
                      and np.array_equal(pid_before, pid_after, equal_nan=True))
            if stable and len(sizes) == 1:
                method = "pulse-ID verified BSA history-buffer tails"
                break

            method = (f"aligned BSA history-buffer tails (pulse-ID check FAILED after "
                      f"{attempts} attempts; buffers may be off by one shot)")
            sleep(0.05)
        else:
            print(f"WARNING: {method}")

        return pmt, mtr, chg, pid_after, method, attempts

    def _apply_charge_correction(self, PMTdata, MTRdata, charge_data):
        """Normalize PMT samples by matched charge; never raises.

        Returns (PMTdata, MTRdata, warning_or_None).  On any problem the data
        are returned uncorrected, self.charge_correction stays None and the
        warning explains why, so a bad charge PV cannot abort a scan.
        """
        self.charge_correction = None
        pv = self.charge_pv_name
        if charge_data.size != PMTdata.size:
            return PMTdata, MTRdata, (
                f"charge buffer length {charge_data.size} != PMT length {PMTdata.size}; "
                "charge correction skipped")

        positive = np.isfinite(charge_data) & (charge_data > 0)
        if not np.any(positive):
            return PMTdata, MTRdata, f"no positive charge samples from {pv}; charge correction skipped"

        reference_charge = float(np.median(charge_data[positive]))
        floor = self.CHARGE_FLOOR_FRACTION * reference_charge
        above_floor = positive & (charge_data > floor)
        keep = above_floor & np.isfinite(PMTdata) & np.isfinite(MTRdata)
        dropped_low = int(np.count_nonzero(positive & ~above_floor))

        if np.count_nonzero(keep) < self.MIN_CORRECTED_SAMPLES:
            return PMTdata, MTRdata, (
                f"only {np.count_nonzero(keep)} shots above {100 * self.CHARGE_FLOOR_FRACTION:.0f}% "
                f"of median charge from {pv}; charge correction skipped")

        PMTdata = PMTdata[keep] * reference_charge / charge_data[keep]
        MTRdata = MTRdata[keep]
        self.charge_correction = {
            "pv": pv,
            "reference_charge": reference_charge,
            "samples": int(np.count_nonzero(keep)),
            "dropped_low_charge": dropped_low,
            "floor_fraction": self.CHARGE_FLOOR_FRACTION,
            "relative_jitter_rms": float(np.std(charge_data[keep]) / reference_charge),
        }
        warning = None
        if dropped_low:
            warning = (f"{dropped_low} low-charge shot(s) (< {100 * self.CHARGE_FLOOR_FRACTION:.0f}% "
                       f"of median) removed before charge correction")
        return PMTdata, MTRdata, warning

    # def scanfunk(self, reverse=None):
    def scanfunk(self, reverse=None, progress_callback=None):
        rate = self.pv_rate.get()
        if rate is None or not np.isfinite(rate) or rate <= 0:
            raise ValueError("Beam rate must be positive")

        if reverse is None or reverse == 0:
            pass
        elif reverse == 1:
            self.reverseit()
        else:
            raise ValueError("Reverse must be 1 to reverse wire scan, or 0 or none for a regular scan")

        self.pv_x.put(int(self.axis == "X"), wait=True)
        self.pv_y.put(int(self.axis == "Y"), wait=True)

        # Stating the Scan
        self.pv_startscan.put(1, wait=True)
        print(f"OK Now Starting {self.axis} wirescan...")

        deadline = monotonic() + self.t_out

        while True:
            scan_progress = self.scanstat_pv.get()

            if scan_progress is not None:
                scan_progress = max(0, min(100, int(scan_progress)))

                if progress_callback is not None:
                    abort_requested = progress_callback(scan_progress)
                    if abort_requested:
                        print("Scan aborted. Collecting available data.")
                        break

                if scan_progress >= 100:
                    break

            sleep(0.01)

            if monotonic() >= deadline:
                print("Scan timed out. Collecting available data.")
                break

        sleep(0.1)

        if reverse == 1:
            self.restoreit()

        # CLEANING UP DATA BEFORE SENDING OUT
        # All ...HSTBR buffers are read together and checked against the BSA
        # pulse-ID buffer so PMT shot n is divided by charge shot n, not n+1.
        PMThist, MTRhist, charge_hist, pulse_ids, alignment, attempts = self._read_bsa_buffers()
        PMThist = np.nan_to_num(PMThist, nan=0.0, posinf=0.0, neginf=0.0)
        MTRhist = np.nan_to_num(MTRhist, nan=0.0, posinf=0.0, neginf=0.0)

        data_length = min(self.shotnum, PMThist.size, MTRhist.size)
        if charge_hist is not None:
            data_length = min(data_length, charge_hist.size)
        ip_raw = self._ip_raw_buffers if self.ip_bpm_correction else None
        if ip_raw is not None:
            data_length = min([data_length] + [buf.size for buf in ip_raw.values()])

        PMTdata = PMThist[-data_length:].copy() if data_length else np.zeros(0)
        MTRdata = MTRhist[-data_length:].copy() if data_length else np.zeros(0)

        correction_warning = None
        if charge_hist is not None:
            charge_data = charge_hist[-data_length:].copy() if data_length else np.zeros(0)
            PMTdata, MTRdata, correction_warning = self._apply_charge_correction(
                PMTdata, MTRdata, charge_data
            )
            if correction_warning:
                print(f"WARNING: {correction_warning}")

        # Tail-aligned BPM position / TMIT shots for PF_FINDER.apply_ip_charge_correction.
        self.ip_correction_buffers = None
        if ip_raw is not None:
            if data_length and all(buf.size for buf in ip_raw.values()):
                self.ip_correction_buffers = {
                    key: buf[-data_length:].copy() for key, buf in ip_raw.items()
                }
            else:
                correction_warning = ("IP BPM/TMIT history buffers empty; "
                                      "IP BPM+charge correction skipped")
                print(f"WARNING: {correction_warning}")

        last_pulse_id = None
        if pulse_ids is not None and pulse_ids.size:
            last_pulse_id = int(pulse_ids[-1]) if np.isfinite(pulse_ids[-1]) else None

        self.sync_info = {
            "method": alignment,
            "pulse_id_pv": self.pulse_id_pv_name,
            "last_pulse_id": last_pulse_id,
            "read_attempts": int(attempts),
            "pmt_history_length": int(PMThist.size),
            "motor_history_length": int(MTRhist.size),
            "charge_history_length": int(charge_hist.size) if charge_hist is not None else None,
            "matched_samples": int(PMTdata.size),
            "charge_correction_warning": correction_warning,
            "ip_correction_buffers": self.ip_correction_buffers is not None,
        }
        # Relative position [µm] = sample time [s] * scan speed [µm/s].
        
        # Motor/LVDT histories do not limit this time-based position array.
        x = MTRdata*(np.sqrt(2.0)/2)
        #x = np.arange(data_length, dtype=float) * self.scanvel / rate / np.sqrt(2.0)

        print(f"Completed {self.axis} wirescan.")
        return x, PMTdata  # , MTRhist #, LVDTdata

    def ParkerFunk(self):
        park_position = self.park_pv.get()
        self.motor_vel_pv.put(1000, wait=True)
        self.motor_set_pv.put(park_position, wait=True)
        print(f"Parked {self.wirePV} {self.axis}")

    def reverseit(self):
        original_outer = self.OGupper_pv.get()
        original_inner = self.OGlower_pv.get()
        # Save the original values only once.
        if self.original_scan_limits is None:
            self.original_scan_limits = (original_outer, original_inner,)
        self.OGupper_pv.put(original_inner, wait=True)
        self.OGlower_pv.put(original_outer, wait=True)

        print(f"Reversed {self.area} {self.axis} scan direction")

    def restoreit(self):
        if self.original_scan_limits is None:
            return
        original_outer, original_inner = self.original_scan_limits

        self.OGupper_pv.put(original_outer, wait=True)
        self.OGlower_pv.put(original_inner, wait=True)

        self.original_scan_limits = None

        print(f"Restored {self.area} {self.axis} scan direction")


# ---------------------------------------------------------------------------
# WIRE:LI20:3179 (IP) BPM-trajectory + charge correction
# Port of the "interpolate bpm position at IP" and "get charge normalization
# factor" sections of WIRESCANANALYZER2.mlx.
# ---------------------------------------------------------------------------
IP_CHARGE_CORRECTION_WIRE = "WIRE:LI20:3179"
IP_CORRECTION_BPMS = ("BPMS:LI20:3156", "BPMS:LI20:3218")   # (upstream, downstream)
IP_BPM_UPSTREAM_Z_M = 1991.31      # BPMS:LI20:3156 s-position [m]
IP_BPM_DOWNSTREAM_Z_M = 1997.77    # BPMS:LI20:3218 s-position [m]
IP_WIRE_Z_M = 1993.7               # WIRE:LI20:3179 s-position [m] (updated coord from Zac)


def ip_bpm_charge_correction(x_um, signal, upstream_pos_mm, downstream_pos_mm, upstream_charge,
                             axis="Y", charge_floor_fraction=0.0):
    """Shot-by-shot IP correction of a WIRE:LI20:3179 scan (WIRESCANANALYZER2.mlx).

    Two effects are removed, exactly as in the MATLAB analysis:

    1. Trajectory jitter.  The beam offset at the wire is interpolated linearly
       between the upstream and downstream BPMs (mean-subtracted, so it is the
       offset w.r.t. the reference trajectory) and *added* to the wire position::

           bpm_distance     = z_3218 - z_3156
           distance_to_wire = z_wire - z_3156
           offset_at_wire   = up_off + (dn_off - up_off) / bpm_distance * distance_to_wire
           x_corr           = x + offset_at_wire            (MATLAB: y_ax_corr = y_ax + y_ip)

    2. Charge jitter.  Each PMT sample is scaled by ``mean(TMIT) / TMIT``::

           signal_corr = signal * mean(charge) / charge   (MATLAB: y_prof_corr)

    Parameters
    ----------
    x_um : wire position per shot [um] (already /sqrt(2) for the 45-degree wire).
    signal : detector sample per shot (PMT counts).
    upstream_pos_mm, downstream_pos_mm : BPM position history for the scanned
        plane [mm] (``BPMS:LI20:3156:<axis>HSTBR``, ``BPMS:LI20:3218:<axis>HSTBR``).
    upstream_charge : ``BPMS:LI20:3156:TMITHSTBR`` history [e].
    axis : "X" or "Y"; only recorded in the returned info.
    charge_floor_fraction : optional extra guard; shots with charge below this
        fraction of the mean are dropped.  Default 0 (MATLAB behaviour: only
        non-positive / non-finite charge shots are dropped).

    All five arrays must be tail-aligned shot-for-shot (same BSA read) and have
    the same length.  Returns ``(x_corr, signal_corr, info)`` with the kept shots
    sorted by corrected position.  Raises ``ValueError`` on unusable input.
    """
    x = np.asarray(x_um, dtype=float).reshape(-1)
    sig = np.asarray(signal, dtype=float).reshape(-1)
    up_mm = np.asarray(upstream_pos_mm, dtype=float).reshape(-1)
    dn_mm = np.asarray(downstream_pos_mm, dtype=float).reshape(-1)
    charge = np.asarray(upstream_charge, dtype=float).reshape(-1)

    sizes = {x.size, sig.size, up_mm.size, dn_mm.size, charge.size}
    if len(sizes) != 1:
        raise ValueError(
            f"IP correction inputs must be the same length (x {x.size}, signal {sig.size}, "
            f"upstream {up_mm.size}, downstream {dn_mm.size}, charge {charge.size})")
    if x.size < 3:
        raise ValueError("IP correction needs at least 3 shots")

    # --- 1. interpolate the BPM offset at the wire (MATLAB: y_ip) -------------
    bpm_distance = IP_BPM_DOWNSTREAM_Z_M - IP_BPM_UPSTREAM_Z_M          # [m]
    distance_to_wire = IP_WIRE_Z_M - IP_BPM_UPSTREAM_Z_M                # [m]
    up_m = up_mm * 1e-3                                                 # [m]
    dn_m = dn_mm * 1e-3                                                 # [m]
    up_off = up_m - np.nanmean(up_m)                                    # [m]
    dn_off = dn_m - np.nanmean(dn_m)                                    # [m]
    offset_at_wire_m = up_off + (dn_off - up_off) / bpm_distance * distance_to_wire
    offset_at_wire_um = offset_at_wire_m * 1e6                          # [um]

    # --- 2. charge normalization factor (MATLAB: mean(charge) ./ charge) -------
    positive = np.isfinite(charge) & (charge > 0)
    if not np.any(positive):
        raise ValueError("no positive charge samples; IP charge correction impossible")
    reference_charge = float(np.mean(charge[positive]))
    keep = positive & np.isfinite(x) & np.isfinite(sig) & np.isfinite(offset_at_wire_um)
    if charge_floor_fraction > 0:
        keep &= charge > charge_floor_fraction * reference_charge
    if np.count_nonzero(keep) < 3:
        raise ValueError(f"only {np.count_nonzero(keep)} usable shots after IP correction masks")

    charge_factor = np.full(charge.shape, np.nan)
    charge_factor[keep] = reference_charge / charge[keep]

    x_corr = x[keep] + offset_at_wire_um[keep]
    sig_corr = sig[keep] * charge_factor[keep]

    # Keep the profile monotonic in position for the peak-window logic.
    order = np.argsort(x_corr, kind="stable")
    x_corr = x_corr[order]
    sig_corr = sig_corr[order]

    info = {
        "wire": IP_CHARGE_CORRECTION_WIRE,
        "axis": str(axis).upper(),
        "upstream_bpm": IP_CORRECTION_BPMS[0],
        "downstream_bpm": IP_CORRECTION_BPMS[1],
        "bpm_distance_m": bpm_distance,
        "distance_to_wire_m": distance_to_wire,
        "reference_charge": reference_charge,
        "relative_jitter_rms": float(np.std(charge[keep]) / reference_charge),
        "offset_rms_um": float(np.std(offset_at_wire_um[keep])),
        "offset_peak_um": float(np.max(np.abs(offset_at_wire_um[keep]))),
        "samples": int(np.count_nonzero(keep)),
        "dropped": int(x.size - np.count_nonzero(keep)),
        "charge_floor_fraction": float(charge_floor_fraction),
        "offset_at_wire_um": offset_at_wire_um[keep][order],
        "charge_factor": charge_factor[keep][order],
    }
    return x_corr, sig_corr, info


class PF_FINDER:
    """Analyze a scan in three steps: detect peaks, calculate RMS, plot.

    Optional calculate_single_scan_error() adds bootstrap uncertainty.
    Public analysis methods come first, shared calculation helpers follow,
    and the plotting entry points and renderer are at the end.
    """

    def __init__(self, x, y, wirePV, wire_diameter_um=45.0):
        self.wirePV = wirePV
        self.x = np.asarray(x, dtype=float)
        self.x = np.nan_to_num(self.x, nan=0.0, posinf=0.0, neginf=0.0)

        self.y = np.asarray(y, dtype=float)
        self.y = np.nan_to_num(self.y, nan=0.0, posinf=0.0, neginf=0.0)

        if self.x.ndim != 1 or self.y.ndim != 1:
            raise ValueError("x and y must be one-dimensional arrays.")
        if len(self.x) != len(self.y):
            raise ValueError("x and y must have the same length.")
        if not np.all(np.isfinite(self.x)) or not np.all(np.isfinite(self.y)):
            raise ValueError("x and y cannot contain NaN or infinite values.")

        self.wire_diameter_um = float(wire_diameter_um)
        if not np.isfinite(self.wire_diameter_um) or self.wire_diameter_um < 0:
            raise ValueError("wire_diameter_um must be finite and nonnegative.")
        self.wire_rms_um = self.wire_diameter_um / 4.0

        self.results = None
        self.peak_windows = None
        self.detection_info = None
        self.beam_result = None
        self.beam_error_result = None
        self.ip_charge_correction = None
        self.fitter = self  # Compatibility for existing finder.fitter calls.

    # Public analysis

    def apply_ip_charge_correction(self, upstream_pos_mm, downstream_pos_mm, upstream_charge,
                                   axis="Y", charge_floor_fraction=0.0):
        """WIRE:LI20:3179 BPM-trajectory + charge correction of this scan.

        Wraps :func:`ip_bpm_charge_correction` (the WIRESCANANALYZER2.mlx port):
        ``self.x`` is shifted shot-by-shot by the BPM-interpolated beam offset at
        the wire and ``self.y`` is scaled by ``mean(TMIT)/TMIT``.  Shots with
        unusable charge are dropped from both arrays.  Any previous peak /
        RMS results are cleared because they no longer match the data.

        Returns ``(x_corr, y_corr)``; the metadata dict is stored in
        ``self.ip_charge_correction``.
        """
        x_corr, y_corr, info = ip_bpm_charge_correction(
            self.x, self.y, upstream_pos_mm, downstream_pos_mm, upstream_charge,
            axis=axis, charge_floor_fraction=charge_floor_fraction,
        )
        self.x = x_corr
        self.y = y_corr
        self.results = None
        self.peak_windows = None
        self.detection_info = None
        self.beam_result = None
        self.beam_error_result = None
        self.ip_charge_correction = info
        return x_corr, y_corr

    def find_peaks_and_widths(
            self, prominence=None, height=None, distance=None, rel_height=0.9, noise_factor=5.0,
            min_prominence_fraction=0.05, ):
        """Find physically prominent peaks and their approximate boundaries.

        When ``prominence`` is omitted, a robust threshold is selected from
        the point-to-point noise and the signal's percentile range. Supply a
        numeric ``prominence`` to override the automatic threshold.
        """
        if len(self.x) < 3:
            self.results = []
            self.peak_windows = np.empty((0, 3), dtype=int)
            return self.results, self.peak_windows

        if prominence is None:
            prominence_used, noise_sigma, robust_range = self._automatic_prominence(
                noise_factor=noise_factor, min_prominence_fraction=min_prominence_fraction
            )
            prominence_mode = "automatic"
        else:
            prominence_used = prominence
            noise_sigma = np.nan
            robust_range = np.percentile(self.y, 95) - np.percentile(self.y, 5)
            prominence_mode = "manual"

        self.detection_info = {
            "prominence_mode": prominence_mode,
            "prominence_used": float(prominence_used),
            "estimated_noise_sigma": float(noise_sigma),
            "robust_signal_range": float(robust_range),
            "noise_factor": float(noise_factor),
            "min_prominence_fraction": float(min_prominence_fraction),
        }

        peaks, properties = find_peaks(self.y, prominence=prominence_used, height=height, distance=distance)

        if len(peaks) == 0:
            self.results = []
            self.peak_windows = np.empty((0, 3), dtype=int)
            return self.results, self.peak_windows

        widths, width_heights, left_ips, right_ips = peak_widths(self.y, peaks, rel_height=rel_height)

        sample_indices = np.arange(len(self.x))
        left_x = np.interp(left_ips, sample_indices, self.x)
        right_x = np.interp(right_ips, sample_indices, self.x)

        results = []
        prominences = properties.get("prominences", np.full(len(peaks), np.nan))

        for i, peak_index in enumerate(peaks):
            left_index = max(int(np.floor(left_ips[i])), 0)
            right_index = min(int(np.ceil(right_ips[i])), len(self.x) - 1)

            results.append({
                "peak_number": i + 1,
                "peak_index": int(peak_index),
                "left_index": left_index,
                "right_index": right_index,
                "left_index_fractional": left_ips[i],
                "right_index_fractional": right_ips[i],
                "x_peak": self.x[peak_index],
                "y_peak": self.y[peak_index],
                "x_left": left_x[i],
                "x_right": right_x[i],
                "x_width": right_x[i] - left_x[i],
                "width_samples": widths[i],
                "width_height": width_heights[i],
                "prominence": prominences[i],
            })

        self.results = results
        self.peak_windows = np.array(
            [[peak["left_index"], peak["peak_index"], peak["right_index"]] for peak in self.results], dtype=int)

        return self.results, self.peak_windows

    def calculate_beam_rms(self, raw_y, peak_index=None, smoothed_y=None, fit_asym_gauss=True):
        """Calculate measured and wire-corrected RMS sizes (x in micrometers).

        Existing beam_rms/raw_rms/fitted_rms keys remain measured values.
        corrected_raw_rms/corrected_fitted_rms subtract (wire diameter / 4)
        in quadrature. A zero result with *_wire_resolved=False means the
        measured RMS does not exceed the wire response.

        ``raw_y`` is used for the background estimate and RMS weights.  By
        default, the signal supplied when constructing the class is used as
        the smoothed signal for reporting and plotting. When
        ``fit_asym_gauss`` is true, an asymmetric Gaussian is fitted
        independently to the complete, untrimmed ``x`` and ``raw_y`` arrays.
        Its RMS, R-squared, and residual RMSE are added to the returned result.
        When ``peak_index`` is omitted, the detected peak with the greatest
        prominence is selected automatically. Pass an integer to select a
        different detected peak explicitly.
        """
        if self.results is None:
            raise RuntimeError("Run find_peaks_and_widths() before calculate_beam_rms().")
        if len(self.results) == 0:
            raw_y, smoothed_y = self._prepare_signals(raw_y, smoothed_y)
            # No usable peak: show zero results without inventing extra samples.
            self.beam_result = dict.fromkeys(
                ("baseline", "beam_centroid", "beam_rms", "raw_rms", "fitted_rms", "fitted_centroid", "beam_skew",
                 "beam_kurtosis", "fitted_skew", "fitted_kurtosis", "goodness_of_fit", "corrected_raw_rms",
                 "corrected_fitted_rms"), 0.0)
            self.beam_result.update({"left_x": float(self.x[0]) if self.x.size else 0.0,
                                     "right_x": float(self.x[-1]) if self.x.size > 1 else 1.0, "raw_y": raw_y,
                                     "smoothed_y": smoothed_y, "fit_result": None, "valid_measurement": False,
                                     "beam_data": pd.DataFrame(
                                         {"x": self.x, "raw_signal": raw_y, "smoothed_signal": smoothed_y})})
            return self.beam_result
        if peak_index is None:
            peak_index = int(np.nanargmax([peak["prominence"] for peak in self.results]))
        if not 0 <= peak_index < len(self.results):
            raise IndexError("peak_index is outside the detected peak range.")

        raw_y, smoothed_y = self._prepare_signals(raw_y, smoothed_y)

        peak = self.results[peak_index]
        left_x = peak["x_left"]
        right_x = peak["x_right"]
        beam_mask = (self.x >= left_x) & (self.x <= right_x)
        background_mask = ~beam_mask

        if not np.any(beam_mask):
            raise ValueError("No samples fall inside the selected beam bounds.")
        if not np.any(background_mask):
            raise ValueError("No background samples remain outside the beam bounds.")

        beam_x = self.x[beam_mask]
        beam_y_raw = raw_y[beam_mask]
        beam_y_smooth = smoothed_y[beam_mask]
        baseline = float(np.median(raw_y[background_mask]))
        beam_weights, beam_centroid, beam_rms = self._weighted_moments(beam_x, beam_y_raw, baseline,
                                                                       "No positive beam signal remains after baseline subtraction.", )
        # SKEW AND KURT SECTION
        centered_x = beam_x - beam_centroid
        total_weight = beam_weights.sum()

        third_moment = np.sum(
            beam_weights * centered_x ** 3
        ) / total_weight

        fourth_moment = np.sum(
            beam_weights * centered_x ** 4
        ) / total_weight

        if beam_rms > 0:
            beam_skew = third_moment / beam_rms ** 3
            beam_kurtosis = fourth_moment / beam_rms ** 4 - 3.0
        else:
            beam_skew = 0.0
            beam_kurtosis = 0.0
        ######

        beam_data = pd.DataFrame(
            {"x": beam_x, "raw_signal": beam_y_raw, "smoothed_signal": beam_y_smooth, "weight": beam_weights})

        fit_result = None
        fitted_rms = 0.0
        fitted_centroid = 0.0
        fitted_skew = 0.0
        fitted_kurtosis = 0.0
        goodness_of_fit = 0.0
        fit_rmse = 0.0

        if fit_asym_gauss and len(self.x) >= 5:
            # Keep the fitted interpretation independent of PF_FINDER's
            # selected beam window: the fitter receives the original full scan.
            fit_result = self.fit_asym_gauss(self.x, raw_y)
            fitted_signal = np.asarray(fit_result["fit_y"], dtype=float)
            fitted_weights, fitted_centroid, fitted_rms = self._weighted_moments(
                self.x,
                fitted_signal,
                fit_result["offset"],
                "No positive fitted beam signal remains after fitted offset subtraction.",
            )

            fitted_centered_x = self.x - fitted_centroid
            fitted_total_weight = fitted_weights.sum()

            fitted_third_moment = np.sum(
                fitted_weights * fitted_centered_x ** 3
            ) / fitted_total_weight

            fitted_fourth_moment = np.sum(
                fitted_weights * fitted_centered_x ** 4
            ) / fitted_total_weight

            if fitted_rms > 0:
                fitted_skew = fitted_third_moment / fitted_rms ** 3
                fitted_kurtosis = (
                        fitted_fourth_moment / fitted_rms ** 4 - 3.0
                )
            # _, fitted_centroid, fitted_rms = self._weighted_moments(
            #     self.x, fitted_signal, fit_result["offset"],
            #     "No positive fitted beam signal remains after fitted offset subtraction.",
            # )

            residuals = raw_y - fitted_signal
            residual_sum_squares = float(np.sum(residuals ** 2))
            total_sum_squares = float(np.sum((raw_y - np.mean(raw_y)) ** 2))
            goodness_of_fit = float(1.0 - residual_sum_squares / total_sum_squares) if total_sum_squares > 0 else 0.0
            fit_rmse = float(np.sqrt(np.mean(residuals ** 2)))
            fit_result["r_squared"] = goodness_of_fit
            fit_result["fit_rmse"] = fit_rmse
            fit_result["fitted_rms"] = fitted_rms
            fit_result["fitted_centroid"] = fitted_centroid
            fit_result["fitted_skew"] = fitted_skew
            fit_result["fitted_kurtosis"] = fitted_kurtosis
        # self.fitted_rms = fitted_rms
        # Keep measured keys unchanged; corrected keys remove the wire response.
        self.beam_result = {
            "peak_index": peak_index,
            "peak": peak,
            "left_x": float(left_x),
            "right_x": float(right_x),
            "baseline": baseline,
            "beam_centroid": beam_centroid,
            "beam_rms": beam_rms,
            "raw_rms": beam_rms,
            "beam_skew": float(beam_skew),  #### Recently Added
            "beam_kurtosis": float(beam_kurtosis),  #### Recently Added
            "fitted_skew": float(fitted_skew),  #### Recently Added
            "fitted_kurtosis": float(fitted_kurtosis),  #### Recently Added
            "fitted_centroid": fitted_centroid,
            "fitted_rms": fitted_rms,
            "goodness_of_fit": goodness_of_fit,
            "r_squared": goodness_of_fit,
            "fit_rmse": fit_rmse,
            "fit_result": fit_result,
            "beam_mask": beam_mask,
            "beam_data": beam_data,
            "raw_y": raw_y,
            "smoothed_y": smoothed_y,
        }
        self.beam_result.update({
            "wire_diameter_um": self.wire_diameter_um,
            "wire_rms_um": self.wire_rms_um,
            "corrected_raw_rms": float(self._correct_wire_rms(beam_rms)),
            "corrected_fitted_rms": float(self._correct_wire_rms(fitted_rms)),
            "raw_wire_resolved": bool(beam_rms > self.wire_rms_um),
            "fitted_wire_resolved": bool(fitted_rms > self.wire_rms_um),
        })
        return self.beam_result

    def calculate_two_bunch_profiles(self, raw_y, smoothed_y=None, n_bootstrap=20):
        """Fit the two most prominent, spatially separated beam profiles."""
        if self.results is None:
            raise RuntimeError("Run find_peaks_and_widths() before two-bunch analysis.")
        if len(self.results) < 2:
            raise ValueError("2-Bunch analysis requested, but fewer than two peaks were detected.")

        selected = sorted(
            sorted(self.results, key=lambda peak: peak["prominence"], reverse=True)[:2],
            key=lambda peak: peak["x_peak"],
        )
        midpoint = 0.5 * (selected[0]["x_peak"] + selected[1]["x_peak"])
        raw_y, smoothed_y = self._prepare_signals(raw_y, smoothed_y)
        analyses = []

        for bunch_number, peak in enumerate(selected, start=1):
            mask = self.x <= midpoint if bunch_number == 1 else self.x > midpoint
            child = PF_FINDER(
                self.x[mask],
                smoothed_y[mask],
                self.wirePV,
                wire_diameter_um=self.wire_diameter_um,
            )
            child.find_peaks_and_widths()
            try:
                result = child.calculate_beam_rms(
                    raw_y=raw_y[mask],
                    smoothed_y=smoothed_y[mask],
                )
                error = child.calculate_single_scan_error(
                    raw_y=raw_y[mask],
                    smoothed_y=smoothed_y[mask],
                    n_bootstrap=n_bootstrap,
                )
            except (RuntimeError, ValueError, IndexError, FloatingPointError) as exc:
                print(f"WARNING: Bunch {bunch_number} fit failed: {exc}; using raw RMS")
                saved_results = child.results
                child.results = []
                result = child.calculate_beam_rms(raw_y=raw_y[mask], smoothed_y=smoothed_y[mask],
                                                  fit_asym_gauss=False)
                child.results = saved_results
                result["analysis_error"] = str(exc)
                error = {"raw_rms_error": 0.0, "fitted_rms_error": 0.0}
            analyses.append({
                "bunch": bunch_number,
                "finder": child,
                "result": result,
                "error_result": error,
            })

        return analyses

    def plot_two_bunch_profiles(self, analyses, show=False, ax=None):
        """Draw both independently fitted bunch profiles on one set of axes."""
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 5))
        else:
            fig = ax.figure
            ax.clear()

        colors = ("tab:blue", "tab:orange")
        summary = []
        for analysis, color in zip(analyses, colors):
            bunch = analysis["bunch"]
            result = analysis["result"]
            error = analysis["error_result"]
            child = analysis["finder"]
            ax.scatter(child.x, result["raw_y"], s=14, color=color, alpha=0.65,
                       label=f"Bunch {bunch} data")
            fit = result.get("fit_result")
            if fit is not None:
                order = np.argsort(fit["fit_x"])
                ax.plot(np.asarray(fit["fit_x"])[order], np.asarray(fit["fit_y"])[order],
                        color=color, linewidth=2, label=f"Bunch {bunch} fit")
            summary.append(
                f"B{bunch}: {result['fitted_rms']:.2f} ± "
                f"{error['fitted_rms_error']:.2f} µm"
            )

        ax.set_title(f"{self.wirePV} | " + "   ".join(summary))
        ax.set_xlabel("Relative wire travel (µm)")
        ax.set_ylabel("Cnts")
        ax.legend(loc="best")
        fig.tight_layout()
        fig.canvas.draw_idle()
        if show:
            plt.show()
        return fig, ax

    def calculate_single_scan_error(
            self, raw_y, smoothed_y=None, peak_index=None, n_bootstrap=1000, confidence=0.95, random_state=None
    ):
        """Estimate RMS uncertainty for one scan using residual bootstrap.

        Noise is estimated from ``raw_y - smoothed_y``. Each bootstrap trial
        resamples those centered residuals, adds them to the smoothed scan,
        and recalculates both the windowed raw RMS and the independent
        full-scan asymmetric-Gaussian fitted RMS.

        The returned ``raw_rms_error`` and ``fitted_rms_error`` are the sample
        standard deviations of the successful bootstrap results (one-sigma
        uncertainty). Percentile confidence intervals are also returned.
        """
        if not isinstance(n_bootstrap, (int, np.integer)) or n_bootstrap < 2:
            raise ValueError("n_bootstrap must be an integer of at least 2.")
        if not 0 < confidence < 1:
            raise ValueError("confidence must be between 0 and 1.")

        raw_y, smoothed_y = self._prepare_signals(raw_y, smoothed_y)

        nominal_result = self.calculate_beam_rms(
            raw_y=raw_y, smoothed_y=smoothed_y, peak_index=peak_index, fit_asym_gauss=True
        )
        if not nominal_result.get("valid_measurement", True):
            self.beam_error_result = {"raw_rms_error": 0.0, "fitted_rms_error": 0.0, "corrected_raw_rms_error": 0.0,
                                      "corrected_fitted_rms_error": 0.0}
            return self.beam_error_result
        selected_peak_index = nominal_result["peak_index"]
        beam_mask = nominal_result["beam_mask"]
        background_mask = ~beam_mask

        residuals = raw_y - smoothed_y
        centered_residuals = residuals - np.mean(residuals)
        noise_sigma = float(np.std(centered_residuals, ddof=1))
        rng = np.random.default_rng(random_state)
        raw_rms_samples = []
        fitted_rms_samples = []

        for _ in range(n_bootstrap):
            sampled_noise = rng.choice(centered_residuals, size=centered_residuals.size, replace=True)
            synthetic_raw = smoothed_y + sampled_noise

            baseline = float(np.median(synthetic_raw[background_mask]))
            try:
                _, raw_centroid, raw_rms = self._weighted_moments(
                    self.x[beam_mask], synthetic_raw[beam_mask], baseline,
                )
            except ValueError:
                continue

            try:
                fit_result = self.fit_asym_gauss(self.x, synthetic_raw)
            except (RuntimeError, ValueError, FloatingPointError):
                continue

            try:
                _, fitted_centroid, fitted_rms = self._weighted_moments(
                    self.x, np.asarray(fit_result["fit_y"]), fit_result["offset"],
                )
            except ValueError:
                continue
            raw_rms_samples.append(raw_rms)
            fitted_rms_samples.append(fitted_rms)

        successful_trials = len(raw_rms_samples)
        if successful_trials < 2:
            raise RuntimeError("Fewer than two bootstrap trials succeeded; uncertainty " "cannot be estimated.")

        raw_rms_samples = np.asarray(raw_rms_samples)
        fitted_rms_samples = np.asarray(fitted_rms_samples)
        alpha = 1.0 - confidence
        percentiles = [100.0 * alpha / 2.0, 100.0 * (1.0 - alpha / 2.0)]

        error_result = {
            "peak_index": selected_peak_index,
            "n_bootstrap_requested": n_bootstrap,
            "n_bootstrap_successful": successful_trials,
            "confidence": float(confidence),
            "estimated_noise_sigma": noise_sigma,
            "raw_rms": nominal_result["raw_rms"],
            "raw_rms_error": float(np.std(raw_rms_samples, ddof=1)),
            "raw_rms_confidence_interval": tuple(np.percentile(raw_rms_samples, percentiles)),
            "fitted_rms": nominal_result["fitted_rms"],
            "fitted_rms_error": float(np.std(fitted_rms_samples, ddof=1)),
            "fitted_rms_confidence_interval": tuple(np.percentile(fitted_rms_samples, percentiles)),
            "raw_rms_samples": raw_rms_samples,
            "fitted_rms_samples": fitted_rms_samples,
        }
        # Transform every bootstrap draw: the correction is nonlinear.
        error_result["wire_rms_um"] = self.wire_rms_um
        for name, samples in (("raw", raw_rms_samples), ("fitted", fitted_rms_samples)):
            corrected = self._correct_wire_rms(samples)
            prefix = f"corrected_{name}_rms"
            error_result[prefix] = nominal_result[prefix]
            error_result[prefix + "_samples"] = corrected
            error_result[prefix + "_error"] = float(np.std(corrected, ddof=1))
            error_result[prefix + "_confidence_interval"] = tuple(np.percentile(corrected, percentiles))
            error_result[prefix + "_unresolved_trials"] = int(np.count_nonzero(samples <= self.wire_rms_um))
        self.beam_error_result = error_result
        return error_result

    def fit_asym_gauss(self, x, y):
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)

        if x.ndim != 1 or y.ndim != 1:
            raise ValueError("x and y must be one-dimensional arrays.")
        if len(x) != len(y):
            raise ValueError("x and y must have the same length.")
        if len(x) < 5:
            raise ValueError("At least five points are recommended for fitting.")
        if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
            raise ValueError("x and y cannot contain NaN or infinite values.")

        peak_i = int(np.argmax(y))
        x_peak = x[peak_i]
        y_peak = y[peak_i]
        offset0 = np.min(y)
        x_range = np.max(x) - np.min(x)
        if x_range <= 0:
            raise ValueError("x must span a nonzero range.")

        p0 = [y_peak - offset0, x_peak, x_range / 6.0, x_range / 6.0, offset0]
        lower_bounds = [0, np.min(x), np.finfo(float).eps, np.finfo(float).eps, -np.inf]
        upper_bounds = [np.inf, np.max(x), x_range, x_range, np.inf]
        popt, pcov = curve_fit(self.asym_gauss, x, y, p0=p0, bounds=(lower_bounds, upper_bounds), maxfev=50000, x_scale="jac")

        amp, x0, sig_left, sig_right, offset = popt
        effective_sigma = np.sqrt((sig_left ** 2 + sig_right ** 2) / 2)
        fwhm = np.sqrt(2 * np.log(2)) * (sig_left + sig_right)
        y_fit = self.asym_gauss(x, *popt)
        curve_start_x, curve_end_x = self.curve_bounds_from_params(x0, sig_left, sig_right)
        return {
            "peak_index_local": peak_i,
            "peak_x_raw": x_peak,
            "peak_y_raw": y_peak,
            "fit_amp": amp,
            "fit_peak_x": x0,
            "sigma_left": sig_left,
            "sigma_right": sig_right,
            "effective_sigma": effective_sigma,
            "full_width_half_max": fwhm,
            "offset": offset,
            "curve_threshold_fraction": 0.05,
            "curve_start_x": curve_start_x,
            "curve_end_x": curve_end_x,
            "fit_x": x,
            "fit_y": y_fit,
            "fit_params": popt,
            "fit_covariance": pcov,
        }

    # Shared calculations
    def _automatic_prominence(self, noise_factor=5.0, min_prominence_fraction=0.05):
        """Estimate a prominence that rejects baseline-scale fluctuations."""
        if noise_factor <= 0:
            raise ValueError("noise_factor must be positive.")
        if not 0 < min_prominence_fraction < 1:
            raise ValueError("min_prominence_fraction must be between 0 and 1.")

        # First differences remove a slowly varying baseline. Dividing by
        # sqrt(2) converts their robust spread to per-sample noise sigma.
        differences = np.diff(self.y)
        difference_median = np.median(differences)
        difference_mad = np.median(np.abs(differences - difference_median))
        noise_sigma = 1.4826 * difference_mad / np.sqrt(2.0)

        # Percentiles keep a single bad sample from defining the full range.
        robust_range = np.percentile(self.y, 95) - np.percentile(self.y, 5)
        noise_prominence = noise_factor * noise_sigma
        relative_prominence = min_prominence_fraction * robust_range
        automatic_prominence = max(noise_prominence, relative_prominence)

        return float(automatic_prominence), float(noise_sigma), float(robust_range)

    def _correct_wire_rms(self, measured_rms):
        """Remove (diameter / 4) in quadrature; x must be in micrometers.

        Negative corrected variance is clipped to zero (wire-unresolved),
        not interpreted as a resolved zero-sized beam. NaN becomes zero.
        The wire diameter is treated as exact in the bootstrap uncertainty.
        """
        # WIRE SIZE SUBTRACTED IN QUADRATURE HERE: sqrt(measured² - (diameter/4)²).
        # This uses the existing round-wire response model and 45 µm default diameter.
        measured_rms = np.nan_to_num(measured_rms, nan=0.0, posinf=0.0, neginf=0.0)
        return np.sqrt(np.maximum(np.asarray(measured_rms) ** 2 - self.wire_rms_um ** 2, 0.0))

    def _prepare_signals(self, raw_y, smoothed_y):
        """Normalize and validate signals for nominal and bootstrap analysis."""
        raw_y = np.nan_to_num(np.asarray(raw_y, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)
        if smoothed_y is None:
            smoothed_y = self.y
        else:
            smoothed_y = np.nan_to_num(np.asarray(smoothed_y, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)

        if raw_y.shape != self.x.shape or smoothed_y.shape != self.x.shape:
            raise ValueError("raw_y and smoothed_y must have the same shape as x.")
        if not np.all(np.isfinite(raw_y)) or not np.all(np.isfinite(smoothed_y)):
            raise ValueError("raw_y and smoothed_y cannot contain NaN or infinite values.")

        return raw_y, smoothed_y

    @staticmethod
    def _weighted_moments(x, signal, baseline,
                          empty_message="No positive signal remains after baseline subtraction."):
        """Return clipped weights, centroid and RMS using sample-weighted sums.

        Both the selected raw window and full fitted scan use this formula;
        bootstrap trials use exactly the same calculation.
        """
        weights = np.clip(signal - baseline, 0, None)
        total_weight = weights.sum()
        if total_weight <= 0:
            raise ValueError(empty_message)
        centroid = float(np.sum(x * weights) / total_weight)
        rms = float(np.sqrt(np.sum(weights * (x - centroid) ** 2) / total_weight))
        return weights, centroid, rms

    @staticmethod
    def asym_gauss(x, amp, x0, sig_left, sig_right, offset):
        sigma = np.where(x < x0, sig_left, sig_right)
        return offset + amp * np.exp(-0.5 * ((x - x0) / sigma) ** 2)

    @staticmethod
    def curve_bounds_from_params(x0, sig_left, sig_right, threshold_fraction=0.05):
        if not 0 < threshold_fraction < 1:
            raise ValueError("threshold_fraction must be between 0 and 1.")
        if sig_left <= 0 or sig_right <= 0:
            raise ValueError("sig_left and sig_right must be positive.")

        multiplier = np.sqrt(-2.0 * np.log(threshold_fraction))
        return (float(x0 - multiplier * sig_left), float(x0 + multiplier * sig_right))

    def plot_beam_rms(self, beam_result=None, error_result=None, figsize=(10, 5), show=True, ax=None):
        """Plot RMS and bootstrap uncertainty through the shared renderer.

        The signature and (figure, axes) return value are preserved. Omitted
        results use the most recently calculated beam and bootstrap results.
        """
        # return self.plot(mode="beam", beam_result=beam_result, error_result=error_result, figsize=figsize, show=show, ax=ax)
        return self.plot(beam_result=beam_result, error_result=error_result, figsize=figsize, show=show, ax=ax, )

    def plot(self, beam_result=None, error_result=None,
             figsize=(10, 5), show=True, ax=None):
        """Renderer for the beam view.

        All artist creation, styling, labels and presentation live here.
        Existing axes are cleared and reused, including embedded Qt axes.
        """
        if beam_result is None:
            beam_result = self.beam_result
        if beam_result is None:
            raise RuntimeError("Run calculate_beam_rms() before plotting, or pass a beam_result.")

        if ax is None:
            fig, ax = plt.subplots(figsize=figsize)
        else:
            fig = ax.figure
            ax.clear()

        beam_data = beam_result["beam_data"]
        beam_rms = beam_result["beam_rms"]
        beam_centroid = beam_result["beam_centroid"]
        baseline = beam_result["baseline"]
        fitted_rms = beam_result.get("fitted_rms", 0.0)
        beam_skew = beam_result.get("beam_skew", 0.0)
        beam_kurtosis = beam_result.get("beam_kurtosis", 0.0)
        fitted_skew = beam_result.get("fitted_skew", 0.0)
        fitted_kurtosis = beam_result.get("fitted_kurtosis", 0.0)
        goodness_of_fit = beam_result.get("goodness_of_fit", np.nan)
        plot_x = self.x if "raw_y" in beam_result else beam_data["x"]

        if error_result is None:
            error_result = self.beam_error_result

        raw_rms_error = np.nan
        fitted_rms_error = np.nan

        if error_result is not None:
            raw_rms_error = error_result.get("raw_rms_error", np.nan)
            fitted_rms_error = error_result.get("fitted_rms_error", np.nan)

        ax.scatter(plot_x, beam_result.get("raw_y", beam_data["raw_signal"]), s=20, label="Raw beam data")
        # Moving AVG
        # ax.plot(plot_x, beam_result.get("smoothed_y", beam_data["smoothed_signal"]), color="orange", linewidth=2,label="Moving-average", )

        fit_result = beam_result.get("fit_result")
        if fit_result is not None:
            fit_x = np.asarray(fit_result["fit_x"])
            fit_y = np.asarray(fit_result["fit_y"])
            idx = np.argsort(fit_x)
            ax.plot(fit_x[idx], fit_y[idx],
                    color="deepskyblue", linewidth=2.5,
                    label="Asym Gaussian fit")

        ax.axvspan(beam_result["left_x"], beam_result["right_x"], color="mediumpurple", alpha=0.15,
                   label="RMS Region", )

        # Not Complex - Text Box Constructor
        ######################################
        result_lines = [
            f"Raw RMS = {beam_rms:.3f} ± {raw_rms_error:.3f} µm",
            f"Fitted RMS = {fitted_rms:.3f} ± {fitted_rms_error:.3f} µm",
            f"Raw skew/kurtosis = {beam_skew:.3f} / {beam_kurtosis:.3f}",
            f"Fitted skew/kurtosis = {fitted_skew:.3f} / {fitted_kurtosis:.3f}",
        ]
        ax.text(0.02, 0.98, "\n".join(result_lines), transform=ax.transAxes, va="top", fontsize=9,bbox={"facecolor": "white", "alpha": 0.8}, )
        ######################################

        ax.axhline(baseline, color="gray", linestyle="--", label="Baseline")
        ax.axvline(beam_centroid, color="limegreen", linestyle="--", label=f"Centroid = {beam_centroid:.3g}")

        # Title Construction:
        ######################################
        title = (f" {self.wirePV} \n"
                 f" RMS {fitted_rms:.3f} ±{fitted_rms_error:.3f} | Skew: {beam_skew:.3f} | kurtosis: {beam_kurtosis:.3f} ")
        title += (
            f"\nWire-corrected raw/fit RMS: {beam_result['corrected_raw_rms']:.3f} / {beam_result['corrected_fitted_rms']:.3f} µm")
        if not beam_result.get("valid_measurement", True):
            title += "\nAnalysis failed - acquired raw data shown"
            if beam_result.get("analysis_error"):
                title += f": {beam_result['analysis_error']}"
        self.title = title
        # Configuring the axis and Title.
        ax.set_title(title)
        ax.set_xlabel("Relative wire travel (µm)")
        ax.set_ylabel("Cnts")
        ######################################

        peaks = [beam_result["peak"]] if "peak" in beam_result else []

        for peak in peaks:
            ax.plot(peak["x_peak"], peak["y_peak"], "x", markersize=10)
            ax.axvline(peak["x_left"], linestyle=":", linewidth=2)
            ax.axvline(peak["x_right"], linestyle=":", linewidth=2)
            ax.hlines(y=peak["width_height"], xmin=peak["x_left"],
                      xmax=peak["x_right"], linewidth=2)
            #ax.annotate(f"Peak {peak['peak_number']}", xy=(peak["x_peak"], peak["y_peak"]), xytext=(0, 10), textcoords="offset points", ha="center")
        left_x = beam_result["left_x"]
        right_x = beam_result["right_x"]
        padding = 0.5 * (right_x - left_x)

        ax.set_xlim(left_x - padding, right_x + padding, )
        ax.legend(loc="best")
        fig.tight_layout()
        fig.canvas.draw_idle()

        if show:
            plt.show()
        return fig, ax


class EmittClass:
    # Retained only as a standalone fallback.  The GUI passes actual transfer
    # matrices and reference Twiss values from Tao.
    DESIGN_PHASE_ADVANCE_DEG = {
        "L2": np.array([0.0, 90.0, 180.0, 270.0]),
        "L3": np.array([0.0, 90.0, 180.0, 270.0]),
    }

    def __init__(self, M, area, axis, transport_matrices=None, reference_twiss=None, M_error=None):
        """Four-wire beam-matrix fit.

        M        : four RMS beam sizes [µm] (ideally wire-diameter corrected).
        M_error  : optional four 1-sigma size errors [µm].  When all are finite
                   and positive the fit is weighted by 1/var(σ²) and a reduced
                   chi² (1 degree of freedom) is reported in self.chi2; otherwise
                   the fit is unweighted and self.chi2 is None.
        """
        self.M = np.asarray(M, dtype=float).reshape(-1)
        if self.M.size != 4:
            raise ValueError("M must contain four beam-size measurements")
        if not np.all(np.isfinite(self.M)) or np.any(self.M <= 0):
            raise ValueError("All four beam sizes must be finite and positive")
        self.M_error = None if M_error is None else np.asarray(M_error, dtype=float).reshape(-1)
        if self.M_error is not None and self.M_error.size != 4:
            raise ValueError("M_error must contain four values")
        self.area = area.upper()
        self.axis = axis.upper()

        self.wire_names = ["WS11444", "WS11614", "WS11744", "WS12214",
                           "WS18944", "WS19144", "WS19244", "WS19344", "IPWS1", ]
        if self.area == "L2":
            k = 0
        elif self.area == "L3":
            k = 4
        else:
            raise ValueError("area must be 'L2' or 'L3'")

        if self.axis == "X":
            j = 0
        elif self.axis == "Y":
            j = 1
        else:
            raise ValueError("axis must be 'X' or 'Y'")

        # Columns: Z [m], Beta_X [m], Beta_Y [m], Alpha_X, Alpha_Y, Eta_X, Eta_Y , Phase Adv [deg].
        self.DTwiss = np.array([
            [1065.0098, 7.892, 33.41, 0.7829, -3.798, -1.380e-07, 0.0, 0],  # L2
            [1080.2526, 34.49, 16.88, 1.178, -1.024, -7.141e-08, 0.0, 90],  # L2
            [1102.0430, 46.06, 28.87, -1.642, 0.5384, 1.377e-07, 0.0, 180],  # L2
            [1132.4750, 66.87, 26.98, 2.057, -0.589, 2.538e-07, 0.0, 270],  # L2
            [1826.9139, 11.44, 46.65, -0.4504, 2.351, -2.032e-06, 0.0, 0],  # L3
            [1840.9015, 44.61, 8.26, -1.921, 0.3942, 6.927e-06, 0.0, 90],  # L3
            [1853.2459, 12.46, 37.00, 0.6501, -2.023, 7.249e-06, 0.0, 180],  # L3
            [1865.5903, 42.72, 11.83, -1.917, 0.4439, 1.618e-05, 0.0, 270],  # L3
            [1993.9100, 0.5032, 0.5032, -0.08, -0.08, -3.285e-07, -4.118e-15, 0],  # IPWS1
        ], dtype=float)
        # Columns: Gamma_X[m], Gamma_Y [m]
        self.gammas = np.column_stack((
            (1 + self.DTwiss[:, 3] ** 2) / self.DTwiss[:, 1],  # Gamma X
            (1 + self.DTwiss[:, 4] ** 2) / self.DTwiss[:, 2],  # Gamma Y
        ))

        self.Twiss = np.array(
            [
                [self.DTwiss[0 + k, 1 + j], self.DTwiss[1 + k, 1 + j], self.DTwiss[2 + k, 1 + j],
                 self.DTwiss[3 + k, 1 + j]],  # beta
                [self.DTwiss[0 + k, 3 + j], self.DTwiss[1 + k, 3 + j], self.DTwiss[2 + k, 3 + j],
                 self.DTwiss[3 + k, 3 + j]],  # alpha
                self.DESIGN_PHASE_ADVANCE_DEG[self.area].copy(),  # phase advance in degrees
                [self.gammas[0 + k, 0 + j], self.gammas[1 + k, 0 + j], self.gammas[2 + k, 0 + j],
                 self.gammas[3 + k, 0 + j]],  # gamma = (1 + alpha**2)/beta
            ]
        )

        self.SIG2 = (self.M * 1e-6) ** 2
        self.m11_ = np.empty(4)
        self.m12_ = np.empty(4)
        self.MIO = np.empty((4, 3))

        if transport_matrices is not None:
            transport_matrices = np.asarray(transport_matrices, dtype=float)
            if transport_matrices.shape != (4, 2, 2):
                raise ValueError("transport_matrices must have shape (4, 2, 2)")
            self.transport_matrices = transport_matrices
            self.m11_[:] = transport_matrices[:, 0, 0]
            self.m12_[:] = transport_matrices[:, 0, 1]
        else:
            Beta_0 = self.Twiss[0, 0]
            Alpha_0 = self.Twiss[1, 0]
            Mu_0 = self.Twiss[2, 0]
            for k in range(4):
                Beta_k = self.Twiss[0, k]
                Mu_k = self.Twiss[2, k]
                Delta_mu = np.deg2rad(Mu_k - Mu_0)
                self.m11_[k] = np.sqrt(Beta_k / Beta_0) * (
                    np.cos(Delta_mu) + Alpha_0 * np.sin(Delta_mu)
                )
                self.m12_[k] = np.sqrt(Beta_0 * Beta_k) * np.sin(Delta_mu)

        for k in range(4):
            self.MIO[k, :] = [
                self.m11_[k] ** 2,
                2.0 * self.m11_[k] * self.m12_[k],
                self.m12_[k] ** 2,
            ]

        if reference_twiss is None:
            self.reference_twiss = (
                self.Twiss[0, 0],
                self.Twiss[1, 0],
                self.Twiss[3, 0],
            )
        else:
            self.reference_twiss = tuple(float(value) for value in reference_twiss)
            if len(self.reference_twiss) != 3:
                raise ValueError("reference_twiss must contain beta, alpha, gamma")

        if np.linalg.matrix_rank(self.MIO) < 3:
            source = "Tao transport matrices" if transport_matrices is not None else "built-in design phase advances"
            raise ValueError(
                f"The {self.area} {source} do not provide three independent beam projections."
            )

        # Weighted least squares on σ² = MIO · (A, B, C).  var(σ²) = (2 σ dσ)².
        self.weighted = False
        self._abs_sqrt_weights = None     # 1/σ(σ²) in absolute units, for chi²
        self._sqrt_weights = np.ones(4)   # same, normalized to max 1, for the fit
        if self.M_error is not None:
            sig2_error = 2.0 * (self.M * 1e-6) * (self.M_error * 1e-6)
            if np.all(np.isfinite(sig2_error)) and np.all(sig2_error > 0):
                self._abs_sqrt_weights = 1.0 / sig2_error
                self._sqrt_weights = self._abs_sqrt_weights / np.max(self._abs_sqrt_weights)
                self.weighted = True

        weighted_mio = self._sqrt_weights[:, None] * self.MIO
        self._column_scale = np.linalg.norm(weighted_mio, axis=0)
        self._scaled_mio = weighted_mio / self._column_scale
        # (A,B,C) = D⁻¹ · pinv(√W·MIO·D) · √W · σ²
        self._fit_operator = (np.diag(1.0 / self._column_scale)
                              @ np.linalg.pinv(self._scaled_mio)
                              @ np.diag(self._sqrt_weights))
        self.chi2 = None

        print("MIO:")
        print(self.MIO)
        print("fit:", "1/σ²-weighted" if self.weighted else "unweighted")

    def EmittIT(self):
        self.A, self.B, self.C = self._fit_operator @ self.SIG2

        residual = self.SIG2 - self.MIO @ np.array([self.A, self.B, self.C])
        self.residual_sig2 = residual
        if self.weighted:
            # Reduced chi²: four measurements, three parameters -> 1 degree of freedom.
            self.chi2 = float(np.sum((self._abs_sqrt_weights * residual) ** 2)) / 1.0
            if self.chi2 > 10.0:
                print(f"WARNING: emittance fit χ²/ndf = {self.chi2:.1f}; "
                      "beam sizes and the optics model are inconsistent.")

        determinant = self.A * self.C - self.B ** 2

        if determinant <= 0:
            raise ValueError("A*C - B**2 is not positive. The fitted beam matrix is unphysical.")

        self.Emitt = np.sqrt(determinant)
        self.Beta_beam = self.A / self.Emitt
        self.Alpha_beam = -self.B / self.Emitt
        self.Gamma_beam = self.C / self.Emitt

        Beta_0, Alpha_0, Gamma_0 = self.reference_twiss

        self.Bmag = 0.5 * (self.Beta_beam * Gamma_0 - 2 * self.Alpha_beam * Alpha_0 + self.Gamma_beam * Beta_0)

        self.BeamTwiss = np.array([self.Emitt, self.Beta_beam, self.Alpha_beam, self.Gamma_beam, self.Bmag])

        print("Emittance:", self.Emitt)
        print("Bmag:", self.Bmag)

        return self.BeamTwiss

    def EmittError(self, M_error):
        """Return propagated 1-sigma errors for emittance and Bmag."""
        M_error = np.asarray(M_error, dtype=float)
        if M_error.shape != (4,):
            raise ValueError("M_error must contain one uncertainty for each of the " "four measurements.")
        if not hasattr(self, "Emitt"):
            raise RuntimeError("Run EmittIT() before EmittError().")

        sigma = self.M * 1e-6
        sigma_error = M_error * 1e-6
        sig2_error = 2.0 * np.abs(sigma) * sigma_error
        covariance_sig2 = np.diag(sig2_error ** 2)

        covariance_abc = self._fit_operator @ covariance_sig2 @ self._fit_operator.T

        A, B, C = self.A, self.B, self.C
        emittance = self.Emitt
        grad_emittance = np.array([C / (2.0 * emittance), -B / emittance, A / (2.0 * emittance)])

        beta_0, alpha_0, gamma_0 = self.reference_twiss
        numerator_gradient = np.array([gamma_0, 2.0 * alpha_0, beta_0])
        grad_bmag = numerator_gradient / (2.0 * emittance) - (self.Bmag / emittance) * grad_emittance

        emittance_variance = grad_emittance @ covariance_abc @ grad_emittance
        bmag_variance = grad_bmag @ covariance_abc @ grad_bmag
        emittance_bmag_covariance = grad_emittance @ covariance_abc @ grad_bmag

        return {
            "emittance": emittance,
            "emittance_error": np.sqrt(max(emittance_variance, 0.0)),
            "bmag": self.Bmag,
            "bmag_error": np.sqrt(max(bmag_variance, 0.0)),
            "covariance_emittance_bmag": emittance_bmag_covariance,
            "covariance_ABC": covariance_abc,
        }


def main():
    if "--version" in sys.argv:
        print(f"FACET-II Wire Scanner GUI {__version__} ({__release_date__})")
        return 0
    app = QtWidgets.QApplication(sys.argv)
    install_excepthook()
    window = MyGui()
    window.setWindowTitle(f"FACET-II Wire Scanner — Ver{__version__.split('.')[0]}")
    window.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main())
