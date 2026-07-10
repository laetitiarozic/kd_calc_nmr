# kd_functions/__init__.py
__version__ = "1.0.0"

from .parsing import load_titration_data
from .calc_kd import kd_model, fit_single_peak, fit_global, get_confidence_bounds, calculate_global_fit, check_csp_threshold
from .plotting import plot_single_curve, DashboardPlotter 
from .reporting import export_summary_excel  # <-- UPDATED NAME
from .processing import process_all_peaks 

__all__ = [
    "load_titration_data",
    "kd_model",
    "fit_single_peak",
    "fit_global",
    "get_confidence_bounds",
    "calculate_global_fit",
    "check_csp_threshold",
    "plot_single_curve",
    "DashboardPlotter", 
    "export_summary_excel", # <-- UPDATED NAME
    "process_all_peaks" 
]