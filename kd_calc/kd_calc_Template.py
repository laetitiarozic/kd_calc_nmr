# kd_calculation/kd_calc/kd_calc_Template.py

import sys
from pathlib import Path
import numpy as np

# -----------------------------------------------------------------------------
# 1. Environment Setup
# -----------------------------------------------------------------------------
root_dir = Path(__file__).resolve().parents[1]
sys.path.append(str(root_dir))
import kd_functions as kf

input_file = root_dir / "input" / "PN271_ERR_CBP_Kd_input.xlsx"
base_name = input_file.stem
results_dir = root_dir / "results" / base_name
results_dir.mkdir(parents=True, exist_ok=True)

# -----------------------------------------------------------------------------
# 2. Parameters & Data Ingestion
# -----------------------------------------------------------------------------
csp_threshold = 0.05  
data_x = np.linspace(1, 6000, 10000)

lig, prot, residues, csps = kf.load_titration_data(input_file)

# -----------------------------------------------------------------------------
# 3. Main Execution Engine
# -----------------------------------------------------------------------------
print(f"Processing {len(residues)} peaks...")

all_kd, all_error, successful_residues, shifts_all, l_all, p_all, peak_log = kf.process_all_peaks(
    csps, residues, prot, lig, csp_threshold, data_x, results_dir, plot_individuals=True
)

# <-- UPDATED: Now calls the Excel export function
kf.export_summary_excel(peak_log, results_dir, base_name)

# -----------------------------------------------------------------------------
# 4. On-Demand Analysis & Plotting Dashboard
# -----------------------------------------------------------------------------
plotter = kf.DashboardPlotter(
    all_kd, all_error, successful_residues, shifts_all, l_all, p_all, data_x, results_dir, base_name
)

plotter.sequence_profile()
plotter.histogram()
plotter.global_curve()

print(f"\nAnalysis complete! Fits, plots, and CSV summary saved to:\n{results_dir}")