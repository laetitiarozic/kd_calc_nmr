# kd_functions/processing.py

import numpy as np
from .calc_kd import check_csp_threshold, fit_single_peak, get_confidence_bounds
from .plotting import plot_single_curve

# NEW: Added plot_individuals argument at the end
def process_all_peaks(csps, residues, prot, lig, csp_threshold, data_x, results_dir, plot_individuals=True):
    """
    The main execution loop. Filters peaks, attempts fits, logs outcomes, 
    plots individual curves (if toggled), and aggregates data for global analysis.
    """
    all_kd, all_error, successful_residues, shifts_all, l_all, p_all = [], [], [], [], [], []
    peak_log = []

    for i in range(len(csps)):
        shifts, numb = csps[i], residues[i]
        max_shift = np.max(shifts)
        
        # 1. THE FILTER
        if not check_csp_threshold(shifts, csp_threshold):
            peak_log.append({
                'Residue': numb, 'Status': 'Skipped (Below Threshold)',
                'Kd_uM': None, 'Kd_Error': None, 'Relative_Error': None, 'Max_CSP': max_shift
            })
            continue 
            
        # 2. THE FAIL-SAFE
        result, success = fit_single_peak(shifts, prot, lig)
        
        if not success:
            peak_log.append({
                'Residue': numb, 'Status': 'Failed (Did not converge)',
                'Kd_uM': None, 'Kd_Error': None, 'Relative_Error': None, 'Max_CSP': max_shift
            })
            continue 

        # 3. SUCCESSFUL FIT
        kd_val = result.params['kd'].value
        kd_err = result.params['kd'].stderr
        norm_val = result.params['norm'].value
        rel_err = kd_err / kd_val if kd_val > 0 else 0
        
        peak_log.append({
            'Residue': numb, 'Status': 'Success',
            'Kd_uM': round(kd_val, 3), 'Kd_Error': round(kd_err, 3), 
            'Relative_Error': round(rel_err, 3), 'Max_CSP': max_shift
        })
        
        all_kd.append(kd_val)
        all_error.append(kd_err)
        successful_residues.append(numb) 
        shifts_all.append(np.divide(shifts, norm_val))
        l_all.append(lig)
        p_all.append(prot)
        
        # --- THE FIX: Toggled Individual Plotting ---
        if plot_individuals:
            fit_hi, fit_lo = get_confidence_bounds(result, prot, data_x)
            fit_text = f"Kd: {kd_val:.3f} \u00B1 {kd_err:.3f} \u03bcM"
            plot_single_curve(lig, shifts, result, data_x, fit_hi, fit_lo, numb, fit_text, results_dir)

    return all_kd, all_error, successful_residues, shifts_all, l_all, p_all, peak_log