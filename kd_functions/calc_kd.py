# kd_functions/calc_kd.py

import numpy as np
from lmfit import Model, Parameters

def kd_model(prot, lig, kd, norm):
    """1:1 binding Model - Readout is shift in ppm"""
    return (norm/prot) * (((prot + kd + lig) - np.sqrt(((prot + kd + lig)**2) - (4*prot*lig))) / 2)

def check_csp_threshold(shifts, threshold):
    """Checks if the maximum CSP for a residue exceeds the noise threshold."""
    return np.max(shifts) >= threshold

def fit_single_peak(shifts, p, l, initial_kd=50):
    """Runs lmfit for a single residue's CSPs with a fail-safe."""
    model = Model(kd_model, independent_vars=['prot', 'lig'])
    params = Parameters()
    params.add('kd', value=initial_kd, min=0)
    params.add('norm', value=1)
    
    try:
        result = model.fit(shifts, params, prot=p, lig=l)
        return result, True  # True flags a successful fit
    except Exception:
        # If lmfit fails to converge, it silently catches the error
        return None, False   # False flags a failed fit

def fit_global(shifts_norm, p_all, l_all, initial_kd=50):
    """Runs a global fit across all normalized peaks."""
    model = Model(kd_model, independent_vars=['prot', 'lig'])
    params = Parameters()
    params.add('kd', value=initial_kd, min=0)
    params.add('norm', value=1) 
    
    result = model.fit(shifts_norm, params, prot=p_all, lig=l_all)
    return result

def get_confidence_bounds(result, p, data_x):
    """Generates the high/low curves based on protein concentration range."""
    kdf = result.values["kd"]
    norm = result.values["norm"]
    
    # Max protein bound
    p_max = np.max(p)
    fit_hi = (norm/p_max) * (((data_x + kdf + p_max) - np.sqrt(((data_x + kdf + p_max)**2) - (4*data_x*p_max))) / 2)
    
    # Min protein bound
    p_min = np.min(p)
    fit_lo = (norm/p_min) * (((data_x + kdf + p_min) - np.sqrt(((data_x + kdf + p_min)**2) - (4*data_x*p_min))) / 2)
    
    return fit_hi, fit_lo

def calculate_global_fit(shifts_all, p_all, l_all, initial_kd=50):
    """Flattens lists from the main loop and runs the global lmfit."""
    shifts = np.concatenate(shifts_all, axis=0)
    pp = np.concatenate(p_all, axis=0)
    ll = np.concatenate(l_all, axis=0)
    
    return fit_global(shifts, pp, ll, initial_kd)