# kd_functions/plotting.py

import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

def plot_single_curve(l, shifts, result, data_x, fit_hi, fit_lo, numb, fit_text, output_dir):
    """Plots the individual CSP curve for a single residue and saves it."""
    plt.figure()
    
    # Plot data and fits
    plt.plot(l, result.best_fit, 'o', color="orange", markersize=7, label='Best Fit Data')
    plt.plot(l, shifts, 'o',  markersize=4, label='Experimental Data')
    plt.plot(data_x, fit_hi, '-', label='Curve Fit hi', color="grey")
    plt.plot(data_x, fit_lo, '-', label='Curve Fit lo', color="grey")
    plt.fill_between(data_x, y1=fit_hi, y2=fit_lo, alpha=0.3, color="grey")
    
    # Formatting
    plt.title(f'CSP Curve Fitting Peak {numb}')
    plt.xscale(value="log")
    plt.grid(visible=True, which="both")
    plt.xlim([1, 6000])
    plt.xlabel('Concentration in \u03bcM')
    plt.ylabel('\u0394 Shift in ppm')
    
    # Text box and legend
    bbox_props = dict(boxstyle="round", fc="w", ec="0.5", alpha=0.8)
    plt.text(0.97, 0.05, fit_text, font="Menlo", fontsize=9, bbox=bbox_props,
             transform=plt.gca().transAxes, ha='right', va='bottom')
    plt.legend(prop={'family': "Menlo", 'size': 9}, edgecolor="0.5")
    
    # Save and close
    save_path = Path(output_dir) / f"Peak_{numb}_Fit.png"
    plt.savefig(fname=save_path, transparent=True, format="png")
    plt.show()
    plt.close() # Using close() instead of show() so it doesn't interrupt the loop

class DashboardPlotter:
    """An on-demand plotting dashboard for successful Kd fits."""
    
    def __init__(self, all_kd, all_error, residues, shifts_all, l_all, p_all, data_x, output_dir, base_name):
        # 1. THE CENTRAL FAIL-SAFE
        self.is_valid = len(all_kd) > 0 
        
        if not self.is_valid:
            print("No successful fits available. Dashboard disabled.")
            return

        # 2. STORE THE DATA INTERNALLY
        self.all_kd = all_kd
        self.all_error = all_error
        self.residues = residues
        self.shifts_all = shifts_all
        self.l_all = l_all
        self.p_all = p_all
        self.data_x = data_x
        self.output_dir = output_dir
        self.base_name = base_name

    def sequence_profile(self):
        if not self.is_valid: return
        
        plt.figure(figsize=(16, 2))
        plt.bar(self.residues, self.all_kd)
        plt.errorbar(self.residues, self.all_kd, yerr=self.all_error, color="black", fmt="None", elinewidth=1, capsize=2)
        plt.title('Barplot of all Kds')
        plt.xlabel('Residue')
        plt.ylabel('Kd in \u03bcM')
        plt.ylim(0, 700)
        
        save_path = Path(self.output_dir) / "Kd_Sequence_Profile.png"
        plt.savefig(fname=save_path, transparent=True, format="png")
        plt.show()
        plt.close()

    def histogram(self):
        if not self.is_valid: return
        
        mean_kd = np.mean(self.all_kd)
        std_kd = np.std(self.all_kd)
        mean_err = np.mean(self.all_error)

        plt.figure()
        plt.hist(self.all_kd)
        plt.title('Histogram of all Kds')
        plt.xlabel('Kd in \u03bcM')
        plt.ylabel('occurrence')
        
        pr1 = f"Kd average: {mean_kd:.3f} \u00B1 {std_kd:.3f} \u03bcM    std"
        pr2 = f"Kd average: {mean_kd:.3f} \u00B1 {mean_err:.3f} \u03bcM    mean"
        
        bbox_props = dict(boxstyle="round", fc="w", ec="0.5", alpha=0.8)
        plt.text(0.5, 0.2, pr1+"\n "+pr2, font="Menlo", fontsize=9, bbox=bbox_props,
                 transform=plt.gca().transAxes, ha='center', va='center')
                 
        save_path = Path(self.output_dir) / "Kd_Histogram.png"
        plt.savefig(fname=save_path, transparent=True, format="png")
        plt.show()
        plt.close()

    def global_curve(self):
        if not self.is_valid: return
        from .calc_kd import calculate_global_fit, get_confidence_bounds
        
        # Calculate global fit using stored data
        global_result = calculate_global_fit(self.shifts_all, self.p_all, self.l_all)
        fit_hi, fit_lo = get_confidence_bounds(global_result, np.concatenate(self.p_all, axis=0), self.data_x)
        
        g_kd_val = global_result.params['kd'].value
        g_kd_err = global_result.params['kd'].stderr
        fit_text = f"Global Kd: {g_kd_val:.3f} \u00B1 {g_kd_err:.3f} \u03bcM"

        ll = np.concatenate(self.l_all, axis=0)
        l_all_T = np.array(self.l_all).transpose()
        shifts_all_T = np.array(self.shifts_all).transpose()

        plt.figure()
        plt.plot(l_all_T, shifts_all_T, 'o',  markersize=4)
        plt.plot(ll, global_result.best_fit, 'o', color="orange", markersize=7, label='Best Fit')
        
        plt.plot(self.data_x, fit_hi, '-', label='Curve Fit hi', color="grey")
        plt.plot(self.data_x, fit_lo, '-', label='Curve Fit lo', color="grey")
        plt.fill_between(self.data_x, y1=fit_hi, y2=fit_lo, alpha=0.3, color="grey")
        
        plt.title(f'{self.base_name} Global CSP Curve Fitting')
        plt.xscale("log")
        plt.grid(visible=True, which="both")
        plt.xlim([1, 6000])
        plt.xlabel('Concentration in \u03bcM')
        plt.ylabel('\u0394 Shift in ppm')
        
        bbox_props = dict(boxstyle="round", fc="w", ec="0.5", alpha=0.8)
        plt.text(0.97, 0.05, fit_text, font="Menlo", fontsize=9, bbox=bbox_props,
                 transform=plt.gca().transAxes, ha='right', va='bottom')
        plt.legend(prop={'family': "Menlo", 'size': 9}, edgecolor="0.5")
        
        save_path = Path(self.output_dir) / "Global_CSP_Curve.png"
        plt.savefig(fname=save_path, transparent=True, format="png")
        plt.show()
        plt.close()