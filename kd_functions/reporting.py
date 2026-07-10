# kd_functions/reporting.py

import pandas as pd
from pathlib import Path

def export_summary_excel(peak_log, output_dir, base_name):
    """Converts the peak tracking log into a sorted Excel report."""
    df = pd.DataFrame(peak_log)
    
    # Sort the data: Successful fits first, then sorted by lowest relative error
    if 'Status' in df.columns and 'Relative_Error' in df.columns:
        df = df.sort_values(by=['Status', 'Relative_Error'], ascending=[False, True])
        
    save_path = Path(output_dir) / f"{base_name}_Fit_Summary.xlsx"
    df.to_excel(save_path, index=False)