# kd_functions/parsing.py

import pandas as pd
import numpy as np

def load_titration_data(filepath, sheet_name="input"):
    """
    Reads the curated Excel titration matrix and returns NumPy arrays 
    ready for thermodynamic fitting.
    """
    df = pd.read_excel(filepath, sheet_name=sheet_name, header=0)
    
    # Extract arrays
    ligand_concs = np.array(df.iloc[0:1, 1:]).flatten()
    protein_concs = np.array(df.iloc[1:2, 1:]).flatten()
    residues = np.array(df.iloc[2:, 0:1]).flatten()
    csps = np.array(df.iloc[2:, 1:])
    
    return ligand_concs, protein_concs, residues, csps