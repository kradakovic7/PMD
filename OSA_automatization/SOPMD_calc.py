#!/usr/bin/env python3
"""

NOT OK FOR NOW. WRONG MEASUREMENT UNIT, NOT OK RESULT -- sopmd_calculator_complete.py IS OK


Dual-Band PMD, SOPMD & Coefficient Comparator
Processes pre-prepared data to compare DGD (ps), PMD Coeff (ps/sqrt(km)), and SOPMD (ps^2).
"""
import pandas as pd
import numpy as np
from scipy.signal import savgol_filter

# ---------------------------------------------------------
# User Settings: Update these paths to your specific files
# ---------------------------------------------------------
FILE_O_BAND = r'DIFF_results_final/PMD_Differences_10m/1_diff.csv'
FILE_L_BAND = r'DIFF_results_final/PMD_Differences_10m_1550nm/6_diff.csv'

# Physics Constants
c0 = 299792458
K  = 0.82
L_km = 0.01  # 10m fiber (Fixed for normalization)

# ----------------------
# Core Logic Functions
# ----------------------

def peakdet(v, delta, x):
    """Refined Billauer algorithm for accurate peak/valley position tracking."""
    maxtab, mintab = [], []
    mn, mx = np.inf, -np.inf
    mnpos, mxpos = np.nan, np.nan 
    lookformax = True
    for i in range(len(v)):
        this = v[i]
        if this > mx: mx = this; mxpos = x[i]
        if this < mn: mn = this; mnpos = x[i]
        if lookformax:
            if this < mx - delta:
                maxtab.append((mxpos, mx)); mn = this; mnpos = x[i]; lookformax = False
        else:
            if this > mn + delta:
                mintab.append((mnpos, mn)); mx = this; mxpos = x[i]; lookformax = True
    return np.array(maxtab), np.array(mintab)

def find_optimal_delta(y, x):
    """Plateau search to ensure stable extrema counting across the spectrum."""
    deltas = np.linspace(0.1, 3.0, 200)
    counts = [len(peakdet(y, d, x)[0]) + len(peakdet(y, d, x)[1]) for d in deltas]
    # Stability check: find where count remains constant for 0.3dB window
    for i in range(len(counts)-20):
        if counts[i] == counts[i+20] and counts[i] > 0:
            return deltas[i+10], counts[i]
    return 0.5, counts[0]

def analyze_prepared_band(file_path):
    """Processes a single band file using sliding windows for SOPMD and DGD."""
    # Load prepared data
    df = pd.read_csv(file_path, sep=';')
    wl = df.iloc[:, 0].values
    diff = df.iloc[:, -1].values # Takes the last column
    
    diff_smooth = savgol_filter(diff, 11, 3)

    # 1. Total First Order DGD (Scalar)
    opt_delta_total, N_total = find_optimal_delta(diff_smooth, wl)
    l1, l2 = wl.min()*1e-9, wl.max()*1e-9
    dgd_total_s = (K * N_total * l1 * l2) / (2 * c0 * (l2 - l1))
    
    # PMD Coefficient (normalized by sqrt of length in km)
    dgd_total_ps = dgd_total_s * 1e12
    pmd_coeff = dgd_total_ps / np.sqrt(L_km)

    # 2. SOPMD via Sliding Window Numerical Differentiation
    window_nm = 20.0
    step_nm = 5.0
    dgd_list, omega_list = [], []
    
    for start in np.arange(wl.min(), wl.max() - window_nm, step_nm):
        mask = (wl >= start) & (wl <= start + window_nm)
        w_wl, w_diff = wl[mask], diff_smooth[mask]
        if len(w_wl) < 10: continue
        
        _, n_ext = find_optimal_delta(w_diff, w_wl)
        wl1, wl2 = w_wl.min()*1e-9, w_wl.max()*1e-9
        w_dgd = (K * n_ext * wl1 * wl2) / (2 * c0 * (wl2 - wl1))
        
        dgd_list.append(w_dgd)
        omega_list.append((2 * np.pi * c0) / (np.mean(w_wl) * 1e-9))

    # Numerical Derivative for SOPMD
    indices = np.argsort(omega_list)
    omegas = np.array(omega_list)[indices]
    dgds = np.array(dgd_list)[indices]
    
    sopmd_vector = np.abs(np.gradient(dgds, omegas))
    
    return dgd_total_ps, pmd_coeff, np.mean(sopmd_vector) * 1e24

# --- RUN COMPARISON ---
header = f"{'Band Segment':<20} | {'DGD (ps)':<10} | {'PMD (ps/√km)':<12} | {'SOPMD (ps²)':<12}"
print(header)
print("-" * len(header))

for label, path in [("O-Band (1200nm)", FILE_O_BAND), ("L-Band (1550nm)", FILE_L_BAND)]:
    try:
        dgd, pmd, sopmd = analyze_prepared_band(path)
        print(f"{label:<20} | {dgd:<10.4f} | {pmd:<12.4f} | {sopmd:<12.6f}")
    except Exception as e:
        print(f"{label:<20} | Analysis failed: {e}")