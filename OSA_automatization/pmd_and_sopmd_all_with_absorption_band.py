#!/usr/bin/env python3
"""
THE ONE TRUE SCRIPT!!
EVERYTHING IS HERE: PMD, SOPMD, CROSS-BAND PREDICTION

SOPMD Measurement via Fixed-Analyser Method
============================================

Computes first-order DGD, the Polarisation-Dependent Chromatic
Dispersion (PCD) component of second-order PMD, and the cross-band
DGD prediction via first-order Taylor extrapolation, all from
fixed-analyser transmission spectra.

Method (matching journal paper equations):
    Eq. (5): Local DGD    Δτ_local = π / |ω_{n+1} - ω_n|
    Eq. (6): PCD          PCD_i = (Δτ_{i+1} - Δτ_i) / (ω̄_{i+1} - ω̄_i)
    Eq. (7): PCD_rms      √(mean(PCD_i²))
    Taylor:  Δτ(ω2) ≈ Δτ(ω1) + (dΔτ/dω)|ω1 · (ω2 - ω1)

References:
    [1] Poole & Favin, JLT 12(6), 917-929, 1994
    [2] Gordon & Kogelnik, PNAS 97(9), 4541-4550, 2000
    [3] ITU-T G.650.2, 2015
    [4] Bruyère, Opt. Fiber Technol. 2(3), 269-280, 1996
"""

import csv
import glob
import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

# =================================================================
# CONFIGURATION
# =================================================================
MEASUREMENT_FOLDER = r'DIFF_results_final/PMD_Differences_10m'  # Folder with *.csv measurement files
OUTPUT_FOLDER      = r'FINAL_RESULTS_MAG_absorption/10m'
FIBER_LENGTH_KM    = 0.01          # 30 m

START_WAVELENGTH   = 1240.0        # nm
STOP_WAVELENGTH    = 1395.0        # nm

# Smoothing (Savitzky-Golay)
SMOOTH_WINDOW      = 21
SMOOTH_POLY        = 3

# Peak detection
SCAN_MIN           = 0.1           # dB
SCAN_MAX           = 3.0           # dB
SCAN_STEPS         = 200
MIN_STABILITY_DB   = 0.3           # dB

# Cross-band prediction (only meaningful for O-band runs) False when running L-band measurements
# TARGET_WL_NM per sample: 10 m -> 1640.0, 20 m -> 1645.0, 30 m -> 1657.5,  C-band -> 1490.0
COMPUTE_PREDICTION = True
TARGET_WL_NM       = 1490.0        # nm
EXTREMA_PER_BAND   = 7

# Physics
c0 = 299_792_458                   # m/s
K  = 0.82                          # ITU-T G.650.2, strong coupling

# =================================================================
# HELPER FUNCTIONS
# =================================================================

def load_csv_trace(filepath):
    """Load a 4-column semicolon-delimited CSV (Wavelength;Meas;Ref;Diff)."""
    data = []
    with open(filepath, 'r') as f:
        next(f)  # skip header
        for line in f:
            parts = line.strip().split(';')
            try:
                data.append([float(x) for x in parts])
            except (ValueError, IndexError):
                continue
    if not data:
        return None
    return np.array(data)


def peakdet(v, delta, x=None):
    """Billauer peak/valley detection with correct position tracking."""
    if x is None:
        x = np.arange(len(v))
    v, x = np.asarray(v), np.asarray(x)
    maxtab, mintab = [], []
    mn, mx = np.inf, -np.inf
    mnpos, mxpos = np.nan, np.nan
    lookformax = True
    for i in range(len(v)):
        this = v[i]
        if this > mx:
            mx = this; mxpos = x[i]
        if this < mn:
            mn = this; mnpos = x[i]
        if lookformax:
            if this < mx - delta:
                maxtab.append((mxpos, mx))
                mn = this; mnpos = x[i]; lookformax = False
        else:
            if this > mn + delta:
                mintab.append((mnpos, mn))
                mx = this; mxpos = x[i]; lookformax = True
    return (np.array(maxtab) if maxtab else np.empty((0, 2)),
            np.array(mintab) if mintab else np.empty((0, 2)))


def find_optimal_delta(y, x):
    """Find smallest delta giving a stable extrema count (plateau method)."""
    deltas = np.linspace(SCAN_MIN, SCAN_MAX, SCAN_STEPS)
    step = deltas[1] - deltas[0]
    min_steps = max(1, int(MIN_STABILITY_DB / step))
    counts = []
    for d in deltas:
        p, v = peakdet(y, d, x)
        counts.append(len(p) + len(v))
    counts = np.array(counts)

    plateaus = []
    cs = 0
    for i in range(1, len(counts) + 1):
        if i == len(counts) or counts[i] != counts[cs]:
            if (i - cs) >= min_steps:
                mid = cs + (i - cs) // 2
                plateaus.append({'count': counts[cs], 'delta': deltas[mid]})
            cs = i
    return plateaus[0]['delta'] if plateaus else deltas[SCAN_STEPS // 2]


def compute_sopmd(wl, T_smooth, start_wl, stop_wl, fiber_length_km):
    """
    Compute first-order DGD and second-order PCD from a fixed-analyser spectrum.

    Returns
    -------
    result : dict with all computed quantities, or None if too few extrema
    """
    # --- Find extrema ---
    opt_delta = find_optimal_delta(T_smooth, wl)
    peaks, valleys = peakdet(T_smooth, opt_delta, wl)

    all_ext = []
    if len(peaks) > 0:
        all_ext.extend([(p[0], p[1]) for p in peaks])
    if len(valleys) > 0:
        all_ext.extend([(v[0], v[1]) for v in valleys])
    all_ext.sort(key=lambda x: x[0])

    ext_wl = np.array([e[0] for e in all_ext])
    N_ext = len(ext_wl)

    if N_ext < 4:
        return None  # need at least 4 extrema for meaningful PCD

    # --- First-order PMD: full-band DGD [ITU-T G.650.2] ---
    l1 = start_wl * 1e-9
    l2 = stop_wl * 1e-9
    DGD_ps = (K * N_ext * l1 * l2) / (2 * c0 * (l2 - l1)) * 1e12
    PMD_coeff = DGD_ps / np.sqrt(fiber_length_km)

    # --- Local DGD from consecutive extrema spacing [Eq. 5] ---
    ext_omega = 2 * np.pi * c0 / (ext_wl * 1e-9)  # rad/s

    local_dgd_s = []    # seconds
    mid_omega = []      # rad/s
    mid_wl_arr = []     # nm

    for i in range(N_ext - 1):
        dw = np.abs(ext_omega[i] - ext_omega[i + 1])
        local_dgd_s.append(np.pi / dw)
        mid_omega.append((ext_omega[i] + ext_omega[i + 1]) / 2)
        mid_wl_arr.append((ext_wl[i] + ext_wl[i + 1]) / 2)

    local_dgd_s = np.array(local_dgd_s)
    local_dgd_ps = local_dgd_s * 1e12
    mid_omega = np.array(mid_omega)
    mid_wl_arr = np.array(mid_wl_arr)

    # --- PCD via finite differences [Eq. 6] ---
    pcd_s2 = []         # s²/rad
    pcd_mid_wl = []     # nm

    for i in range(len(local_dgd_s) - 1):
        d_dgd = local_dgd_s[i + 1] - local_dgd_s[i]
        d_omega = mid_omega[i + 1] - mid_omega[i]
        pcd_s2.append(d_dgd / d_omega)
        pcd_mid_wl.append((mid_wl_arr[i] + mid_wl_arr[i + 1]) / 2)

    pcd_s2 = np.array(pcd_s2)
    pcd_ps2 = pcd_s2 * 1e24
    pcd_mid_wl = np.array(pcd_mid_wl)

    # --- PCD_rms [Eq. 7] ---
    PCD_rms = np.sqrt(np.mean(pcd_ps2**2))

    return {
        'N_ext': N_ext,
        'opt_delta': opt_delta,
        'DGD_ps': DGD_ps,
        'PMD_coeff': PMD_coeff,
        'local_dgd_ps': local_dgd_ps,
        'mid_wl': mid_wl_arr,
        'pcd_ps2': pcd_ps2,
        'pcd_mid_wl': pcd_mid_wl,
        'PCD_rms': PCD_rms,
        'peaks': peaks,
        'valleys': valleys,
    }


def subband_slope(wl, T_smooth, E_total):
    """Mean signed PCD slope (s²/rad) from adaptive sub-bands, OK bands only.

    Returns (slope, n_bands); slope is None when no band reaches OK status,
    in which case the prediction falls back to the base DGD alone.
    """
    n_bands = max(2, E_total // EXTREMA_PER_BAND)
    lo0, hi0 = wl[0], wl[-1]
    bw = (hi0 - lo0) / n_bands
    centers, dgds, flags = [], [], []
    for i in range(n_bands):
        lo, hi = lo0 + i * bw, lo0 + (i + 1) * bw
        m = (wl >= lo) & (wl <= hi)
        if m.sum() < 15:
            continue
        d = find_optimal_delta(T_smooth[m], wl[m])
        p, v = peakdet(T_smooth[m], d, wl[m])
        E = len(p) + len(v)
        l1, l2 = lo * 1e-9, hi * 1e-9
        dgd_s = (K * E * l1 * l2) / (2 * c0 * (l2 - l1))
        centers.append((lo + hi) / 2)
        dgds.append(dgd_s)
        flags.append('OK' if E >= 5 else 'FEW')
    if len(centers) < 2:
        return None, n_bands
    centers, dgds = np.array(centers), np.array(dgds)
    omega = 2 * np.pi * c0 / (centers * 1e-9)
    slope = np.gradient(dgds, omega)
    ok = np.array([f == 'OK' for f in flags])
    if not ok.any():
        return None, n_bands
    return float(np.mean(slope[ok])), n_bands


# =================================================================
# BATCH PROCESSING
# =================================================================
if __name__ == '__main__':

    os.makedirs(OUTPUT_FOLDER, exist_ok=True)

    file_list = sorted(glob.glob(os.path.join(MEASUREMENT_FOLDER, '*.csv')))
    if not file_list:
        sys.exit(f'No CSV files found in {MEASUREMENT_FOLDER}')

    print(f'--- SOPMD Batch Processor ---')
    print(f'Folder: {MEASUREMENT_FOLDER}')
    print(f'Files:  {len(file_list)}')
    print(f'Fiber:  {FIBER_LENGTH_KM * 1000:.0f} m')
    print(f'Range:  {START_WAVELENGTH}–{STOP_WAVELENGTH} nm')
    if COMPUTE_PREDICTION:
        print(f'Target: {TARGET_WL_NM} nm (cross-band prediction)')
    print()

    results_table = []

    for idx, filepath in enumerate(file_list):
        filename = os.path.basename(filepath)
        print(f'[{idx+1}/{len(file_list)}] {filename}', end='\r')

        raw = load_csv_trace(filepath)
        if raw is None:
            continue

        wl_full = raw[:, 0]
        diff_dB = raw[:, 3]

        mask = (wl_full >= START_WAVELENGTH) & (wl_full <= STOP_WAVELENGTH)
        wl = wl_full[mask]
        if len(wl) < SMOOTH_WINDOW:
            continue
        T_smooth = savgol_filter(diff_dB[mask], SMOOTH_WINDOW, SMOOTH_POLY)

        result = compute_sopmd(wl, T_smooth, START_WAVELENGTH,
                               STOP_WAVELENGTH, FIBER_LENGTH_KM)
        if result is None:
            results_table.append([filename, 0, '', '', '', '', '', ''])
            continue

        # --- Cross-band prediction (Taylor, first order) ---
        pred_str, nb_str = '', ''
        if COMPUTE_PREDICTION:
            w1 = 2 * np.pi * c0 / (np.mean(wl) * 1e-9)        # window centroid
            w2 = 2 * np.pi * c0 / (TARGET_WL_NM * 1e-9)       # target
            slope, nb = subband_slope(wl, T_smooth, result['N_ext'])
            pred_ps = result['DGD_ps'] + (slope * (w2 - w1) * 1e12
                                          if slope is not None else 0.0)
            pred_str = f'{pred_ps:.4f}'
            nb_str = str(nb)

        results_table.append([
            filename,
            result['N_ext'],
            f"{result['DGD_ps']:.4f}",
            f"{result['PMD_coeff']:.4f}",
            f"{result['PCD_rms']:.6f}",
            f"{result['opt_delta']:.2f}",
            pred_str,
            nb_str,
        ])

        # --- Per-file figure ---
        fig, axes = plt.subplots(1, 3, figsize=(18, 5))

        # Spectrum
        ax = axes[0]
        ax.plot(wl, T_smooth, 'r-', lw=0.8)
        if len(result['peaks']) > 0:
            ax.plot(result['peaks'][:, 0], result['peaks'][:, 1], 'bv', ms=6)
        if len(result['valleys']) > 0:
            ax.plot(result['valleys'][:, 0], result['valleys'][:, 1], 'g^', ms=6)
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('T (dB)')
        ax.set_title(f'N={result["N_ext"]} | DGD={result["DGD_ps"]:.4f} ps')
        ax.grid(True, alpha=0.3)

        # Local DGD
        ax = axes[1]
        ax.plot(result['mid_wl'], result['local_dgd_ps'], 'ko-', ms=4, lw=0.8)
        ax.axhline(result['DGD_ps'], color='r', ls='--', lw=1)
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('Local DGD (ps)')
        ax.set_title('Δτ(λ) from extrema spacing')
        ax.grid(True, alpha=0.3)

        # PCD
        ax = axes[2]
        if len(result['pcd_ps2']) > 0:
            bw = np.mean(np.diff(result['pcd_mid_wl'])) * 0.8 if len(result['pcd_mid_wl']) > 1 else 3
            ax.bar(result['pcd_mid_wl'], result['pcd_ps2'], width=bw,
                   color='steelblue', edgecolor='navy', alpha=0.7)
            ax.axhline(result['PCD_rms'], color='r', ls='--', lw=1)
            ax.axhline(-result['PCD_rms'], color='r', ls='--', lw=1)
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xlabel('Wavelength (nm)')
        ax.set_ylabel('PCD (ps²)')
        ax.set_title(f'PCD_rms = {result["PCD_rms"]:.4f} ps²')
        ax.grid(True, alpha=0.3)

        plt.suptitle(filename, fontsize=11)
        plt.tight_layout()
        figname = os.path.splitext(filename)[0] + '.png'
        plt.savefig(os.path.join(OUTPUT_FOLDER, figname), dpi=120, bbox_inches='tight')
        plt.close(fig)

    # --- Summary CSV ---
    summary_path = os.path.join(OUTPUT_FOLDER, 'SOPMD_SUMMARY.csv')
    with open(summary_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Filename', 'N_ext', 'DGD_ps', 'PMD_coeff_ps_sqrtkm',
                         'PCD_rms_ps2', 'Delta_dB', 'Pred_DGD_ps', 'N_bands'])
        writer.writerows(results_table)

    # --- Batch statistics ---
    dgd_vals  = np.array([float(r[2]) for r in results_table if r[2]])
    pmd_vals  = np.array([float(r[3]) for r in results_table if r[3]])
    pcd_vals  = np.array([float(r[4]) for r in results_table if r[4]])
    next_vals = np.array([int(r[1])   for r in results_table if r[2]])
    pred_vals = np.array([float(r[6]) for r in results_table if r[6]])

    print(f'\n\nDone. {len(results_table)} files processed.')
    print(f'Results in {OUTPUT_FOLDER}/')
    if len(dgd_vals):
        print(f'\n--- BATCH STATISTICS ({len(dgd_vals)} valid measurements) ---')
        print(f'DGD:       {np.mean(dgd_vals):.4f} ± {np.std(dgd_vals):.4f} ps '
              f'(median {np.median(dgd_vals):.4f})')
        print(f'PMD coeff: {np.mean(pmd_vals):.4f} ± {np.std(pmd_vals):.4f} ps/√km')
        print(f'PCD_rms:   {np.mean(pcd_vals):.6f} ± {np.std(pcd_vals):.6f} ps² '
              f'(median {np.median(pcd_vals):.6f})')
        print(f'N_ext:     mean {np.mean(next_vals):.1f}, '
              f'range {next_vals.min()}–{next_vals.max()}')
    if len(pred_vals):
        sem = np.std(pred_vals) / np.sqrt(len(pred_vals))
        print(f'Pred DGD:  {np.mean(pred_vals):.4f} ± {np.std(pred_vals):.4f} ps '
              f'(median {np.median(pred_vals):.4f}, SEM {sem:.4f})')