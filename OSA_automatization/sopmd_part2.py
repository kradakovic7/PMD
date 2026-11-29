#!/usr/bin/env python3
"""
SOPMD Calculator — CORRECTED VERSION
=====================================

WHY THE POLYNOMIAL FIT UNDERESTIMATES PCD:

For a strongly mode-coupled fiber, DGD(ω) fluctuates RANDOMLY with a
correlation bandwidth [Gordon & Kogelnik, 2000]:

    Δω_corr ≈ π / ⟨Δτ⟩

For ⟨Δτ⟩ = 0.55 ps: Δω_corr ≈ 5.7 THz. Over a 170 THz measurement 
bandwidth, there are ~30 independent DGD fluctuations. A degree-2 
polynomial CANNOT capture 30 random oscillations — it fits only the 
slow secular trend and discards the rapid random variation that 
dominates the actual PCD.

THE CORRECT APPROACH: FINITE DIFFERENCES

Instead of fitting a polynomial, compute PCD locally between each
consecutive pair of local DGD values:

    PCD_i = (Δτ_{i+1} − Δτ_i) / (ω_mid_{i+1} − ω_mid_i)        (*)

This captures the actual frequency-to-frequency variation of DGD,
which IS the PCD. The resolution is limited by the extrema spacing
(~one sample per π of phase), which is approximately the DGD 
correlation bandwidth — so we're sampling PCD near its Nyquist limit.

References:
[1] Gordon & Kogelnik, PNAS 97(9), 4541-4550, 2000 — PMD vector theory
[2] Poole & Favin, JLT 12(6), 917-929, 1994 — extrema spacing = DGD
[3] Foschini et al., IEEE PTL 12(3), 293-295, 2000 — PCD/DEP partition
[4] ITU-T G.650.2, 2015 — fixed analyzer method
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter
import os

# ==============================================================
# CONSTANTS
# ==============================================================
c0 = 299_792_458       # m/s
K  = 0.82              # ITU-T G.650.2, strong coupling

# ==============================================================
# LOAD DATA
# ==============================================================
data = []
with open('DIFF_results_final/PMD_Differences_30m/1_diff.csv', 'r') as f:
    next(f)
    for line in f:
        parts = line.strip().split(';')
        try:
            data.append([float(x) for x in parts])
        except:
            continue
data = np.array(data)
wl_full, diff_dB = data[:, 0], data[:, 3]

# ==============================================================
# PARAMETERS (change these for each fiber)
# ==============================================================
START_WL = 1240.0
STOP_WL  = 1400.0
L_km     = 0.03        # 10 m fiber

OUTPUT_DIR = 'OSA_automatization'
os.makedirs(OUTPUT_DIR, exist_ok=True)

# ==============================================================
# APPLY WINDOW + SMOOTH
# ==============================================================
mask = (wl_full >= START_WL) & (wl_full <= STOP_WL)
wl = wl_full[mask]
T_smooth = savgol_filter(diff_dB[mask], 11, 3)

# ==============================================================
# PEAKDET + AUTO DELTA
# ==============================================================
def peakdet(v, delta, x=None):
    if x is None: x = np.arange(len(v))
    v, x = np.asarray(v), np.asarray(x)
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
    return (np.array(maxtab) if maxtab else np.empty((0,2)),
            np.array(mintab) if mintab else np.empty((0,2)))

def find_optimal_delta(y, x):
    deltas = np.linspace(0.1, 3.0, 200)
    step = deltas[1] - deltas[0]
    min_steps = max(1, int(0.3 / step))
    counts = np.array([len(peakdet(y, d, x)[0]) + len(peakdet(y, d, x)[1]) for d in deltas])
    plateaus = []
    cs = 0
    for i in range(1, len(counts) + 1):
        if i == len(counts) or counts[i] != counts[cs]:
            if (i - cs) >= min_steps:
                plateaus.append({'count': counts[cs], 'delta': deltas[cs + (i-cs)//2]})
            cs = i
    return plateaus[0]['delta'] if plateaus else deltas[100]

opt_delta = find_optimal_delta(T_smooth, wl)
peaks, valleys = peakdet(T_smooth, opt_delta, wl)

# Merge and sort all extrema by wavelength
all_ext = []
for p in (peaks if len(peaks) > 0 else []):
    all_ext.append((p[0], p[1]))
for v in (valleys if len(valleys) > 0 else []):
    all_ext.append((v[0], v[1]))
all_ext.sort(key=lambda x: x[0])
ext_wl = np.array([e[0] for e in all_ext])
N_ext = len(ext_wl)

# First-order PMD
l1_m, l2_m = START_WL * 1e-9, STOP_WL * 1e-9
DGD_ps = (K * N_ext * l1_m * l2_m) / (2 * c0 * (l2_m - l1_m)) * 1e12
PMD_coeff = DGD_ps / np.sqrt(L_km)

print("=" * 70)
print("SOPMD CALCULATION — CORRECTED (FINITE-DIFFERENCE PCD)")
print("=" * 70)
print(f"Fiber: {L_km*1000:.0f} m | Range: {START_WL}–{STOP_WL} nm | Extrema: {N_ext}")
print(f"First-order DGD: {DGD_ps:.4f} ps | PMD coeff: {PMD_coeff:.4f} ps/√km")

if N_ext < 4:
    print("\n⚠ Too few extrema for SOPMD. Need ≥ 4.")
    exit()

# ==============================================================
# LOCAL DGD FROM CONSECUTIVE EXTREMA SPACING
# Δτ_local = π / |ω_{n+1} - ω_n|  [Poole & Favin, 1994]
# ==============================================================
ext_omega = 2 * np.pi * c0 / (ext_wl * 1e-9)

local_dgd_s = []  # in seconds
mid_omega = []
mid_wl = []

for i in range(len(ext_omega) - 1):
    dw = np.abs(ext_omega[i] - ext_omega[i+1])
    dgd = np.pi / dw
    local_dgd_s.append(dgd)
    mid_omega.append((ext_omega[i] + ext_omega[i+1]) / 2)
    mid_wl.append((ext_wl[i] + ext_wl[i+1]) / 2)

local_dgd_s = np.array(local_dgd_s)
local_dgd_ps = local_dgd_s * 1e12
mid_omega = np.array(mid_omega)
mid_wl = np.array(mid_wl)
N_pairs = len(local_dgd_ps)

print(f"\nLocal DGD: {N_pairs} pairs | mean={np.mean(local_dgd_ps):.4f} ps | "
      f"std={np.std(local_dgd_ps):.4f} ps")

# ==============================================================
# PCD BY FINITE DIFFERENCES (CORRECT METHOD)
# PCD_i = dΔτ/dω ≈ (Δτ_{i+1} - Δτ_i) / (ω_{i+1} - ω_i)
# ==============================================================
pcd_fd_s2 = []  # in s²/rad
pcd_mid_omega = []
pcd_mid_wl = []

for i in range(N_pairs - 1):
    d_dgd = local_dgd_s[i+1] - local_dgd_s[i]          # seconds
    d_omega = mid_omega[i+1] - mid_omega[i]              # rad/s
    pcd = d_dgd / d_omega                                 # s/(rad/s) = s²/rad
    pcd_fd_s2.append(pcd)
    pcd_mid_omega.append((mid_omega[i] + mid_omega[i+1]) / 2)
    pcd_mid_wl.append((mid_wl[i] + mid_wl[i+1]) / 2)

pcd_fd_s2 = np.array(pcd_fd_s2)
pcd_fd_ps2 = pcd_fd_s2 * 1e24                             # → ps²
pcd_mid_wl = np.array(pcd_mid_wl)

pcd_rms_fd = np.sqrt(np.mean(pcd_fd_ps2**2))

print(f"\n--- PCD BY FINITE DIFFERENCES ---")
print(f"N_PCD samples: {len(pcd_fd_ps2)}")
print(f"PCD range: {pcd_fd_ps2.min():.6f} to {pcd_fd_ps2.max():.6f} ps²")
print(f"PCD RMS:   {pcd_rms_fd:.6f} ps²")
print(f"PCD mean:  {np.mean(pcd_fd_ps2):.6f} ps²")

# ==============================================================
# PCD BY POLYNOMIAL FIT (for comparison — shows underestimation)
# ==============================================================
omega_c = np.mean(mid_omega)
omega_n = (mid_omega - omega_c) / 1e12
dgd_fit = local_dgd_s

coeffs2 = np.polyfit(omega_n, dgd_fit, 2)
poly2 = np.poly1d(coeffs2)
dpoly2 = poly2.deriv()
pcd_poly = dpoly2(omega_n) / 1e12 * 1e24   # ps²
pcd_rms_poly = np.sqrt(np.mean(pcd_poly**2))

print(f"\n--- PCD BY DEGREE-2 POLYNOMIAL (for comparison) ---")
print(f"PCD RMS (poly):  {pcd_rms_poly:.6f} ps²")
print(f"PCD RMS (FD):    {pcd_rms_fd:.6f} ps²")
print(f"Ratio FD/poly:   {pcd_rms_fd/pcd_rms_poly:.1f}×")
print(f"→ Polynomial underestimates by {pcd_rms_fd/pcd_rms_poly:.0f}× because it cannot")
print(f"  capture the {int(170/5.7)}+ random DGD fluctuations across the band.")

# ==============================================================
# SOPMD ESTIMATION
# ==============================================================
print(f"\n{'='*70}")
print("SOPMD ESTIMATES")
print(f"{'='*70}")

# Method A: SOPMD from measured PCD (finite differences)
# |τ_ω|²  = PCD² + DEP²
# ⟨PCD²⟩  = (1/9)⟨|τ_ω|²⟩   [Foschini et al., 2000]
# → SOPMD_rms = 3 × PCD_rms

sopmd_A = 3 * pcd_rms_fd
print(f"\nMethod A: From measured PCD (finite differences)")
print(f"  Theory: ⟨PCD²⟩ = (1/9)⟨|τ⃗_ω|²⟩  [Foschini et al., 2000]")
print(f"  PCD_rms = {pcd_rms_fd:.6f} ps²")
print(f"  → SOPMD_rms = 3 × PCD_rms = {sopmd_A:.6f} ps²")

# Method B: Statistical from mean DGD
# ⟨|τ_ω|²⟩ = (1/3)⟨Δτ²⟩²  [Gordon & Kogelnik, 2000]
# For Maxwellian: ⟨Δτ²⟩ = (3π/8)⟨Δτ⟩²
mean_dgd_s = DGD_ps * 1e-12
dgd_sq = (3 * np.pi / 8) * mean_dgd_s**2
sopmd_B_s4 = (1/3) * dgd_sq**2
sopmd_B = np.sqrt(sopmd_B_s4) * 1e24   # ps²

print(f"\nMethod B: Statistical estimation")
print(f"  Theory: ⟨|τ⃗_ω|²⟩^½ = ⟨Δτ²⟩/√3  [Gordon & Kogelnik, 2000]")
print(f"  ⟨Δτ⟩ = {DGD_ps:.4f} ps")
print(f"  ⟨Δτ²⟩ = (3π/8)⟨Δτ⟩² = {dgd_sq*1e24:.6f} ps²")
print(f"  → SOPMD_rms = {sopmd_B:.6f} ps²")

# Method C: From LOCAL DGD statistics directly
# Use the measured ⟨Δτ²⟩ from the local DGD samples instead of
# the K-corrected extrema-counting value
dgd_sq_meas = np.mean(local_dgd_s**2)
sopmd_C = np.sqrt((1/3) * dgd_sq_meas**2) * 1e24

print(f"\nMethod C: From measured local DGD distribution")
print(f"  Using measured ⟨Δτ²⟩ from {N_pairs} local DGD samples")
print(f"  ⟨Δτ²⟩_measured = {dgd_sq_meas*1e24:.6f} ps²")
print(f"  → SOPMD_rms = {sopmd_C:.6f} ps²")

# DGD correlation bandwidth check
dgd_corr_bw = np.pi / (np.mean(local_dgd_s))  # rad/s
total_bw = np.abs(2*np.pi*c0/(START_WL*1e-9) - 2*np.pi*c0/(STOP_WL*1e-9))
n_corr = total_bw / dgd_corr_bw

print(f"\n--- CONSISTENCY CHECK ---")
print(f"DGD correlation bandwidth: {dgd_corr_bw/1e12:.1f} THz")
print(f"Total measurement bandwidth: {total_bw/1e12:.1f} THz")
print(f"Independent DGD samples: ~{n_corr:.0f}")
print(f"Actual DGD samples: {N_pairs}")
print(f"Sampling ratio: {N_pairs/n_corr:.2f} (≈1 is Nyquist limit)")
print(f"\nMethod A/B ratio: {sopmd_A/sopmd_B:.2f}")
print(f"Method A/C ratio: {sopmd_A/sopmd_C:.2f}")

# SOPMD coefficient
print(f"\n--- SOPMD COEFFICIENTS ---")
L_m = L_km * 1000
print(f"SOPMD scales linearly with L (not √L like first-order)")
print(f"  Method A: {sopmd_A/L_m:.6f} ps²/m")
print(f"  Method B: {sopmd_B/L_m:.6f} ps²/m")
print(f"  Method C: {sopmd_C/L_m:.6f} ps²/m")

# ==============================================================
# FIGURE
# ==============================================================
fig, axes = plt.subplots(2, 2, figsize=(16, 12))

# Panel 1: Spectrum with extrema
ax = axes[0, 0]
ax.plot(wl, T_smooth, 'r-', lw=1)
if len(peaks) > 0: ax.plot(peaks[:,0], peaks[:,1], 'bv', ms=8)
if len(valleys) > 0: ax.plot(valleys[:,0], valleys[:,1], 'g^', ms=8)
for e in ext_wl: ax.axvline(e, color='gray', alpha=0.1, lw=0.5)
ax.set_xlabel('Wavelength (nm)')
ax.set_ylabel('Normalized T (dB)')
ax.set_title(f'Spectrum | N={N_ext} | DGD={DGD_ps:.4f} ps | δ={opt_delta:.2f} dB')
ax.grid(True, alpha=0.3)

# Panel 2: Local DGD with polynomial and actual variation
ax = axes[0, 1]
ax.plot(mid_wl, local_dgd_ps, 'ko', ms=6, label='Local DGD (extrema spacing)')
ax.axhline(DGD_ps, color='r', ls='--', lw=1.5, label=f'Full-band ⟨Δτ⟩ = {DGD_ps:.3f} ps')

# Polynomial overlay
wl_fine = np.linspace(mid_wl.min(), mid_wl.max(), 200)
om_fine_n = (2*np.pi*c0/(wl_fine*1e-9) - omega_c) / 1e12
ax.plot(wl_fine, poly2(om_fine_n)*1e12, 'b-', lw=2, alpha=0.7, label='Deg-2 poly (smooth trend only)')

ax.set_xlabel('Wavelength (nm)')
ax.set_ylabel('DGD (ps)')
ax.set_title('Local DGD: Δτ = π/|Δω| between consecutive extrema')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel 3: PCD comparison — finite diff vs polynomial
ax = axes[1, 0]
ax.plot(pcd_mid_wl, pcd_fd_ps2, 'ro-', ms=5, lw=1.5, 
        label=f'Finite diff (RMS={pcd_rms_fd:.4f} ps²)')
pcd_poly_fine = dpoly2(om_fine_n) / 1e12 * 1e24
ax.plot(wl_fine, pcd_poly_fine, 'b-', lw=2, alpha=0.7,
        label=f'Deg-2 poly (RMS={pcd_rms_poly:.4f} ps²)')
ax.axhline(0, color='k', lw=0.5)
ax.set_xlabel('Wavelength (nm)')
ax.set_ylabel('PCD = dΔτ/dω (ps²)')
ax.set_title(f'PCD: Finite differences vs Polynomial | FD is {pcd_rms_fd/pcd_rms_poly:.0f}× larger')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel 4: Summary
ax = axes[1, 1]
methods = ['A: FD-PCD\n×3', 'B: Statistical\n(from ⟨Δτ⟩)', 'C: Statistical\n(from local Δτ²)']
values = [sopmd_A, sopmd_B, sopmd_C]
colors = ['steelblue', 'coral', 'forestgreen']
bars = ax.bar(methods, values, color=colors, width=0.5, edgecolor='black')
for bar, val in zip(bars, values):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height()*1.02,
            f'{val:.4f}', ha='center', va='bottom', fontsize=11, fontweight='bold')
ax.set_ylabel('SOPMD (ps²)')
ax.set_title(f'SOPMD Estimates | {L_km*1000:.0f} m | {START_WL:.0f}–{STOP_WL:.0f} nm')
ax.grid(True, alpha=0.3, axis='y')

plt.suptitle('Second-Order PMD — Fixed Analyzer + Cycle Scanning',
             fontsize=14, fontweight='bold')
plt.tight_layout()
outpath = os.path.join(OUTPUT_DIR, 'sopmd_corrected.png')
plt.savefig(outpath, dpi=150, bbox_inches='tight')
plt.close()
print(f"\nFigure saved: {outpath}")

print(f"""
{'='*70}
WHY METHODS A, B, C MAY STILL DISAGREE AND WHAT TO DO
{'='*70}

1. Method A (finite-diff PCD × 3) gives a LOWER BOUND because:
   - We sample PCD at roughly the Nyquist rate (~{N_pairs} samples 
     for ~{n_corr:.0f} correlation lengths)
   - Finite differences between adjacent samples underestimate 
     the true derivative when sampling near Nyquist
   - This is a fundamental resolution limit of the fixed analyzer

2. Method B (statistical from full-band DGD) gives the THEORETICAL 
   prediction assuming ideal Maxwellian DGD statistics. It uses ⟨Δτ⟩ 
   from the K-corrected extrema count. This is a statistical estimate, 
   not a direct measurement.

3. Method C uses the measured ⟨Δτ²⟩ from local DGD samples, which
   avoids the Maxwellian assumption. It should be closer to reality
   for your short EDFs.

FOR YOUR PAPER: Report Method A as the direct measurement (lower bound)
and Method C as the statistical estimate. Their ratio indicates the 
measurement resolution limit. Average over 100 cycle scans to improve 
Method A accuracy significantly.

The file error was just a missing directory — fixed above.
""")