#!/usr/bin/env python3
"""
make_fig_pcd_ensemble.py
========================
Ensemble PCD-extraction figure for ONE configuration (e.g. 30 m, O-band).

For each of the ~100 cycle files it computes local DGD from extrema spacing
(eq. fa-lokalni-dgd), then averages local DGD across cycles in fixed
wavelength bins. The faint grey cloud is the per-pair scatter of all cycles;
the dark points are the ensemble mean per bin (error bars = standard error
of the mean across cycles); the red line is a single linear fit, whose slope
is the signed mean d(Delta tau)/d(omega) used for cross-band extrapolation.

Input: a folder of per-cycle CSV files in the OSA export format
(semicolon-separated, header row, columns:
 Wavelength ; Intensity_Meas ; Intensity_Ref ; Difference_dB).

Slovenian labels, white background, decimal-comma axes.
"""
import csv, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from scipy.signal import savgol_filter

# ---- CONFIG ----
DATA_GLOB   = "DIFF_results_final/PMD_Differences_30m/*.csv"    # folder of 100 cycle files for this configuration
OUT_PDF     = "pcd_ensemble_slope_false.pdf"
START_WL    = 1240.0                # nm
STOP_WL     = 1395.0               # nm
SMOOTH_WIN  = 21
SMOOTH_POLY = 3
SCAN_MIN, SCAN_MAX, SCAN_STEPS = 0.1, 3.0, 200
W_STAB_DB   = 0.3
N_BINS      = 12                   # wavelength bins for ensemble averaging
EDGE_TRIM   = 3.0                  # nm trimmed at each end before local-DGD (edge fringes unreliable)
SHOW_SLOPE  = False                 # annotate the fitted signed slope d(dtau)/d(omega)
c0          = 299_792_458.0

plt.style.use("default")
matplotlib.rcParams.update({
    'font.size': 10, 'font.family': 'sans-serif', 'axes.labelsize': 11,
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'text.color': 'black',
    'axes.labelcolor': 'black', 'axes.edgecolor': 'black',
    'xtick.color': 'black', 'ytick.color': 'black',
})
SL = FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ","))

def load_diff(path):
    """OSA export: semicolon-separated, header row, Difference_dB is last column."""
    wl, d = [], []
    with open(path) as f:
        sample = f.readline(); f.seek(0)
        delim = ';' if ';' in sample else ','
        reader = csv.reader(f, delimiter=delim)
        first = next(reader, None)
        try:                       # keep first row if it is already data
            float(first[0]); rows = [first]
        except (ValueError, TypeError, IndexError):
            rows = []              # otherwise it was a header
        rows.extend(reader)
    for row in rows:
        try:
            wl.append(float(row[0])); d.append(float(row[-1]))
        except (ValueError, IndexError):
            continue
    a = np.array([wl, d]).T
    return a[a[:, 0].argsort()]

def peakdet(v, delta, x):
    v = np.asarray(v); x = np.asarray(x)
    maxt, mint = [], []
    mn, mx = np.inf, -np.inf; mnp, mxp = np.nan, np.nan
    look = True
    for i in range(len(v)):
        t = v[i]
        if t > mx: mx, mxp = t, x[i]
        if t < mn: mn, mnp = t, x[i]
        if look:
            if t < mx - delta:
                maxt.append(mxp); mn, mnp = t, x[i]; look = False
        else:
            if t > mn + delta:
                mint.append(mnp); mx, mxp = t, x[i]; look = True
    return np.array(maxt), np.array(mint)

def optimal_delta(y, x):
    ds = np.linspace(SCAN_MIN, SCAN_MAX, SCAN_STEPS)
    msteps = int(W_STAB_DB / (ds[1] - ds[0]))
    counts = np.array([len(peakdet(y, d, x)[0]) + len(peakdet(y, d, x)[1]) for d in ds])
    s = 0
    for i in range(1, len(counts) + 1):
        if i == len(counts) or counts[i] != counts[s]:
            if i - s >= msteps:
                return ds[s + (i - s) // 2]
            s = i
    return ds[len(ds) // 2]

def local_dgd(diff_arr):
    """Return (mid_wl[nm], mid_omega[rad/s], dtau_lok[ps]) for one cycle."""
    m = (diff_arr[:, 0] >= START_WL) & (diff_arr[:, 0] <= STOP_WL)
    wl, d = diff_arr[m, 0], diff_arr[m, 1]
    if len(d) <= SMOOTH_WIN:
        return None
    ds = savgol_filter(d, SMOOTH_WIN, SMOOTH_POLY)
    delta = optimal_delta(ds, wl)
    mx, mn = peakdet(ds, delta, wl)
    ext = np.sort(np.concatenate([mx, mn]))
    ext = ext[(ext >= START_WL + EDGE_TRIM) & (ext <= STOP_WL - EDGE_TRIM)]
    if len(ext) < 2:
        return None
    omega = 2 * np.pi * c0 / (ext * 1e-9)
    mid_w = 0.5 * (omega[:-1] + omega[1:])
    mid_l = 0.5 * (ext[:-1] + ext[1:])
    dtau = np.pi / np.abs(np.diff(omega)) * 1e12      # ps
    return mid_l, mid_w, dtau

# ---- process all cycles ----
files = sorted(glob.glob(DATA_GLOB))
if not files:
    raise SystemExit(f"No files matched DATA_GLOB = {DATA_GLOB!r}")

edges   = np.linspace(START_WL, STOP_WL, N_BINS + 1)
centers = 0.5 * (edges[:-1] + edges[1:])
cent_w  = 2 * np.pi * c0 / (centers * 1e-9)
per_cycle_bin = [[] for _ in range(N_BINS)]           # per-bin list of per-cycle means
raw_wl, raw_dgd = [], []
n_used = 0

for fpath in files:
    res = local_dgd(load_diff(fpath))
    if res is None:
        continue
    mid_l, mid_w, dtau = res
    raw_wl.extend(mid_l); raw_dgd.extend(dtau)
    idx = np.clip(np.digitize(mid_l, edges) - 1, 0, N_BINS - 1)
    for b in range(N_BINS):
        vals = dtau[idx == b]
        if len(vals):
            per_cycle_bin[b].append(vals.mean())      # one value per cycle per bin
    n_used += 1

ens_mean = np.array([np.mean(v) if v else np.nan for v in per_cycle_bin])
ens_sem  = np.array([np.std(v, ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan
                     for v in per_cycle_bin])

# single linear fit through ensemble bin means (in omega) -> signed mean slope
ok = ~np.isnan(ens_mean)
p = np.polyfit(cent_w[ok], ens_mean[ok], 1)
slope_ps2 = p[0] * 1e12                                # ps/(rad/s) -> ps^2

# ---- plot ----
fig, ax = plt.subplots(figsize=(7.2, 4.6))
ax.scatter(raw_wl, raw_dgd, s=10, color='#9ecae1', alpha=0.35, zorder=1,
           label='posamezni cikli')
ax.errorbar(centers[ok], ens_mean[ok], yerr=ens_sem[ok], fmt='o', ms=6,
            color='#08519c', ecolor='#08519c', capsize=3, zorder=3,
            label='ansambelsko povprečje')
xx = np.linspace(START_WL, STOP_WL, 100)
ww = 2 * np.pi * c0 / (xx * 1e-9)
ax.plot(xx, np.polyval(p, ww), color='#d62728', lw=2, zorder=4,
        label=(rf'naklon $d\Delta\tau/d\omega \approx {slope_ps2:.2e}$ ps$^2$'
               if SHOW_SLOPE else 'linearni naklon'))

ax.set_xlabel('Valovna dolžina (nm)')
ax.set_ylabel(r'$\Delta\tau_\mathrm{lok}$ (ps)')
ax.set_xlim(START_WL, STOP_WL)
# robust y-limits from the ensemble means (ignore stray edge pairs in the raw cloud)
ylo = np.nanmin(ens_mean) - 0.12
yhi = np.nanmax(ens_mean) + 0.12
ax.set_ylim(max(0, ylo), yhi)
ax.grid(True, alpha=0.25, ls='--', lw=0.5)
ax.set_axisbelow(True)
ax.xaxis.set_major_formatter(SL); ax.yaxis.set_major_formatter(SL)
ax.legend(loc='best', framealpha=0.95, edgecolor='black', fancybox=False)
fig.tight_layout()
fig.savefig(OUT_PDF, dpi=300, bbox_inches='tight')
fig.savefig(OUT_PDF.replace('.pdf', '.png'), dpi=200, bbox_inches='tight')
print(f"cycles used: {n_used}/{len(files)} | bins filled: {ok.sum()}/{N_BINS}")
print(f"signed mean slope d(dtau)/d(omega) = {slope_ps2:.3e} ps^2")
print(f"saved {OUT_PDF}")