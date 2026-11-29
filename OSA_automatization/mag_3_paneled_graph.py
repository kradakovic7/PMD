#!/usr/bin/env python3
"""
============================================================================
PMD Fringe Analysis Batch Processor  (thesis figures, Slovenian)
============================================================================
Produces per measurement file:
  1. *_FRINGE.pdf      single-panel fringe spectrum
  2. *_threshold.pdf   threshold-selection (plateau) figure
  3. *_pipeline.pdf    THREE-PANEL pipeline overview  <- thesis figure
     (+ *_pipeline.png preview)
  SUMMARY.csv          results table

All labels in Slovenian, white background, decimal-comma axes.
For the thesis: run this, pick one representative cycle of the 30 m
sample, and rename its *_pipeline.pdf to Slike/pipeline_overview.pdf.
============================================================================
"""
import csv
import sys
import os
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from scipy.signal import savgol_filter

# ─────────────────────────────────────────────────────────────────────────
# WHITE-BACKGROUND, BLACK-TEXT STYLE  (overrides any ambient dark style)
# ─────────────────────────────────────────────────────────────────────────
plt.style.use("default")
matplotlib.rcParams.update({
    'font.size': 10,
    'font.family': 'sans-serif',
    'axes.labelsize': 11,
    'axes.titlesize': 12,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 9,
    'figure.titlesize': 13,
    'lines.linewidth': 1.2,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.7,
    'ytick.major.width': 0.7,
    'figure.facecolor': 'white',
    'axes.facecolor': 'white',
    'savefig.facecolor': 'white',
    'text.color': 'black',
    'axes.labelcolor': 'black',
    'axes.edgecolor': 'black',
    'xtick.color': 'black',
    'ytick.color': 'black',
})

# Slovenian decimal-comma tick formatter (integers pass through unchanged)
def _sl_comma(x, pos):
    return f"{x:g}".replace(".", ",")
SL = FuncFormatter(_sl_comma)

def _fmt(v, nd=3):
    """Format a number with a Slovenian decimal comma, for titles/captions."""
    return f"{v:.{nd}f}".replace(".", ",")

# ─────────────────────────────────────────────────────────────────────────
# MEASUREMENT CONFIGURATION
# ─────────────────────────────────────────────────────────────────────────
MEASUREMENT_FOLDER = r'PMD_Spectra_30m'
REFERENCE_FILE     = r'PMD_Spectra_30m_reference/1.csv'
OUTPUT_FOLDER      = r'MAG_3_paneled'

fiber_length_km    = 0.03
START_WAVELENGTH   = 1240.0
STOP_WAVELENGTH    = 1395.0

# ─────────────────────────────────────────────────────────────────────────
# PROCESSING PARAMETERS
# ─────────────────────────────────────────────────────────────────────────
ENABLE_SMOOTHING = True
SMOOTH_WINDOW = 21
SMOOTH_POLY = 3

scan_min = 0.1
scan_max = 3.0
scan_steps = 200
MIN_STABILITY_WIDTH_DB = 0.3

# ─────────────────────────────────────────────────────────────────────────
# PHYSICAL CONSTANTS
# ─────────────────────────────────────────────────────────────────────────
c0 = 299_792_458
K  = 0.82

# ----------------------
# Helper Functions
# ----------------------
def load_csv_trace(filepath):
    data = []
    try:
        with open(filepath, 'r', newline='') as f:
            sample = f.read(1024)
            f.seek(0)
            try:
                dialect = csv.Sniffer().sniff(sample)
            except csv.Error:
                dialect = csv.excel
            reader = csv.reader(f, dialect)
            for row in reader:
                try:
                    data.append([float(row[0]), float(row[1])])
                except (ValueError, IndexError):
                    continue
    except Exception:
        return None
    arr = np.array(data)
    if len(arr) == 0:
        return None
    return arr[arr[:, 0].argsort()]

def peakdet(v, delta, x=None):
    """Billauer algorithm with correct position tracking."""
    if x is None:
        x = np.arange(len(v))
    v = np.asarray(v); x = np.asarray(x)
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
                mn = this; mnpos = x[i]
                lookformax = False
        else:
            if this > mn + delta:
                mintab.append((mnpos, mn))
                mx = this; mxpos = x[i]
                lookformax = True
    return np.array(maxtab), np.array(mintab)

def find_optimal_delta(y_val, x_val):
    deltas = np.linspace(scan_min, scan_max, scan_steps)
    step_size = deltas[1] - deltas[0]
    min_steps = int(MIN_STABILITY_WIDTH_DB / step_size)
    counts = []
    for d in deltas:
        p, v = peakdet(y_val, d, x_val)
        counts.append(len(p) + len(v))
    counts = np.array(counts)
    valid_plateaus = []
    curr_start = 0
    for i in range(1, len(counts) + 1):
        if i == len(counts) or counts[i] != counts[curr_start]:
            run_len = i - curr_start
            if run_len >= min_steps:
                mid_idx = curr_start + run_len // 2
                valid_plateaus.append({'count': counts[curr_start],
                                       'delta': deltas[mid_idx]})
            curr_start = i
    if not valid_plateaus:
        return deltas[len(deltas)//2], deltas, counts
    return valid_plateaus[0]['delta'], deltas, counts

# ----------------------
# Figure Production Functions
# ----------------------
def make_publication_fringe_figure(wl, diff_smooth, peaks, valleys, N_ext, dgd_ps,
                                   band_name, output_path):
    """Single-panel fringe spectrum (Slovenian)."""
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.plot(wl, diff_smooth, color='#1f77b4', linewidth=1.8,
            label='Diferenčni spekter', zorder=2)
    if len(peaks) > 0:
        ax.scatter(peaks[:, 0], peaks[:, 1], s=60, marker='o',
                   edgecolors='#d62728', linewidths=1.5,
                   facecolors='none', label='Maksimumi', zorder=4)
    if len(valleys) > 0:
        ax.scatter(valleys[:, 0], valleys[:, 1], s=70, marker='s',
                   edgecolors='#2ca02c', linewidths=1.5,
                   facecolors='none', label='Minimumi', zorder=4)
    ax.set_xlabel('Valovna dolžina (nm)', fontsize=11)
    ax.set_ylabel('Prenos (dB)', fontsize=11)
    ax.grid(True, alpha=0.25, linestyle='--', linewidth=0.5)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(SL); ax.yaxis.set_major_formatter(SL)
    ax.legend(loc='upper right', framealpha=0.98, edgecolor='black', fancybox=False)
    textstr = (f'$N_{{\\mathrm{{ext}}}}$ = {N_ext}\n'
               f'$\\Delta\\tau_{{\\mathrm{{PMD}}}}$ = {_fmt(dgd_ps)} ps')
    ax.text(0.02, 0.97, textstr, transform=ax.transAxes, fontsize=10,
            verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', format='pdf')
    plt.savefig(output_path.replace('.pdf', '.png'), dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"    → {os.path.basename(output_path)}")

def make_threshold_methodology_figure(deltas, counts, optimal_delta, N_ext, output_path):
    """Plateau threshold-selection figure (Slovenian)."""
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(deltas, counts, color='#1f77b4', linewidth=2.0, label='Število ekstremov')
    ax.axhline(y=N_ext, color='gray', linestyle=':', linewidth=1, alpha=0.5)
    ax.plot(optimal_delta, N_ext, marker='o', color='#d62728', markersize=10,
            linestyle='none', label=f'Izbrani prag: {_fmt(optimal_delta, 2)} dB', zorder=5)
    ax.axvspan(optimal_delta - MIN_STABILITY_WIDTH_DB/2,
               optimal_delta + MIN_STABILITY_WIDTH_DB/2,
               color='#2ca02c', alpha=0.15, label='Stabilni plato')
    ax.set_xlabel('Prag (dB)', fontsize=11)
    ax.set_ylabel('Število ekstremov', fontsize=11)
    ax.grid(True, alpha=0.25, linestyle='--', linewidth=0.5)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_formatter(SL); ax.yaxis.set_major_formatter(SL)
    ax.legend(loc='best', framealpha=0.98, edgecolor='black', fancybox=False)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', format='pdf')
    plt.close(fig)
    print(f"    → {os.path.basename(output_path)}")

def make_pipeline_figure(wl, int_ref_masked, int_meas_masked, diff_smooth,
                         peaks, valleys, N_ext, dgd_ps, deltas, counts,
                         optimal_delta, pmd_coeff, output_path):
    """
    THREE-PANEL PIPELINE OVERVIEW  (thesis figure, Slovenian).
    (a) input spectra  (b) extrema detection  (c) threshold plateau.
    """
    fig = plt.figure(figsize=(9.5, 9.0))
    gs = fig.add_gridspec(3, 1, hspace=0.55)

    # Panel (a): input spectra
    ax1 = fig.add_subplot(gs[0])
    ax1.plot(wl, int_ref_masked, 'g--', linewidth=1.3, label='Referenca', alpha=0.8)
    ax1.plot(wl, int_meas_masked, color='#1f77b4', linewidth=1.3,
             label='Meritev', alpha=0.9)
    ax1.set_xlabel('Valovna dolžina (nm)', fontsize=10)
    ax1.set_ylabel('Optična moč $P$ (dBm)', fontsize=10)
    ax1.set_title('(a) Vhodna spektra', fontsize=11, fontweight='bold')
    ax1.legend(loc='best', framealpha=0.95)
    ax1.grid(True, alpha=0.25, linestyle=':')
    ax1.set_xlim(np.min(wl), np.max(wl))

    # Panel (b): extrema detection
    ax2 = fig.add_subplot(gs[1])
    ax2.plot(wl, diff_smooth, color='#1f77b4', linewidth=1.3, label='Diferenčni spekter')
    if len(peaks) > 0:
        ax2.scatter(peaks[:, 0], peaks[:, 1], s=50, marker='o',
                    edgecolors='#d62728', linewidths=1.2,
                    facecolors='none', label='Maksimumi')
    if len(valleys) > 0:
        ax2.scatter(valleys[:, 0], valleys[:, 1], s=50, marker='s',
                    edgecolors='#2ca02c', linewidths=1.2,
                    facecolors='none', label='Minimumi')
    ax2.set_xlabel('Valovna dolžina (nm)', fontsize=10)
    ax2.set_ylabel('Prenos (dB)', fontsize=10)
    ax2.set_title(f'(b) Zaznavanje ekstremov: '
                  f'$N_{{\\mathrm{{ext}}}}$ = {N_ext}, '
                  f'$\\Delta\\tau_{{\\mathrm{{PMD}}}}$ = {_fmt(dgd_ps)} ps, '
                  f'$D_{{\\mathrm{{PMD}}}}$ = {_fmt(pmd_coeff, 2)} ps/$\\sqrt{{\\mathrm{{km}}}}$',
                  fontsize=11, fontweight='bold')
    ax2.legend(loc='best', framealpha=0.95)
    ax2.grid(True, alpha=0.25, linestyle=':')
    ax2.set_xlim(np.min(wl), np.max(wl))

    # Panel (c): threshold plateau
    ax3 = fig.add_subplot(gs[2])
    ax3.plot(deltas, counts, color='#1f77b4', linewidth=1.8)
    ax3.plot(optimal_delta, N_ext, 'o', color='#d62728', markersize=9, zorder=5)
    ax3.axvspan(optimal_delta - MIN_STABILITY_WIDTH_DB/2,
                optimal_delta + MIN_STABILITY_WIDTH_DB/2,
                color='#2ca02c', alpha=0.15)
    ax3.set_xlabel('Prag $\\delta$ (dB)', fontsize=10)
    ax3.set_ylabel('Število ekstremov', fontsize=10)
    ax3.set_title(f'(c) Izbira praga: izbran {_fmt(optimal_delta, 2)} dB',
                  fontsize=11, fontweight='bold')
    ax3.grid(True, alpha=0.25, linestyle=':')

    for ax in (ax1, ax2, ax3):
        ax.xaxis.set_major_formatter(SL)
        ax.yaxis.set_major_formatter(SL)

    plt.savefig(output_path, dpi=300, bbox_inches='tight', format='pdf')
    plt.savefig(output_path.replace('.pdf', '.png'), dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"    → {os.path.basename(output_path)} (+ PNG)")

# ─────────────────────────────────────────────────────────────────────────
# BATCH PROCESSING
# ─────────────────────────────────────────────────────────────────────────
def main():
    if not os.path.exists(OUTPUT_FOLDER):
        os.makedirs(OUTPUT_FOLDER)

    print("\n" + "=" * 70)
    print("  PMD Publication Figure Generator")
    print("=" * 70)

    ref_data = load_csv_trace(REFERENCE_FILE)
    if ref_data is None:
        sys.exit(f"ERROR: Cannot load reference file: {REFERENCE_FILE}")
    wl_ref = ref_data[:, 0]
    int_ref = ref_data[:, 1]

    file_list = sorted(glob.glob(os.path.join(MEASUREMENT_FOLDER, "*.csv")))
    results_table = []
    processed_count = 0

    print(f"\nReference: {REFERENCE_FILE}")
    print(f"Folder: {MEASUREMENT_FOLDER}")
    print(f"Output: {OUTPUT_FOLDER}/")
    print(f"Range: {START_WAVELENGTH}-{STOP_WAVELENGTH} nm")
    print(f"Fiber: {fiber_length_km*1000:.0f} m, K = {K}\n")

    for meas_path in file_list:
        filename = os.path.basename(meas_path)
        if os.path.abspath(meas_path) == os.path.abspath(REFERENCE_FILE):
            continue
        processed_count += 1
        print(f"[{processed_count:3d}] {filename:40s} ", end="", flush=True)

        meas_data = load_csv_trace(meas_path)
        if meas_data is None:
            print("(load error)")
            continue

        wl_meas = meas_data[:, 0]
        int_meas = meas_data[:, 1]
        int_ref_interp = np.interp(wl_meas, wl_ref, int_ref)
        diff = int_meas - int_ref_interp

        mask = (wl_meas >= START_WAVELENGTH) & (wl_meas <= STOP_WAVELENGTH)
        wl = wl_meas[mask]
        diff = diff[mask]
        int_meas_masked = int_meas[mask]
        int_ref_masked = int_ref_interp[mask]
        if len(wl) == 0:
            print("(no data in range)")
            continue

        if ENABLE_SMOOTHING and len(diff) > SMOOTH_WINDOW:
            diff_smooth = savgol_filter(diff, SMOOTH_WINDOW, SMOOTH_POLY)
        else:
            diff_smooth = diff

        optimal_delta, deltas_checked, counts_found = find_optimal_delta(diff_smooth, wl)
        peaks, valleys = peakdet(diff_smooth, optimal_delta, x=wl)
        N_ext = len(peaks) + len(valleys)

        l1, l2 = np.min(wl) * 1e-9, np.max(wl) * 1e-9
        dgd_ps = (K * N_ext * l1 * l2) / (2 * c0 * (l2 - l1)) * 1e12
        pmd_coeff = dgd_ps / np.sqrt(fiber_length_km)

        results_table.append([filename, N_ext, f"{dgd_ps:.4f}",
                              f"{pmd_coeff:.4f}", f"{optimal_delta:.2f}"])
        band_name = "O-Band" if START_WAVELENGTH < 1400 else "L-Band"
        base_name = os.path.splitext(filename)[0]

        print()
        make_publication_fringe_figure(
            wl, diff_smooth, peaks, valleys, N_ext, dgd_ps, band_name,
            os.path.join(OUTPUT_FOLDER, f"{base_name}_FRINGE.pdf"))
        make_threshold_methodology_figure(
            deltas_checked, counts_found, optimal_delta, N_ext,
            os.path.join(OUTPUT_FOLDER, f"{base_name}_threshold.pdf"))
        make_pipeline_figure(
            wl, int_ref_masked, int_meas_masked, diff_smooth, peaks, valleys,
            N_ext, dgd_ps, deltas_checked, counts_found, optimal_delta, pmd_coeff,
            os.path.join(OUTPUT_FOLDER, f"{base_name}_pipeline.pdf"))

    summary_path = os.path.join(OUTPUT_FOLDER, "SUMMARY.csv")
    with open(summary_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(["Filename", "N_ext", "DGD_ps", "PMD_Coeff_ps_sqrt_km", "Threshold_dB"])
        writer.writerows(results_table)

    print("\n" + "=" * 70)
    print(f"Done: {processed_count} files. Summary: {summary_path}")
    print("  *_pipeline.pdf  -> thesis figure (rename one to Slike/pipeline_overview.pdf)")
    print("=" * 70 + "\n")

if __name__ == "__main__":
    main()