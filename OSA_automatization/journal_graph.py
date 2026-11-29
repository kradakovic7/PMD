#!/usr/bin/env python3
"""
============================================================================
Publication-Quality PMD Fringe Analysis Batch Processor
============================================================================

Generates journal-ready figures from PMD measurement data suitable for
optical fiber papers. Produces:

  1. *_FRINGE.pdf     ← USE THIS IN YOUR PAPER (Section 3 or 5)
  2. *_threshold.pdf  ← Optional methodology figure
  3. *_diagnostic.png ← Internal quality control (all panels)
  4. SUMMARY.csv      ← Measurement results table

This script replaces the three-panel diagnostics with separate, publication-
quality output files. The main fringe figure is optimized for single-column
or double-column insertion into LaTeX documents.

============================================================================
USAGE IN LATEX:

\begin{figure}
    \centering
    \includegraphics[width=0.95\textwidth]{30m_sample_FRINGE.pdf}
    \caption{Fixed-analyser fringe spectrum for 30 m EDF in O-Band.
             Red circles mark maxima, green squares mark minima. 
             The extrema count $N_\\mathrm{ext} = 36$ corresponds to
             $\\Delta\\tau_\\mathrm{PMD} = 0.538$ ps.}
    \label{fig:pmd-fringe-30m}
\end{figure}

============================================================================
"""
import csv
import sys
import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
from scipy.signal import savgol_filter

# ─────────────────────────────────────────────────────────────────────────
# PUBLICATION-QUALITY MATPLOTLIB SETTINGS
# ─────────────────────────────────────────────────────────────────────────
matplotlib.rcParams['font.size'] = 10
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['axes.labelsize'] = 11
matplotlib.rcParams['axes.titlesize'] = 12
matplotlib.rcParams['xtick.labelsize'] = 10
matplotlib.rcParams['ytick.labelsize'] = 10
matplotlib.rcParams['legend.fontsize'] = 10
matplotlib.rcParams['figure.titlesize'] = 13
matplotlib.rcParams['lines.linewidth'] = 1.2
matplotlib.rcParams['axes.linewidth'] = 0.8
matplotlib.rcParams['xtick.major.width'] = 0.7
matplotlib.rcParams['ytick.major.width'] = 0.7
matplotlib.rcParams['axes.edgecolor'] = 'black'

# ─────────────────────────────────────────────────────────────────────────
# MEASUREMENT CONFIGURATION
# ─────────────────────────────────────────────────────────────────────────
MEASUREMENT_FOLDER = r'PMD_Spectra_30m'      # Folder with *.csv measurement files
REFERENCE_FILE     = r'PMD_Spectra_30m_reference/1.csv'  # Reference spectrum
OUTPUT_FOLDER      = r'MAG_3_paneled'  # Where to save figures

fiber_length_km    = 0.03    # In km! (e.g., 30 m = 0.03 km)
START_WAVELENGTH   = 1240.0  # Measurement window start (nm)
STOP_WAVELENGTH    = 1395.0  # Measurement window end (nm)

# ─────────────────────────────────────────────────────────────────────────
# PROCESSING PARAMETERS
# ─────────────────────────────────────────────────────────────────────────
ENABLE_SMOOTHING = True       # Apply Savitzky-Golay smoothing
SMOOTH_WINDOW = 21            # Must be odd; use 11–15 for typical data
SMOOTH_POLY = 3               # Polynomial order (2–3 recommended)

# Automatic threshold selection
scan_min = 0.1                # Threshold range to scan (dB)
scan_max = 3.0
scan_steps = 200              # Resolution of scan
MIN_STABILITY_WIDTH_DB = 0.3  # Minimum plateau width for valid threshold (dB)

# ─────────────────────────────────────────────────────────────────────────
# PHYSICAL CONSTANTS
# ─────────────────────────────────────────────────────────────────────────
c0 = 299_792_458              # Speed of light (m/s)
K  = 0.82                     # Coupling factor (ITU-T G.650.2)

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
    if len(arr) == 0: return None
    return arr[arr[:, 0].argsort()]

def peakdet(v, delta, x=None):
    """Billauer algorithm with correct position tracking."""
    if x is None: x = np.arange(len(v))
    v = np.asarray(v); x = np.asarray(x)
    
    maxtab, mintab = [], []
    mn, mx = np.inf, -np.inf
    mnpos, mxpos = np.nan, np.nan
    
    lookformax = True

    for i in range(len(v)):
        this = v[i]
        if this > mx: 
            mx = this
            mxpos = x[i]
        if this < mn: 
            mn = this
            mnpos = x[i]
            
        if lookformax:
            if this < mx - delta:
                maxtab.append((mxpos, mx)) 
                mn = this
                mnpos = x[i]
                lookformax = False
        else:
            if this > mn + delta:
                mintab.append((mnpos, mn))
                mx = this
                mxpos = x[i]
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
                valid_plateaus.append({
                    'count': counts[curr_start],
                    'delta': deltas[mid_idx]
                })
            curr_start = i
            
    if not valid_plateaus:
        return deltas[len(deltas)//2], deltas, counts
    
    return valid_plateaus[0]['delta'], deltas, counts

# ----------------------
# Figure Production Functions
# ----------------------

def make_publication_fringe_figure(wl, diff_smooth, peaks, valleys, N_ext, dgd_ps, 
                                   band_name, output_path):
    """
    === PRIMARY JOURNAL FIGURE ===
    
    Creates a publication-quality fringe counting figure suitable for 
    directly inserting into the Results section. Optimized for:
    - Single-column or double-column paper layouts
    - Black & white or color printing
    - High DPI (300 dpi PDF) for publication
    
    Output: PDF (for LaTeX) + PNG preview
    """
    fig, ax = plt.subplots(figsize=(8, 4.8), dpi=100)
    
    # Plot spectrum (blue line, solid)
    ax.plot(wl, diff_smooth, color='#1f77b4', linewidth=1.8, label='Transmission spectrum', zorder=2)
    
    # Plot peaks (red circles, hollow)
    if len(peaks) > 0:
        ax.scatter(peaks[:, 0], peaks[:, 1], s=60, marker='o', 
                  color='#d62728', edgecolors='#d62728', linewidths=1.5, 
                  facecolors='none', label='Maxima', zorder=4)
    
    # Plot valleys (green squares, hollow)
    if len(valleys) > 0:
        ax.scatter(valleys[:, 0], valleys[:, 1], s=70, marker='s', 
                  color='#2ca02c', edgecolors='#2ca02c', linewidths=1.5, 
                  facecolors='none', label='Minima', zorder=4)
    
    # Clean, professional formatting
    ax.set_xlabel('Wavelength (nm)', fontsize=11, fontweight='bold')
    ax.set_ylabel('Transmission (dB)', fontsize=11, fontweight='bold')
    ax.grid(True, alpha=0.25, linestyle='--', linewidth=0.5)
    ax.set_axisbelow(True)
    
    # Legend (no title, clean placement)
    ax.legend(loc='upper right', framealpha=0.98, edgecolor='black', 
              fancybox=False, shadow=False, fontsize=10)
    
    # Add infobox with results
    textstr = f'$N_{{\\mathrm{{ext}}}}$ = {N_ext}\n$\\Delta\\tau_{{\\mathrm{{PMD}}}}$ = {dgd_ps:.3f} ps'
    ax.text(0.02, 0.97, textstr, transform=ax.transAxes, fontsize=10,
            verticalalignment='top', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    plt.tight_layout()
    
    # Save as PDF (for LaTeX) at publication resolution
    plt.savefig(output_path, dpi=300, bbox_inches='tight', format='pdf', 
                facecolor='white', edgecolor='none')
    print(f"    → {os.path.basename(output_path)}", end='')
    
    # Also save PNG preview at same resolution for quick viewing
    png_path = output_path.replace('.pdf', '.png')
    plt.savefig(png_path, dpi=300, bbox_inches='tight', format='png', 
                facecolor='white', edgecolor='none')
    print(f" + PNG preview")
    
    plt.close(fig)

def make_threshold_methodology_figure(deltas, counts, optimal_delta, N_ext, output_path):
    """
    === OPTIONAL METHODOLOGY FIGURE ===
    
    Shows the automatic threshold selection process via plateau stability.
    Use this in the Methods section if you want to justify your thresholding
    algorithm in detail. Not required for Results.
    
    Output: PDF only (lower priority than fringe figure)
    """
    fig, ax = plt.subplots(figsize=(7, 4.5), dpi=100)
    
    ax.plot(deltas, counts, color='#1f77b4', linewidth=2.0, label='Extrema count')
    ax.axhline(y=N_ext, color='gray', linestyle=':', linewidth=1, alpha=0.5)
    ax.plot(optimal_delta, N_ext, marker='o', color='#d62728', markersize=10, 
            linestyle='none', label=f'Selected: {optimal_delta:.2f} dB', zorder=5)
    
    # Shade stability region
    ax.axvspan(optimal_delta - MIN_STABILITY_WIDTH_DB/2, 
               optimal_delta + MIN_STABILITY_WIDTH_DB/2, 
               color='#2ca02c', alpha=0.15, label='Stability plateau')
    
    ax.set_xlabel('Threshold (dB)', fontsize=11, fontweight='bold')
    ax.set_ylabel('Number of extrema', fontsize=11, fontweight='bold')
    ax.grid(True, alpha=0.25, linestyle='--', linewidth=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc='best', framealpha=0.98, edgecolor='black', fancybox=False)
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', format='pdf',
                facecolor='white', edgecolor='none')
    print(f"    → {os.path.basename(output_path)}")
    plt.close(fig)

def make_diagnostic_panel_figure(wl, int_ref_masked, int_meas_masked, diff_smooth, 
                                 peaks, valleys, N_ext, dgd_ps, deltas, counts, 
                                 optimal_delta, pmd_coeff, output_path):
    """
    === INTERNAL DIAGNOSTIC ONLY ===
    
    Three-panel figure showing measurement quality, fringe detection, and
    threshold selection all together. Useful for batch QA but NOT intended
    for publication. Kept at screen resolution (100 dpi PNG) for quick review.
    
    Use this to spot-check your measurements before extracting the clean
    publication figures.
    """
    fig = plt.figure(figsize=(11, 9), dpi=100)
    gs = fig.add_gridspec(3, 1, hspace=0.32)
    
    # Panel 1: Input spectra
    ax1 = fig.add_subplot(gs[0])
    ax1.plot(wl, int_ref_masked, 'g--', linewidth=1.3, label='Reference', alpha=0.75)
    ax1.plot(wl, int_meas_masked, color='#1f77b4', linewidth=1.3, label='Measured', alpha=0.9)
    ax1.set_ylabel('Optična moč P (dBm)', fontsize=10)
    ax1.set_title('(a) Input Spectra', fontsize=11, fontweight='bold')
    ax1.legend(loc='best', framealpha=0.95, fontsize=9)
    ax1.grid(True, alpha=0.25, linestyle=':')
    ax1.set_xlim(np.min(wl), np.max(wl))
    
    # Panel 2: Fringe detection
    ax2 = fig.add_subplot(gs[1])
    ax2.plot(wl, diff_smooth, color='#1f77b4', linewidth=1.3, label='Difference spectrum')
    if len(peaks) > 0:
        ax2.scatter(peaks[:, 0], peaks[:, 1], s=50, marker='o', 
                   color='#d62728', edgecolors='#d62728', linewidths=1.2,
                   facecolors='none', label='Maxima')
    if len(valleys) > 0:
        ax2.scatter(valleys[:, 0], valleys[:, 1], s=50, marker='s', 
                   color='#2ca02c', edgecolors='#2ca02c', linewidths=1.2,
                   facecolors='none', label='Minima')
    ax2.set_ylabel('Transmission (dB)', fontsize=10)
    ax2.set_title(f'(b) Extrema Detection: $N_{{\\mathrm{{ext}}}}$ = {N_ext}, '
                  f'$\\Delta\\tau_{{\\mathrm{{PMD}}}}$ = {dgd_ps:.3f} ps, '
                  f'$D_{{\\mathrm{{PMD}}}}$ = {pmd_coeff:.2f} ps/√km', 
                 fontsize=11, fontweight='bold')
    ax2.legend(loc='best', framealpha=0.95, fontsize=9)
    ax2.grid(True, alpha=0.25, linestyle=':')
    ax2.set_xlim(np.min(wl), np.max(wl))
    
    # Panel 3: Threshold plateau
    ax3 = fig.add_subplot(gs[2])
    ax3.plot(deltas, counts, color='#1f77b4', linewidth=1.8)
    ax3.plot(optimal_delta, N_ext, 'o', color='#d62728', markersize=9, zorder=5)
    ax3.axvspan(optimal_delta - MIN_STABILITY_WIDTH_DB/2, 
               optimal_delta + MIN_STABILITY_WIDTH_DB/2, 
               color='#2ca02c', alpha=0.15)
    ax3.set_xlabel('Threshold (dB)', fontsize=10)
    ax3.set_ylabel('Extrema count', fontsize=10)
    ax3.set_title(f'(c) Threshold Selection: Chosen {optimal_delta:.2f} dB', 
                 fontsize=11, fontweight='bold')
    ax3.grid(True, alpha=0.25, linestyle=':')
    
    plt.savefig(output_path, dpi=100, bbox_inches='tight')
    print(f"    → {os.path.basename(output_path)}")
    plt.close(fig)

# ─────────────────────────────────────────────────────────────────────────
# BATCH PROCESSING
# ─────────────────────────────────────────────────────────────────────────
if not os.path.exists(OUTPUT_FOLDER):
    os.makedirs(OUTPUT_FOLDER)

print("\n" + "="*70)
print("  PMD Publication Figure Generator")
print("="*70)

ref_data = load_csv_trace(REFERENCE_FILE)
if ref_data is None: 
    sys.exit(f"ERROR: Cannot load reference file: {REFERENCE_FILE}")
    
wl_ref = ref_data[:, 0]
int_ref = ref_data[:, 1]

file_list = glob.glob(os.path.join(MEASUREMENT_FOLDER, "*.csv"))
file_list.sort()
results_table = []
processed_count = 0

print(f"\nReference: {REFERENCE_FILE}")
print(f"Folder: {MEASUREMENT_FOLDER}")
print(f"Output: {OUTPUT_FOLDER}/")
print(f"Range: {START_WAVELENGTH}–{STOP_WAVELENGTH} nm")
print(f"Fiber: {fiber_length_km*1000:.0f} m, K = {K}\n")

for meas_path in file_list:
    filename = os.path.basename(meas_path)
    
    # Skip reference file
    if os.path.abspath(meas_path) == os.path.abspath(REFERENCE_FILE): 
        continue
        
    processed_count += 1
    print(f"[{processed_count:3d}] {filename:40s} ", end="", flush=True)

    # Load measurement data
    meas_data = load_csv_trace(meas_path)
    if meas_data is None: 
        print("✗ (load error)")
        continue

    wl_meas = meas_data[:, 0]
    int_meas = meas_data[:, 1]
    
    # Compute difference (remove reference spectrum)
    int_ref_interp = np.interp(wl_meas, wl_ref, int_ref)
    diff = int_meas - int_ref_interp
    
    # Crop to measurement window
    mask = (wl_meas >= START_WAVELENGTH) & (wl_meas <= STOP_WAVELENGTH)
    wl = wl_meas[mask]
    diff = diff[mask]
    int_meas_masked = int_meas[mask]
    int_ref_masked = int_ref_interp[mask]
    
    if len(wl) == 0: 
        print("✗ (no data in range)")
        continue
    
    # Smooth the spectrum
    if ENABLE_SMOOTHING and len(diff) > SMOOTH_WINDOW:
        diff_smooth = savgol_filter(diff, SMOOTH_WINDOW, SMOOTH_POLY)
    else:
        diff_smooth = diff

    # Find optimal detection threshold via plateau stability
    optimal_delta, deltas_checked, counts_found = find_optimal_delta(diff_smooth, wl)
    peaks, valleys = peakdet(diff_smooth, optimal_delta, x=wl)
    N_ext = len(peaks) + len(valleys)

    # Calculate PMD from extrema count
    l1, l2 = np.min(wl)*1e-9, np.max(wl)*1e-9
    dgd_ps = (K * N_ext * l1 * l2) / (2 * c0 * (l2 - l1)) * 1e12
    pmd_coeff = dgd_ps / np.sqrt(fiber_length_km)

    # Store results
    results_table.append([filename, N_ext, f"{dgd_ps:.4f}", f"{pmd_coeff:.4f}", f"{optimal_delta:.2f}"])

    # Determine band from wavelength
    band_name = "O-Band" if START_WAVELENGTH < 1400 else "L-Band"

    # Generate PUBLICATION-QUALITY FRINGE FIGURE (main output)
    base_name = os.path.splitext(filename)[0]
    fringe_path = os.path.join(OUTPUT_FOLDER, f"{base_name}_FRINGE.pdf")
    make_publication_fringe_figure(wl, diff_smooth, peaks, valleys, N_ext, dgd_ps, 
                                   band_name, fringe_path)

    # Generate optional threshold methodology figure
    threshold_path = os.path.join(OUTPUT_FOLDER, f"{base_name}_threshold.pdf")
    make_threshold_methodology_figure(deltas_checked, counts_found, optimal_delta, 
                                     N_ext, threshold_path)

    # Generate diagnostic panel (internal use only)
    diagnostic_path = os.path.join(OUTPUT_FOLDER, f"{base_name}_diagnostic.png")
    make_diagnostic_panel_figure(wl, int_ref_masked, int_meas_masked, diff_smooth, 
                                peaks, valleys, N_ext, dgd_ps, deltas_checked, counts_found,
                                optimal_delta, pmd_coeff, diagnostic_path)

# Write results summary table
summary_path = os.path.join(OUTPUT_FOLDER, "SUMMARY.csv")
with open(summary_path, 'w', newline='') as f:
    writer = csv.writer(f)
    writer.writerow(["Filename", "N_ext", "DGD_ps", "PMD_Coeff_ps_sqrt_km", "Threshold_dB"])
    writer.writerows(results_table)

print(f"\n" + "="*70)
print(f"✓ Processing complete: {processed_count} files")
print(f"✓ Summary table: {summary_path}")
print("="*70)
print(f"\nOUTPUT FILES:")
print(f"  *_FRINGE.pdf     ← INSERT INTO YOUR PAPER (Results section)")
print(f"  *_threshold.pdf  ← Optional (Methods section)")
print(f"  *_diagnostic.png ← Internal QA (do not publish)")
print(f"\nAll figures at: {OUTPUT_FOLDER}/")
print("="*70 + "\n")