"""
BATCH SOPMD ANALYSIS PIPELINE - DEGREE-2 POLYNOMIAL ONLY
Processes multiple spectrum CSV files using consistent quadratic polynomial method
Simpler, cleaner, more professional for journal submission
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
import os
from pathlib import Path
from datetime import datetime

# ============================================================================
# CONFIGURATION
# ============================================================================

INPUT_DIR = 'DIFF_results_final/PMD_Differences_10m_1550nm'  # ← MODIFY THIS with your path
OUTPUT_DIR = 'polynominal_results_1550nm'

FILE_PATTERN = '*.csv'  # CSV files

# Extrema counting parameters (NO CHANGES NEEDED)
WINDOW_NM = 20      # Window size in nm
STEP_NM = 5         # Step size in nm
PROMINENCE = 0.05   # Peak prominence threshold (dB)

# Polynomial degree - NOW SINGLE METHOD
POLY_DEGREE = 2     # Quadratic polynomial (simple, robust, publishable)

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

def find_input_files(input_dir, pattern='*.csv'):
    """Find all input files matching pattern"""
    try:
        path = Path(input_dir)
        if not path.exists():
            print(f"✗ Directory does not exist: {input_dir}")
            return []
        
        files = sorted(path.glob(pattern))
        return files
    except Exception as e:
        print(f"✗ Error searching for files: {e}")
        return []


def load_spectrum_data(filepath):
    """Load spectrum data from CSV file"""
    try:
        # Try different separators
        try:
            df = pd.read_csv(filepath, sep=';')
        except:
            try:
                df = pd.read_csv(filepath, sep=',')
            except:
                df = pd.read_csv(filepath)
        
        print(f"    Columns: {list(df.columns)[:4]}...")
        print(f"    Shape: {df.shape}")
        
        # Handle different column structures
        if df.shape[1] >= 4:
            wavelengths = df.iloc[:, 0].values
            spectrum = df.iloc[:, 3].values
            print(f"    Format: 4+ columns (using col 0, col 3)")
        elif df.shape[1] == 2:
            wavelengths = df.iloc[:, 0].values
            spectrum = df.iloc[:, 1].values
            print(f"    Format: 2 columns (using col 0, col 1)")
        else:
            print(f"  ✗ Unexpected format: {df.shape[1]} columns")
            return None, None
        
        return wavelengths, spectrum
    except Exception as e:
        print(f"  ✗ Error loading: {e}")
        return None, None


def count_extrema_in_window(spec_window, prominence=0.05):
    """Count peaks and troughs"""
    try:
        peaks, _ = find_peaks(spec_window, prominence=prominence, distance=2)
        troughs, _ = find_peaks(-spec_window, prominence=prominence, distance=2)
        n_extrema = len(peaks) + len(troughs)
        n_cycles = n_extrema / 2.0 if n_extrema > 0 else 0
        return n_cycles, len(peaks), len(troughs)
    except:
        return 0, 0, 0


def extract_dgd_from_spectrum(wavelengths, spectrum, window_nm=20, step_nm=5, prominence=0.05):
    """Extract DGD using extrema counting"""
    c0 = 299792458  # Speed of light (m/s)
    
    min_wl = wavelengths.min()
    max_wl = wavelengths.max()
    
    window_centers = []
    dgd_values = []
    extrema_counts = []
    peak_counts = []
    trough_counts = []
    
    current_wl = min_wl
    while current_wl + window_nm <= max_wl:
        mask = (wavelengths >= current_wl) & (wavelengths < current_wl + window_nm)
        wl_window = wavelengths[mask]
        spec_window = spectrum[mask]
        
        if len(wl_window) > 5:
            n_cycles, n_peaks, n_troughs = count_extrema_in_window(
                spec_window, prominence=prominence
            )
            
            if n_cycles > 0.3:
                wl_center = np.mean(wl_window)
                wl_span = wl_window.max() - wl_window.min()
                
                dgd_ps = (n_cycles / 2.0) * (wl_center * 1e-9)**2 / (np.pi * (wl_span * 1e-9) * c0) * 1e12
                
                window_centers.append(wl_center)
                dgd_values.append(dgd_ps)
                extrema_counts.append(n_cycles)
                peak_counts.append(n_peaks)
                trough_counts.append(n_troughs)
        
        current_wl += step_nm
    
    return (np.array(window_centers), np.array(dgd_values), 
            np.array(extrema_counts), np.array(peak_counts), np.array(trough_counts))


def fit_polynomial_sopmd(wavelengths, dgd_values, poly_degree=2):
    """Fit polynomial and calculate SOPMD"""
    if len(wavelengths) < poly_degree + 1:
        return None
    
    coeffs = np.polyfit(wavelengths, dgd_values, poly_degree)
    poly_func = np.poly1d(coeffs)
    
    deriv_coeffs = np.polyder(coeffs)
    sopmd_func = np.poly1d(deriv_coeffs)
    
    sopmd_values = np.abs(sopmd_func(wavelengths))
    
    # Mean SOPMD over central 80% of band
    n = len(wavelengths)
    start_idx = int(0.1 * n)
    end_idx = int(0.9 * n)
    mean_sopmd = np.mean(sopmd_values[start_idx:end_idx]) if start_idx < end_idx else np.mean(sopmd_values)
    
    # Calculate R²
    ss_res = np.sum((dgd_values - poly_func(wavelengths))**2)
    ss_tot = np.sum((dgd_values - np.mean(dgd_values))**2)
    r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0
    
    return {
        'degree': poly_degree,
        'coeffs': coeffs,
        'poly_func': poly_func,
        'sopmd_func': sopmd_func,
        'sopmd_values': sopmd_values,
        'mean_sopmd': mean_sopmd,
        'r_squared': r_squared,
        'deriv_coeffs': deriv_coeffs,
        'dgd_fitted': poly_func(wavelengths)
    }


def determine_band_name(wavelengths):
    """Determine band name from wavelength range"""
    wl_min = wavelengths.min()
    wl_max = wavelengths.max()
    
    if 1200 <= wl_min and wl_max <= 1450:
        return f'O-Band ({wl_min:.0f}-{wl_max:.0f} nm)'
    elif 1520 <= wl_min and wl_max <= 1580:
        return f'C-Band ({wl_min:.0f}-{wl_max:.0f} nm)'
    elif 1550 <= wl_min and wl_max <= 1720:
        return f'L-Band ({wl_min:.0f}-{wl_max:.0f} nm)'
    else:
        return f'Band ({wl_min:.0f}-{wl_max:.0f} nm)'


def create_analysis_plot(wavelengths, spectrum, window_centers, dgd_values, 
                        extrema_counts, result, band_name, filename):
    """Create clean 2-panel analysis plot (degree-2 only)"""
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle(f'{band_name} - SOPMD Analysis\nFile: {filename}', 
                 fontsize=12, fontweight='bold')
    
    wl_smooth = np.linspace(window_centers.min(), window_centers.max(), 300)
    
    # Left panel: DGD and polynomial fit
    ax = axes[0]
    ax.scatter(window_centers, dgd_values, s=100, alpha=0.8, label='Measured DGD',
              color='darkblue', edgecolors='black', linewidth=1.5, zorder=5)
    ax.plot(wl_smooth, result['poly_func'](wl_smooth), 'r-', linewidth=2.5,
           label=f'Quadratic Fit (R²={result["r_squared"]:.4f})')
    ax.set_xlabel('Wavelength (nm)', fontsize=11, fontweight='bold')
    ax.set_ylabel('DGD (ps)', fontsize=11, fontweight='bold')
    ax.set_title('(a) DGD Extraction & Polynomial Fit', fontsize=12, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    
    # Right panel: SOPMD profile
    ax = axes[1]
    sopmd_smooth = np.abs(result['sopmd_func'](wl_smooth))
    ax.fill_between(wl_smooth, sopmd_smooth, alpha=0.3, color='green')
    ax.plot(wl_smooth, sopmd_smooth, 'g-', linewidth=2.5, label='SOPMD Profile')
    ax.axhline(y=result['mean_sopmd'], color='darkgreen', linestyle='--', linewidth=2,
              label=f'Mean = {result["mean_sopmd"]:.3e} ps/nm')
    ax.set_xlabel('Wavelength (nm)', fontsize=11, fontweight='bold')
    ax.set_ylabel('SOPMD (ps/nm)', fontsize=11, fontweight='bold')
    ax.set_title('(b) Second-Order PMD', fontsize=12, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3)
    
    return fig


def analyze_file(filepath, output_dir, window_nm=20, step_nm=5, prominence=0.05):
    """Complete analysis for a single file using degree-2 polynomial"""
    
    filename = Path(filepath).stem
    print(f"\n{'='*90}")
    print(f"Processing: {filepath.name}")
    print(f"{'='*90}")
    
    # Load data
    print("[1] Loading spectrum data...", end=" ")
    wavelengths, spectrum = load_spectrum_data(filepath)
    if wavelengths is None:
        print("✗ FAILED")
        return None
    print("✓")
    print(f"    Wavelength: {wavelengths.min():.2f} - {wavelengths.max():.2f} nm")
    print(f"    Spectrum: {spectrum.min():.4f} - {spectrum.max():.4f} dB")
    
    # Determine band name
    band_name = determine_band_name(wavelengths)
    print(f"    Detected band: {band_name}")
    
    # Extract DGD
    print("[2] Extracting DGD via extrema counting...", end=" ")
    window_centers, dgd_values, extrema_counts, peak_counts, trough_counts = extract_dgd_from_spectrum(
        wavelengths, spectrum, window_nm=window_nm, step_nm=step_nm, prominence=prominence
    )
    
    if len(window_centers) == 0:
        print("✗ No windows extracted")
        return None
    print("✓")
    print(f"    Windows: {len(window_centers)}")
    print(f"    DGD range: {dgd_values.min():.6f} - {dgd_values.max():.6f} ps")
    print(f"    Mean DGD: {np.mean(dgd_values):.6f} ps")
    
    # Fit polynomial (degree 2 only)
    print("[3] Fitting quadratic polynomial...", end=" ")
    result = fit_polynomial_sopmd(window_centers, dgd_values, poly_degree=POLY_DEGREE)
    if result is None:
        print("✗ FAILED")
        return None
    print("✓")
    print(f"    R² = {result['r_squared']:.6f}")
    print(f"    Mean SOPMD = {result['mean_sopmd']:.6e} ps/nm")
    
    # Determine quality
    if result['r_squared'] > 0.8:
        quality = "EXCELLENT"
    elif result['r_squared'] > 0.5:
        quality = "ACCEPTABLE"
    else:
        quality = "POOR"
    print(f"    Quality: {quality}")
    
    # Create plot
    print("[4] Generating plot...", end=" ")
    fig = create_analysis_plot(wavelengths, spectrum, window_centers, dgd_values, 
                              extrema_counts, result, band_name, filename)
    plot_path = f'{output_dir}/SOPMD_{filename}.png'
    fig.savefig(plot_path, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print("✓")
    print(f"    Saved: {plot_path}")
    
    # Save detailed results
    print("[5] Saving results...", end=" ")
    results_text = f"""
SOPMD ANALYSIS RESULTS
{'='*80}
File: {filepath.name}
Processed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}

BAND INFORMATION:
  Detected band: {band_name}
  Wavelength range: {wavelengths.min():.2f} - {wavelengths.max():.2f} nm
  Spectrum range: {spectrum.min():.4f} - {spectrum.max():.4f} dB

EXTREMA COUNTING (DGD EXTRACTION):
  Window size: {window_nm} nm
  Step size: {step_nm} nm
  Prominence threshold: {prominence} dB
  Number of windows: {len(window_centers)}
  DGD range: {dgd_values.min():.6f} - {dgd_values.max():.6f} ps
  Mean DGD: {np.mean(dgd_values):.6f} ps
  PMD cycles: {extrema_counts.min():.1f} - {extrema_counts.max():.1f}

POLYNOMIAL FITTING RESULTS (QUADRATIC):
  Polynomial degree: {POLY_DEGREE}
  R² = {result['r_squared']:.6f}
  Mean SOPMD = {result['mean_sopmd']:.6e} ps/nm
  SOPMD range: {np.min(result['sopmd_values']):.6e} - {np.max(result['sopmd_values']):.6e} ps/nm
  Coefficients: {result['coeffs']}

FINAL RESULT:
  Polynomial degree: {POLY_DEGREE} (Quadratic)
  Mean SOPMD: {result['mean_sopmd']:.6e} ps/nm
  R² (goodness of fit): {result['r_squared']:.6f}
  Quality: {quality}

FOR YOUR PAPER:
"Second-order PMD (SOPMD) was determined via polynomial fitting of wavelength-dependent 
DGD measurements. The spectrum spanning {wavelengths.min():.0f}–{wavelengths.max():.0f} nm was analyzed 
using {window_nm} nm sliding windows (step {step_nm} nm) to extract DGD values via extrema counting. 
A quadratic polynomial was fitted to the {len(window_centers)} extracted DGD points, and SOPMD was 
calculated as the analytical derivative: d(DGD)/dλ. The resulting mean SOPMD value was 
{result['mean_sopmd']:.3e} ps/nm (R² = {result['r_squared']:.4f})."
"""
    
    results_file = f'{output_dir}/Results_{filename}.txt'
    with open(results_file, 'w') as f:
        f.write(results_text)
    
    # Save DGD values
    dgd_csv = f'{output_dir}/DGD_{filename}.csv'
    dgd_df = pd.DataFrame({
        'Wavelength_nm': window_centers,
        'DGD_ps': dgd_values,
        'Extrema_Cycles': extrema_counts,
        'Peaks': peak_counts,
        'Troughs': trough_counts
    })
    dgd_df.to_csv(dgd_csv, index=False)
    
    print("✓")
    print(f"    Results: {results_file}")
    print(f"    DGD data: {dgd_csv}")
    
    return {
        'filename': filename,
        'filepath': filepath,
        'band_name': band_name,
        'wavelengths': (wavelengths.min(), wavelengths.max()),
        'dgd_mean': np.mean(dgd_values),
        'dgd_range': (dgd_values.min(), dgd_values.max()),
        'windows': len(window_centers),
        'polynomial_degree': POLY_DEGREE,
        'sopmd': result['mean_sopmd'],
        'r_squared': result['r_squared'],
        'quality': quality
    }


# ============================================================================
# BATCH PROCESSING
# ============================================================================

def batch_process_files(input_dir, output_dir, file_pattern='*.csv', 
                       window_nm=20, step_nm=5, prominence=0.05):
    """Process all files in input directory"""
    
    print("\n" + "="*90)
    print("BATCH SOPMD ANALYSIS - QUADRATIC POLYNOMIAL METHOD")
    print("="*90)
    
    # Create output directory if needed
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Find files
    print(f"\n[0] Searching for files...")
    print(f"    Directory: {input_dir}")
    print(f"    Pattern: {file_pattern}")
    
    files = find_input_files(input_dir, file_pattern)
    
    if not files:
        print(f"✗ No files found matching '{file_pattern}' in {input_dir}")
        print(f"\n✓ SOLUTION:")
        print(f"  1. Update INPUT_DIR in the script with your actual path")
        print(f"  2. Make sure files end with .csv (or .txt)")
        print(f"  3. Run the script again")
        return
    
    print(f"✓ Found {len(files)} file(s) to process")
    for f in files:
        print(f"  - {f.name}")
    
    # Process each file
    results_list = []
    for filepath in files:
        result = analyze_file(filepath, output_dir, window_nm=window_nm, 
                            step_nm=step_nm, prominence=prominence)
        if result is not None:
            results_list.append(result)
    
    # Create summary report
    print(f"\n{'='*90}")
    print("SUMMARY REPORT")
    print(f"{'='*90}\n")
    
    if len(results_list) == 0:
        print("✗ No files were successfully processed")
        return
    
    summary_df = pd.DataFrame([
        {
            'File': r['filename'],
            'Band': r['band_name'],
            'SOPMD (ps/nm)': f"{r['sopmd']:.6e}",
            'SOPMD (×10⁻³)': f"{r['sopmd']*1e3:.4f}",
            'R²': f"{r['r_squared']:.4f}",
            'Quality': r['quality'],
            'Polynomial': 'Quadratic',
            'DGD Mean (ps)': f"{r['dgd_mean']:.6f}",
            'Windows': r['windows']
        }
        for r in results_list
    ])
    
    print(summary_df.to_string(index=False))
    
    # Save summary
    summary_file = f'{output_dir}/SUMMARY_Results.csv'
    summary_df.to_csv(summary_file, index=False)
    print(f"\n✓ Summary saved: {summary_file}")
    
    # Create comparison plot if multiple files
    if len(results_list) > 1:
        print("\n[6] Creating comparison plot...", end=" ")
        
        fig, axes = plt.subplots(2, 2, figsize=(14, 10))
        fig.suptitle('SOPMD Results Across All Files', fontsize=14, fontweight='bold')
        
        filenames = [r['filename'] for r in results_list]
        sopmd_vals = [r['sopmd']*1e3 for r in results_list]
        r2_vals = [r['r_squared'] for r in results_list]
        dgd_means = [r['dgd_mean'] for r in results_list]
        
        # SOPMD values
        ax = axes[0, 0]
        bars = ax.bar(filenames, sopmd_vals, color='steelblue', alpha=0.7, edgecolor='black', linewidth=2)
        ax.set_ylabel('SOPMD (×10⁻³ ps/nm)', fontsize=11, fontweight='bold')
        ax.set_title('(a) SOPMD Values', fontsize=12, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y')
        ax.tick_params(axis='x', rotation=45)
        
        # R² values
        ax = axes[0, 1]
        bars = ax.bar(filenames, r2_vals, color='coral', alpha=0.7, edgecolor='black', linewidth=2)
        ax.axhline(y=0.8, color='g', linestyle='--', alpha=0.5, label='Excellent (>0.8)')
        ax.axhline(y=0.5, color='orange', linestyle='--', alpha=0.5, label='Acceptable (>0.5)')
        ax.set_ylabel('R² (Goodness of Fit)', fontsize=11, fontweight='bold')
        ax.set_title('(b) Fit Quality', fontsize=12, fontweight='bold')
        ax.set_ylim([0, 1])
        ax.grid(True, alpha=0.3, axis='y')
        ax.legend(fontsize=9)
        ax.tick_params(axis='x', rotation=45)
        
        # DGD means
        ax = axes[1, 0]
        bars = ax.bar(filenames, dgd_means, color='seagreen', alpha=0.7, edgecolor='black', linewidth=2)
        ax.set_ylabel('Mean DGD (ps)', fontsize=11, fontweight='bold')
        ax.set_title('(c) Mean DGD Values', fontsize=12, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y')
        ax.tick_params(axis='x', rotation=45)
        
        # Summary table
        ax = axes[1, 1]
        ax.axis('tight')
        ax.axis('off')
        
        table_data = [['File', 'SOPMD (×10⁻³)', 'R²', 'Quality']]
        for r in results_list:
            table_data.append([
                r['filename'],
                f"{r['sopmd']*1e3:.4f}",
                f"{r['r_squared']:.3f}",
                r['quality']
            ])
        
        table = ax.table(cellText=table_data, cellLoc='center', loc='center',
                        colWidths=[0.25, 0.25, 0.2, 0.25])
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        table.scale(1, 2)
        
        for i in range(4):
            table[(0, i)].set_facecolor('#40466e')
            table[(0, i)].set_text_props(weight='bold', color='white')
        
        ax.set_title('(d) Summary Table', fontsize=12, fontweight='bold', pad=20)
        
        plt.tight_layout()
        comparison_plot = f'{output_dir}/Comparison_All_Files.png'
        fig.savefig(comparison_plot, dpi=150, bbox_inches='tight')
        plt.close(fig)
        print("✓")
        print(f"    Saved: {comparison_plot}")
    
    print(f"\n{'='*90}")
    print(f"BATCH PROCESSING COMPLETE!")
    print(f"Results saved in: {output_dir}")
    print(f"{'='*90}\n")


# ============================================================================
# MAIN EXECUTION
# ============================================================================

if __name__ == "__main__":
    # Run batch analysis
    batch_process_files(
        input_dir=INPUT_DIR,
        output_dir=OUTPUT_DIR,
        file_pattern=FILE_PATTERN,
        window_nm=WINDOW_NM,
        step_nm=STEP_NM,
        prominence=PROMINENCE
    )