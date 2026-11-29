#!/usr/bin/env python3
"""
Debug FFT Analysis - Single File Inspection (CORRECTED)
"""

import numpy as np
import matplotlib.pyplot as plt
import csv
import sys
from scipy import signal

c0 = 299_792_458
K = 0.82

def load_spectrum(filepath):
    """Load wavelength and intensity from CSV."""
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
            
            # Skip header
            first_row = next(reader, None)
            if first_row and any(isinstance(cell, str) and cell.strip() and not cell[0].isdigit() 
                                  for cell in first_row[:2]):
                pass
            elif first_row:
                try:
                    wl = float(first_row[0])
                    intensity = float(first_row[1])
                    if 1000 < wl < 2000 and -100 < intensity < 10:
                        data.append([wl, intensity])
                except (ValueError, IndexError):
                    pass
            
            for row in reader:
                try:
                    wl = float(row[0])
                    intensity = float(row[1])
                    if 1000 < wl < 2000 and -100 < intensity < 10:
                        data.append([wl, intensity])
                except (ValueError, IndexError):
                    continue
    except Exception as e:
        return None
    
    if len(data) == 0:
        return None
    
    arr = np.array(data)
    arr = arr[arr[:, 0].argsort()]
    return arr

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 debug_fft.py <spectrum_file.csv>")
        sys.exit(1)
    
    filepath = sys.argv[1]
    print(f"\n{'='*70}")
    print(f"  DEBUG FFT Analysis")
    print(f"{'='*70}")
    print(f"\nFile: {filepath}")
    
    # Load data
    data = load_spectrum(filepath)
    if data is None:
        print("ERROR: Cannot load file")
        sys.exit(1)
    
    wavelengths = data[:, 0]
    spectrum = data[:, 1]
    
    print(f"\nData loaded:")
    print(f"  Wavelength range: {wavelengths[0]:.2f}–{wavelengths[-1]:.2f} nm")
    print(f"  Number of points: {len(wavelengths)}")
    print(f"  Step size: {np.mean(np.diff(wavelengths)):.4f} nm")
    print(f"  Intensity range: {np.min(spectrum):.2f}–{np.max(spectrum):.2f} dBm")
    
    print(f"\nSpectrum characteristics:")
    print(f"  Mean: {np.mean(spectrum):.2f} dBm")
    print(f"  Std dev: {np.std(spectrum):.2f} dBm")
    
    # Detect peaks
    spec_smooth = signal.savgol_filter(spectrum - np.mean(spectrum), 11, 3)
    peaks, _ = signal.find_peaks(spec_smooth, height=np.std(spec_smooth)*0.3)
    valleys, _ = signal.find_peaks(-spec_smooth, height=np.std(spec_smooth)*0.3)
    
    print(f"\nPeak detection:")
    print(f"  Peaks: {len(peaks)}")
    print(f"  Valleys: {len(valleys)}")
    print(f"  Total extrema: {len(peaks) + len(valleys)}")
    
    if len(peaks) > 0:
        peak_spacing = np.mean(np.diff(wavelengths[peaks]))
        print(f"  Average peak spacing: {peak_spacing:.3f} nm")
    
    # FFT WITHOUT detrending
    print(f"\n{'─'*70}")
    print("FFT Analysis (NO DETRENDING)")
    print(f"{'─'*70}")
    
    wl_step = np.mean(np.diff(wavelengths))
    spectrum_ac = spectrum - np.mean(spectrum)
    window = signal.windows.hann(len(spectrum_ac))
    spectrum_windowed = spectrum_ac * window
    
    fft_result = np.fft.fft(spectrum_windowed)
    fft_magnitude_orig = np.abs(fft_result)
    frequencies_full = np.fft.fftfreq(len(spectrum), wl_step)
    
    # Keep only positive frequencies
    positive_idx = frequencies_full > 0
    frequencies_orig = frequencies_full[positive_idx]
    fft_mag_orig = fft_magnitude_orig[positive_idx]
    
    print(f"\nTop 5 peaks (BEFORE detrending):")
    top_idx_orig = np.argsort(-fft_mag_orig)[:5]
    lambda_mean = np.mean(wavelengths)
    
    for i, idx in enumerate(top_idx_orig, 1):
        freq = frequencies_orig[idx]
        period = 1.0/freq if freq > 0 else np.inf
        dgd_ps = (lambda_mean*1e-9)**2 / (2 * c0 * period*1e-9) * 1e12 if freq > 0 else 0
        print(f"  {i}. Freq={freq:.6f} nm⁻¹, Period={period:.3f} nm, DGD={dgd_ps:.4f} ps")
    
    # FFT WITH detrending
    print(f"\n{'─'*70}")
    print("FFT Analysis (WITH DETRENDING)")
    print(f"{'─'*70}")
    
    poly_order = 3
    poly_coeffs = np.polyfit(wavelengths, spectrum_ac, poly_order)
    poly_fit = np.polyval(poly_coeffs, wavelengths)
    spectrum_detrended = spectrum_ac - poly_fit
    
    print(f"\nDetrending:")
    print(f"  Polynomial order: {poly_order}")
    print(f"  Envelope removed: {np.max(poly_fit) - np.min(poly_fit):.2f} dB")
    
    window = signal.windows.hann(len(spectrum_detrended))
    spectrum_windowed = spectrum_detrended * window
    
    fft_result = np.fft.fft(spectrum_windowed)
    fft_magnitude = np.abs(fft_result)
    
    # Keep only positive frequencies (IMPORTANT: filter properly)
    fft_mag = fft_magnitude[positive_idx]
    frequencies = frequencies_orig  # Use same frequency axis
    
    print(f"\nTop 5 peaks (AFTER detrending):")
    top_idx = np.argsort(-fft_mag)[:5]
    
    for i, idx in enumerate(top_idx, 1):
        freq = frequencies[idx]
        period = 1.0/freq if freq > 0 else np.inf
        dgd_ps = (lambda_mean*1e-9)**2 / (2 * c0 * period*1e-9) * 1e12 if freq > 0 else 0
        print(f"  {i}. Freq={freq:.6f} nm⁻¹, Period={period:.3f} nm, DGD={dgd_ps:.4f} ps")
    
    # DGD from extrema
    n_extrema = len(peaks) + len(valleys)
    dgd_extrema = (K * n_extrema * wavelengths[0]*1e-9 * wavelengths[-1]*1e-9) / \
                  (2 * c0 * (wavelengths[-1] - wavelengths[0])*1e-9) * 1e12
    
    # Best FFT result (detrended, in PMD range)
    pmd_mask = (frequencies > 0.01) & (frequencies < 0.25)
    if np.any(pmd_mask):
        best_idx = np.argmax(fft_mag[pmd_mask]) + np.where(pmd_mask)[0][0]
        best_freq = frequencies[best_idx]
        best_period = 1.0 / best_freq
        dgd_fft = (lambda_mean*1e-9)**2 / (2 * c0 * best_period*1e-9) * 1e12
    else:
        dgd_fft = 0
    
    print(f"\n{'='*70}")
    print("COMPARISON")
    print(f"{'='*70}")
    print(f"\nDGD from extrema counting:     {dgd_extrema:.4f} ps")
    print(f"DGD from FFT (detrended):     {dgd_fft:.4f} ps")
    
    if dgd_extrema > 0:
        diff = 100 * abs(dgd_fft - dgd_extrema) / dgd_extrema
        print(f"Difference:                    {diff:.1f}%")
    
    # Create visualization
    print(f"\nGenerating plots...")
    
    fig, axes = plt.subplots(3, 1, figsize=(14, 10))
    
    # Plot 1: Raw spectrum
    ax = axes[0]
    ax.plot(wavelengths, spectrum, 'b-', linewidth=1.5)
    ax.set_ylabel('Power (dBm)', fontsize=10)
    ax.set_title(f'(a) Raw Spectrum - {len(peaks)} peaks, {len(valleys)} valleys', 
                 fontsize=11, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(wavelengths[0], wavelengths[-1])
    
    # Plot 2: Detrending
    ax = axes[1]
    ax.plot(wavelengths, spectrum_ac, 'gray', linewidth=1, alpha=0.5, label='Raw AC')
    ax.plot(wavelengths, poly_fit, 'orange', linewidth=2.5, label='Envelope fit')
    ax.plot(wavelengths, spectrum_detrended, 'g-', linewidth=1.5, label='Detrended')
    ax.axhline(0, color='k', linestyle=':', alpha=0.3)
    ax.set_ylabel('Amplitude', fontsize=10)
    ax.set_title('(b) Detrending: Removing Envelope', fontsize=11, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best', fontsize=9)
    ax.set_xlim(wavelengths[0], wavelengths[-1])
    
    # Plot 3: FFT comparison
    ax = axes[2]
    ax.semilogy(frequencies_orig, fft_mag_orig, 'b-', linewidth=1, alpha=0.5, label='Before detrending')
    ax.semilogy(frequencies, fft_mag, 'r-', linewidth=1.5, label='After detrending')
    ax.axvline(0.01, color='orange', linestyle='--', alpha=0.7, label='PMD range')
    ax.axvline(0.25, color='orange', linestyle='--', alpha=0.7)
    ax.set_xlabel('Frequency (nm⁻¹)', fontsize=10)
    ax.set_ylabel('FFT Magnitude (log)', fontsize=10)
    ax.set_title(f'(c) FFT Comparison: FFT={dgd_fft:.4f} ps vs Extrema={dgd_extrema:.4f} ps', 
                 fontsize=11, fontweight='bold')
    ax.grid(True, alpha=0.3, which='both')
    ax.legend(loc='best', fontsize=9)
    ax.set_xlim(0, 0.3)
    
    plt.tight_layout()
    
    output_file = filepath.replace('.csv', '_debug.png')
    plt.savefig(output_file, dpi=150, bbox_inches='tight')
    print(f"✓ Saved: {output_file}")
    
    print(f"\n{'='*70}\n")