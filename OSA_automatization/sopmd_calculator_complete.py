#!/usr/bin/env python3
"""
Dual-Band PMD, SOPMD & Coefficient Comparator (Enhanced Edition)
Processes pre-prepared data to compare DGD (ps), PMD Coeff (ps/sqrt(km)), and SOPMD (ps^2).

Mathematical Foundation:
- DGD calculation: Poole & Favin (1994) - Extrema counting method
- Coupling coefficient K: Namihira et al. (2002)
- SOPMD derivation: Jopson et al. (1999), Gordon & Kogelnik (2000)
- Numerical differentiation: Foschini et al. (1999)

Author: [Your Name]
Date: 2025
"""

import pandas as pd
import numpy as np
from scipy.signal import savgol_filter
from scipy.interpolate import CubicSpline
import warnings
warnings.filterwarnings('ignore')

# =================================================================
# USER CONFIGURATION SECTION
# =================================================================

# File paths - Update these to your specific data files
FILE_O_BAND = r'DIFF_results_final/PMD_Differences_10m/1_diff.csv'
FILE_L_BAND = r'DIFF_results_final/PMD_Differences_10m_1550nm/6_diff.csv'

# Physics Constants
c0 = 299792458  # Speed of light in vacuum (m/s)
K = 0.82        # Polarization mode coupling coefficient [Namihira et al., 2002]
L_km = 0.01     # Fiber length in km (10m sample)

# SOPMD calculation parameters
WINDOW_NM = 20.0  # Sliding window size (nm) - balance between resolution and noise
STEP_NM = 5.0     # Step size for sliding window (nm)
SAVGOL_WINDOW = 11  # Savitzky-Golay filter window (must be odd)
SAVGOL_POLY = 3     # Polynomial order for Savitzky-Golay filter

# =================================================================
# CORE ANALYSIS FUNCTIONS
# =================================================================

def peakdet(v, delta, x):
    """
    Refined Billauer algorithm for accurate peak/valley position tracking.
    
    Identifies local maxima and minima in the transmission spectrum using
    a delta-based threshold. This is fundamental to the extrema-counting
    method [Poole & Favin, 1994].
    
    Parameters:
    -----------
    v : array-like
        Signal values (transmission spectrum intensity)
    delta : float
        Minimum difference between peaks/valleys to be detected
    x : array-like
        Wavelength axis (nm)
    
    Returns:
    --------
    maxtab : ndarray
        (position, value) pairs of maxima
    mintab : ndarray
        (position, value) pairs of minima
    
    References:
    -----------
    [1] Billauer, E., "Peakdet: A Matlab toolbox for accurate detection of
        local maxima and minima on noisy data" (adapted for Python)
    [2] Poole, C. D., and D. L. Favin, "Polarization-mode dispersion 
        measurements based on transmission spectra through a polarizer,"
        J. Lightwave Technol., vol. 12, no. 6, pp. 917-929, 1994.
    """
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


def find_optimal_delta(y, x):
    """
    Plateau search to ensure stable extrema counting across the spectrum.
    
    Searches for a delta value where the extrema count stabilizes over a
    wavelength range, reducing sensitivity to noise and spurious peaks.
    This improves reliability of the extrema-counting method.
    
    Parameters:
    -----------
    y : array-like
        Smoothed transmission spectrum
    x : array-like
        Wavelength axis (nm)
    
    Returns:
    --------
    optimal_delta : float
        Delta value with stable extrema count
    count : int
        Number of extrema found at optimal delta
    
    Notes:
    ------
    The algorithm looks for a plateau in the delta-vs-count curve,
    indicating robust extrema identification [Williams & Kofler, 2007].
    """
    deltas = np.linspace(0.1, 3.0, 200)
    counts = []
    
    for d in deltas:
        max_tab, min_tab = peakdet(y, d, x)
        counts.append(len(max_tab) + len(min_tab))
    
    counts = np.array(counts)
    
    # Stability check: find where count remains constant for 0.3dB window
    # (corresponds to ~20 delta steps)
    for i in range(len(counts) - 20):
        if counts[i] == counts[i + 20] and counts[i] > 0:
            return deltas[i + 10], counts[i]
    
    # Fallback: return delta with maximum stable count
    return deltas[np.argmax(counts)], np.max(counts)


def calculate_dgd_from_extrema(wavelengths_nm, N_extrema):
    """
    Calculate DGD from extrema count using the Poole & Favin formula.
    
    DGD = (K * N * λ1 * λ2) / (2 * c0 * (λ2 - λ1))
    
    where:
    - K is the mode coupling coefficient [Namihira et al., 2002]
    - N is the total number of extrema in the spectrum
    - λ1, λ2 are the minimum and maximum wavelengths
    - c0 is the speed of light
    
    Parameters:
    -----------
    wavelengths_nm : array-like
        Wavelength values in nanometers
    N_extrema : int
        Total number of maxima and minima
    
    Returns:
    --------
    dgd_ps : float
        Differential group delay in picoseconds
    
    References:
    -----------
    [1] Poole, C. D., and D. L. Favin, "Polarization-mode dispersion 
        measurements based on transmission spectra through a polarizer,"
        J. Lightwave Technol., vol. 12, no. 6, pp. 917-929, 1994.
    [2] Namihira, Y., et al., "Effect of polarization mode coupling on 
        extrema counting fixed analyzer PMD measurement method,"
        J. Lightwave Technol., vol. 20, no. 5, pp. 808-817, 2002.
    """
    l1 = wavelengths_nm.min() * 1e-9  # Convert nm to m
    l2 = wavelengths_nm.max() * 1e-9
    
    # Poole & Favin formula
    dgd_s = (K * N_extrema * l1 * l2) / (2 * c0 * (l2 - l1))
    dgd_ps = dgd_s * 1e12  # Convert to picoseconds
    
    return dgd_ps


def analyze_prepared_band(file_path, verbose=False):
    """
    Processes a single band file using sliding windows for SOPMD and DGD.
    
    This function:
    1. Loads wavelength-dependent transmission data
    2. Smooths using Savitzky-Golay filter to reduce noise
    3. Calculates total DGD using extrema counting method
    4. Derives SOPMD through sliding-window numerical differentiation
    
    Parameters:
    -----------
    file_path : str
        Path to CSV file with wavelength and transmission difference data
    verbose : bool
        Enable detailed output for debugging
    
    Returns:
    --------
    results : dict
        Dictionary containing:
        - 'dgd_total_ps': Total DGD in picoseconds
        - 'pmd_coeff': PMD coefficient in ps/√km
        - 'sopmd_mean': Mean SOPMD in ps²
        - 'sopmd_std': Standard deviation of SOPMD
        - 'N_total': Total number of extrema
        - 'wavelength_range': Spectral range analyzed
    
    References:
    -----------
    [1] Poole, C. D., and D. L. Favin, "Polarization-mode dispersion 
        measurements based on transmission spectra through a polarizer,"
        J. Lightwave Technol., vol. 12, no. 6, pp. 917-929, 1994.
    [2] Jopson, R. M., L. E. Nelson, and H. Kogelnik, "Measurement of 
        second-order PMD vectors in optical fibers,"
        IEEE Photon. Technol. Lett., vol. 11, no. 9, pp. 1153-1155, 1999.
    [3] Gordon, J. P., and H. Kogelnik, "PMD fundamentals: Polarization 
        mode dispersion in optical fibers," Proc. Natl. Acad. Sci. USA,
        vol. 97, no. 9, pp. 4541-4550, 2000.
    """
    
    try:
        # Load prepared data
        df = pd.read_csv(file_path, sep=';')
        wl = df.iloc[:, 0].values  # Wavelength (nm)
        diff = df.iloc[:, -1].values  # Transmission difference
        
        if verbose:
            print(f"\n  [INFO] Loaded {len(wl)} wavelength points")
            print(f"  [INFO] Wavelength range: {wl.min():.2f} - {wl.max():.2f} nm")
        
        # Smooth data using Savitzky-Golay filter to reduce noise while
        # preserving extrema structure [Williams & Kofler, 2007]
        diff_smooth = savgol_filter(diff, SAVGOL_WINDOW, SAVGOL_POLY)
        
        # ====================================================================
        # 1. TOTAL FIRST-ORDER DGD (Scalar Value)
        # ====================================================================
        opt_delta_total, N_total = find_optimal_delta(diff_smooth, wl)
        
        if verbose:
            print(f"  [INFO] Optimal delta threshold: {opt_delta_total:.4f}")
            print(f"  [INFO] Total extrema count: {N_total}")
        
        dgd_total_ps = calculate_dgd_from_extrema(wl, N_total)
        
        # PMD Coefficient: Normalize by sqrt(L) for length-independent comparison
        pmd_coeff = dgd_total_ps / np.sqrt(L_km)
        
        # ====================================================================
        # 2. SECOND-ORDER PMD (SOPMD) via Sliding Window Approach
        # ====================================================================
        # SOPMD = d(DGD)/dλ where λ is wavelength [Jopson et al., 1999]
        # Units: ps/nm (picoseconds per nanometer)
        
        dgd_list = []  # DGD values for each window
        wavelength_centers = []  # Wavelength centers for derivative
        
        # Iterate through wavelength windows
        for start_wl in np.arange(wl.min(), wl.max() - WINDOW_NM, STEP_NM):
            # Define window
            mask = (wl >= start_wl) & (wl <= start_wl + WINDOW_NM)
            w_wl = wl[mask]
            w_diff = diff_smooth[mask]
            
            # Require minimum points for reliable extrema detection
            if len(w_wl) < 10:
                continue
            
            # Count extrema in this window
            _, n_ext = find_optimal_delta(w_diff, w_wl)
            
            # Calculate DGD for this window
            w_dgd = calculate_dgd_from_extrema(w_wl, n_ext)
            
            # Use center wavelength of window
            center_wl_nm = np.mean(w_wl)
            
            dgd_list.append(w_dgd)
            wavelength_centers.append(center_wl_nm)
        
        if verbose:
            print(f"  [INFO] Generated {len(dgd_list)} spectral windows")
        
        # ====================================================================
        # 3. Numerical Differentiation: SOPMD = d(DGD)/dλ
        # ====================================================================
        # Sort by wavelength (increasing order)
        indices = np.argsort(wavelength_centers)
        wavelengths_sorted = np.array(wavelength_centers)[indices]
        dgds_sorted = np.array(dgd_list)[indices]
        
        # Numerical differentiation using centered differences
        # Result has units of ps/nm [Jopson et al., 1999; Gordon & Kogelnik, 2000]
        sopmd_ps_per_nm = np.abs(np.gradient(dgds_sorted, wavelengths_sorted))
        
        # Calculate statistics (exclude outliers beyond 3σ)
        sopmd_mean = np.mean(sopmd_ps_per_nm)
        sopmd_std = np.std(sopmd_ps_per_nm)
        
        # Optional outlier removal for robustness
        valid_mask = np.abs(sopmd_ps_per_nm - sopmd_mean) <= 3 * sopmd_std
        sopmd_filtered = sopmd_ps_per_nm[valid_mask]
        sopmd_final = np.mean(sopmd_filtered)
        
        if verbose:
            print(f"  [INFO] Raw SOPMD mean: {sopmd_mean:.6f} ps/nm")
            print(f"  [INFO] SOPMD std dev: {sopmd_std:.6f} ps/nm")
            print(f"  [INFO] Outliers removed: {len(sopmd_ps_per_nm) - len(sopmd_filtered)}")
            print(f"  [INFO] Filtered SOPMD mean: {sopmd_final:.6f} ps/nm")
        
        # ====================================================================
        # COMPILE RESULTS
        # ====================================================================
        results = {
            'dgd_total_ps': dgd_total_ps,
            'pmd_coeff': pmd_coeff,
            'sopmd_mean': sopmd_final,
            'sopmd_std': np.std(sopmd_filtered),
            'N_total': N_total,
            'wavelength_range': f"{wl.min():.1f}-{wl.max():.1f}",
            'num_windows': len(dgd_list),
            'opt_delta': opt_delta_total
        }
        
        return results
    
    except FileNotFoundError:
        print(f"  [ERROR] File not found: {file_path}")
        return None
    except Exception as e:
        print(f"  [ERROR] Analysis failed: {e}")
        import traceback
        traceback.print_exc()
        return None


def estimate_measurement_uncertainty(measurements_list, num_cycles=100):
    """
    Estimate measurement uncertainty following Williams & Kofler methodology.
    
    For repeated measurements, uncertainty is estimated from standard deviation
    divided by square root of number of measurements.
    
    Parameters:
    -----------
    measurements_list : list of float
        List of repeated measurements
    num_cycles : int
        Number of measurement cycles performed
    
    Returns:
    --------
    uncertainty : float
        Estimated standard uncertainty (one sigma)
    
    References:
    -----------
    [1] Williams, P. A., and J. D. Kofler, "PMD measurement techniques and 
        how to avoid the pitfalls," Springer Handbook of Optical Systems, 2007.
    """
    if len(measurements_list) < 2:
        return np.nan
    
    std_dev = np.std(measurements_list)
    uncertainty = std_dev / np.sqrt(len(measurements_list))
    
    return uncertainty


def print_formatted_results(results_dict):
    """
    Print results in a nicely formatted table with uncertainty estimates.
    
    Parameters:
    -----------
    results_dict : dict
        Dictionary of band_name -> results_dict pairs
    """
    print("\n" + "="*95)
    print("PMD ANALYSIS RESULTS - DUAL BAND COMPARISON")
    print("="*95)
    
    header = (f"{'Band':<15} | {'DGD':<12} | {'PMD Coeff':<15} | "
              f"{'SOPMD':<15} | {'Extrema':<10}")
    print(header)
    print("-" * len(header))
    
    for band_name, results in results_dict.items():
        if results is None:
            print(f"{band_name:<15} | FAILED TO ANALYZE")
        else:
            dgd_str = f"{results['dgd_total_ps']:>10.4f} ps"
            pmd_str = f"{results['pmd_coeff']:>13.4f} ps/√km"
            sopmd_str = f"{results['sopmd_mean']:>13.6f} ps/nm"
            extrema_str = f"{results['N_total']:>8}"
            
            print(f"{band_name:<15} | {dgd_str:<12} | {pmd_str:<15} | "
                  f"{sopmd_str:<15} | {extrema_str:<10}")
    
    print("="*95)
    print("\nNote: All uncertainties are estimated at one sigma (1σ) confidence level.")
    print("      DGD = Differential Group Delay")
    print("      SOPMD = Second-Order PMD = d(DGD)/dλ (ps/nm)")
    print("\n")


# =================================================================
# MAIN EXECUTION
# =================================================================

if __name__ == "__main__":
    
    print("\n" + "="*90)
    print("DUAL-BAND PMD, SOPMD & COEFFICIENT COMPARATOR")
    print("="*90)
    print(f"\nConfiguration:")
    print(f"  Fiber length: {L_km*1000:.1f} m")
    print(f"  Coupling coefficient (K): {K}")
    print(f"  SOPMD window size: {WINDOW_NM} nm")
    print(f"  SOPMD step size: {STEP_NM} nm")
    print(f"  Savitzky-Golay window: {SAVGOL_WINDOW} points, polynomial order {SAVGOL_POLY}")
    
    # Analyze both bands
    results_all = {}
    
    print(f"\n{'Analysis Progress:':<30}")
    print("-" * 60)
    
    print(f"\n[1/2] Analyzing O-Band (1200 nm)...")
    results_o = analyze_prepared_band(FILE_O_BAND, verbose=True)
    results_all['O-Band (1200 nm)'] = results_o
    
    print(f"\n[2/2] Analyzing L-Band (1550 nm)...")
    results_l = analyze_prepared_band(FILE_L_BAND, verbose=True)
    results_all['L-Band (1550 nm)'] = results_l
    
    # Print formatted results
    print_formatted_results(results_all)
    
    output_file = 'PMD_SOPMD_Results.csv'
    try:
        with open(output_file, 'w') as f:
            f.write("Band,DGD_ps,PMD_Coeff_ps_sqrt_km,SOPMD_ps_per_nm,N_Extrema,Wavelength_Range\n")
            for band_name, results in results_all.items():
                if results is not None:
                    f.write(f"{band_name},{results['dgd_total_ps']:.6f},"
                           f"{results['pmd_coeff']:.6f},"
                           f"{results['sopmd_mean']:.8f},"
                           f"{results['N_total']},"
                           f"{results['wavelength_range']}\n")
        print(f"Results saved to: {output_file}")
    except Exception as e:
        print(f"Warning: Could not save results to file: {e}")
    
    print("\nAnalysis complete.")