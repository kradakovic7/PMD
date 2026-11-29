"""
PMD Fixed-Analyzer Analysis Pipeline
=====================================
IEC 60793-1-48 Method A — multi-file averaging edition.

This version uses STABLE-PLATEAU threshold selection for extrema
detection (matching the thesis, §"Algoritem stabilnega platoja")
instead of a fixed prominence fraction, and the Savitzky-Golay
window is 11 to match §"Predobdelava signala".

USAGE
-----
Single file:
  python pmd_analysis.py data.csv

Folder of files (all .txt and .csv processed):
  python pmd_analysis.py path/to/folder/

Explicit list:
  python pmd_analysis.py file1.csv file2.csv file3.csv ...

CONFIGURATION
-------------
Edit the block below.  The most important settings are:

  START_WAVELENGTH / STOP_WAVELENGTH  — analysis band in nm
  FIBER_LENGTH_M                      — physical fibre length
  TARGET_WL_NM                        — extrapolation target

For different fibre lengths just change FIBER_LENGTH_M before running.
"""

import os
import sys
import glob
import warnings
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter, find_peaks
from scipy.interpolate import CubicSpline

warnings.filterwarnings("ignore")

# ╔══════════════════════════════════════════════════════════════╗
# ║                     C O N F I G U R A T I O N               ║
# ╚══════════════════════════════════════════════════════════════╝

# ── Analysis wavelength window (nm) ──────────────────────────────
START_WAVELENGTH = 1240.0
STOP_WAVELENGTH  = 1395.0

# ── Fibre parameters ─────────────────────────────────────────────
FIBER_LENGTH_M = 30.0       # physical fibre length (metres)
K_FACTOR       = 0.82        # 1.0 = short EDF (deterministic); 0.82 = long random-coupled

# ── Extrapolation target ─────────────────────────────────────────
TARGET_WL_NM = 1490.0

# ── SOPMD sub-band analysis ───────────────────────────────────────
# Adaptive sub-band count: N = max(2, floor(E / EXTREMA_PER_BAND_TARGET))
# Examples: 10m (E~11) -> N=2,  20m (E~20) -> N=3,  30m (E~35) -> N=5
EXTREMA_PER_BAND_TARGET = 7   # target extrema per sub-band for reliable PCD

# ── Signal processing ─────────────────────────────────────────────
SG_WINDOW          = 21     # Savitzky-Golay window (must be odd, >= 5) — matches thesis
SG_POLY            = 3      # SG polynomial order
PROMINENCE_FRAC    = 0.08   # FALLBACK threshold if no stable plateau is found
BASELINE_POLY_DEG  = 5      # polynomial degree for spectral envelope removal
FFT_THRESHOLD_MULT = 2.0    # noise-floor multiplier for FFT spike detection

# ── Stable-plateau threshold selection ────────────────────────────
# Signal is normalised to unit peak-to-peak before detection, so the
# prominence scan range is expressed as a fraction of the full swing
# (analogue of the 0.1–3.0 dB scan with 0.3 dB minimum plateau width
# used on the dB-domain signal in the main measurement pipeline).
PROM_MIN, PROM_MAX, PROM_STEPS = 0.02, 0.60, 200
W_STAB = 0.06   # required plateau width (~20 consecutive scan steps)

# ── Output ────────────────────────────────────────────────────────
OUT_DIR = "estimate_results_plateau_30m_sg_window_21_absorption_test_22_6_2026"

# ── Physical constant ─────────────────────────────────────────────
C_MS = 2.99792458e8         # speed of light (m/s)


# ╔══════════════════════════════════════════════════════════════╗
# ║                     C O R E  F U N C T I O N S              ║
# ╚══════════════════════════════════════════════════════════════╝

# ── I/O ──────────────────────────────────────────────────────────

def load_file(filepath):
    """
    Load an OSA data file (.txt or .csv).
    Expected columns: Wavelength ; Intensity_Meas ; Intensity_Ref ; Difference_dB
    Delimiter is auto-detected (semicolon or comma).
    Returns (wavelength_nm, R_linear) where R = 10^(Difference_dB / 10).
    """
    delim = ";"
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.lower().startswith("wave"):
                continue
            delim = "," if line.count(",") >= line.count(";") else ";"
            break

    wl, diff_db = [], []
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.lower().startswith("wave"):
                continue
            parts = line.split(delim)
            if len(parts) < 4:
                continue
            try:
                wl.append(float(parts[0]))
                diff_db.append(float(parts[3]))
            except ValueError:
                continue
    if not wl:
        raise ValueError(f"No valid data rows found in {filepath}")
    wl      = np.array(wl,      dtype=float)
    diff_db = np.array(diff_db, dtype=float)
    R = 10.0 ** (diff_db / 10.0)
    return wl, R


def extract_band(wl, R, start_nm, stop_nm):
    mask = (wl >= start_nm) & (wl <= stop_nm)
    if mask.sum() < 10:
        raise ValueError(
            f"Only {mask.sum()} points in [{start_nm}, {stop_nm}] nm. "
            "Check START_WAVELENGTH / STOP_WAVELENGTH."
        )
    return wl[mask].copy(), R[mask].copy()


# ── Baseline removal ─────────────────────────────────────────────

def remove_baseline(wl, R):
    x = 2.0 * (wl - wl[0]) / (wl[-1] - wl[0]) - 1.0
    coeffs   = np.polyfit(x, R, deg=BASELINE_POLY_DEG)
    baseline = np.polyval(coeffs, x)
    residual = R - baseline
    pp = np.ptp(residual)
    return (residual / pp) if pp > 0 else residual


# ── Stable-plateau threshold selection ───────────────────────────

def stable_plateau_prominence(R_smooth):
    """
    Scan prominence thresholds and return the centre of the first
    stable plateau in N_ext(delta), i.e. the first interval of width
    >= W_STAB over which the total extrema count stays constant and
    nonzero.  Falls back to PROMINENCE_FRAC * ptp if no plateau is
    found.
    """
    scan = np.linspace(PROM_MIN, PROM_MAX, PROM_STEPS)
    counts = np.empty(len(scan), dtype=int)
    for i, d in enumerate(scan):
        p, _ = find_peaks( R_smooth, prominence=d)
        v, _ = find_peaks(-R_smooth, prominence=d)
        counts[i] = len(p) + len(v)

    i = 0
    while i < len(counts):
        j = i
        while j + 1 < len(counts) and counts[j + 1] == counts[i]:
            j += 1
        if counts[i] > 0 and scan[j] - scan[i] >= W_STAB:
            return scan[(i + j) // 2]          # plateau centre
        i = j + 1

    return PROMINENCE_FRAC * np.ptp(R_smooth)  # fallback: old behaviour


# ── Method 1: Extrema counting (IEC A.3.1) ───────────────────────

def extrema_count(wl, R_norm, k=1.0):
    R_smooth = savgol_filter(R_norm, window_length=SG_WINDOW, polyorder=SG_POLY)
    prom = stable_plateau_prominence(R_smooth)

    peaks,   _ = find_peaks( R_smooth, prominence=prom)
    valleys, _ = find_peaks(-R_smooth, prominence=prom)
    E = len(peaks) + len(valleys)

    lam1 = wl[0]  * 1e-9
    lam2 = wl[-1] * 1e-9
    dlam = (wl[-1] - wl[0]) * 1e-9

    dgd_ps = k * E * lam1 * lam2 / (2.0 * C_MS * dlam) * 1e12
    return dgd_ps, E, peaks, valleys, R_smooth


# ── Method 2: FFT (IEC A.3.2) ─────────────────────────────────────

def _next_pow2(n):
    return 1 << (n - 1).bit_length()


def fft_method(wl, R_norm):
    freq  = C_MS / (wl * 1e-9)
    N     = _next_pow2(len(wl))
    f_uni = np.linspace(freq[-1], freq[0], N)
    R_uni = CubicSpline(freq[::-1], R_norm[::-1])(f_uni)

    win   = np.hanning(N)
    R_win = (R_uni - R_uni.mean()) * win

    P     = np.abs(np.fft.rfft(R_win, n=N)) ** 2
    df    = abs(f_uni[1] - f_uni[0])
    tau   = np.fft.rfftfreq(N, d=df) * 1e12

    noise  = np.sqrt(np.mean(P[N // 6:]))
    smask  = (P > FFT_THRESHOLD_MULT * noise) & (tau > 0)

    if np.any(smask):
        idxs = np.where(smask)[0]
        gaps = np.where(np.diff(idxs) > 3)[0]
        if len(gaps):
            idxs = idxs[:gaps[0] + 1]
        sm = np.zeros(len(P), dtype=bool)
        sm[idxs] = True
        dgd_ps = np.sum(P[sm] * tau[sm]) / np.sum(P[sm])
    else:
        sm, dgd_ps = smask, 0.0

    return dgd_ps, tau, P, sm


# ── SOPMD sub-band PCD ────────────────────────────────────────────

def subband_sopmd(wl, R, n_bands, k=1.0):
    lo0, hi0 = wl[0], wl[-1]
    bw = (hi0 - lo0) / n_bands
    centers, dgds, flags = [], [], []

    for i in range(n_bands):
        lo = lo0 + i * bw
        hi = lo + bw
        mask = (wl >= lo) & (wl <= hi)
        if mask.sum() < 15:
            continue
        wl_b = wl[mask]
        R_b  = remove_baseline(wl_b, R[mask])
        dgd, E, *_ = extrema_count(wl_b, R_b, k)
        centers.append((lo + hi) / 2.0)
        dgds.append(dgd)
        flags.append("OK" if E >= 5 else ("FEW" if E >= 2 else "ZERO"))

    centers = np.array(centers)
    dgds    = np.array(dgds)
    omega   = 2.0 * np.pi * C_MS / (centers * 1e-9)
    pcd     = np.gradient(dgds * 1e-12, omega)

    return centers, dgds, pcd, flags


# ── Cross-band extrapolation ──────────────────────────────────────

def extrapolate(dgd_ref_ps, pcd_s2, pcd_flags,
                center_ref_nm, target_nm=1550.0):
    w1 = 2.0 * np.pi * C_MS / (center_ref_nm * 1e-9)
    w2 = 2.0 * np.pi * C_MS / (target_nm * 1e-9)
    dw = w2 - w1

    ok = np.array([f == "OK" for f in pcd_flags])
    if np.any(ok):
        pcd_mean = float(np.mean(pcd_s2[ok]))
        pred = dgd_ref_ps + pcd_mean * dw * 1e12
        note = "Taylor (PCD from reliable sub-bands)"
    else:
        pcd_mean = 0.0
        pred = dgd_ref_ps
        note = "Flat-Dng fallback (no reliable sub-band PCD)"

    if pred < 0:
        pred = abs(pred)
        note += " [sign reversed - treat as lower bound]"

    return pred, dw, pcd_mean, note


def delta_ng(dgd_ps):
    return C_MS * dgd_ps * 1e-12 / FIBER_LENGTH_M


# ╔══════════════════════════════════════════════════════════════╗
# ║           P E R - F I L E   A N A L Y S I S                 ║
# ╚══════════════════════════════════════════════════════════════╝

def analyse_one(filepath):
    try:
        wl_full, R_full = load_file(filepath)
        wl, R = extract_band(wl_full, R_full, START_WAVELENGTH, STOP_WAVELENGTH)
    except Exception as e:
        print(f"  [SKIP] {os.path.basename(filepath)}: {e}")
        return None

    R_norm = remove_baseline(wl, R)

    dgd_e, E, peaks, valleys, R_smooth = extrema_count(wl, R_norm, K_FACTOR)
    dgd_f, tau_ps, P_tau, spike_mask   = fft_method(wl, R_norm)

    n_bands = max(2, int(E / EXTREMA_PER_BAND_TARGET))  # adaptive: ~7 extrema/band
    band_c, dgd_b, pcd_b, flags        = subband_sopmd(wl, R, n_bands, K_FACTOR)

    dgd_best = (0.5 * (dgd_e + dgd_f) if dgd_e > 0 and dgd_f > 0
                else max(dgd_e, dgd_f))

    # Prediction base: extrema-count DGD (same estimator as the direct
    # measurement in the extended L-band).  FFT retained as internal QA.
    pred, dw, pcd_used, note = extrapolate(
        dgd_e, pcd_b, flags,
        center_ref_nm=float(np.mean(wl)),
        target_nm=TARGET_WL_NM
    )

    return {
        "file"          : os.path.basename(filepath),
        "wl"            : wl,
        "R_full"        : R_full,
        "wl_full"       : wl_full,
        "R_norm"        : R_norm,
        "R_smooth"      : R_smooth,
        "peaks"         : peaks,
        "valleys"       : valleys,
        "tau_ps"        : tau_ps,
        "P_tau"         : P_tau,
        "spike_mask"    : spike_mask,
        "dgd_extrema_ps": dgd_e,
        "dgd_fft_ps"    : dgd_f,
        "dgd_best_ps"   : dgd_best,
        "delta_ng"      : delta_ng(dgd_e),
        "E"             : E,
        "n_bands"       : n_bands,
        "band_centers"  : band_c,
        "dgd_bands"     : dgd_b,
        "pcd_s2"        : pcd_b,
        "pcd_flags"     : flags,
        "dgd_pred_ps"   : pred,
        "pcd_used"      : pcd_used,
        "extrap_note"   : note,
    }


# ╔══════════════════════════════════════════════════════════════╗
# ║                  P L O T T I N G                             ║
# ╚══════════════════════════════════════════════════════════════╝

BG, PANEL, BORDER = "#0e1117", "#1a1d27", "#3a3f52"
TEXT, TITLE_C     = "#c8d0e0", "#e0e6f0"
CYAN, ORANGE, GREEN, RED, PURPLE = "#4fc3f7", "#ffb347", "#69d98e", "#ff6b6b", "#c39ef5"
YELLOW = "#f7e347"

def _ax(ax):
    ax.set_facecolor(PANEL)
    ax.tick_params(colors=TEXT, labelsize=8)
    for sp in ax.spines.values():
        sp.set_edgecolor(BORDER)

KLEG = dict(facecolor=PANEL, edgecolor=BORDER, labelcolor=TEXT, fontsize=7)


def plot_per_file(res, idx):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), facecolor=BG)
    for ax in axes.flat:
        _ax(ax)

    ax = axes[0, 0]
    ax.plot(res["wl_full"],
            10 * np.log10(np.clip(res["R_full"], 1e-10, None)),
            color=CYAN, lw=0.6, alpha=0.7)
    ax.axvspan(START_WAVELENGTH, STOP_WAVELENGTH, color=ORANGE, alpha=0.13,
               label="Analysis window")
    ax.set_title(f"Full scan  —  {res['file']}", color=TITLE_C, fontsize=9)
    ax.set_xlabel("Wavelength (nm)", color=TEXT)
    ax.set_ylabel("R(lambda) dB", color=TEXT)
    ax.legend(**KLEG)

    ax = axes[0, 1]
    wl = res["wl"]
    ax.plot(wl, res["R_norm"],   color=CYAN,  lw=0.7, alpha=0.4, label="Normalised R")
    ax.plot(wl, res["R_smooth"], color=GREEN, lw=1.3, label="SG-smoothed")
    if len(res["peaks"]):
        ax.plot(wl[res["peaks"]],   res["R_smooth"][res["peaks"]],
                "^", color=ORANGE, ms=5, label=f"Max ({len(res['peaks'])})")
    if len(res["valleys"]):
        ax.plot(wl[res["valleys"]], res["R_smooth"][res["valleys"]],
                "v", color=RED, ms=5, label=f"Min ({len(res['valleys'])})")
    ax.axhline(0, color=BORDER, lw=0.8, ls="--")
    ax.set_title(
        f"E={res['E']}  N_bands={res['n_bands']}  "
        f"DGD={res['dgd_extrema_ps']:.3f}ps (ext) / "
        f"{res['dgd_fft_ps']:.3f}ps (FFT)",
        color=TITLE_C, fontsize=9)
    ax.set_xlabel("Wavelength (nm)", color=TEXT)
    ax.set_ylabel("Normalised R(lambda)", color=TEXT)
    ax.legend(**KLEG)

    ax = axes[1, 0]
    best = max(res["dgd_extrema_ps"], res["dgd_fft_ps"], 0.05)
    xlim = max(8 * best, 0.5)
    m = res["tau_ps"] <= xlim
    ax.semilogy(res["tau_ps"][m], res["P_tau"][m], color=PURPLE, lw=0.9)
    sm = res["spike_mask"] & m
    if np.any(sm):
        ax.semilogy(res["tau_ps"][sm], res["P_tau"][sm],
                    color=ORANGE, lw=2, label="Spike")
    ax.axvline(res["dgd_fft_ps"],     color=RED,   ls="--", lw=1.2,
               label=f"FFT={res['dgd_fft_ps']:.3f}ps")
    ax.axvline(res["dgd_extrema_ps"], color=GREEN, ls=":",  lw=1.2,
               label=f"Ext={res['dgd_extrema_ps']:.3f}ps")
    ax.set_title("FFT  P(tau)", color=TITLE_C, fontsize=9)
    ax.set_xlabel("Delay tau (ps)", color=TEXT)
    ax.set_ylabel("|FFT|^2 (log)", color=TEXT)
    ax.legend(**KLEG)

    ax = axes[1, 1]
    cmap = {"OK": GREEN, "FEW": ORANGE, "ZERO": RED}
    bc, db, fl = res["band_centers"], res["dgd_bands"], res["pcd_flags"]
    bw = (bc[1] - bc[0]) * 0.65 if len(bc) > 1 else 10.0
    for c, d, f in zip(bc, db, fl):
        ax.bar(c, d, width=bw, color=cmap[f], edgecolor=BG, lw=0.4)
    ax.axhline(res["dgd_extrema_ps"], color=CYAN, ls="--", lw=1.2,
               label=f"Ext={res['dgd_extrema_ps']:.3f}ps")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=GREEN, label="OK>=5"),
                        Patch(color=ORANGE, label="FEW 2-4"),
                        Patch(color=RED, label="ZERO<2")] +
              ax.get_legend_handles_labels()[0], **KLEG)
    ax.set_title(f"Sub-band DGD  (N_bands={res['n_bands']})", color=TITLE_C, fontsize=9)
    ax.set_xlabel("Band centre (nm)", color=TEXT)
    ax.set_ylabel("DGD (ps)", color=TEXT)

    fig.suptitle(
        f"File {idx+1}  |  L={FIBER_LENGTH_M}m  |  K={K_FACTOR}  |  "
        f"Band {START_WAVELENGTH:.0f}-{STOP_WAVELENGTH:.0f} nm",
        color=TITLE_C, fontsize=10, y=1.01)
    fig.tight_layout(pad=1.8)
    path = os.path.join(OUT_DIR, f"pmd_file_{idx+1:03d}.png")
    fig.savefig(path, dpi=120, bbox_inches="tight", facecolor=BG)
    plt.close(fig)
    return path


def plot_summary(results):
    dgd_ref   = np.array([r["dgd_extrema_ps"] for r in results])
    dgd_pred  = np.array([r["dgd_pred_ps"]    for r in results])
    dng_vals  = np.array([r["delta_ng"]       for r in results])
    n_files   = len(results)
    file_idx  = np.arange(1, n_files + 1)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), facecolor=BG)
    for ax in axes.flat:
        _ax(ax)

    def hist(ax, data, label, color, unit="ps"):
        mu = float(data.mean())
        sd = float(data.std(ddof=1)) if len(data) > 1 else 0.0
        n_bins = max(5, min(20, n_files // 3))
        ax.hist(data, bins=n_bins, color=color, edgecolor=BG, alpha=0.85)
        ax.axvline(mu,      color="white", lw=1.5, ls="--", label=f"Mean={mu:.4f} {unit}")
        ax.axvline(mu - sd, color=ORANGE,  lw=1.0, ls=":",  label=f"+-1sigma={sd:.4f} {unit}")
        ax.axvline(mu + sd, color=ORANGE,  lw=1.0, ls=":")
        ax.set_title(label, color=TITLE_C, fontsize=10)
        ax.set_xlabel(f"DGD ({unit})", color=TEXT)
        ax.set_ylabel("Count", color=TEXT)
        ax.legend(**KLEG)

    hist(axes[0, 0], dgd_ref,  "DGD distribution  (O-band, extrema)", CYAN)
    hist(axes[0, 1], dgd_pred, f"DGD distribution  @{TARGET_WL_NM:.0f} nm (predicted)", ORANGE)

    ax = axes[1, 0]
    ax.scatter(file_idx, dgd_ref, color=CYAN, s=20, zorder=3)
    ax.axhline(dgd_ref.mean(), color=GREEN, lw=1.5, ls="--",
               label=f"Mean={dgd_ref.mean():.4f} ps")
    ax.fill_between(file_idx,
                    dgd_ref.mean() - dgd_ref.std(ddof=1),
                    dgd_ref.mean() + dgd_ref.std(ddof=1),
                    color=GREEN, alpha=0.12, label="+-1sigma band")
    ax.set_title("Per-file DGD (O-band, extrema)", color=TITLE_C, fontsize=10)
    ax.set_xlabel("File index", color=TEXT)
    ax.set_ylabel("DGD (ps)", color=TEXT)
    ax.legend(**KLEG)

    ax = axes[1, 1]
    ax.scatter(file_idx, dng_vals * 1e6, color=PURPLE, s=20, zorder=3)
    ax.axhline(dng_vals.mean() * 1e6, color=GREEN, lw=1.5, ls="--",
               label=f"Mean={dng_vals.mean():.3e}")
    ax.set_title("Per-file  Delta_ng  (O-band)", color=TITLE_C, fontsize=10)
    ax.set_xlabel("File index", color=TEXT)
    ax.set_ylabel("Delta_ng  (x10^-6)", color=TEXT)
    ax.legend(**KLEG)

    fig.suptitle(
        f"ENSEMBLE SUMMARY  —  {n_files} files  |  L={FIBER_LENGTH_M} m  |  "
        f"K={K_FACTOR}  |  Band {START_WAVELENGTH:.0f}-{STOP_WAVELENGTH:.0f} nm",
        color=TITLE_C, fontsize=11, y=1.01)
    fig.tight_layout(pad=2.0)
    path = os.path.join(OUT_DIR, "pmd_summary.png")
    fig.savefig(path, dpi=150, bbox_inches="tight", facecolor=BG)
    plt.close(fig)
    return path


# ╔══════════════════════════════════════════════════════════════╗
# ║                  M A I N   P I P E L I N E                  ║
# ╚══════════════════════════════════════════════════════════════╝

def collect_files(args):
    DATA_EXTS = ("*.txt", "*.csv")
    paths = []
    for arg in args:
        if os.path.isdir(arg):
            for pat in DATA_EXTS:
                paths.extend(sorted(glob.glob(os.path.join(arg, pat))))
        elif "*" in arg or "?" in arg:
            paths.extend(sorted(glob.glob(arg)))
        else:
            paths.append(arg)
    seen, unique = set(), []
    for p in paths:
        if p not in seen:
            seen.add(p)
            unique.append(p)
    return unique


def print_stats(label, values):
    arr = np.array(values, dtype=float)
    n   = int(len(arr))
    mu  = float(arr.mean())
    sd  = float(arr.std(ddof=1)) if n > 1 else 0.0
    sem = sd / float(np.sqrt(n)) if n > 1 else 0.0
    ci  = 1.96 * sem
    print(f"  {label:<35}: {mu:.4f}  +-{sd:.4f} (1sigma)  "
          f"[95% CI: {mu-ci:.4f} - {mu+ci:.4f}]  n={n}")
    return mu, sd


def run(file_list):
    SEP = "=" * 66
    os.makedirs(OUT_DIR, exist_ok=True)

    print(SEP)
    print("  PMD FIXED-ANALYZER ANALYSIS  (IEC 60793-1-48 Method A)")
    print(SEP)
    print(f"  Analysis band : {START_WAVELENGTH} - {STOP_WAVELENGTH} nm")
    print(f"  Fiber length  : {FIBER_LENGTH_M} m")
    print(f"  k-factor      : {K_FACTOR}")
    print(f"  Target WL     : {TARGET_WL_NM} nm")
    print(f"  Sub-bands     : adaptive (target {EXTREMA_PER_BAND_TARGET} extrema/band)")
    print(f"  Threshold     : stable plateau "
          f"(scan {PROM_MIN}-{PROM_MAX}, {PROM_STEPS} steps, W_stab={W_STAB})")
    print(f"  Files to process: {len(file_list)}")
    print()

    results  = []
    per_file_plots = []
    for idx, fpath in enumerate(file_list):
        fname = os.path.basename(fpath)
        print(f"  [{idx+1:>3}/{len(file_list)}]  {fname}")

        res = analyse_one(fpath)
        if res is None:
            continue
        results.append(res)

        agree = (abs(res["dgd_extrema_ps"] - res["dgd_fft_ps"]) /
                 (0.5 * (res["dgd_extrema_ps"] + res["dgd_fft_ps"]) + 1e-15) * 100
                 if (res["dgd_extrema_ps"] > 0 and res["dgd_fft_ps"] > 0) else 999)
        flag  = "✓" if agree < 20 else "⚠"

        print(f"         E={res['E']:>3}  N_bands={res['n_bands']}  "
              f"DGD_ext={res['dgd_extrema_ps']:.3f}ps  "
              f"DGD_fft={res['dgd_fft_ps']:.3f}ps  "
              f"agree={agree:.0f}%{flag}  "
              f"pred@{TARGET_WL_NM:.0f}nm={res['dgd_pred_ps']:.3f}ps")

        pp = plot_per_file(res, idx)
        per_file_plots.append(pp)

    if not results:
        print("\n  ERROR: No files were successfully processed.")
        sys.exit(1)

    n = len(results)

    print()
    print(SEP)
    print(f"  ENSEMBLE STATISTICS  ({n} / {len(file_list)} files processed)")
    print(SEP)

    mu_e,  sd_e  = print_stats("DGD O-band  (extrema, ps)",       [r["dgd_extrema_ps"] for r in results])
    mu_f,  sd_f  = print_stats("DGD O-band  (FFT, ps)",           [r["dgd_fft_ps"]     for r in results])
    mu_p,  sd_p  = print_stats(f"DGD @{TARGET_WL_NM:.0f} nm  (predicted, ps)", [r["dgd_pred_ps"] for r in results])
    mu_ng, sd_ng = print_stats("Delta_ng O-band  (x10^-6)",       [r["delta_ng"] * 1e6 for r in results])

    med_p = float(np.median([r["dgd_pred_ps"] for r in results]))
    print(f"  {'DGD predicted (median, ps)':<35}: {med_p:.4f}")
    print()

    print(SEP)
    print("  PER-FILE RESULTS TABLE")
    print(SEP)
    hdr = (f"  {'File':<30}  {'E':>4}  {'N':>3}  {'DGD_ext':>9}  "
           f"{'DGD_fft':>9}  {'Pred':>10}  {'Dng x10-6':>10}")
    print(hdr)
    print("  " + "-" * (len(hdr) - 2))
    for r in results:
        print(f"  {r['file']:<30}  {r['E']:>4}  {r['n_bands']:>3}  "
              f"{r['dgd_extrema_ps']:>9.4f}  "
              f"{r['dgd_fft_ps']:>9.4f}  "
              f"{r['dgd_pred_ps']:>10.4f}  "
              f"{r['delta_ng']*1e6:>10.4f}")
    print("  " + "-" * (len(hdr) - 2))
    print(f"  {'MEAN':<30}  {'':>4}  {'':>3}  "
          f"{mu_e:>9.4f}  {mu_f:>9.4f}  {mu_p:>10.4f}  {mu_ng:>10.4f}")
    print(f"  {'STD DEV':<30}  {'':>4}  {'':>3}  "
          f"{sd_e:>9.4f}  {sd_f:>9.4f}  {sd_p:>10.4f}  {sd_ng:>10.4f}")
    print(SEP)

    summary_path = plot_summary(results)
    print(f"\n  Summary plot  -> {summary_path}")
    print(f"  Per-file plots -> {OUT_DIR}/pmd_file_NNN.png  ({len(per_file_plots)} files)")

    return results


# ╔══════════════════════════════════════════════════════════════╗
# ║                    E N T R Y  P O I N T                      ║
# ╚══════════════════════════════════════════════════════════════╝

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        print("Usage: python pmd_analysis.py <file|folder|glob> [file2 ...]")
        sys.exit(1)

    files = collect_files(sys.argv[1:])
    if not files:
        print(f"  ERROR: No .txt or .csv files found for: {sys.argv[1:]}")
        sys.exit(1)

    run(files)