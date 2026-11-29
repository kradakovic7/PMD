#!/usr/bin/env python3
"""
Figures for the PMD guides (PMD_guide_telecom.md, PMD_guide_optics.md).
Reads the measured data in OSA_automatization/ and writes PNGs to Guides/figures/.
Run from anywhere:  python3 Guides/make_guide_figures.py
"""
import csv
import importlib.util
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.signal import savgol_filter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                      # OSA_automatization
SAG = os.path.join(ROOT, "SAGNAC_method")
OUT = os.path.join(HERE, "figures")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, SAG)
from normalize_reference import read_osa_csv, load_reference_sum, sine_fit   # noqa: E402
from OSA_zajem import C0, quick_delay_ps                                     # noqa: E402

# FA pipeline functions (peakdet, plateau threshold) from the final FA script
_spec = importlib.util.spec_from_file_location(
    "fa", os.path.join(ROOT, "pmd_sompd_prediction_absorption_all_testing_22_6_2026.py"))
fa = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fa)

# ---- style: reference palette (light), recessive axes -------------------------------
S1, S2, S3, S4, S7 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#4a3aa7"
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df", "#fcfcfb"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9.5,
    "axes.labelsize": 8.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "lines.linewidth": 1.4,
    "legend.frameon": False, "legend.fontsize": 7.8, "text.color": INK,
    "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.titlelocation": "left",
})
W = 6.6   # inches, text width on A4


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("  ", name)


def step0_ref():
    return load_reference_sum([os.path.join(SAG, "Step0_portC_18_11_2026"),
                               os.path.join(SAG, "Step0_portD_18_11_2026")])


def normalized(length, wmin=1610, wmax=1685, sweep=1, order=3):
    wl_r, ref_db, _, _ = step0_ref()
    wl, lv = read_osa_csv(os.path.join(SAG, "Sagnac_{}m_18_11_2026".format(length), "{}.csv".format(sweep)))
    ref = np.interp(wl, wl_r, ref_db)
    k = (wl >= wmin) & (wl <= wmax)
    wl, t = wl[k], (lv - ref)[k]
    x = wl - wl.mean()
    t_det = t - np.polyval(np.polyfit(x, t, order), x)
    d_ft, _ = quick_delay_ps(wl, t)
    tau, _, r2, fit_db = sine_fit(wl, t_det, d_ft)
    return wl, t_det, fit_db, tau, r2


# ---- diagrams ------------------------------------------------------------------------
def box(ax, x, y, w, h, text, fc="#f3f2ee", ec=MUTED, bold=False, color=INK, fs=7.6):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.06",
                                fc=fc, ec=ec, lw=0.9))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=color,
            fontweight="bold" if bold else "normal", linespacing=1.25)


def arrow(ax, p, q, color=INK2, ls="-", rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=9, color=color, lw=1.0,
                                 linestyle=ls, connectionstyle="arc3,rad={}".format(rad)))


def blank(h):
    fig, ax = plt.subplots(figsize=(W, h))
    ax.set_axis_off()
    ax.set_xlim(0, 10)
    ax.set_ylim(0, h / W * 10)
    return fig, ax


def fig_fa_setup():
    fig, ax = blank(1.7)
    xs = [0.8, 2.45, 4.1, 5.75, 7.4, 9.1]
    labels = ["Broadband\nsource\nOBS-15A", "Polarizer", "3-paddle\ncontroller\n(Arduino)",
              "EDF under\ntest\n10/20/30 m", "Analyzer\n(polarizer)", "OSA\nAQ6317"]
    for x, t in zip(xs, labels):
        box(ax, x, 1.35, 1.45, 0.95, t, fc="#fde8dd" if "EDF" in t else "#f3f2ee",
            ec=S2 if "EDF" in t else MUTED)
    for a, b in zip(xs[:-1], xs[1:]):
        arrow(ax, (a + 0.74, 1.35), (b - 0.74, 1.35))
    ax.text(4.1, 0.45, "random angles 1–90° per paddle, 100 states per fiber", ha="center",
            fontsize=7.2, color=INK2, style="italic")
    ax.text(9.1, 0.45, "PC via Prologix GPIB", ha="center", fontsize=7.2, color=INK2, style="italic")
    save(fig, "fa_setup.png")


def fig_sagnac_setup():
    fig, ax = blank(2.5)
    box(ax, 1.05, 2.6, 1.75, 0.8, "Broadband\nsource\nOBS-15A")
    box(ax, 1.05, 0.95, 1.75, 0.75, "OSA AQ6317\n(port B)")
    box(ax, 3.9, 1.78, 1.6, 2.0, "2×2 coupler\n1310/1550 nm\n50:50", fc="#e6effb", ec=S1)
    for t, y in (("A", 2.6), ("B", 0.95)):
        ax.text(2.9, y + 0.13, t, fontsize=7.4, color=INK2, fontweight="bold", ha="right")
    for t, y in (("C", 2.6), ("D", 0.95)):
        ax.text(4.72, y + 0.13, t, fontsize=7.4, color=INK2, fontweight="bold")
    arrow(ax, (1.95, 2.6), (3.08, 2.6))
    arrow(ax, (3.08, 0.95), (1.95, 0.95))
    box(ax, 6.3, 2.6, 1.4, 0.65, "OVP-15\npolarizer")
    box(ax, 6.3, 0.95, 1.6, 0.65, "EDF\n10/20/30 m", fc="#fde8dd", ec=S2)
    ax.plot([4.72, 5.58], [2.6, 2.6], color=INK2, lw=1.0)
    ax.plot([4.72, 5.48], [0.95, 0.95], color=INK2, lw=1.0)
    ax.plot([7.02, 8.6, 8.6, 7.12], [2.6, 2.6, 0.95, 0.95], color=INK2, lw=1.0)
    arrow(ax, (7.3, 2.85), (8.3, 2.85), color=S1)
    ax.text(7.8, 2.95, "CW", fontsize=7, color=S1, ha="center", va="bottom")
    arrow(ax, (8.3, 0.7), (7.3, 0.7), color=S7)
    ax.text(7.8, 0.6, "CCW", fontsize=7, color=S7, ha="center", va="top")
    ax.text(9.0, 1.78, "loop:\nno polarization\ncontroller,\ncords taped\ndown", fontsize=6.9,
            color=INK2, va="center", style="italic")
    save(fig, "sagnac_setup.png")


def fig_step0():
    fig, ax = blank(1.6)
    box(ax, 1.0, 1.05, 1.5, 0.7, "Broadband\nsource")
    box(ax, 3.9, 1.05, 1.6, 1.2, "2×2 coupler", fc="#e6effb", ec=S1)
    box(ax, 7.4, 1.05, 1.9, 0.7, "OSA: 1st port C,\nthen port D")
    arrow(ax, (1.76, 1.05), (3.08, 1.05))
    ax.text(2.9, 1.18, "A", fontsize=7.4, fontweight="bold", color=INK2, ha="right")
    ax.text(4.75, 1.45, "C", fontsize=7.4, fontweight="bold", color=INK2)
    ax.text(4.75, 0.5, "D", fontsize=7.4, fontweight="bold", color=INK2)
    arrow(ax, (4.72, 1.38), (6.43, 1.15))
    arrow(ax, (4.72, 0.62), (6.43, 0.95), ls="--")
    ax.text(5.5, 0.15, "loop open · R(λ) = P_C + P_D · κ(λ) = P_D / (P_C + P_D)",
            fontsize=7.2, color=INK2, ha="center", style="italic")
    save(fig, "step0_setup.png")


# ---- FA figures ----------------------------------------------------------------------
def fig_fa_example():
    path = os.path.join(ROOT, "DIFF_results_final", "PMD_Differences_30m", "1_diff.csv")
    raw = fa.load_csv_trace(path)
    wl, d = raw[:, 0], raw[:, 3]
    k = (wl >= 1240) & (wl <= 1395)
    wl, d = wl[k], d[k]
    ts = savgol_filter(d, 21, 3)
    delta = fa.find_optimal_delta(ts, wl)
    pk, vl = fa.peakdet(ts, delta, wl)
    deltas = np.linspace(0.1, 3.0, 200)
    counts = [sum(len(z) for z in fa.peakdet(ts, dd, wl)) for dd in deltas]
    n = len(pk) + len(vl)
    dgd = 0.82 * n * 1240e-9 * 1395e-9 / (2 * C0 * (1395e-9 - 1240e-9)) * 1e12

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(W, 2.5), gridspec_kw=dict(width_ratios=[2.2, 1]))
    a1.plot(wl, d, color=GRID, lw=0.8, label="difference spectrum")
    a1.plot(wl, ts, color=S1, label="Savitzky–Golay (21, 3)")
    a1.plot(pk[:, 0], pk[:, 1], "v", color=S2, ms=5, label="maxima ({})".format(len(pk)))
    a1.plot(vl[:, 0], vl[:, 1], "^", color=S3, ms=5, label="minima ({})".format(len(vl)))
    a1.set_xlabel("Wavelength (nm)")
    a1.set_ylabel("Meas − Ref (dB)")
    a1.set_title("FA, one polarization state (30 m, O-band):\nN = {} extrema → DGD = {:.3f} ps (K = 0.82)".format(n, dgd))
    a1.set_ylim(min(d.min(), ts.min()) - 7, 1.5)
    a1.legend(loc="lower left", ncol=4, fontsize=7, columnspacing=1.0, handlelength=1.5)
    a2.plot(deltas, counts, color=S1, lw=1.4, drawstyle="steps-mid")
    a2.axvline(delta, color=S2, lw=1, ls="--")
    a2.text(delta + 0.05, max(counts) * 0.9, "chosen Δ = {:.2f} dB".format(delta), fontsize=7.2, color=INK2)
    a2.set_xlabel("Threshold Δ (dB)")
    a2.set_ylabel("Extrema found")
    a2.set_title("Stable-plateau threshold")
    fig.tight_layout()
    save(fig, "fa_example.png")


def summary_dgd(folder):
    with open(os.path.join(ROOT, folder, "SOPMD_SUMMARY.csv")) as fh:
        return np.array([float(r["DGD_ps"]) for r in csv.DictReader(fh) if r.get("DGD_ps")])


def fig_fa_hist():
    fig, axes = plt.subplots(1, 3, figsize=(W, 2.0), sharey=True)
    for ax, L in zip(axes, (10, 20, 30)):
        o = summary_dgd("FINAL_RESULTS_MAG/{}m".format(L))
        l = summary_dgd("FINAL_RESULTS_MAG/{}m_1550nm".format(L))
        bins = np.linspace(0, max(o.max(), l.max()) * 1.05, 26)
        ax.hist(o, bins=bins, color=S1, alpha=0.85, label="O-band", edgecolor="white", lw=0.5)
        ax.hist(l, bins=bins, color=S2, alpha=0.85, label="L-band", edgecolor="white", lw=0.5)
        ax.set_title("{} m".format(L))
        ax.set_xlabel("DGD (ps), K = 0.82")
        ax.text(0.98, 0.95, "O {:.3f}\nL {:.3f}".format(o.mean(), l.mean()), transform=ax.transAxes,
                ha="right", va="top", fontsize=7.2, color=INK2)
    axes[0].set_ylabel("Polarization states")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, "fa_hist.png")


# ---- Sagnac figures ------------------------------------------------------------------
def fig_kappa():
    def lin_avg(folder):
        return np.mean([10 ** (read_osa_csv(os.path.join(SAG, folder, "%d.csv" % i))[1] / 10)
                        for i in (1, 2, 3)], 0)
    wl = read_osa_csv(os.path.join(SAG, "Step0_portC_18_11_2026", "1.csv"))[0]
    pc, pd = lin_avg("Step0_portC_18_11_2026"), lin_avg("Step0_portD_18_11_2026")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(W, 2.2))
    a1.plot(wl, 10 * np.log10(pc), color=S1, label="port C")
    a1.plot(wl, 10 * np.log10(pd), color=S2, label="port D")
    a1.plot(wl, 10 * np.log10(pc + pd), color=INK, lw=1.0, ls="--", label="R = C + D")
    a1.set_xlabel("Wavelength (nm)")
    a1.set_ylabel("Level (dBm)")
    a1.set_title("Step 0: light entering the loop")
    a1.legend()
    a2.plot(wl, pd / (pc + pd), color=S1)
    a2.axhline(0.5, color=MUTED, lw=0.8, ls=":")
    a2.set_ylim(0.35, 0.6)
    a2.set_xlabel("Wavelength (nm)")
    a2.set_ylabel("κ = P_D / (P_C + P_D)")
    a2.set_title("Coupler split ratio")
    fig.tight_layout()
    save(fig, "step0_kappa.png")


def fig_sagnac_30m():
    wl_r, ref_db, _, _ = step0_ref()
    wl, lv = read_osa_csv(os.path.join(SAG, "Sagnac_30m_18_11_2026", "1.csv"))
    w, t, fit, tau, r2 = normalized(30)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(W, 3.9), sharex=True)
    a1.plot(wl_r, ref_db, color=S2, label="reference R = P_C + P_D (step 0)")
    a1.plot(wl, lv, color=S1, label="loop output, 30 m EDF (port B)")
    a1.axhspan(-66, -61, color=GRID, alpha=0.6, lw=0)
    a1.text(1572, -63.5, "OSA noise floor", fontsize=7, color=INK2, va="center")
    a1.set_ylabel("Level (dBm)")
    a1.set_title("Raw spectra")
    a1.legend(loc="upper right")
    a2.axvspan(1610, 1685, color="#e6effb", lw=0, zorder=0)
    a2.plot(w, t, color=INK, lw=1.1, label="normalized, detrended")
    a2.plot(w, fit, color=S3, lw=1.3, ls="--", label="sine fit: {:.3f} ps".format(tau))
    a2.set_xlabel("Wavelength (nm)")
    a2.set_ylabel("T (dB)")
    a2.set_title("Normalized transmission, analysis window 1610–1685 nm")
    a2.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "sagnac_30m.png")


def fig_sagnac_all():
    fig, axes = plt.subplots(3, 1, figsize=(W, 4.6), sharex=True)
    for ax, L in zip(axes, (10, 20, 30)):
        w, t, fit, tau, r2 = normalized(L)
        ax.plot(w, t, color=INK, lw=1.1)
        ax.plot(w, fit, color=S3, lw=1.3, ls="--")
        ax.set_ylabel("T (dB)")
        ax.set_title("{} m — sine fit {:.4f} ps (R² {:.2f})".format(L, tau, r2))
    axes[0].plot([], [], color=INK, label="measured, normalized")
    axes[0].plot([], [], color=S3, ls="--", label="sine fit")
    axes[0].legend(loc="lower right", ncol=2)
    axes[-1].set_xlabel("Wavelength (nm)")
    fig.tight_layout()
    save(fig, "sagnac_all.png")


def fig_dgd_vs_length():
    L = np.array([10, 20, 30])
    fa_o = np.array([summary_dgd("FINAL_RESULTS_MAG/%dm" % x).mean() for x in L])
    fa_l = np.array([summary_dgd("FINAL_RESULTS_MAG/%dm_1550nm" % x).mean() for x in L])
    fa_l_sd = np.array([summary_dgd("FINAL_RESULTS_MAG/%dm_1550nm" % x).std() for x in L])
    sag = np.array([normalized(x)[3] for x in L])
    p = np.polyfit(L, sag, 1)
    xx = np.linspace(0, 32, 50)
    fig, ax = plt.subplots(figsize=(W, 2.9))
    ax.plot(xx, np.polyval(p, xx), color=S3, lw=0.9, ls=":", zorder=1)
    ax.plot(L, sag, "o-", color=S3, ms=6, label="Sagnac, 1610–1685 nm (no K)")
    ax.errorbar(L, fa_l / 0.82, yerr=fa_l_sd / 0.82, fmt="s-", color=S1, ms=5, capsize=3,
                label="FA L-band, K = 1")
    ax.errorbar(L, fa_l, yerr=fa_l_sd, fmt="s--", color=S1, ms=5, capsize=3, alpha=0.5,
                mfc="white", label="FA L-band, K = 0.82 (as published)")
    ax.plot(L, fa_o, "^--", color=S2, ms=5, mfc="white", label="FA O-band, K = 0.82")
    ax.text(31, np.polyval(p, 31) - 0.16, "fit: {:.4f} ps/m\nΔn_g ≈ {:.2e}".format(p[0], C0 * p[0] * 1e-12),
            fontsize=7.2, color=INK2, va="center")
    ax.set_xlim(0, 39)
    ax.set_ylim(0, None)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("EDF length (m)")
    ax.set_ylabel("DGD (ps)")
    ax.set_title("DGD grows linearly with length (weak coupling)")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "dgd_vs_length.png")


def fig_resolution():
    a = read_osa_csv(os.path.join(SAG, "test_sweep_2", "1.csv"))
    b = read_osa_csv(os.path.join(SAG, "test_sweep_3", "1.csv"))
    fig, ax = plt.subplots(figsize=(W, 2.3))
    lv2 = np.where(a[1] < -100, np.nan, a[1])
    ax.plot(b[0], b[1], color=S1, label="1.0 nm resolution (test_sweep_3)")
    ax.plot(a[0], lv2, color=S2, lw=1.0, label="0.2 nm resolution (test_sweep_2)")
    drop = a[0][a[1] < -100]
    ax.plot(drop, np.full(drop.size, -70), "x", color=S2, ms=5, label="below sensitivity (−210 dBm)")
    ax.set_ylim(-73, -42)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Level (dBm)")
    ax.set_title("Resolution vs sensitivity at the weak end")
    ax.legend(loc="upper right")
    fig.tight_layout()
    save(fig, "resolution.png")


def fig_references():
    def avg(folder):
        w = read_osa_csv(os.path.join(SAG, folder, "1.csv"))[0]
        return w, 10 * np.log10(np.mean([10 ** (read_osa_csv(os.path.join(SAG, folder, "%d.csv" % i))[1] / 10)
                                         for i in (1, 2, 3)], 0))
    w1, r1 = avg("Reference_patchcord")
    w2, r2 = avg("Reference_shortfiber_2")
    w0, r0, _, _ = step0_ref()
    fig, ax = plt.subplots(figsize=(W, 2.4))
    ax.plot(w0, r0, color=INK, lw=1.2, label="step 0: P_C + P_D (loop open)")
    ax.plot(w1, r1, color=S1, label="loop with short fiber #1")
    ax.plot(w2, np.where(r2 < -100, np.nan, r2), color=S2, label="loop with short fiber #2 (re-laid)")
    ax.annotate("", xy=(1640, r2[np.argmin(abs(w2 - 1640))]), xytext=(1640, r1[np.argmin(abs(w1 - 1640))]),
                arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8))
    ax.text(1572, -60, "short fibers #1 and #2:\n≈ 9 dB apart at 1640 nm,\ndepends on how the cords lie", fontsize=7, color=INK2, va="center")
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Level (dBm)")
    ax.set_title("Reference candidates")
    ax.legend(loc="upper right")
    fig.tight_layout()
    save(fig, "references.png")


def fig_pcd():
    meas = {"10 m": (2.168, 1.208), "20 m": (-2.856, -0.701), "30 m": (0.060, 1.302)}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(W, 2.3), gridspec_kw=dict(width_ratios=[1.4, 1]))
    x = np.arange(3)
    a1.bar(x - 0.18, [v[0] for v in meas.values()], 0.34, color=S1, label="window 1610–1685 nm")
    a1.bar(x + 0.18, [v[1] for v in meas.values()], 0.34, color=S2, label="widest window")
    a1.axhline(0, color=INK2, lw=0.8)
    a1.set_xticks(x, list(meas))
    a1.set_ylabel("dΔτ/dω (10⁻³ ps²)")
    a1.set_title("Measured: sign and size not consistent")
    a1.legend(loc="upper right")
    tests = ["+1.0, narrow", "+1.0, wide", "+1.0, absorption", "−1.0, narrow"]
    got = [0.9981, 1.001, 0.9965, -0.9894]
    a2.barh(np.arange(4), got, 0.5, color=S3)
    a2.scatter([1, 1, 1, -1], np.arange(4), marker="|", s=160, color=INK, zorder=3)
    a2.grid(axis="y", visible=False)
    a2.set_yticks(np.arange(4), tests)
    a2.set_xlim(-1.3, 1.3)
    a2.axvline(0, color=INK2, lw=0.8)
    a2.set_xlabel("Recovered (10⁻³ ps²)")
    a2.set_title("Synthetic test (tick = true value)")
    fig.tight_layout()
    save(fig, "pcd.png")


def fig_sagnac_theory():
    lam = np.linspace(1610, 1685, 800)
    tau = 1.088e-12
    phi = 2 * np.pi * C0 / (lam * 1e-9) * tau
    fig, ax = plt.subplots(figsize=(W, 2.2))
    for th, c in ((45, S1), (30, S2), (15, S3)):
        ax.plot(lam, 0.25 * np.sin(np.radians(2 * th)) ** 2 * np.sin(phi / 2) ** 2, color=c,
                label="θ = {}°".format(th))
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("T (linear)")
    ax.set_title("Model T = ¼·sin²(2θ)·sin²(φ/2) at Δτ = 1.088 ps: θ sets height, not period")
    ax.set_ylim(-0.01, 0.33)
    ax.legend(loc="upper center", ncol=3)
    fig.tight_layout()
    save(fig, "sagnac_theory.png")


def fig_cascade():
    n = np.arange(1, 201)
    fig, ax = plt.subplots(figsize=(W, 2.4))
    for d, c, lab in ((0.353, S3, "10 m EDF per amplifier"), (0.724, S2, "20 m"), (1.088, S1, "30 m")):
        ax.plot(n, d * np.sqrt(n), color=c, label=lab)
    ax.axhline(10, color=MUTED, lw=0.8, ls="--")
    ax.text(3, 10.25, "≈10 % of bit period, 10 Gb/s NRZ", fontsize=7, color=INK2)
    ax.axhline(2.5, color=MUTED, lw=0.8, ls="--")
    ax.text(198, 2.2, "≈10 % of bit period, 40 Gb/s", fontsize=7, color=INK2, ha="right", va="top")
    ax.set_xlabel("Number of amplifiers in cascade")
    ax.set_ylabel("Accumulated DGD (ps)")
    ax.set_title("EDF contribution in a cascade (random axes: grows with √N)")
    ax.set_ylim(0, 19)
    ax.legend(loc="upper left", ncol=3)
    fig.tight_layout()
    save(fig, "cascade.png")


if __name__ == "__main__":
    print("Writing figures to", OUT)
    for f in (fig_fa_setup, fig_sagnac_setup, fig_step0, fig_fa_example, fig_fa_hist, fig_kappa,
              fig_sagnac_30m, fig_sagnac_all, fig_dgd_vs_length, fig_resolution, fig_references,
              fig_pcd, fig_sagnac_theory, fig_cascade):
        f()
