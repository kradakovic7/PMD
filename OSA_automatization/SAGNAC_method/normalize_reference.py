#!/usr/bin/env python3
"""
Normalize Sagnac/EDF spectra by a reference spectrum taken without the EDF
(EDF replaced by a short regular fiber), then find the fringe extrema and the DGD.

  T(lambda) [dB] = measured [dB] - reference [dB]      (= ratio of linear powers)

This removes the source spectrum (slope, ripple). The local fringe depth is not
changed; the extrema become symmetric and evenly placed, which helps extrema
counting and the Fourier estimate. What the reference does not contain (EDF
absorption, splice/connector loss) is removed with a low-order polynomial (--detrend).

Examples
  python3 normalize_reference.py --ref Reference_patchcord --meas test_sweep_3 test_sweep_4 \
      --out Normalized_test

  python3 normalize_reference.py --ref Step0_portC Step0_portD --meas Sagnac_10m \
      --out Normalized_10m
      step 0 reference: port C and port D are averaged separately and added

  python3 normalize_reference.py --ref Reference_patchcord --meas Sagnac_30m_L/2.csv \
      --out Normalized_30m --detrend 3 --prominence 0.5 --wl-min 1615 --wl-max 1700

Input: CSV files written by OSA_zajem.py (header row, point-count row, wavelength;level).
A folder given as --ref is averaged (all N.csv files, in linear power); a folder
given as --meas means every N.csv in it, each normalized separately.

Output folder (must not contain the output files already; nothing is overwritten):
  <name>_normalized.csv    wavelength; T (dB); T detrended (dB), same two header rows
  <name>_normalized.png    raw spectra, normalized spectrum with extrema
  summary.csv              one row per measurement: extrema count, DGD from extrema,
                           from the Fourier peak and from a sine fit over optical
                           frequency (precise also with only a few fringes)
DGD from adjacent extrema of the same kind: tau = l1*l2 / (c*|l2-l1|).
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
from scipy.signal import find_peaks

from OSA_zajem import C0, quick_delay_ps


def read_osa_csv(path):
    d = np.loadtxt(path, delimiter=";", skiprows=2)
    return d[:, 0], d[:, 1]


def csv_files(path):
    """A file, or every N.csv in a folder (numeric order)."""
    if os.path.isfile(path):
        return [path]
    files = [f for f in glob.glob(os.path.join(path, "*.csv")) if re.fullmatch(r"\d+\.csv", os.path.basename(f))]
    if not files:
        raise SystemExit("no N.csv files in {}".format(path))
    return sorted(files, key=lambda f: int(os.path.basename(f)[:-4]))


def load_reference(path):
    files = csv_files(path)
    wl, _ = read_osa_csv(files[0])
    lin = []
    for f in files:
        w, lv = read_osa_csv(f)
        if w.shape != wl.shape or not np.allclose(w, wl, atol=1e-3):
            raise SystemExit("reference {} has different wavelengths than {}".format(f, files[0]))
        lin.append(10 ** (lv / 10))
    lin = np.array(lin)
    spread = float(np.median(np.std(10 * np.log10(lin), axis=0)))
    return wl, 10 * np.log10(lin.mean(axis=0)), files, spread


def load_reference_sum(paths):
    """Several reference folders (step 0: port C and port D): each is averaged, then
    the averages are added in linear power, R = P_C + P_D."""
    wl, total, files, spreads = None, None, [], []
    for p in paths:
        w, db, f, s = load_reference(p)
        if wl is None:
            wl, total = w, np.zeros_like(db)
        elif w.shape != wl.shape or not np.allclose(w, wl, atol=1e-3):
            raise SystemExit("reference {} has different wavelengths than {}".format(p, paths[0]))
        total = total + 10 ** (db / 10)
        files += f
        spreads.append(s)
    return wl, 10 * np.log10(total), files, max(spreads)


def dgd_from_extrema(wl_nm, idx):
    """DGD (ps) from each pair of neighbouring extrema of the same kind."""
    if len(idx) < 2:
        return np.array([])
    l1, l2 = wl_nm[idx[:-1]] * 1e-9, wl_nm[idx[1:]] * 1e-9
    return l1 * l2 / (C0 * np.abs(l2 - l1)) * 1e12


def sine_fit(wl_nm, t_det_db, tau0_ps):
    """Fit y = a0 + a1*u + bc*cos(2 pi tau u) + bs*sin(2 pi tau u) to the detrended linear
    transmission over optical frequency u (THz, centred). For a birefringent fiber the
    fringes are periodic in frequency with period 1/tau. Uses every point, not only the
    extrema, so it stays precise with only a few fringes in the window.
    tau is first scanned over 0.5-1.5 x tau0 (linear least squares per tau), then refined.
    Returns tau (ps), its formal 1-sigma error (ps), R^2 and the model in dB (for plotting).
    The formal error assumes independent noise and is optimistic for real spectra."""
    from scipy.optimize import curve_fit
    nu = C0 / (np.asarray(wl_nm) * 1e-9) * 1e-12            # THz
    u = nu - nu.mean()
    y = 10 ** (np.asarray(t_det_db) / 10)

    def design(tau):
        ph = 2 * np.pi * tau * u
        return np.column_stack([np.ones_like(u), u, np.cos(ph), np.sin(ph)])

    taus = np.linspace(0.5 * tau0_ps, 1.5 * tau0_ps, 801)
    ssr = [np.linalg.lstsq(design(t), y, rcond=None)[1] for t in taus]
    ssr = [s[0] if len(s) else np.inf for s in ssr]
    t_best = taus[int(np.argmin(ssr))]
    p_lin = np.linalg.lstsq(design(t_best), y, rcond=None)[0]

    def model(u_, a0, a1, bc, bs, tau):
        ph = 2 * np.pi * tau * u_
        return a0 + a1 * u_ + bc * np.cos(ph) + bs * np.sin(ph)

    p, cov = curve_fit(model, u, y, p0=list(p_lin) + [t_best])
    fit = model(u, *p)
    r2 = 1 - np.sum((y - fit) ** 2) / np.sum((y - y.mean()) ** 2)
    fit_db = 10 * np.log10(np.clip(fit, 1e-6, None))
    return float(p[4]), float(np.sqrt(cov[4, 4])), float(r2), fit_db


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, nargs="+",
                    help="reference folder (averaged) or a single CSV; give two folders "
                         "(step 0 port C and port D) to use their sum P_C + P_D")
    ap.add_argument("--meas", required=True, nargs="+", help="measurement folders and/or CSV files")
    ap.add_argument("--out", required=True, help="output folder")
    ap.add_argument("--detrend", type=int, default=2, help="polynomial order removed after normalizing (-1 = none)")
    ap.add_argument("--prominence", type=float, default=1.0, help="minimum extremum prominence, dB")
    ap.add_argument("--wl-min", type=float, default=None, help="analyse only from this wavelength, nm")
    ap.add_argument("--wl-max", type=float, default=None, help="analyse only up to this wavelength, nm")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()

    wl_ref, ref_db, ref_files, ref_spread = load_reference_sum(a.ref)
    print("Reference: {} sweep(s) from {}, sweep-to-sweep spread (median) {:.3f} dB".format(
        len(ref_files), " + ".join(a.ref), ref_spread))

    meas_files = [f for m in a.meas for f in csv_files(m)]
    names = []
    for f in meas_files:
        parts = os.path.normpath(f).split(os.sep)
        names.append("_".join(parts[-2:])[:-4] if len(parts) > 1 else parts[-1][:-4])

    os.makedirs(a.out, exist_ok=True)
    targets = [os.path.join(a.out, n + s) for n in names for s in ("_normalized.csv", "_normalized.png")]
    targets.append(os.path.join(a.out, "summary.csv"))
    clash = [t for t in targets if os.path.exists(t)]
    if clash:
        raise SystemExit("output files already exist, choose another --out: {}".format(", ".join(clash)))

    if not a.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

    rows = []
    for f, name in zip(meas_files, names):
        wl, lv = read_osa_csv(f)
        if wl.shape == wl_ref.shape and np.allclose(wl, wl_ref, atol=1e-3):
            ref_here = ref_db
            note = ""
        else:
            ref_here = np.interp(wl, wl_ref, ref_db)
            note = "reference interpolated (different wavelength grid)"
            print("  {}: {}".format(name, note))
        keep = np.ones(wl.size, bool)
        if a.wl_min is not None:
            keep &= wl >= a.wl_min
        if a.wl_max is not None:
            keep &= wl <= a.wl_max
        wl, lv, ref_here = wl[keep], lv[keep], ref_here[keep]
        t_db = lv - ref_here
        x = wl - wl.mean()
        trend = np.polyval(np.polyfit(x, t_db, a.detrend), x) if a.detrend >= 0 else np.zeros_like(t_db)
        t_det = t_db - trend

        step = float(np.median(np.diff(wl)))
        d_ft, res_ft = quick_delay_ps(wl, t_db)
        # neighbouring extrema of one kind are one fringe apart; keep them at least half a fringe apart
        fringe_nm = (wl.mean() * 1e-9) ** 2 / (C0 * d_ft * 1e-12) * 1e9 if d_ft > 0 else 0.0
        dist = max(1, int(0.5 * fringe_nm / step))
        mx, _ = find_peaks(t_det, prominence=a.prominence, distance=dist)
        mn, _ = find_peaks(-t_det, prominence=a.prominence, distance=dist)
        tau = np.concatenate([dgd_from_extrema(wl, mx), dgd_from_extrema(wl, mn)])
        depth = float(np.percentile(t_det, 99) - np.percentile(t_det, 1))
        try:
            d_fit, d_fit_err, r2, fit_db = sine_fit(wl, t_det, d_ft)
        except Exception as e:                       # report and keep the other results
            print("  {}: sine fit failed ({})".format(name, e))
            d_fit, d_fit_err, r2, fit_db = np.nan, np.nan, np.nan, None

        out_csv = os.path.join(a.out, name + "_normalized.csv")
        with open(out_csv, "w", newline="") as fh:
            fh.write("Wavelength (nm);T (dB);T detrended (dB)\n")
            fh.write("{0};{0};{0}\n".format(float(len(wl))))
            for w, t, td in zip(wl, t_db, t_det):
                fh.write("{};{:.4f};{:.4f}\n".format(w, t, td))

        row = dict(measurement=f, maxima=len(mx), minima=len(mn),
                   dgd_extrema_mean_ps=float(np.mean(tau)) if tau.size else np.nan,
                   dgd_extrema_median_ps=float(np.median(tau)) if tau.size else np.nan,
                   dgd_extrema_std_ps=float(np.std(tau)) if tau.size > 1 else np.nan,
                   dgd_fourier_ps=d_ft, fourier_resolution_ps=res_ft,
                   dgd_sinefit_ps=d_fit, dgd_sinefit_err_ps=d_fit_err, sinefit_r2=r2,
                   fringe_depth_db=depth, note=note)
        rows.append(row)
        print("{}: {} maxima, {} minima, DGD extrema {:.3f} +- {:.3f} ps (median {:.3f}), "
              "Fourier {:.3f} ps, sine fit {:.4f} +- {:.4f} ps (R2 {:.3f}), fringe depth {:.2f} dB".format(
                  name, len(mx), len(mn), row["dgd_extrema_mean_ps"], row["dgd_extrema_std_ps"],
                  row["dgd_extrema_median_ps"], d_ft, d_fit, d_fit_err, r2, depth))

        if not a.no_plot:
            fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
            ax1.plot(wl, lv, lw=1, label="measured")
            ax1.plot(wl_ref, ref_db, lw=1, label="reference (avg of {})".format(len(ref_files)))
            ax1.set_ylabel("Level (dBm)")
            ax1.legend()
            ax1.set_title(name)
            ax2.plot(wl, t_det, lw=1, color="k", label="normalized, detrended (order {})".format(a.detrend))
            if fit_db is not None:
                ax2.plot(wl, fit_db, lw=1, ls="--", color="tab:green", label="sine fit (R² {:.3f})".format(r2))
            ax2.plot(wl[mx], t_det[mx], "^", color="tab:red", label="maxima ({})".format(len(mx)))
            ax2.plot(wl[mn], t_det[mn], "v", color="tab:blue", label="minima ({})".format(len(mn)))
            ax2.set_xlabel("Wavelength (nm)")
            ax2.set_ylabel("T (dB)")
            ax2.legend(loc="best", fontsize=8)
            ax2.text(0.01, 0.03, "DGD extrema {:.3f} ± {:.3f} ps, Fourier {:.3f} ps, sine fit {:.3f} ± {:.3f} ps".format(
                row["dgd_extrema_mean_ps"], row["dgd_extrema_std_ps"], d_ft, d_fit, d_fit_err),
                transform=ax2.transAxes, fontsize=8)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, name + "_normalized.png"), dpi=150)
            plt.close(fig)

    with open(os.path.join(a.out, "summary.csv"), "w", newline="") as fh:
        keys = list(rows[0].keys())
        fh.write(";".join(keys) + "\n")
        for r in rows:
            fh.write(";".join("{:.4f}".format(r[k]) if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")
    print("Written to {}".format(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
