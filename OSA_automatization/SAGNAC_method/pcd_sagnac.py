#!/usr/bin/env python3
"""
PCD (polarization-dependent chromatic dispersion, d(Delta tau)/d(omega)) from Sagnac
loop spectra, normalized by the step 0 reference as in normalize_reference.py.

Two estimates per sweep:
  1. Local DGD from neighbouring extrema (max <-> min), Delta tau = pi / |Delta omega|,
     at the mid frequency of each pair; a straight line in omega gives the slope.
     Same definition as fig_pcd_slope.py for the FA data.
  2. Chirped sine fit over optical frequency nu (all points), background fitted jointly:
        y = P(u) * (1 + bc*cos(2 pi (tau0 u + tau1 u^2 / 2)) + bs*sin(...)),  u = nu - nu_c
     so the local DGD is tau(nu) = tau0 + tau1*u, and d(Delta tau)/d(omega) = tau1 / (2 pi).

Tested on synthetic spectra (1.0 ps, 1.0e-3 ps^2): the chirp fit recovers the slope;
the extrema method needs a wide window (1570-1715 nm: correct; 1610-1685 nm: less than
half the true slope, because a handful of pairs on a 0.145 nm grid cannot resolve it).

Slopes are given in ps^2 (d tau / d omega, as in fig_pcd_slope.py) and ps/nm
(d tau / d lambda at the window centre). The fit's formal errors assume independent
noise; the spread over the sweeps of one measurement is the honest error.

Example
  python3 pcd_sagnac.py --ref Step0_portC_18_11_2026 Step0_portD_18_11_2026 \
      --meas Sagnac_10m_18_11_2026 Sagnac_20m_18_11_2026 Sagnac_30m_18_11_2026 \
      --out PCD_18_11_2026 --wl-min 1610 --wl-max 1685
"""
import argparse
import os
import sys

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

from OSA_zajem import C0, quick_delay_ps
from normalize_reference import csv_files, load_reference_sum, read_osa_csv, sine_fit


def local_dgd(wl_nm, t_det_db, prominence, min_dist):
    """Local DGD (ps) from neighbouring extrema of either kind, at the mid frequency (THz)."""
    mx, _ = find_peaks(t_det_db, prominence=prominence, distance=min_dist)
    mn, _ = find_peaks(-t_det_db, prominence=prominence, distance=min_dist)
    ext = np.sort(np.concatenate([mx, mn]))
    nu = C0 / (wl_nm[ext] * 1e-9) * 1e-12                      # THz
    om = 2 * np.pi * nu                                          # rad/ps
    mid_nu = 0.5 * (nu[:-1] + nu[1:])
    dtau = np.pi / np.abs(np.diff(om))                           # ps
    return mid_nu, dtau, ext


def chirp_fit(wl_nm, t_db, tau0_ps, order=3):
    """Chirped sine fit with the slow background fitted at the same time (not removed first):
        y = P(u) * (1 + bc*cos(ph) + bs*sin(ph)),  ph = 2 pi (tau0 u + tau1 u^2 / 2)
    with P a polynomial of the given order (EDF absorption, coupler, residual slope).
    Removing a polynomial before fitting biased the slope by ~10 % in tests (it absorbs
    part of the chirp); fitting both together does not.
    Returns tau0 (ps), tau1 (ps/THz), their errors, centre nu (THz), R^2."""
    nu = C0 / (np.asarray(wl_nm) * 1e-9) * 1e-12
    nu_c = nu.mean()
    u = (nu - nu_c)
    us = u / np.abs(u).max()                                     # scaled for the polynomial
    y = 10 ** ((np.asarray(t_db) - np.mean(t_db)) / 10)

    def model(u_, *p):
        poly = np.polyval(p[:order + 1], us)
        bc, bs, t0, t1 = p[order + 1:]
        ph = 2 * np.pi * (t0 * u_ + 0.5 * t1 * u_ ** 2)
        return poly * (1 + bc * np.cos(ph) + bs * np.sin(ph))

    base = np.polyfit(us, y, order)
    ph0 = 2 * np.pi * tau0_ps * u
    r = y / np.polyval(base, us) - 1
    bc0, bs0 = np.linalg.lstsq(np.column_stack([np.cos(ph0), np.sin(ph0)]), r, rcond=None)[0]
    p, cov = curve_fit(model, u, y, p0=list(base) + [bc0, bs0, tau0_ps, 0.0], maxfev=20000)
    fit = model(u, *p)
    r2 = 1 - np.sum((y - fit) ** 2) / np.sum((y - y.mean()) ** 2)
    err = np.sqrt(np.diag(cov))
    return p[-2], p[-1], err[-2], err[-1], nu_c, r2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, nargs="+", help="reference folder(s); two = step 0 port C + port D")
    ap.add_argument("--meas", required=True, nargs="+", help="measurement folders (one per fiber length)")
    ap.add_argument("--out", required=True, help="output folder (new)")
    ap.add_argument("--wl-min", type=float, default=1610.0)
    ap.add_argument("--wl-max", type=float, default=1685.0)
    ap.add_argument("--detrend", type=int, default=3,
                    help="polynomial order of the slow background (fitted together with the "
                         "fringes in the chirp fit; removed beforehand for extrema detection)")
    ap.add_argument("--prominence", type=float, default=1.0, help="minimum extremum prominence, dB")
    a = ap.parse_args()

    if os.path.exists(a.out) and os.listdir(a.out):
        raise SystemExit("{} exists and is not empty; choose another --out".format(a.out))
    os.makedirs(a.out, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    wl_ref, ref_db, ref_files, _ = load_reference_sum(a.ref)
    print("Reference: {} sweeps from {}".format(len(ref_files), " + ".join(a.ref)))

    rows, per_meas = [], []
    for folder in a.meas:
        name = os.path.basename(os.path.normpath(folder))
        pts_nu, pts_tau, chirp = [], [], []
        for f in csv_files(folder):
            wl, lv = read_osa_csv(f)
            ref_here = np.interp(wl, wl_ref, ref_db)
            keep = (wl >= a.wl_min) & (wl <= a.wl_max)
            wl, t_db = wl[keep], (lv - ref_here)[keep]
            x = wl - wl.mean()
            t_det = t_db - np.polyval(np.polyfit(x, t_db, a.detrend), x)

            # start value: constant-period sine fit, itself seeded from the Fourier peak
            d_ft, _ = quick_delay_ps(wl, t_db)
            tau_s = sine_fit(wl, t_det, d_ft)[0]
            t0, t1, e0, e1, nu_c, r2 = chirp_fit(wl, t_db, tau_s, a.detrend)

            step = float(np.median(np.diff(wl)))
            fringe_nm = (wl.mean() * 1e-9) ** 2 / (C0 * tau_s * 1e-12) * 1e9
            mid_nu, dtau, ext = local_dgd(wl, t_det, a.prominence, max(1, int(0.3 * fringe_nm / step)))
            if dtau.size >= 3:
                p = np.polyfit(2 * np.pi * mid_nu, dtau, 1)          # ps per rad/ps = ps^2
                slope_ext = p[0]
            else:
                slope_ext = np.nan
            pts_nu.append(mid_nu)
            pts_tau.append(dtau)

            lam_c = C0 / (nu_c * 1e12) * 1e9                          # nm
            dnu_dlam = -C0 / (lam_c * 1e-9) ** 2 * 1e-9 * 1e-12       # THz per nm
            row = dict(measurement=os.path.join(folder, os.path.basename(f)),
                       tau_centre_ps=t0, lambda_centre_nm=lam_c,
                       pcd_chirp_ps2=t1 / (2 * np.pi), pcd_chirp_err_ps2=e1 / (2 * np.pi),
                       pcd_chirp_ps_per_nm=t1 * dnu_dlam,
                       pcd_extrema_ps2=slope_ext,
                       pcd_extrema_ps_per_nm=slope_ext * 2 * np.pi * dnu_dlam,
                       n_extrema=len(ext), chirp_r2=r2)
            rows.append(row)
            chirp.append(row)
        c = np.array([r["pcd_chirp_ps2"] for r in chirp])
        e = np.array([r["pcd_extrema_ps2"] for r in chirp])
        t = np.array([r["tau_centre_ps"] for r in chirp])
        per_meas.append((name, t.mean(), c.mean(), c.std(ddof=1) if c.size > 1 else np.nan,
                         np.nanmean(e), np.nanstd(e, ddof=1) if np.sum(~np.isnan(e)) > 1 else np.nan,
                         chirp[0]["lambda_centre_nm"], np.concatenate(pts_nu), np.concatenate(pts_tau)))
        print("{}: DGD {:.4f} ps | PCD chirp fit {:+.3e} +- {:.1e} ps^2 ({:+.2e} ps/nm) | "
              "extrema {:+.3e} +- {:.1e} ps^2  ({} sweeps)".format(
                  name, t.mean(), c.mean(), per_meas[-1][3], c.mean() * 2 * np.pi * dnu_dlam,
                  np.nanmean(e), per_meas[-1][5], len(chirp)))

    keys = list(rows[0].keys())
    with open(os.path.join(a.out, "pcd_per_sweep.csv"), "w", newline="") as fh:
        fh.write(";".join(keys) + "\n")
        for r in rows:
            fh.write(";".join("{:.6g}".format(r[k]) if isinstance(r[k], (float, np.floating)) else str(r[k])
                              for k in keys) + "\n")
    with open(os.path.join(a.out, "pcd_summary.csv"), "w", newline="") as fh:
        fh.write("measurement;dgd_ps;pcd_chirp_ps2;pcd_chirp_std_ps2;pcd_extrema_ps2;pcd_extrema_std_ps2;lambda_centre_nm\n")
        for m in per_meas:
            fh.write("{};{:.5f};{:.4e};{:.2e};{:.4e};{:.2e};{:.2f}\n".format(*m[:7]))

    fig, axes = plt.subplots(len(per_meas), 1, figsize=(8, 2.8 * len(per_meas)), sharex=True, squeeze=False)
    for ax, (name, tau, pc, pcs, pe, pes, lam_c, nus, taus) in zip(axes[:, 0], per_meas):
        lam = C0 / (nus * 1e12) * 1e9
        ax.plot(lam, taus, "o", ms=3, alpha=0.4, color="0.4", label="local DGD, extrema pairs (all sweeps)")
        nu_c = C0 / (lam_c * 1e-9) * 1e-12
        nn = np.linspace(C0 / (a.wl_max * 1e-9), C0 / (a.wl_min * 1e-9), 50) * 1e-12
        ax.plot(C0 / (nn * 1e12) * 1e9, tau + pc * 2 * np.pi * (nn - nu_c), "-", color="tab:red",
                label="chirped sine fit: {:+.2e} ps²".format(pc))
        ax.set_ylabel("Δτ (ps)")
        ax.set_title(name, fontsize=10)
        ax.legend(fontsize=8, loc="best")
    axes[-1, 0].set_xlabel("Wavelength (nm)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "pcd_local_dgd.png"), dpi=150)
    print("Written to {}".format(a.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
