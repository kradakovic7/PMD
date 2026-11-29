#!/usr/bin/env python3
"""
make_fig_dgd_histogram.py
=========================
Histogram of per-cycle DGD across the 100 cycles of one configuration,
to show the distribution is narrow / peaked (deterministic regime),
not a broad Maxwellian. Reads the SUMMARY.csv your batch script writes
(column 'DGD_ps').

Slovenian labels, white background, decimal-comma axes.
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

# ---- CONFIG ----
SUMMARY_CSV = "PMD_30m_all_measurements/SUMMARY.csv"            # from the batch script (30 m O-band run)
OUT_PDF     = "dgd_histogram.pdf"
N_BINS      = 8
LABEL       = "vzorec 30 m, O-pas"     # adjust per configuration

plt.style.use("default")
matplotlib.rcParams.update({
    'font.size': 10, 'font.family': 'sans-serif', 'axes.labelsize': 11,
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'text.color': 'black',
    'axes.labelcolor': 'black', 'axes.edgecolor': 'black',
    'xtick.color': 'black', 'ytick.color': 'black',
})
SL = FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ","))

# ---- load DGD column ----
vals = []
with open(SUMMARY_CSV, newline='') as f:
    reader = csv.DictReader(f)
    for r in reader:
        try:
            vals.append(float(r["DGD_ps"]))
        except (ValueError, KeyError, TypeError):
            continue
vals = np.array(vals)
mean, sigma = vals.mean(), vals.std(ddof=0)
cv = sigma / mean * 100

fig, ax = plt.subplots(figsize=(6.6, 4.4))
ax.hist(vals, bins=N_BINS, color='#1f77b4', edgecolor='white', alpha=0.85)
ax.axvline(mean, color='#2ca02c', ls='--', lw=1.8,
           label=f'povprečje = {mean:.3f} ps'.replace('.', ','))
ax.axvline(mean - sigma, color='#d62728', ls=':', lw=1.4)
ax.axvline(mean + sigma, color='#d62728', ls=':', lw=1.4,
           label=f'$\\pm\\sigma$ = {sigma:.3f} ps'.replace('.', ','))

ax.set_xlabel(r'$\Delta\tau_\mathrm{PMD}$ (ps)')
ax.set_ylabel('Število ciklov')
ax.grid(True, alpha=0.25, ls='--', lw=0.5, axis='y')
ax.set_axisbelow(True)
ax.xaxis.set_major_formatter(SL); ax.yaxis.set_major_formatter(SL)
ax.legend(loc='upper left', framealpha=0.95, edgecolor='black', fancybox=False,
          title=f'{LABEL}  (CV = {cv:.0f}\\,%)'.replace('.', ','))
fig.tight_layout()
fig.savefig(OUT_PDF, dpi=300, bbox_inches='tight')
fig.savefig(OUT_PDF.replace('.pdf', '.png'), dpi=200, bbox_inches='tight')
print(f"n={len(vals)}, mean={mean:.4f}, sigma={sigma:.4f}, CV={cv:.1f}%")
print(f"saved {OUT_PDF}")