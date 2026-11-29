"""Generates fig_crossband_prediction.pdf — cross-band DGD prediction vs. measurement."""
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

L = [10, 20, 30]

# O-band prediction bases, window 1240–1395 nm (extrema estimator)
o_dgd    = [0.172, 0.275, 0.519]
o_err    = [0.017, 0.047, 0.029]

# Predictions in extended L-band (extrema base), per-sample lambda_2

pred     = [0.277, 0.519, 0.801]
pred_err = [0.069, 0.203, 0.159]

# Direct measurements in extended L-band
meas     = [0.265, 0.482, 0.826]
meas_err = [0.030, 0.067, 0.048]

fig, ax = plt.subplots(figsize=(6.0, 4.2))

dx = 0.35  # horizontal offset so error bars don't overlap
ax.errorbar([l - dx for l in L], o_dgd, yerr=o_err,
            fmt='s--', color='tab:blue', capsize=4,
            label='O-pas')
ax.errorbar(L, pred, yerr=pred_err,
            fmt='^-', color='tab:orange', capsize=4,
            label='Napoved, razširjeni L-pas')
ax.errorbar([l + dx for l in L], meas, yerr=meas_err,
            fmt='o-', color='tab:green', capsize=4,
            label='Meritev, razširjeni L-pas')

ax.set_xlabel('Dolžina vlakna [m]')
ax.set_ylabel(r'DGD $\Delta\tau_\mathrm{PMD}$ [ps]')
ax.set_xticks(L)
ax.set_ylim(bottom=0)
ax.yaxis.set_major_formatter(
    FuncFormatter(lambda v, _: f'{v:.1f}'.replace('.', ',')))
ax.grid(True, alpha=0.3)
ax.legend(frameon=False, loc='upper left')

fig.tight_layout()
fig.savefig('Slike/fig_crossband_prediction_2.pdf')
print('Saved Slike/fig_crossband_prediction_2.pdf')