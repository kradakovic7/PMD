import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os

# --- CONFIGURATION ---
# Format: (csv_path, length_m, band_label)
FILE_MAP = [
    ("PMD_summaries_1550nm_compare/SUMMARY_10m.csv",        10, "O"),
    ("PMD_summaries_1550nm_compare/SUMMARY_20m.csv",        20, "O"),
    ("PMD_summaries_1550nm_compare/SUMMARY_30m.csv",        30, "O"),
    ("PMD_summaries_1550nm_compare/SUMMARY_10m_1550nm.csv", 10, "L"),
    ("PMD_summaries_1550nm_compare/SUMMARY_20m_1550nm.csv", 20, "L"),
    ("PMD_summaries_1550nm_compare/SUMMARY_30m_1550nm.csv", 30, "L"),
]

OUTPUT_FILE = "PMD_summaries_1550nm_compare/dgd_vs_length.png"

# --- READ DATA ---
results = []

for filepath, length, band in FILE_MAP:
    if not os.path.exists(filepath):
        print(f"Warning: {filepath} not found, skipping")
        continue

    df = pd.read_csv(filepath)

    # Find the DGD column (look for "DGD" in column names)
    dgd_col = next((c for c in df.columns if "DGD" in c), None)
    # Find the PMD coefficient column
    pmd_col = next((c for c in df.columns if "PMD" in c), None)

    if dgd_col:
        results.append({
            'length': length,
            'band': band,
            'dgd_mean': df[dgd_col].mean(),
            'dgd_std': df[dgd_col].std(),
            'pmd_mean': df[pmd_col].mean() if pmd_col else None,
            'pmd_std': df[pmd_col].std() if pmd_col else None,
        })
        print(f"Loaded: {length}m {band}-Band from {filepath} "
              f"(DGD = {df[dgd_col].mean():.4f} ± {df[dgd_col].std():.4f} ps)")
    else:
        print(f"Error: No DGD column in {filepath}")

# --- ORGANISE BY BAND ---
o_band = sorted([r for r in results if r['band'] == 'O'], key=lambda x: x['length'])
l_band = sorted([r for r in results if r['band'] == 'L'], key=lambda x: x['length'])

lengths_o = np.array([r['length'] for r in o_band])
dgd_o     = np.array([r['dgd_mean'] for r in o_band])
dgd_o_std = np.array([r['dgd_std'] for r in o_band])

lengths_l = np.array([r['length'] for r in l_band])
dgd_l     = np.array([r['dgd_mean'] for r in l_band])
dgd_l_std = np.array([r['dgd_std'] for r in l_band])

# --- sqrt(L) REFERENCE (normalised to 10m) ---
lengths_fine = np.linspace(8, 35, 100)
dgd_sqrtL_o = dgd_o[0] * np.sqrt(lengths_fine / lengths_o[0])
dgd_sqrtL_l = dgd_l[0] * np.sqrt(lengths_fine / lengths_l[0])

# --- PLOT ---
fig, ax = plt.subplots(figsize=(8, 5))

ax.errorbar(lengths_o, dgd_o, yerr=dgd_o_std, fmt='o-', color='#1f77b4',
            capsize=5, markersize=8, linewidth=1.5, label='O-Band (1240–1400 nm)')
ax.errorbar(lengths_l, dgd_l, yerr=dgd_l_std, fmt='s-', color='#d62728',
            capsize=5, markersize=8, linewidth=1.5, label='Ext. L-Band (1570–1715 nm)')

#ax.plot(lengths_fine, dgd_sqrtL_o, '--', color='#1f77b4', alpha=0.4,
        #label=r'$\propto\sqrt{L}$ (strong coupling)')
#ax.plot(lengths_fine, dgd_sqrtL_l, '--', color='#d62728', alpha=0.4)

ax.set_xlabel('Fibre length (m)', fontsize=12)
ax.set_ylabel(r'DGD $\Delta\tau_\mathrm{PMD}$ (ps)', fontsize=12)
ax.set_xticks([10, 20, 30])
ax.set_xlim(5, 35)
ax.grid(True, linestyle='--', alpha=0.3)
ax.legend(fontsize=10)
plt.tight_layout()

os.makedirs(os.path.dirname(OUTPUT_FILE), exist_ok=True)
plt.savefig(OUTPUT_FILE, dpi=200, bbox_inches='tight')
plt.close()

print(f"\nSaved: {OUTPUT_FILE}")