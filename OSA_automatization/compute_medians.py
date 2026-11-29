#!/usr/bin/env python3
"""
Compute median PCD from existing SOPMD_SUMMARY.csv files.
Run this on your machine pointing to your actual folders.
"""
import numpy as np
import csv
import os

configs = [
    ('10m O-band', 'SOPMD_results_10m/SOPMD_SUMMARY.csv'),
    ('20m O-band', 'SOPMD_results_20m/SOPMD_SUMMARY.csv'),
    ('30m O-band', 'SOPMD_results_30m/SOPMD_SUMMARY.csv'),
    ('10m L-band', 'SOPMD_results_10m_1550nm/SOPMD_SUMMARY.csv'),
    ('20m L-band', 'SOPMD_results_20m_1550nm/SOPMD_SUMMARY.csv'),
    ('30m L-band', 'SOPMD_results_30m_1550nm/SOPMD_SUMMARY.csv'),
]

print(f"{'Config':<14} {'N':>4} {'DGD mean':>10} {'DGD std':>10} "
      f"{'PCD mean':>12} {'PCD median':>12} {'PCD std':>12}")
print("-" * 80)

for label, path in configs:
    if not os.path.exists(path):
        print(f"{label:<14} FILE NOT FOUND: {path}")
        continue

    dgd_vals, pcd_vals = [], []
    with open(path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            if row['DGD_ps']:
                dgd_vals.append(float(row['DGD_ps']))
            if row['PCD_rms_ps2']:
                pcd_vals.append(float(row['PCD_rms_ps2']))

    dgd = np.array(dgd_vals)
    pcd = np.array(pcd_vals)

    print(f"{label:<14} {len(pcd):4d} {np.mean(dgd):10.4f} {np.std(dgd):10.4f} "
          f"{np.mean(pcd):12.6f} {np.median(pcd):12.6f} {np.std(pcd):12.6f}")