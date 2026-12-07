#!/usr/bin/env python3
"""
poster_final_summary.py — bar chart of final-model AUC(test) across all
12 (mode, bin) combinations, read from
tmva/plots/poster/final_auc_summary.csv (written by the ROOT macro
tmva/export_poster_data.C -- run that first).

Pure Python (pandas + matplotlib). Does NOT use PyROOT, which is not
installed in this project's .venv; all ROOT-file reading happens in
tmva/export_poster_data.C instead.

Usage (from the project root):
    python3 scripts/poster_final_summary.py [csvPath]

Default csvPath: tmva/plots/poster/final_auc_summary.csv

Output:
    tmva/plots/poster/final_auc_summary.png
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV_PATH = sys.argv[1] if len(sys.argv) > 1 else "tmva/plots/poster/final_auc_summary.csv"
OUT_DIR = os.path.dirname(CSV_PATH) or "."

MODE_ORDER = ["inclusive", "charge", "kinematic", "kinematics-blind"]
BIN_ORDER = ["jetPt1_20", "jetPt20_30", "jetPt30plus"]

if not os.path.exists(CSV_PATH):
    sys.exit(f"ERROR: {CSV_PATH} not found. Run "
             f"'root -l -b -q tmva/export_poster_data.C' first.")

df = pd.read_csv(CSV_PATH)
missing = df[df["aucTest"].isna()]
if not missing.empty:
    print(f"WARNING: {len(missing)} (mode,bin) rows have missing aucTest "
          f"(model file or histogram absent). These will show as gaps.")
    print(missing[["mode", "bin"]].to_string(index=False))

print(df.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

n_modes = len(MODE_ORDER)
fig, ax = plt.subplots(figsize=(11, 7))
x = np.arange(len(BIN_ORDER))
width = 0.8 / n_modes
for k, mode in enumerate(MODE_ORDER):
    offset = (k - (n_modes - 1) / 2) * width
    vals = []
    for b in BIN_ORDER:
        match = df[(df["mode"] == mode) & (df["bin"] == b)]
        vals.append(match["aucTest"].values[0] if not match.empty else np.nan)
    ax.bar(x + offset, vals, width, label=mode)
ax.set_xticks(x)
ax.set_xticklabels(BIN_ORDER)
ax.set_ylabel("AUC (test)")
ax.set_title("Final model AUC(test) per (mode, jet bin)\n"
             "(tuned hyperparameters from the grid scan)")
ax.set_ylim(0.5, 1.0)
ax.legend()
fig.tight_layout()
png_path = os.path.join(OUT_DIR, "final_auc_summary.png")
fig.savefig(png_path, dpi=150)
plt.close(fig)
print(f"Saved {png_path}")