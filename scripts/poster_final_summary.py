#!/usr/bin/env python3
"""
poster_final_summary.py — reads AUC_test / AUC_train from the twelve
final trained models (tmva/BDT_<mode>_<bin>.root, from
train_bdt_jetbins.C) and produces a cross-mode summary bar chart plus a
CSV table, matching the style of plots/scan/scan_best_summary.png but for
the final tuned models actually used for the poster (rather than the
scan's own best-found value, which is a useful cross-check between the
two).

Usage (from the project root):
    python3 scripts/poster_final_summary.py

Output:
    tmva/plots/poster/final_auc_summary.csv
    tmva/plots/poster/final_auc_summary.png
"""

import os
import ROOT
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import csv

MODES = ["inclusive", "charge", "kinematic", "kinematics-blind"]
BINS = ["jetPt1_20", "jetPt20_30", "jetPt30plus"]
OUT_DIR = "tmva/plots/poster"

os.makedirs(OUT_DIR, exist_ok=True)

rows = []
for mode in MODES:
    for bin_tag in BINS:
        path = f"tmva/BDT_{mode}_{bin_tag}.root"
        if not os.path.exists(path):
            print(f"WARNING: missing {path}, skipping.")
            rows.append({"mode": mode, "bin": bin_tag,
                         "aucTest": np.nan, "aucTrain": np.nan, "gap": np.nan})
            continue
        f = ROOT.TFile.Open(path, "READ")
        aucTestObj = f.Get("AUC_test")
        aucTrainObj = f.Get("AUC_train")
        aucTest = aucTestObj.GetVal() if aucTestObj else np.nan
        aucTrain = aucTrainObj.GetVal() if aucTrainObj else np.nan
        gap = aucTrain - aucTest if not (np.isnan(aucTest) or np.isnan(aucTrain)) else np.nan
        rows.append({"mode": mode, "bin": bin_tag,
                     "aucTest": aucTest, "aucTrain": aucTrain, "gap": gap})
        f.Close()

csv_path = os.path.join(OUT_DIR, "final_auc_summary.csv")
with open(csv_path, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["mode", "bin", "aucTest", "aucTrain", "gap"])
    writer.writeheader()
    writer.writerows(rows)
print(f"Saved {csv_path}")
for r in rows:
    print(f"  {r['mode']:18s} {r['bin']:14s} "
          f"aucTest={r['aucTest']:.4f}  aucTrain={r['aucTrain']:.4f}  gap={r['gap']:.4f}"
          if not np.isnan(r["aucTest"]) else f"  {r['mode']:18s} {r['bin']:14s} MISSING")

# --- Bar chart: AUC(test) per (mode, bin) ---
n_modes = len(MODES)
fig, ax = plt.subplots(figsize=(11, 7))
x = np.arange(len(BINS))
width = 0.8 / n_modes
for k, mode in enumerate(MODES):
    offset = (k - (n_modes - 1) / 2) * width
    vals = [next(r["aucTest"] for r in rows if r["mode"] == mode and r["bin"] == b)
            for b in BINS]
    ax.bar(x + offset, vals, width, label=mode)
ax.set_xticks(x)
ax.set_xticklabels(BINS)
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