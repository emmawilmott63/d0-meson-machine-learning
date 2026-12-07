#!/usr/bin/env python3
"""
poster_working_point.py — background rejection at fixed signal-efficiency
working points, read from the twelve final trained models
(tmva/BDT_<mode>_<bin>.root, from train_bdt_jetbins.C). Complements the
full ROC overlay (tmva/poster_plots.C's roc_overlay_<bin>.png): instead
of the whole curve, this reduces each curve to a few concrete numbers at
chosen target efficiencies -- the figure you'd actually quote, e.g.
"at 50% signal efficiency, mode X achieves Y% background rejection."

Usage (from the project root):
    python3 scripts/poster_working_point.py [effS1 effS2 ...]

Default working points: 0.3 0.5 0.7
(interpreted as fractions, i.e. 0.5 = 50% signal efficiency)

Output:
    tmva/plots/poster/working_point_summary.csv     long-format table
    tmva/plots/poster/working_point_<effS>.png       one bar chart per target
"""

import os
import sys
import csv
import ROOT
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MODES = ["inclusive", "charge", "kinematic", "kinematics-blind"]
BINS = ["jetPt1_20", "jetPt20_30", "jetPt30plus"]
OUT_DIR = "tmva/plots/poster"

TARGET_EFFS = [float(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else [0.3, 0.5, 0.7]
for e in TARGET_EFFS:
    if not (0.0 < e < 1.0):
        sys.exit(f"ERROR: working points must be in (0,1); got {e}")

os.makedirs(OUT_DIR, exist_ok=True)

rows = []
for mode in MODES:
    for bin_tag in BINS:
        model = f"BDT_{mode}_{bin_tag}"
        path = f"tmva/{model}.root"
        if not os.path.exists(path):
            print(f"WARNING: missing {path}, skipping.")
            for e in TARGET_EFFS:
                rows.append({"mode": mode, "bin": bin_tag, "effS_target": e, "rejB": np.nan})
            continue

        f = ROOT.TFile.Open(path, "READ")
        dataset = f"data/dataset_{model}/Method_BDT/BDT"
        roc = f.Get(f"{dataset}/MVA_BDT_rejBvsS")
        if not roc:
            print(f"WARNING: no MVA_BDT_rejBvsS in {path}, skipping.")
            for e in TARGET_EFFS:
                rows.append({"mode": mode, "bin": bin_tag, "effS_target": e, "rejB": np.nan})
            f.Close()
            continue

        xlo, xhi = roc.GetXaxis().GetXmin(), roc.GetXaxis().GetXmax()
        for e in TARGET_EFFS:
            if e < xlo or e > xhi:
                print(f"WARNING: {model} effS={e} outside histogram range "
                      f"[{xlo:.3f},{xhi:.3f}]; recording NaN.")
                rejB = np.nan
            else:
                rejB = roc.Interpolate(e)
            rows.append({"mode": mode, "bin": bin_tag, "effS_target": e, "rejB": rejB})
        f.Close()

csv_path = os.path.join(OUT_DIR, "working_point_summary.csv")
with open(csv_path, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["mode", "bin", "effS_target", "rejB"])
    writer.writeheader()
    writer.writerows(rows)
print(f"Saved {csv_path}")

# --- One bar chart per working point: x=bin, grouped bars=mode ---
n_modes = len(MODES)
for e in TARGET_EFFS:
    fig, ax = plt.subplots(figsize=(11, 7))
    x = np.arange(len(BINS))
    width = 0.8 / n_modes
    for k, mode in enumerate(MODES):
        offset = (k - (n_modes - 1) / 2) * width
        vals = [next(r["rejB"] for r in rows
                     if r["mode"] == mode and r["bin"] == b and r["effS_target"] == e)
                for b in BINS]
        ax.bar(x + offset, vals, width, label=mode)
    ax.set_xticks(x)
    ax.set_xticklabels(BINS)
    ax.set_ylabel(f"Background rejection @ {int(e*100)}% signal efficiency")
    ax.set_title(f"Background rejection at fixed signal efficiency ({int(e*100)}%)\n"
                 f"per (mode, jet bin)")
    ax.set_ylim(0.0, 1.0)
    ax.legend()
    fig.tight_layout()
    png_path = os.path.join(OUT_DIR, f"working_point_{e}.png")
    fig.savefig(png_path, dpi=150)
    plt.close(fig)
    print(f"Saved {png_path}")