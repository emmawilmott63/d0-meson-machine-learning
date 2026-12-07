#!/usr/bin/env python3
"""
poster_working_point.py — bar charts of background rejection at fixed
signal-efficiency working points, read from
tmva/plots/poster/working_point_summary.csv (written by the ROOT macro
tmva/export_poster_data.C -- run that first; it computes the default
working points {0.3, 0.5, 0.7}. Edit that macro's targetEffs argument
and re-run it if you need different values -- this script can only plot
what's already in the CSV, since it has no ROOT access itself).

Pure Python (pandas + matplotlib). Does NOT use PyROOT.

Usage (from the project root):
    python3 scripts/poster_working_point.py [csvPath] [effS1 effS2 ...]

Default csvPath: tmva/plots/poster/working_point_summary.csv
Default: plot every working point found in the CSV.

Output:
    tmva/plots/poster/working_point_<effS>.png   one bar chart per target
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

args = sys.argv[1:]
CSV_PATH = "tmva/plots/poster/working_point_summary.csv"
if args and not args[0].replace(".", "", 1).isdigit():
    CSV_PATH = args[0]
    args = args[1:]
OUT_DIR = os.path.dirname(CSV_PATH) or "."

MODE_ORDER = ["inclusive", "charge", "kinematic", "kinematics-blind"]
BIN_ORDER = ["jetPt1_20", "jetPt20_30", "jetPt30plus"]

if not os.path.exists(CSV_PATH):
    sys.exit(f"ERROR: {CSV_PATH} not found. Run "
             f"'root -l -b -q tmva/export_poster_data.C' first.")

df = pd.read_csv(CSV_PATH)
available_effs = sorted(df["effS_target"].unique())

if args:
    requested = [float(a) for a in args]
    target_effs = []
    for e in requested:
        match = [a for a in available_effs if abs(a - e) < 1e-6]
        if not match:
            print(f"WARNING: effS={e} not found in {CSV_PATH} "
                  f"(available: {available_effs}). Skipping -- "
                  f"re-run tmva/export_poster_data.C with that value "
                  f"in targetEffs if you need it.")
            continue
        target_effs.append(match[0])
else:
    target_effs = available_effs

missing = df[df["rejB"].isna()]
if not missing.empty:
    print(f"WARNING: {len(missing)} rows have missing rejB. These will show as gaps.")

n_modes = len(MODE_ORDER)
for e in target_effs:
    sub = df[df["effS_target"] == e]
    fig, ax = plt.subplots(figsize=(11, 7))
    x = np.arange(len(BIN_ORDER))
    width = 0.8 / n_modes
    for k, mode in enumerate(MODE_ORDER):
        offset = (k - (n_modes - 1) / 2) * width
        vals = []
        for b in BIN_ORDER:
            match = sub[(sub["mode"] == mode) & (sub["bin"] == b)]
            vals.append(match["rejB"].values[0] if not match.empty else np.nan)
        ax.bar(x + offset, vals, width, label=mode)
    ax.set_xticks(x)
    ax.set_xticklabels(BIN_ORDER)
    ax.set_ylabel(f"Background rejection @ {int(round(e*100))}% signal efficiency")
    ax.set_title(f"Background rejection at fixed signal efficiency ({int(round(e*100))}%)\n"
                 f"per (mode, jet bin)")
    ax.set_ylim(0.0, 1.0)
    ax.legend()
    fig.tight_layout()
    png_path = os.path.join(OUT_DIR, f"working_point_{e}.png")
    fig.savefig(png_path, dpi=150)
    plt.close(fig)
    print(f"Saved {png_path}")