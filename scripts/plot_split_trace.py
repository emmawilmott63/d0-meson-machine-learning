#!/usr/bin/env python3
"""
plot_split_trace.py — visualizes the split trace produced by
tmva/trace_splits.C: where in the boosting sequence (tree index) and at
what depth sameSign cuts occur, if at all.

Usage (from the project root):
    python3 scripts/plot_split_trace.py <model>
Example:
    python3 scripts/plot_split_trace.py BDT_kinematic_jetPt1_20

Reads:
    tmva/plots/<model>/split_nodes.csv
    tmva/plots/<model>/root_splits_by_tree.csv

Output:
    tmva/plots/<model>/split_depth_hist.png   sameSign vs all-split depth
    tmva/plots/<model>/root_split_timeline.png  root-split variable vs tree index
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

if len(sys.argv) < 2:
    sys.exit("Usage: python3 scripts/plot_split_trace.py <model>")
MODEL = sys.argv[1]
DIR = f"tmva/plots/{MODEL}"

all_path = os.path.join(DIR, "split_nodes.csv")
root_path = os.path.join(DIR, "root_splits_by_tree.csv")
if not os.path.exists(all_path) or not os.path.exists(root_path):
    sys.exit(f"ERROR: missing CSVs in {DIR}. Run "
             f"'root -l -b -q tmva/trace_splits.C(...)' for this model first.")

df = pd.read_csv(all_path)
root_df = pd.read_csv(root_path)

has_samesign = (df["variable"] == "sameSign").any()

# --- Plot 1: depth distribution, sameSign vs all splits ---
fig, ax = plt.subplots(figsize=(8, 6))
max_depth = df["depth"].max()
bins = np.arange(0, max_depth + 2) - 0.5
ax.hist(df["depth"], bins=bins, alpha=0.5, label="All splits", density=True)
if has_samesign:
    ax.hist(df.loc[df["variable"] == "sameSign", "depth"], bins=bins,
            alpha=0.7, label="sameSign splits", density=True, color="crimson")
else:
    ax.text(0.5, 0.5, "sameSign is not a feature in this mode\n(fully ablated)",
            transform=ax.transAxes, ha="center", va="center", fontsize=11)
ax.set_xlabel("Split depth (0 = root)")
ax.set_ylabel("Density")
ax.set_title(f"{MODEL}: split depth, sameSign vs. all variables")
ax.legend()
fig.tight_layout()
out1 = os.path.join(DIR, "split_depth_hist.png")
fig.savefig(out1, dpi=150)
plt.close(fig)
print(f"Saved {out1}")

# --- Plot 2: root-split variable vs. boosting iteration (tree index) ---
fig, ax = plt.subplots(figsize=(11, 4))
root_df = root_df.sort_values("itree")
if has_samesign:
    indicator = (root_df["variable"] == "sameSign").astype(int)
    ax.scatter(root_df["itree"], indicator, s=8, alpha=0.6, label="root split = sameSign")
    window = max(5, len(root_df) // 40)
    rolling = indicator.rolling(window, center=True, min_periods=1).mean()
    ax.plot(root_df["itree"], rolling, color="crimson",
            label=f"rolling mean (window={window})")
    ax.set_ylim(-0.1, 1.1)
    ax.set_ylabel("Root split is sameSign (1/0)")
else:
    ax.text(0.5, 0.5, "sameSign is not a feature in this mode (fully ablated) -- "
                       "no root-split timeline to show.",
            transform=ax.transAxes, ha="center", va="center", fontsize=11)
ax.set_xlabel("Tree index (boosting iteration)")
ax.set_title(f"{MODEL}: is sameSign the root split, by boosting iteration?")
if has_samesign:
    ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
out2 = os.path.join(DIR, "root_split_timeline.png")
fig.savefig(out2, dpi=150)
plt.close(fig)
print(f"Saved {out2}")