#!/usr/bin/env python3
"""
analyze_bdt_scan.py — summarize and plot the BDT hyperparameter grid scan
results produced by macros/study_bdt_params.C (data/bdt_param_scan.csv).

Usage (from the project root):
    python3 scripts/analyze_bdt_scan.py [csvPath] [outDir]

Defaults:
    csvPath = data/bdt_param_scan.csv
    outDir  = plots/scan

Outputs (per (mode, bin) group, up to 12 groups total):
    <outDir>/leaderboard_<mode>_<bin>.csv   - top-10 configs sorted by aucTest
    <outDir>/scan_lines_<mode>_<bin>.png    - AUC(test) vs NTrees, lines per
                                               MaxDepth, panels = MinNodeSize x Shrinkage
    <outDir>/scan_heatmap_<mode>_<bin>.png  - best aucTest per MaxDepth x MinNodeSize
    <outDir>/scan_overfit_<mode>_<bin>.png  - train/test gap distribution per MaxDepth

Plus, across all groups:
    <outDir>/best_config_summary.csv        - one row per (mode, bin): best config + its AUCs
    <outDir>/scan_best_summary.png           - bar chart comparing best aucTest across all groups
"""

import sys
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CSV_PATH = sys.argv[1] if len(sys.argv) > 1 else "data/bdt_param_scan.csv"
OUT_DIR  = sys.argv[2] if len(sys.argv) > 2 else "plots/scan"

BIN_ORDER  = ["jetPt1_20", "jetPt20_30", "jetPt30plus"]
# NOTE: this previously read ["inclusive", "OS"] -- "OS" was a stale label
# from before study_bdt_params.C was renamed to use "charge"/"kinematic"/
# "kinematics-blind". Since pd.Categorical() silently maps any value not
# in this list to NaN, and groupby(observed=True) silently drops NaN
# groups, every "charge" and "kinematic" row was being excluded from
# every output below with no error or warning. Fixed by matching this
# list to macros/bdtCommon.h's kModes exactly (plus the new ablation mode).
MODE_ORDER = ["inclusive", "charge", "kinematic", "kinematics-blind"]

os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(CSV_PATH)
# Recompute gap defensively: a run performed before the aucTrain/gap fix
# (EvaluateAllMethods missing) would have aucTrain = -1, gap = -1. Flag
# and drop those from the overfitting analysis rather than silently
# plotting nonsense.
df["gap"] = df["aucTrain"] - df["aucTest"]
bad_train = df["aucTrain"] < 0
if bad_train.any():
    print(f"WARNING: {bad_train.sum()} rows have aucTrain=-1 (missing train "
          f"histogram) and will be excluded from overfitting plots.\n")

df["bin"]  = pd.Categorical(df["bin"],  categories=BIN_ORDER,  ordered=True)
df["mode"] = pd.Categorical(df["mode"], categories=MODE_ORDER, ordered=True)

# Defensive check: catch any future label mismatch immediately instead of
# letting it silently vanish into a dropped NaN group again.
unmapped = df[df["mode"].isna() | df["bin"].isna()]
if not unmapped.empty:
    bad_modes = sorted(set(unmapped["mode"].astype(str)) - set(MODE_ORDER))
    bad_bins  = sorted(set(unmapped["bin"].astype(str)) - set(BIN_ORDER))
    print(f"WARNING: {len(unmapped)} rows have a mode/bin not in "
          f"MODE_ORDER/BIN_ORDER and will be silently dropped by groupby. "
          f"Unrecognized mode values: {bad_modes}, bin values: {bad_bins}\n")

df = df.sort_values(["mode", "bin"])

groups = df.groupby(["mode", "bin"], observed=True)
print(f"Loaded {len(df)} rows from {CSV_PATH}")
print(f"Found {len(groups)} (mode, bin) groups.\n")

# ---------------------------------------------------------------------------
# 1. Leaderboards: top-10 configs per group, by test AUC
# ---------------------------------------------------------------------------
cols = ["nTrees", "maxDepth", "minNodeSize", "shrinkage", "aucTrain", "aucTest", "gap"]
summary_rows = []

for (mode, binTag), g in groups:
    top = g.sort_values("aucTest", ascending=False).head(10).copy()
    top_path = os.path.join(OUT_DIR, f"leaderboard_{mode}_{binTag}.csv")
    top[cols].to_csv(top_path, index=False)

    best = top.iloc[0]
    summary_rows.append({
        "mode": mode, "bin": binTag,
        "best_aucTest": best["aucTest"], "best_aucTrain": best["aucTrain"],
        "best_gap": best["gap"], "nTrees": best["nTrees"],
        "maxDepth": best["maxDepth"], "minNodeSize": best["minNodeSize"],
        "shrinkage": best["shrinkage"],
    })

    print(f"=== {mode} / {binTag} — top 5 by aucTest ===")
    print(top[cols].head(5).to_string(index=False, float_format=lambda x: f"{x:.4f}"))
    print(f"(full top-10 saved to {top_path})\n")

summary = pd.DataFrame(summary_rows)
summary_path = os.path.join(OUT_DIR, "best_config_summary.csv")
summary.to_csv(summary_path, index=False)
print("=== Best configuration per (mode, bin) ===")
print(summary.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
print(f"(saved to {summary_path})\n")

# ---------------------------------------------------------------------------
# 2. Per-group line plots: aucTest vs NTrees, one line per MaxDepth,
#    arranged in a MinNodeSize (rows) x Shrinkage (cols) grid.
# ---------------------------------------------------------------------------
depths = sorted(df["maxDepth"].unique())
cmap = plt.get_cmap("viridis", len(depths))
depth_color = {d: cmap(i) for i, d in enumerate(depths)}

for (mode, binTag), g in groups:
    minNodes   = sorted(g["minNodeSize"].unique(), reverse=True)
    shrinkages = sorted(g["shrinkage"].unique())

    fig, axes = plt.subplots(len(minNodes), len(shrinkages),
                              figsize=(9, 7), sharex=True, sharey=True)
    for i, mn in enumerate(minNodes):
        for j, sh in enumerate(shrinkages):
            ax = axes[i, j] if len(minNodes) > 1 else axes[j]
            cell = g[(g["minNodeSize"] == mn) & (g["shrinkage"] == sh)]
            for d in depths:
                line = cell[cell["maxDepth"] == d].sort_values("nTrees")
                ax.plot(line["nTrees"], line["aucTest"], "o-",
                         color=depth_color[d], label=f"depth={d}")
            ax.set_title(f"MinNodeSize={mn}%  Shrinkage={sh}", fontsize=8)
            ax.tick_params(labelsize=7)
            if i == len(minNodes) - 1:
                ax.set_xlabel("NTrees", fontsize=8)
            if j == 0:
                ax.set_ylabel("AUC (test)", fontsize=8)

    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=len(depths),
               fontsize=8, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(f"{mode} / {binTag}: AUC(test) across the full grid",
                 fontsize=11, y=1.08)
    fig.tight_layout()
    out_path = os.path.join(OUT_DIR, f"scan_lines_{mode}_{binTag}.png")
    fig.savefig(out_path, dpi=100, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")

# ---------------------------------------------------------------------------
# 3. Per-group heatmap: best aucTest per (MaxDepth, MinNodeSize),
#    maximized over Shrinkage and NTrees.
# ---------------------------------------------------------------------------
for (mode, binTag), g in groups:
    pivot = g.pivot_table(values="aucTest", index="minNodeSize",
                           columns="maxDepth", aggfunc="max")
    pivot = pivot.sort_index(ascending=False)

    fig, ax = plt.subplots(figsize=(9, 7))
    im = ax.imshow(pivot.values, cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns)
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels([f"{v}%" for v in pivot.index])
    ax.set_xlabel("MaxDepth")
    ax.set_ylabel("MinNodeSize")
    ax.set_title(f"{mode} / {binTag}: best AUC(test)\n"
                 f"(max over Shrinkage, NTrees)")
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            val = pivot.values[i, j]
            ax.text(j, i, f"{val:.3f}", ha="center", va="center",
                     color="white" if val < pivot.values.mean() else "black",
                     fontsize=9)
    fig.colorbar(im, ax=ax, label="AUC (test)")
    fig.tight_layout()
    out_path = os.path.join(OUT_DIR, f"scan_heatmap_{mode}_{binTag}.png")
    fig.savefig(out_path, dpi=100)
    plt.close(fig)
    print(f"Saved {out_path}")

# ---------------------------------------------------------------------------
# 4. Per-group overfitting check: distribution of (aucTrain - aucTest)
#    per MaxDepth, as a boxplot. Rows with aucTrain=-1 are excluded.
# ---------------------------------------------------------------------------
for (mode, binTag), g in groups:
    g_ok = g[g["aucTrain"] >= 0]
    if g_ok.empty:
        print(f"Skipping overfit plot for {mode}/{binTag}: no valid aucTrain values.")
        continue

    fig, ax = plt.subplots(figsize=(9, 7))
    data = [g_ok[g_ok["maxDepth"] == d]["gap"].values for d in depths]
    ax.boxplot(data, tick_labels=[str(d) for d in depths])
    ax.axhline(0, color="gray", linewidth=1, linestyle="--")
    ax.set_xlabel("MaxDepth")
    ax.set_ylabel("Gap (aucTrain - aucTest)")
    ax.set_title(f"{mode} / {binTag}: overtraining gap by MaxDepth\n"
                 f"(spread across MinNodeSize, Shrinkage, NTrees)")
    fig.tight_layout()
    out_path = os.path.join(OUT_DIR, f"scan_overfit_{mode}_{binTag}.png")
    fig.savefig(out_path, dpi=100)
    plt.close(fig)
    print(f"Saved {out_path}")

# ---------------------------------------------------------------------------
# 5. Cross-group summary: best aucTest achieved in each (mode, bin).
#    Generalized to however many modes are in MODE_ORDER -- previously
#    hardcoded a fixed width/offset assuming exactly 2 modes, which would
#    have overlapped/mis-centered bars as soon as a 3rd or 4th mode
#    (charge, kinematic, kinematics-blind) was added.
# ---------------------------------------------------------------------------
n_modes = len(MODE_ORDER)
fig, ax = plt.subplots(figsize=(11, 7))
x = np.arange(len(BIN_ORDER))
width = 0.8 / n_modes
for k, mode in enumerate(MODE_ORDER):
    offset = (k - (n_modes - 1) / 2) * width
    vals = [summary[(summary["mode"] == mode) & (summary["bin"] == b)]["best_aucTest"]
            .values[0] if not summary[(summary["mode"] == mode) & (summary["bin"] == b)].empty
            else np.nan for b in BIN_ORDER]
    ax.bar(x + offset, vals, width, label=mode)
ax.set_xticks(x)
ax.set_xticklabels(BIN_ORDER)
ax.set_ylabel("Best AUC (test)")
ax.set_title("Best achievable AUC(test) per (mode, jet bin)")
ax.set_ylim(0.5, 1.0)
ax.legend()
fig.tight_layout()
out_path = os.path.join(OUT_DIR, "scan_best_summary.png")
fig.savefig(out_path, dpi=100)
plt.close(fig)
print(f"Saved {out_path}")

print("\nDone.")