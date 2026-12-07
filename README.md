# README.md

## Directory Layout

```
macros/      C++ and ROOT macros
  bdtCommon.h           shared mode/feature/jet-bin definitions, AUC calc,
                         split-tree builder -- single source of truth for
                         train_bdt_jetbins.C, study_bdt_params.C,
                         features_jetbins.cc, and the tmva/ tools below
  train_bdt_jetbins.C   trains the final 12 BDTs (4 modes x 3 jet-pT bins)
  study_bdt_params.C    hyperparameter grid scan for one (mode, bin)
  features_jetbins.cc   per-mode feature distribution plots
scripts/
  run_generation.sh
  run_bdt_study.sh       scan driver, all modes/bins
  analyze_bdt_scan.py    scan leaderboards/heatmaps/overfit plots
  poster_final_summary.py   final-model AUC bar chart (pandas/matplotlib only)
  poster_working_point.py   background rejection @ fixed signal eff.
  plot_split_trace.py       split-depth/root-split-timeline plots
data/        (created)
plots/       (created)
logs/        (created)
tmva/        machine learning scripts and output
  plot_bdt.C             per-model diagnostic plots
  poster_plots.C         ROC overlays + importance comparisons, all modes
  export_poster_data.C   dumps AUC/working-point CSVs (no PyROOT needed)
  confusion_matrix.C     signal/background prediction-vs-truth counts
  trace_splits.C         BDT split-order/cut-sequence trace (sameSign focus)
  plots/       (created)
```

## Commands

```
make       # build programs (same as make all)
make clean # delete programs
```

### Run Individual Programs

Simulate p+p collision events in PYTHIA.
```
make generate EVENTS=1000 JOBS=3   
# or 
./scripts/run_generation.sh 1000 EVENTS 3
```
Output: `data/d0_inc_5_100.root`

Create a ROOT TTree with K-Pi pair candidates.
```
make candidates 
# or 
./buildtree data/d0_inc_5_100.root
```
Output: `data/candidates_inc_5_100.root`

Create a ROOT TTree with only opposite-charge K-Pi pair candidates.
```
make candidates-os
# or 
./buildtree_os data/d0_inc_5_100.root
```
Output: `data/candidates_os_inc_5_100.root`

Plot the TTree candidate distribution for each recorded feature.
```
make features-plots
# or 
./features_jetbins data/candidates_inc_5_100.root
```

```
make features-plots-os
# or 
./features_jetbins_os data/candidates_os_inc_5_100.root
```

Confirm TMVA (Toolkit for Multivariate Analysis) compatibility before running.
```
make check-tmva
```

---

## BDT Preselection / Feature-Ablation Modes

All BDT training and scanning (`train_bdt_jetbins.C`, `study_bdt_params.C`,
`features_jetbins.cc`) is driven by **four modes**, defined once in
`macros/bdtCommon.h` (`kModes`) and shared everywhere else. Two are
**sample-difficulty cuts** and two are **feature-ablation studies** --
they are not the same kind of manipulation, and it matters for how the
results should be read:

| Mode | Candidate cut | Feature list | Type |
|---|---|---|---|
| `inclusive` | none (besides jet-pT bin) | full | control |
| `charge` | opposite-sign only (reject `sameSign`) | `sameSign` dropped | feature ablation (charge) |
| `kinematic` | `ptK > 5 GeV/c` | full | sample-difficulty cut |
| `kinematics-blind` | none (same as `inclusive`) | `ptK`, `ptPi`, `ptHard`, `ptSoft`, `ptSum`, `ptBalance` dropped | feature ablation (kinematics) |

`charge` and `kinematics-blind` are mirror-image ablations of each
other -- same candidates, one axis of information (charge vs.
pT-magnitude) removed from what the BDT is allowed to see. `kinematic`
is a genuinely different kind of change (it narrows the candidate
sample itself, removing the easy low-pT background) and should not be
read as directly comparable to the two ablation modes without that
distinction in mind.

Jet-pT bins (`kJetBins` in `bdtCommon.h`): `jetPt1_20`, `jetPt20_30`,
`jetPt30plus`. Every mode is trained/scanned in all three bins
separately (not pooled) -- see project notes on why jet-pT bins were
kept rather than collapsed into one pooled sample (statistical
imbalance across bins, and losing cross-regime robustness as evidence).

---

## Hyperparameter Scan

Grid (`macros/study_bdt_params.C`): `NTrees={300,600,900}`,
`MaxDepth={2,4,6}`, `MinNodeSize={0.01,0.1,1}%`,
`Shrinkage={0.01,0.1,0.5}` -> 81 configs per (mode, bin), 972 total
across all 4 modes x 3 bins.

Run the full scan (or one mode at a time):
```
./scripts/run_bdt_study.sh data/candidates_inc_5_100.root All
# or one mode:
./scripts/run_bdt_study.sh data/candidates_inc_5_100.root Charge
```
Modes accepted (case-insensitive): `C|Charge`, `K|Kinematic`,
`Inc|Inclusive`, `KB|Blind|Kinematics-blind`, `All`.

Output: `data/bdt_param_scan.csv` (one row per config; re-run after
changing the grid only after deleting this file first, since a
partially-overlapping old/new grid will produce an inconsistent,
non-rectangular table).

Analyze the scan:
```
python3 scripts/analyze_bdt_scan.py
```
Output (per mode/bin, 12 groups): `plots/scan/leaderboard_<mode>_<bin>.csv`,
`scan_lines_<mode>_<bin>.png`, `scan_heatmap_<mode>_<bin>.png`,
`scan_overfit_<mode>_<bin>.png`; across all groups:
`plots/scan/best_config_summary.csv`, `scan_best_summary.png`.

---

## Train the Final BDTs

Trains all 12 (mode x bin) models, using the tuned hyperparameters from
`plots/scan/best_config_summary.csv` if present (falls back to a
hardcoded default + warning otherwise -- run the scan first for a real
result).
```
make train-bdt-jetbins
# or 
root -l -b -q 'train_bdt_jetbins.C("data/candidates_inc_5_100.root","tmva")'
```
Output per model: `tmva/BDT_<mode>_<bin>.root` (contains the TMVA
output, `AUC_test`/`AUC_train` TParameters, and a `VariableImportance`
histogram) and `tmva/plots/<model>/variable_importance.png`.

Plot per-model diagnostics (classifier output, efficiencies,
overtraining check, ROC curve, variable importance):
```
root -l -q 'tmva/plot_bdt.C()'
```

---

## Poster Figures

Cross-mode comparison figures, built from the 12 final trained models.

```
make poster-plots
```
equivalent to:
```
root -l -b -q 'tmva/poster_plots.C()'
root -l -b -q 'tmva/export_poster_data.C()'
python3 scripts/poster_final_summary.py
python3 scripts/poster_working_point.py
```

Output, all in `tmva/plots/poster/`:
- `roc_overlay_<bin>.png` -- all 4 modes overlaid, one per jet-pT bin
- `importance_inclusive_vs_charge_<bin>.png`,
  `importance_inclusive_vs_kinematic_<bin>.png`,
  `importance_inclusive_vs_kinematics-blind_<bin>.png` -- paired
  split-frequency bars
- `final_auc_summary.csv` / `.png` -- AUC(test/train) per (mode, bin)
- `working_point_summary.csv`, `working_point_0.3.png`,
  `working_point_0.5.png`, `working_point_0.7.png` -- background
  rejection at fixed signal efficiency (default targets 30/50/70%;
  edit `targetEffs` in `tmva/export_poster_data.C` and re-run it to
  change these)

Note: `export_poster_data.C` and the two Python scripts exist because
PyROOT is not installed in this project's `.venv` -- all ROOT-file
reading happens in C++ (`export_poster_data.C`), writing plain CSVs
that the Python scripts read with pandas only.

---

## Sanity-Check Tools

**Confusion matrix** -- for one specific (mode, bin, hyperparameter
point), reports exact candidate counts: how many the trained BDT
scores as signal/background vs. how many are actually signal/
background by truth label (full TP/FP/TN/FN table, train/test/combined).
Retrains that one config directly (independent of the saved scan/final
models), so you can check any hyperparameter point as a representative
spot-check.
```
make confusion-matrix INPUT=data/candidates_inc_5_100.root MODE=charge \
    BIN=jetPt1_20 NTREES=600 MAXDEPTH=4 MINNODE=0.1 SHRINK=0.1 CUT=0.0
```
Output: console table + `data/confusion_summary.csv`.

**Split-order tracing** -- parses an already-trained final model's TMVA
weights XML to show which variable is cut on, at what depth, and in
which boosting iteration (tree index) -- in particular, how often (if
ever) `sameSign` is used, and whether it tends to appear at the root
(earliest/most decisive split) or deeper in the tree. Requires
`make train-bdt-jetbins` to have been run first.
```
make trace-splits MODE=kinematic BIN=jetPt1_20
```
Output: `tmva/plots/<model>/split_nodes.csv`,
`root_splits_by_tree.csv`, `split_depth_hist.png`,
`root_split_timeline.png`. `sameSign` has no splits to report in
`charge` mode (fully ablated there) -- expected, not an error.
