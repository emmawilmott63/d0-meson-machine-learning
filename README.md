# Directory Layout

```
macros/      C++ and ROOT macros
  analysisUtils.h    shared CLI/CSV helpers (getOption, getTag, upsertCsvRow, ...)
  bdtCommon.h         shared BDT constants/helpers: jet-pT bins, input-variable
                      list, preselection-mode cut logic (inclusive/charge/
                      kinematic), AUC computation, scratch-file-backed split
                      trees. Used by train_bdt_jetbins.C, features_jetbins.cc,
                      and study_bdt_params.C.
  generateCommon.h    shared helpers for the PYTHIA generators
  buildtree.cc        particle tree -> K-pi candidate tree
  features_jetbins.cc candidate-feature plots (inclusive/charge/kinematic x
                      3 jet-pT bins)
  jets-charm.cc       PYTHIA generator, charm-enriched sample
  jets-inc.cc         PYTHIA generator, inclusive sample
  reconstructD0.cc    D0 truth-reconstruction helper
  study_bdt_params.C  hyperparameter scan for one (mode, jet-pT bin)
  plots/              (created)
scripts/     
  run_generation.sh   drives jets-charm / jets-inc over multiple jobs
  run_bdt_study.sh     drives study_bdt_params.C over all 3 bins for one
                       or all 3 modes
  analyze_bdt_scan.py leaderboards/plots from the hyperparameter scan CSV
data/        (created)
  scan/      (created) per-run TMVA output from the BDT hyperparameter scan
plots/       (created)
  <mode>/    (created) feature plots per preselection mode
logs/        (created)
tmva/        BDT training macro and output
  plots/     (created)
```

# Commands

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

Create a ROOT TTree with K-Pi pair candidates. Both daughters are always
required to be constituents of the same reconstructed anti-kT jet
(`sameJet`); this is enforced at construction time in `buildtree.cc`, not
by anything downstream.
```
make candidates 
# or 
./buildtree data/d0_inc_5_100.root
```
Output: `data/candidates_inc_5_100.root`

Plot the candidate distribution for every recorded feature, across all
three BDT preselection modes and all three shared-jet-pT bins (9 sets of
panels total, one tree pass). Modes (see `macros/bdtCommon.h` for exact
cut definitions):
  - `inclusive` — no preselection cut; `sameSign` plotted/scored as a feature
  - `charge`    — opposite-sign-only cut; `sameSign` excluded (constant after the cut)
  - `kinematic` — `ptK > 5 GeV/c` cut; no charge cut; `sameSign` plotted/scored as a feature
```
make features-plots
# or 
./features_jetbins data/candidates_inc_5_100.root
```
Output: `plots/<mode>/features<tag>_<bin>.png` for each of the 3 modes x 3 bins

Confirm TMVA (Toolkit for Multivariate Analysis) compatibility before running.
```
make check-tmva
```

Train BDTs (boosted decision trees) across the same three preselection
modes and three jet-pT bins (9 models total), from the single full
candidate file.
```
make train-bdt-jetbins
# or 
root -l -b -q 'train_bdt_jetbins.C("data/candidates_inc_5_100.root","tmva")'
```
Output: `tmva/BDT_<mode>_<bin>.root`, `tmva/plots/BDT_<mode>_<bin>/variable_importance.png`

Plot BDT results
```
root -l -q 'tmva/plot_bdt.C()'
```

Scan BDT hyperparameters (NTrees, MaxDepth, MinNodeSize, Shrinkage) for one
mode and one jet-pT bin.
```
root -l -b -q 'macros/study_bdt_params.C("data/candidates_inc_5_100.root","charge","jetPt1_20")'
```
Output: appends rows to `data/bdt_param_scan.csv`

Run the full hyperparameter scan across all three jet-pT bins for a chosen
mode (or all three modes). Mode is case-insensitive; short or full form
both accepted: `C`/`Charge`, `K`/`Kinematic`, `Inc`/`Inclusive`, or `All`.
```
./scripts/run_bdt_study.sh data/candidates_inc_5_100.root Charge
```
Output: `data/bdt_param_scan.csv`

Analyze and visualize the scan results: leaderboards (top-10 per group),
best-config summary, line plots, heatmaps, and a cross-group AUC comparison.
```
python3 scripts/analyze_bdt_scan.py
```
Output: `plots/scan/leaderboard_<mode>_<bin>.csv`, `plots/scan/best_config_summary.csv`, `plots/scan/scan_lines_<mode>_<bin>.png`, `plots/scan/scan_heatmap_<mode>_<bin>.png`, `plots/scan/scan_best_summary.png`
