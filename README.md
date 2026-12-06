# Directory Layout

```
macros/      C++ and ROOT macros
scripts/     run_generation.sh
data/        (created)
plots/       (created)
logs/        (created)
tmva/        machine learning script and output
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

Run TMVA machine learning with BDT (boosted decision trees).
```
make train-bdt-jetbins
# or 
root -l -b -q 'train_bdt_jetbins.C("data/candidates_inc_5_100.root","tmva")'
```

Plot BDT results
```
root -l -q 'tmva/plot_bdt.C()'
```

Scan BDT hyperparameters (NTrees, MaxDepth, MinNodeSize, Shrinkage) across all bins (`inclusive`, `OS`) and jet-pT bins (`jetPt1_20`, `jetPt20_30`, `jetPt30plus`).
```
./scripts/run_bdt_study.sh data/candidates_inc_5_100.root
# or, for one bin only
root -l -b -q 'macros/study_bdt_params.C("data candidates_inc_5_100.root","inclusive","jetPt1_20")'
```
Output: `data/bdt_param_scan.csv`

Analyze and visualize scan results
```
python3 scripts/analyze_bdt_scan.py
```
Output: `plots/scan/leaderboard_<mode>_<bin>.csv`, `plots/scan/best_config_summary.csv`, `plots/scan/scan_lines_<mode>_<bin>.png`, `plots/scan/scan_heatmap_<mode>_<bin>.png`, `plots/scan/scan_best_summary.png`