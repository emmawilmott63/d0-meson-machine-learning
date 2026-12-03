#!/bin/bash
# Grid-search the BDT hyperparameters (MaxDepth, MinNodeSize, Shrinkage,
# NTrees) for every (mode, jetBin) combination.
#
# Usage: ./run_bdt_study.sh [inputCandidatesFile]
set -e

INPUT=${1:-data/candidates_inc_5_100.root}
mkdir -p logs data/scan

for MODE in inclusive OS; do
    for BIN in jetPt1_20 jetPt20_30 jetPt30plus; do
        LOG="logs/study_${MODE}_${BIN}.log"
        echo "=== Scanning ${MODE} / ${BIN} (log: ${LOG}) ==="
        root -l -b -q "study_bdt_params.C(\"$INPUT\",\"$MODE\",\"$BIN\")" \
            > "$LOG" 2>&1
        tail -n 3 "$LOG"
    done
done

echo
echo "All scans complete. Results in data/bdt_param_scan.csv"