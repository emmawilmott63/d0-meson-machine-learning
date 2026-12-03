#!/bin/bash

# Grid-search the BDT hyperparameters (MaxDepth, MinNodeSize, Shrinkage,
# NTrees) for every (mode, jetBin) combination.
#
# Usage (from the project root):
#   ./scripts/run_bdt_study.sh [inputCandidatesFile]
# Example:
#   ./scripts/run_bdt_study.sh data/candidates_inc_5_100.root

INPUT=${1:-data/candidates_inc_5_100.root}
MACRO="macros/study_bdt_params.C"

if [ ! -f "$MACRO" ]; then
    echo "Error: $MACRO not found."
    echo "Run this script from your project root directory."
    exit 1
fi

if [ ! -f "$INPUT" ]; then
    echo "Error: input file $INPUT not found."
    exit 1
fi

if ! command -v root > /dev/null 2>&1; then
    echo "Error: root not found (is ROOT set up in this shell?)."
    exit 1
fi

mkdir -p logs data/scan

for MODE in inclusive OS; do
    for BIN in jetPt1_20 jetPt20_30 jetPt30plus; do
        LOG="logs/study_${MODE}_${BIN}.log"
        echo "=== Scanning ${MODE} / ${BIN} (log: ${LOG}) ==="
        root -l -b -q "${MACRO}(\"$INPUT\",\"$MODE\",\"$BIN\")" \
            > "$LOG" 2>&1
        tail -n 3 "$LOG"
    done
done

echo
echo "All scans complete. Results in data/bdt_param_scan.csv"