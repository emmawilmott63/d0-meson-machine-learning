#!/bin/bash

# Run the BDT hyperparameter scan (macros/study_bdt_params.C) across all
# three jet-pT bins, for one or more preselection modes.
#
# Usage (from the project root):
#   ./scripts/run_bdt_study.sh <input.root> <mode>
# Example:
#   ./scripts/run_bdt_study.sh data/candidates_inc_5_100.root Charge
#
# <mode> (case-insensitive; short or full form both accepted):
#   C   | Charge     -> opposite-sign-only preselection
#   K   | Kinematic   -> ptK > 5 GeV/c preselection
#   Inc | Inclusive  -> no preselection cut (control)
#   All                -> run all three modes, one after another
#
# Each (mode, bin) combination appends/updates its own row set in
# data/bdt_param_scan.csv (see macros/study_bdt_params.C for the grid).

INPUT=${1:?"Usage: $0 <input.root> <C|Charge|K|Kinematic|Inc|Inclusive|All>"}
MODE_ARG=${2:?"Usage: $0 <input.root> <C|Charge|K|Kinematic|Inc|Inclusive|All>"}

BINS=("jetPt1_20" "jetPt20_30" "jetPt30plus")

MODE_LOWER=$(echo "$MODE_ARG" | tr '[:upper:]' '[:lower:]')
case "$MODE_LOWER" in
    c|charge)      MODES=("charge") ;;
    k|kinematic)   MODES=("kinematic") ;;
    inc|inclusive) MODES=("inclusive") ;;
    all)           MODES=("inclusive" "charge" "kinematic") ;;
    *)
        echo "Error: unrecognized mode '$MODE_ARG'."
        echo "Usage: $0 <input.root> <C|Charge|K|Kinematic|Inc|Inclusive|All>"
        exit 1
        ;;
esac

if [ ! -f "$INPUT" ]; then
    echo "Error: input file '$INPUT' not found."
    exit 1
fi

mkdir -p logs plots/scan data/scan

echo "Input: $INPUT"
echo "Modes: ${MODES[*]}"
echo "Bins:  ${BINS[*]}"
echo

FAILED=0
for MODE in "${MODES[@]}"; do
    for BIN in "${BINS[@]}"; do
        LOG="logs/study_bdt_params_${MODE}_${BIN}.log"
        echo "=== mode=$MODE bin=$BIN ==="
        root -l -b -q "macros/study_bdt_params.C(\"$INPUT\",\"$MODE\",\"$BIN\")" \
            > "$LOG" 2>&1
        STATUS=$?
        if [ "$STATUS" -ne 0 ]; then
            echo "FAILED: mode=$MODE bin=$BIN. Check $LOG"
            FAILED=1
        else
            tail -n 3 "$LOG"
        fi
        echo
    done
done

if [ "$FAILED" -ne 0 ]; then
    echo "At least one scan job failed. Check logs/."
    exit 1
fi

echo "Done. Results in data/bdt_param_scan.csv"