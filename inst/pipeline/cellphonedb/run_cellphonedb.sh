#!/bin/bash

# ============================================================
# Script: run_cellphonedb.sh
#
# Purpose:
# Runs CellPhoneDB for every condition folder exported by
# export_cellphonedb_inputs.R.
#
# dona_run_cellphonedb() fills in these settings from config.R.
# They can also be set by hand before running this script.
# ============================================================

set -e

PROJECT_FOLDER="${PROJECT_FOLDER:-$PWD}"
RESULTS_FOLDER="${RESULTS_FOLDER:-$PROJECT_FOLDER/results/cellphonedb}"
CPDB_ZIP="${CPDB_ZIP:-$PROJECT_FOLDER/resources/cellphonedb.zip}"
VENV_ACTIVATE="${VENV_ACTIVATE:-$PROJECT_FOLDER/cellphonedb/venv/bin/activate}"
THREADS="${THREADS:-4}"
SEED="${SEED:-123}"
PYTHON_SCRIPT="$PROJECT_FOLDER/cellphonedb/run_cellphonedb.py"

if [ ! -f "$VENV_ACTIVATE" ]; then
  echo "Python environment not found: $VENV_ACTIVATE"
  exit 1
fi
if [ ! -f "$CPDB_ZIP" ]; then
  echo "CellPhoneDB database not found: $CPDB_ZIP"
  exit 1
fi

cd "$PROJECT_FOLDER"
source "$VENV_ACTIVATE"

found_input=false
for INPUT_FOLDER in "$RESULTS_FOLDER"/*/input; do
  [ -d "$INPUT_FOLDER" ] || continue
  found_input=true
  CONDITION_FOLDER="$(basename "$(dirname "$INPUT_FOLDER")")"
  OUTPUT_FOLDER="$RESULTS_FOLDER/$CONDITION_FOLDER/output"
  mkdir -p "$OUTPUT_FOLDER"
  echo "Running CellPhoneDB for: $CONDITION_FOLDER"
  python "$PYTHON_SCRIPT" "$CPDB_ZIP" "$INPUT_FOLDER" "$OUTPUT_FOLDER" "$THREADS" "$SEED"
done

if [ "$found_input" = false ]; then
  echo "No CellPhoneDB input folders were found under: $RESULTS_FOLDER"
  exit 1
fi
