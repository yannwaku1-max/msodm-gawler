#!/usr/bin/env bash
# Run every step that needs only data/derived and results. Logs go to outputs/.
set -e
here="$(cd "$(dirname "$0")" && pwd)"; mkdir -p "$here/outputs"
run() { echo ">> $1/$2"; (cd "$here/code/$1" && python3 "$2" > "$here/outputs/${2%.py}.log" 2>&1); }
run 01_occurrence_model fit_occurrence_model.py
run 02_coverage_and_identifiability coverage_variants.py
run 02_coverage_and_identifiability identifiability.py
run 03_detection detection_summaries.py
run 04_algorithm_comparison algorithm_comparison.py
run 05_craton_statistics craton_index_support_bounds.py
run 05_craton_statistics craton_summaries.py
echo "done; now run: python3 verify.py"
