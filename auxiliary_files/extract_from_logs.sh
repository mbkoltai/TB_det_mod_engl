#!/usr/bin/env bash

# Exit on error
set -euo pipefail

# ROOT folder (where we launch the script)
ROOT_DIR="$(pwd)"

# Paths
LOG_DIR="$ROOT_DIR/output/inflow_progr_immigr/mcmc/logs"
OUT_CSV="$ROOT_DIR/output/inflow_progr_immigr/mcmc/last_plus_rows.csv"

# Make sure output directory exists
mkdir -p "$(dirname "$OUT_CSV")"

# CSV header
echo "id,p1,p2,p3,p4,p5,p6,p7,p8,p9,p10,p11,p12,p13,p14,p15,p16,LLH" > "$OUT_CSV"

# Loop through log files safely
shopt -s nullglob
for f in "$LOG_DIR"/mcmc_*.log; do
  awk -v fname="$(basename "$f")" '
    /^\+/ { last = $0 }
    END {
      if (last) {
        # extract ID (number after mcmc_)
        match(fname, /mcmc_([0-9]+)/, id)

        # extract LLH
        match(last, /postLLH: ([^ ]+)/, llh)

        # extract the last parentheses content (the 16 numbers)
        # split on parentheses
        n = split(last, arr, /\(|\)/)
        params = arr[n-1]

        # remove spaces after commas
        gsub(/, */, ",", params)

        # print CSV row
        print id[1] "," params "," llh[1]
      }
    }
  ' "$f" >> "$OUT_CSV"
done

echo "Wrote: $OUT_CSV"

