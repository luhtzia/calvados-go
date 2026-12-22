#!/usr/bin/env bash
# Bound-dimer scan: PEI1C and PEI2C dimers, no inter-chain Go + three eps values.
# Usage (inside `pipenv shell`, from PEI_domains/):
#   ./run_scan.sh                 # CUDA, 100 ns each, runs one after the other
#   PLATFORM=CPU THREADS=8 NS=50 ./run_scan.sh
#   EPS="0 0.5 0.9 1.5 2.5" ./run_scan.sh
set -euo pipefail
cd "$(dirname "$0")"

PLATFORM=${PLATFORM:-CUDA}
THREADS=${THREADS:-1}
NS=${NS:-100}
EPS=${EPS:-"0 0.5 0.9 1.5"}
DIMERS=${DIMERS:-"PEI1C PEI2C"}

for dimer in $DIMERS; do
    for eps in $EPS; do
        path=$(python prepare.py --dimer "$dimer" --eps "$eps" --ns "$NS" \
                                 --platform "$PLATFORM" --threads "$THREADS" | tail -1)
        if [ -f "$path/done" ]; then
            echo "skip $path (done)"; continue
        fi
        echo "=== $path"
        python "$path/run.py" --path "$path" > "$path/run.log" 2>&1
        touch "$path/done"
    done
done
python analyse_dimer.py runs/*_dimer_*
