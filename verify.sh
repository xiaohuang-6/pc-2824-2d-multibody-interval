#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out="$(python3 -B verify.py)"
printf '%s\n' "$out" | sed -E 's/ \([0-9]+(\.[0-9]+)?s\)$//; s/, "elapsed_sec": [0-9.]*\}/}/'
