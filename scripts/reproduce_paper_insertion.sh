#!/usr/bin/env bash
# Full reproduction of the reported paired cached-distance insertion protocol.
# WARNING: the largest run used >37 GiB RAM and takes substantial wall-clock time.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BCOV_CPU="${BCOV_CPU:--1}" # set BCOV_CPU=0 only where CPU 0 is allowed for affinity
cmake -S "$ROOT" -B "$ROOT/build" -DCMAKE_BUILD_TYPE=Release -DBCOV_PROFILE_32K=ON -DBCOV_CHUNK_SIZE=16
cmake --build "$ROOT/build" -j --target bcov_validate bcov_pilot
"$ROOT/build/bcov_validate" 100 50
mkdir -p "$ROOT/reproduced"
python3 "$ROOT/scripts/run_paired_pilot_v2.py" \
  --bin "$ROOT/build/bcov_pilot" \
  --sizes 4096 8192 16384 20480 24576 \
  --datasets dependent --operations insert --distance-modes cached \
  --seeds 5 --repeats 5 --cpu "$BCOV_CPU" \
  --out-prefix "$ROOT/reproduced/optimized_chunked_insert"
