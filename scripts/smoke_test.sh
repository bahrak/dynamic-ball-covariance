#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cmake -S "$ROOT" -B "$ROOT/build" -DCMAKE_BUILD_TYPE=Release -DBCOV_PROFILE_32K=ON -DBCOV_CHUNK_SIZE=16
cmake --build "$ROOT/build" -j --target bcov_validate bcov_pilot
"$ROOT/build/bcov_validate" 100 50
python3 "$ROOT/checks/verify_published_results.py"
python3 "$ROOT/checks/structural_checks.py"
echo 'PASS: optimized build, exact validator, published CSVs, and small packed-metric identities.'
