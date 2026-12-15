# Reproducibility and measurement contract

## Exact arithmetic and rank semantics

The dynamic algorithm tracks 14 translation-closed moments. The clear-denominator
BCov numerator is aggregated in signed `__int128`; `ARITHMETIC_CERTIFICATE.md`
details persistent-block width bounds. This experiment uses the **32K profile**
(`N_max=32768`) and a chunk size of 16. `Record` occupies 24 bytes and a
chunk-tree node 128 bytes in the reported compiled layout.

Distances are squared Euclidean distances between two-dimensional synthetic
vectors. These are keys for ball-membership order comparisons, not a claim that
squared Euclidean distance itself is a metric. Computation is exact conditional
on the resulting floating-point order comparisons; cleared BCov aggregation is
integer exact within the certified maximum sample-size profile.

## Original paired insertion protocol

* Dataset: independent 2D `X ~ N(0,I)`; `Y=X+0.15*epsilon`, where epsilon is
  independent standard 2D normal noise.
* Generator: C++ `std::mt19937_64` and `std::normal_distribution`.
  Standard-library normal generator streams may differ between C++ library
  implementations; identical seeds alone do not ensure identical CSV checksums
  across different standard-library versions.
* Initial sample sizes: 4096, 8192, 16384, 20480, 24576.
* Seed for seed index `s=0..4`: `20261005 + 997*s`. Samples are nested over n
  for a fixed seed index.
* Five fresh-process update repetitions per seed, same initial sample and
  inserted observation, paired dynamic vs. incremental scan.
* Pairs shuffled globally; within each pair, method execution order randomized.
  On the original host all were pinned to logical CPU 0.
* Timer includes rank maintenance, allocation and block restructuring caused by
  the insertion, **but excludes preparation of the old distance matrix and the
  new distance row**. Build time is logged separately.
* Each paired run compares exact cleared BCov numerator checksums.
* `peak_rss_mib` is the Linux `/proc/self/status` process `VmHWM` high-water
  resident-memory value. The CSV additionally stores CPU/wall efficiency, page
  faults, context switches and host load snapshots.
* Paper summaries: within a seed, median of 5 repeated times; across seeds,
  median of the 5 seed-level medians; speedups are seedwise scan/dynamic ratios,
  summarized by their median, minimum and maximum. Do not divide the two
  marginal medians to reconstruct a paired speedup.

Archived CSV filenames are in `data/paired_insert/`. The scripts use the original
raw column names and reproducibility definitions.

## Optional sequence-validation runner

Build `bcov_sequence_compare` and run, for example:

```bash
python3 scripts/run_sequence_pilot.py --bin ./build/bcov_sequence_compare \
  --mode sliding --sizes 256 --ops 30 --seeds 2 --cpu -1 \
  --datasets dependent --distance-modes cached --out-prefix sliding_local

python3 scripts/run_sequence_pilot.py --bin ./build/bcov_sequence_compare \
  --mode epoch --sizes 256 --seeds 2 --cpu -1 \
  --datasets dependent --distance-modes cached --out-prefix epoch_local
```

The runner compares dynamic and incremental-scan exact final checksums, logs
separately measured update times, and replays the exact trace with instrumentation
enabled to extract split, merge and epoch-rebuild counts. Instrumented replay
timings are discarded. These optional commands generate new, host-specific data. No measured
sequence runtimes are claimed in the manuscript or included in this archive.

## Platform

The archived metadata in `data/provenance/original_host_hardware.txt` was supplied
with the earlier crossover code branch for the original benchmarking host,
described in the paper as a shared VMware VM exposing Intel Xeon Gold 6230
vCPUs. The machine hostname has been redacted for public distribution. It is provenance, **not** a live read of the original optimized
run's environment. For any reproduction, regenerate with:

```bash
bash scripts/collect_hardware.sh > local_hardware.txt
```

The source uses `-O3 -march=native -DNDEBUG` with GCC/Clang extensions
(`__int128`), so Linux/GNU-compatible compilers are the expected environment.

## Audit scope

`checks/structural_checks.py` performs deterministic small-instance identity
checks on direct scalar BCov from packed metrics (including ties and the
triangle inequality), extraction via 5 center multiplicities and 3 padding
sizes, and source/probe suffix-energy identities. This does **not** constitute
machine validation of the full conditional lower-bound proof.
