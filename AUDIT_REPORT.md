# Audit of code and archived experimental evidence

## Current repository adaptation

The original source ZIP was inspected and its scientific payload (all `src/`,
`include/`, `scripts/`, `checks/`, `CMakeLists.txt`, and the three archived
benchmark CSVs) was preserved byte-for-byte. The archived hardware metadata
was changed only to redact the machine hostname. Public-facing documentation
and repository metadata were updated. The historical optimized v0.9 branch
was not independently retrieved for comparison.

## Verification on the repackaging environment

The following checks were run successfully using GCC 14.2.0 on Linux:

- `bash scripts/smoke_test.sh`: optimized 32K/16-chunk library, validator
  and benchmark pilot compiled successfully.
- `bcov_validate 100 50`: 5,100 exact dynamic states passed.
- `checks/verify_published_results.py`: 250 raw records, 125 exact-matching
  paired comparisons, 50 seed-level records, and 10 summary records passed.
- `checks/structural_checks.py`: 30 packed-metric/scalar-extraction cases
  (including ties) and 100 source/probe tests passed.

The original five-size large benchmark was not rerun. No new sustained timings
were measured. These checks are not a formal machine verification of the full
conditional lower-bound proof. See `PROVENANCE_NOTES.md` for the unresolved
historical structural-event count discrepancy.

## Integrity

Run `sha256sum -c MANIFEST.sha256` from the repository root to verify the
packaged scientific files and documentation. Owner-editable `LICENSE` and
`CITATION.cff`, generated build/output directories and the manifest itself
are intentionally outside the manifest's scope.
