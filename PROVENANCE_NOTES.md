# Provenance and scope

The supplied artifact identifies its source, headers and CMake configuration as
coming from the optimized v0.9 branch used for the reported five-seed,
five-repeat cached-distance insertion benchmark, rather than the earlier
per-record-tree implementation. These files, the experiment and verification
scripts, and the original paired insertion CSVs are preserved byte-for-byte in
this repository adaptation. The historical branch itself was not independently
retrieved or compared during repackaging.

The small packed-metric structural checker and CSV audit script support
reproducibility; they are not separate lower-bound proofs.

**Historical structural-event counts:** An older manuscript version reported
1,904 splits, 1,878 merges/redistributions, and 512 epoch rebuilds for a
particular 514-update wave. A historical audit replay of the optimized branch
with a specified seed recorded 1,975 splits, 1,998 merges, and 512 rebuilds.
The source of the historical discrepancy remains unresolved. The current
manuscript makes no numerical claim about this wave. The discrepancy does not
alter the archived isolated-insertion measurements.

No sustained-update timing measurements from a newer host are included or
presented as manuscript results. The sequence runner remains available for
independent investigation.

The archived host metadata was collected with an earlier crossover branch and
is not a live capture of the optimized run. The machine hostname has been
redacted for public distribution; hardware and software specifications are
otherwise unchanged.

The repository adaptation updates public-facing documentation and adds license,
citation, ignore and checksum files. The checksum manifest describes this
artifact, not any historical ZIP archive.
