# Compatibility

CITLALI is at version 0.x. Any 0.x release can change commands, output files and results. The [release notes](https://github.com/K81ta/citlali/releases) name the changes that need action. Use one version for all samples of a study.

- **Prepared references** carry a format number. When a release cannot read an older reference, the command says so and you run `citlali prepare` again.
- **Fragment files** also carry a format number. `citlali export` reads only the current format. Fragment format 4 represents the alignment with query atoms and reference coordinates, without a separate edit-run stream.

The BAM header and the JSON report record the CITLALI version that wrote them. The report also gives identifiers for the reference and the FASTQ content, which stay the same when a file is moved or compressed again.
