# Compatibility

CITLALI is at version 0.x. A 0.x release can change commands, output files, and results. The [release notes](https://github.com/K81ta/citlali/releases) describe changes that require action. Pin one release or development build for all samples in a study.

`citlali --version` reports the software version and the two format numbers supported by the executable. `citlali -V` prints the software version only; a development build can share the software version of a published release while supporting different formats.

- **Prepared reference:** CITLALI opens only the current prepared-reference format. Rebuild an older reference from the original FASTA in a new directory. The search indexes are components of this format, not independently versioned files. `run` opens the indexes it uses, while `export` needs the matching reference sequence but not the search indexes.
- **Fragment archive:** `citlali export` reads only the current `.citlali-fragments` format. To export an older archive, use a build that reads its format and the matching prepared reference, or map the FASTQs again.

In `citlali.json`, [the execution summary](reports.md#execution_summary) records the software version that wrote the report and the formats used in that invocation. The mapping summary retains the original mapper's software version, including when another executable exports the archive. The [reference ID](reference-artifact.md#reference-identity) identifies the ordered contigs and their sequences, not the file format or FASTA path.
