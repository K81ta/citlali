# Compatibility

CITLALI is at version 0.x. Any 0.x release can change commands, output files and results. The [release notes](https://github.com/K81ta/citlali/releases) name the changes that need action. Use one version for all samples of a study.

- **Prepared references** carry a format number. When a release cannot read an older reference, the command says so and you run `citlali prepare` again.
- **Fragment files** also carry a format number. See [saved fragment files](#saved-fragment-files).

The BAM header and the JSON report record the CITLALI version that wrote them. The report includes the [reference ID](reference-artifact.md#reference-identity), which identifies the ordered contig names and sequences independently of the FASTA path or compression.


## Saved fragment files

`citlali export` reads only the current fragment format. Format 9 cannot read format 8. Export a format-8 file with the release that produced it, or rerun mapping from the original FASTQs to apply the new counting policy. The prepared reference format is unchanged; you do not need to rebuild a reference because of this fragment format change.
