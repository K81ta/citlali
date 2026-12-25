# Fragment Artifact

`run dna` and `run meth` write `mapping.citlali-fragments` by default. Use `--no-fragments` to omit it. `citlali export` reads this file and its matching prepared reference.

If mapping finishes but a later output step fails, the command still exits with an
error. When it can preserve the completed archive, it prints its path next to the
requested output directory (for example, `sample.recovered.citlali-fragments`).
Use that file with `citlali export` and the same prepared reference to regenerate
outputs in a new directory without remapping. To match the original outputs,
repeat any options supported by `export`, such as `--emit bam,coverage,pat`,
or `--no-mbias`. The archive already holds the read-group fields, including
`--platform`. No partial output directory is published. Interrupted runs, incomplete archives and runs with `--no-fragments`
do not create a recovery file. If the recovery name is occupied, CITLALI tries
the next numbered name (for example, `sample.recovered-1.citlali-fragments`).
Use separate output paths for concurrent runs: a competing recovery can replace
a file created between the name check and the rename.

## Semantic layers

| Layer | Contents |
| --- | --- |
| Run catalog | Producer software version, analysis mode including WGBS directionality, reference identity/contig dictionary, single-end or paired-end layout, trim and ignore lengths, where 3′ lengths start, adapter candidates, read-group ID, sample, library and platform |
| FragmentRecord stream | Sequential finalized fragment-level semantic records |
| Final summary | Fragment/placement counts, whole-artifact integrity |

The catalog records `--max-mate-gap` in base pairs, including its default of 1,000. For paired-end input, export reports the saved setting without remapping.

Adapter candidate sequences in the run catalog use canonical uppercase A/C/G/T, for both explicit and built-in candidates.

Export applies the saved trim lengths and the requested ignore lengths (saved values by default), and the start of the 3′ ignore length if `--end-3p` is given, to the original fragment intervals using the recorded template ends and physical geometry; it does not remap reads. It can also [replace the saved read-group fields](bam.md#header).

## Framing

The writer validates the header and reserves its memory before creating the archive file. An invalid or oversized header does not leave an empty archive.

| Part | Current contract |
| --- | --- |
| File magic | Eight bytes `CITLFRGZ` |
| Header | 32-bit little-endian length followed by postcard data of at most 8 MiB |
| Block marker | `BLK1` |
| Block metadata | Fragment count, first and last ordinal, stored size, decoded size, and CRC32 of the stored payload, in that order. Ordinals are 64-bit and the other fields are 32-bit. All are little-endian. |
| Block payload | Postcard records with 32-bit little-endian length prefixes. Consecutive representative columns and common correspondence rows can be encoded as runs. Each representative column contains a query atom, a reference coordinate, or both. BAM projection derives alignment geometry from these columns, and uses the raw and reference bases for mismatch tags. The record does not store a second stream of representative edit runs. Equal stored and decoded sizes indicate a raw payload. A smaller stored size indicates one Zstandard frame with its decoded size. The decoded block and each record are bounded by 64 MiB. |
| Trailer marker | `END1` |
| Trailer | 32-bit little-endian length, postcard summary of at most 1 MiB, then a 32-bit little-endian CRC32 of the encoded summary |
| Whole-stream integrity | SHA-256 over the header and blocks as stored |

## Decoder contract

A complete decode validates the following properties.

- Format version, bounded lengths, and block CRCs
- Fragment ordinal continuity and consistency with the library’s single-end or paired-end layout
- Annotation ranges, representative alignments, segment assignments, and confidence evidence
- Common correspondence and boundary facts
- Reference identity and contig dictionary
- Trailer checksum, fragment total and mapped/unmapped totals, stream digest, and EOF

A consumer must reach the completed trailer for full artifact validation. Other summary counts are kept as recorded by the producer for reporting, not recomputed for validation.

Molecule grouping uses the unclipped 5′ end of each mate in the deterministic representative alignment. It is extended outward from the mate's earliest aligned base in a source that does not tie. A tied source supplies the end only when the mate has no other. The key combines these ends with their contig and orientation, the read role and conversion strand for bisulfite libraries, and the resolved fragment length, if known, for single-end reads. Coordinates withheld from the common correspondence do not affect the key.

Format 8 still stores one optional endpoint boundary per mate in the all-best facts, in R1/R2 order. The representative alignment records transitions between its segments.

Downstream processing derives molecule keys and group identifiers from the representative alignment. MAPQ plays no role in the keys. It is used only to [choose the representative](bam.md#duplicate-marking) of a group.

The header starts with a format number. `citlali export` reads only the current fragment format. Run `citlali --version` to see the format supported by your executable. See [Compatibility](compatibility.md).

## Placement and confidence

The summary `states` array is ordered `[Mapped, Unmapped]`. Every record stores whether its search was limited and has a separate `equal_best_distinct_identity` flag. A mapped record retains the physical relation, the deterministic representative alignment, and the correspondence and boundary facts shared by optimal alignments of the selected identity. In methylation runs, coordinates near an ambiguous junction or unsupported terminal extension can be missing from the common facts while still appearing in the BAM representative.

Each genomic source stores its contig, orientation, assigned reference span, chemistry, and raw R1/R2 intervals. Separated mate pieces can belong to the same genomic source. Evidence for an unassigned or query-only base retains its raw observation without a genomic coordinate.

Confidence evidence records the selected score, best retained distinct competitor score when available, whether unresolved competitors limit confidence, and counts of retained competitors, ties, and physical, aligned, or seed-supported positions. Component evidence tracks the highest retained score that moves each source, and records the reference interval of each piece that all close competitors share. The interval is absent if the fragment has no close competitor, if there is no shared part, or if close competitors may be missing. These counts cover the retained placements from the heuristic search. A distinct equal-best tie keeps a mapped representative. The [MAPQ](bam.md#estimated-mapq) of each alignment comes from the component evidence of its source, so it is 0 only for the sources that tie. The parts that all close competitors share can supply [methylation evidence](methylation.md#confidence-of-the-placement). The evidence of the whole fragment is kept for diagnosis. Export applies the current MAPQ and molecular counting rules to the saved placements. A MAPQ from an older format 8 file is therefore no longer capped at 30 or 20 when no competitor was seen, whatever the file stored for a missing competitor. The evidence itself is not updated. Files written by an earlier version still count competitors [at the same locus](bam.md#estimated-mapq) against a source, so exporting them again keeps the lower MAPQ of such sources. They also have no shared intervals for tied fragments, nor for some others with close competitors, and give no methylation calls from these fragments. Map the reads again to apply the current rules for both the MAPQ and the methylation calls. [Placement search](placement.md) · [BAM projection](bam.md#placement-projection)
