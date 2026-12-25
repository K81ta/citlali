# Fragment Artifact

`run dna` and `run meth` write `mapping.citlali-fragments` by default. Use `--no-fragments` to omit it. `citlali export` reads this file and its matching prepared reference.

If mapping finishes but a later output step fails, the command still exits with an
error. When it can preserve the completed archive, it prints its path next to the
requested output directory (for example, `sample.recovered.citlali-fragments`).
Use that file with `citlali export` and the same prepared reference to regenerate
outputs in a new directory without remapping. To match the original outputs,
repeat any options supported by `export`, such as `--emit bam,coverage,pat`,
`--no-mbias` or `--platform ILLUMINA`. No partial output directory is
published. Interrupted runs, incomplete archives and runs with `--no-fragments`
do not create a recovery file. If the recovery name is occupied, CITLALI tries
the next numbered name (for example, `sample.recovered-1.citlali-fragments`).
Use separate output paths for concurrent runs: a competing recovery can replace
a file created between the name check and the rename.

## Semantic layers

| Layer | Contents |
| --- | --- |
| Run catalog | Producer software version, analysis mode including WGBS directionality, reference identity/contig dictionary, single-end or paired-end layout, trim and ignore lengths, where 3′ lengths start, adapter candidates, run metadata |
| FragmentRecord stream | Sequential finalized fragment-level semantic records |
| Final summary | Fragment/placement counts, whole-artifact integrity |

The catalog records `--max-mate-gap` in base pairs, including its default of 1,000. For paired-end input, export reports the saved setting without remapping.

Adapter candidate sequences in the run catalog use canonical uppercase A/C/G/T, for both explicit and built-in candidates.

Export applies the saved trim lengths and the requested ignore lengths (saved values by default), and the start of the 3′ ignore length if `--end-3p` is given, to the original fragment intervals using the recorded template ends and physical geometry; it does not remap reads.

## Framing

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
- Common correspondence and boundary facts used to derive molecule identity
- Reference identity and contig dictionary
- Trailer checksum, summary counts, stream digest, and EOF

A consumer must reach the completed trailer for full artifact validation.

Molecule grouping uses the 5′ reference edge of each mate's first nontechnical template observation. An edge must be common to all optimal paths; if that observation has no usable edge or is later masked, no other base replaces it. Contig and orientation come from the saved raw correspondence for the same observation.

The Rust `AllBestInvariant` now exposes `endpoint_boundaries` in R1/R2 order instead of per-base boundary rows; it no longer carries a second copy of alignment topology. `RepresentativeAlignment` still records its transitions.

Downstream processing derives molecule keys and group identifiers from the saved correspondence and template boundaries. MAPQ plays no role.

The header starts with a format number. Format 9 cannot read format 8. Export a format-8 file with the release that produced it, or rerun mapping from the FASTQs to apply the new counting policy. This change does not require rebuilding the prepared reference. See [Compatibility](compatibility.md).

## Placement and confidence

The summary `states` array is ordered `[Mapped, Unmapped]`. Every record stores whether its search was limited and has a separate `equal_best_distinct_identity` flag. A mapped record retains the physical relation, the deterministic representative alignment, and the correspondence and boundary facts shared by optimal alignments of the selected identity. Coordinates near an ambiguous junction or unsupported terminal extension can be missing from the common facts while still appearing in the BAM representative.

Each genomic source stores its contig, orientation, assigned reference span, chemistry, and raw R1/R2 intervals. Separated mate pieces can belong to the same genomic source. Evidence for an unassigned or query-only base retains its raw observation without a genomic coordinate.

Confidence evidence records the selected score, best retained distinct competitor score when available, whether missing or unresolved competitors limit confidence, and counts of retained competitors, ties, and physical, aligned, or seed-supported positions. Component evidence tracks the highest retained score that changes each source assignment and can record a shared reference interval supported by nearby competitors. Format 9 also stores one native methylation-withholding flag per source, independent of its coordinates and 5′ endpoints. These counts cover the retained placements from the heuristic search. A distinct equal-best tie keeps a mapped representative with MAPQ 0. A source preserved by the tied placements can supply [methylation evidence](methylation.md#confidence-of-the-placement). Export applies the current molecular counting rules to the saved placements. [Placement search](placement.md) · [BAM projection](bam.md#placement-projection)
