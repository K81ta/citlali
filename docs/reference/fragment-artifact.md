# Fragment Artifact

`run dna` and `run meth` write `mapping.citlali-fragments` in container format version 1 by default. Use `--no-fragments` to omit it. `citlali export` reads this file and its matching prepared reference.

## Semantic layers

| Layer | Contents |
| --- | --- |
| Run catalog | Producer software version, analysis mode including WGBS directionality, reference identity/contig dictionary, source/read roles, molecule-grouping policy, adapter interpretation, mapping-policy identities, run metadata, MAPQ model identity |
| FragmentRecord stream | Sequential finalized fragment-level semantic records |
| Final summary | Logical input identity, fragment/placement counts, mapping measurements, policy provenance, adapter summary, whole-artifact integrity |

Adapter candidate sequences in the run catalog and final summary use canonical uppercase A/C/G/T, for both explicit and built-in candidates.

The annotation policy records 5′ trim and additional ignore lengths in `fragment-end-intervals-v1/p=P/m=M`, with `/p3=P3/m3=M3` when either 3′ setting is nonzero. Values are a scalar or an R1,R2 pair. Export applies these lengths to the original fragment intervals using the recorded template ends and physical geometry; it does not remap reads.

## Framing

| Part | Current contract |
| --- | --- |
| File magic | Eight bytes `CITLFRGZ` |
| Header | 32-bit little-endian length followed by postcard data of at most 8 MiB |
| Block marker | `BLK1` |
| Block metadata | Fragment count, first and last ordinal, stored size, decoded size, and CRC32 of the stored payload, in that order. Ordinals are 64-bit and the other fields are 32-bit. All are little-endian. |
| Block payload | Postcard records with 32-bit little-endian length prefixes. Consecutive representative columns and common correspondence rows can be encoded as runs. Equal stored and decoded sizes indicate a raw payload. A smaller stored size indicates one Zstandard frame with its decoded size. The decoded block and each record are bounded by 64 MiB. |
| Trailer marker | `END1` |
| Trailer | 32-bit little-endian length, postcard summary of at most 1 MiB, then a 32-bit little-endian CRC32 of the encoded summary |
| Whole-stream integrity | SHA-256 over the header and blocks as stored |

The writer finishes and syncs the artifact in the private working directory after input EOF. The mapping command publishes it with the other requested outputs and reports. [Publication and scratch storage](../guide/results.md#temporary-storage-and-publication)

## Decoder contract

A complete decode validates the following properties.

- Format version, bounded lengths, and block CRCs
- Fragment ordinal continuity and source-catalog read roles
- Annotation ranges, representative alignments, segment assignments, and confidence states
- Common correspondence and boundary facts used to derive molecule identity
- Reference identity and contig dictionary
- Trailer checksum, summary counts, logical input identity, stream digest, and EOF

A consumer must reach the completed trailer for full artifact validation.

Writing and reading account for the stored and decoded blocks and the compression or decompression workspace in the managed memory budget. Export also budgets header, trailer, and decoded-record storage. An insufficient budget produces a resource error.

`citlali export` requires the matching prepared reference, decodes records sequentially, reuses the stored mapping summary, and never rewrites the source artifact.

Boundary facts identify the contig, orientation, and immediate `reference_before` and `reference_after` edges for a physical base, possibly shared by both mates. Edges are in canonical reference order. Each edge is independently common across optimal paths, and facing edges across a deletion stay separate.

Downstream processing derives molecule keys and group identifiers from the saved correspondence, template boundaries, and grouping policy. Coordinate grouping uses those facts independently of MAPQ.

Logical input identity and version migration rules are in [Reproducibility & Compatibility](compatibility.md).

Applied-model provenance retains `model_sha256`, the model's original `training_policy` digest, train/calibration/test checksums and counts, and its unchanged training description.

## Placement and confidence

The summary `mapping_states` and mapping `states` arrays are ordered `[Mapped, Unmapped]`. Every record has search diagnostics and a separate `equal_best_distinct_identity` flag. A mapped record retains the physical relation, the deterministic representative alignment, and the correspondence and boundary facts shared by optimal alignments of the selected identity. Coordinates near an ambiguous junction or unsupported terminal extension can be missing from the common facts while still appearing in the BAM representative.

Each genomic source stores its contig, orientation, assigned reference span, chemistry, and raw R1/R2 intervals. Separated mate pieces can belong to the same genomic source. Evidence for an unassigned or query-only base retains its raw observation without a genomic coordinate.

Confidence evidence records the selected score, best retained distinct competitor score when available, whether missing or unresolved competitors limit confidence, and counts of retained competitors, ties, and physical, aligned, or seed-supported positions. Component evidence tracks the highest retained score that changes each source assignment and can record a shared reference interval supported by nearby competitors. These counts cover the retained placements from the heuristic search. A distinct equal-best tie keeps a mapped representative with MAPQ 0. A source preserved by the tied placements can supply [partial methylation evidence](methylation.md). Export applies the current molecular counting rules to the saved placements. [Placement search](../guide/run.md#how-citlali-places-a-fragment) · [BAM projection](bam.md#placement-projection)
