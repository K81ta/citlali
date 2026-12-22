# Reproducibility & Compatibility

A saved mapping result is identified by software and policy provenance, canonical reference, logical input, artifact format, and integrity. Reports record execution settings separately.

## Reproducibility identities

| Dimension | Recorded meaning | What changes it |
| --- | --- | --- |
| Software / policy | CITLALI version plus named semantic-policy identities and SHA-256 parameter digests | A semantic policy/model change |
| Canonical reference identity | One identity shared by canonical data and DNA/C2T/G2A coordinate indexes | A semantically different reference |
| Logical input identity | Validated retained fragment evidence in source/fragment order | Retained QNAME or R1/R2 sequence or quality |
| Fragment format | Durable container version | Incompatible container-schema change |
| Artifact integrity | Block checks plus whole-stream digest | Any byte-level corruption/change in protected content |

Logical input identity is derived from source identity, logical order, retained QNAME, and raw R1/R2 sequence and quality. A change to the FASTQ path, compression, or a header comment outside the retained identity leaves the digest the same.

Fragment-artifact policy provenance includes fragment interpretation, annotation, search, alignment, decision, validity-floor, MAPQ, and base-event schema identities. The run catalog retains the mapping software version, original WGBS directionality, MAPQ model identity, molecule-grouping policy and library/read roles. Export reports the original mapping software version and directionality together with the version used to create the new outputs. The decoder recomputes logical input identity while records are decoded.

CPU count, memory budget, batching, queues, temporary storage, and output paths describe the invocation.

## Compatibility matrix

| Surface | Version / identity mechanism | Compatible evolution | When user action is required |
| --- | --- | --- | --- |
| CLI / input rules | Released command contract | Additive behavior that preserves documented commands | A released incompatible command/input change belongs in a new minor release with migration instructions |
| Reference artifact | Format + canonical identity | Reproducible rebuild from the same FASTA | Incompatible reference-format change can require `citlali prepare` again |
| `mapping.citlali-fragments` | Explicit container version + semantic policy identities | Lossless conversion/export support when all required facts exist | If new semantics require facts absent from the old artifact, remap from FASTQ |
| BAM tags | Documented tag meaning | Add new tags/values without changing existing meaning | Existing CITLALI tag meaning cannot be silently reassigned |
| JSON report | `format_version` | Additions compatible with the current schema policy | Established name/type/required-structure/meaning changes require a report-version decision |
| Mapping algorithm | Software + policy provenance | Algorithm can improve while file schemas stay stable | Reproducing the earlier result requires its recorded software/policy |

Patch releases preserve documented commands and durable mapping-result compatibility. A released change that requires user action belongs in a new minor release and is described in release notes.

## Changes in 0.2.0

Existing references and fragment files remain valid, and documented commands work as before. Results differ from 0.1.x in these ways:

- **Mapping.** The search keeps up to 96 candidate anchors per fragment instead of 24. Mapping the same reads again can change placements, MAPQ and CpG counts, with fewer wrong CpG calls in the [benchmarks](benchmarks.md). Mapping takes up to about 30% more CPU time. Use one version for all samples of a study.
- **MAPQ.** Reads that were given exactly 20 because the search reached a limit now have [values from 20 to 60](bam.md#estimated-mapq). A filter such as MAPQ ≥ 30 therefore keeps more reads. Exporting a 0.1.x fragment file applies the new values, but its CpG counts stay the same.
- **BAM.** Records carry the mate CIGAR (`MC`), and the header records the command (`CL`). BAM files from equivalent runs are no longer byte-identical, although their records are.
- **New optional outputs.** `--emit` accepts [`merged-coverage`](methylation.md#optional-strand-merged-coverage) and [`cpg-report`](methylation.md#optional-genome-wide-cpg-report).

## Initial 0.1.0 versions

Current development format, schema, and policy versions:

| Surface | Initial version | Contract |
| --- | ---: | --- |
| Reference artifact | 1 | Canonical reference and prepared search components |
| Search index schema | 1 | Sampled DNA/C2T/G2A word and coordinate indexes |
| Fragment artifact | 1 | Mapped or unmapped records with a separate equal-best flag, selected-identity correspondence, and finite-search diagnostics |
| JSON report | 1 | Current run/export report schema |
| Mapping decision policy | 1 | The current producer records `decision/physical-junction` for fragment placement, including conversion-aware overlap scoring and the comparison of genomic sources with periodic sequence at a junction. Export uses the placements saved by the original producer. |

The fragment artifact uses the `CITLFRGZ` magic and format version 1.

!!! note "Public compatibility surface"
    Documented CLI/input behavior, prepared references, durable fragment artifacts, standard output formats, CITLALI-specific tags, and report schemas form the public compatibility surface. Internal Rust module names, private structs, helper functions, and field layout are not public API commitments.

## Integrity

The fragment writer stores block checksums and a whole-stream integrity digest. Full validation requires decoding through the completed trailer, checking summary counts/integrity, and reaching EOF.

Export verifies the matching reference and contig dictionary, reuses the stored mapping summary, and records new output paths, checksums, and execution measurements.

See [Fragment Artifact](fragment-artifact.md) for container checks and [JSON Report](reports.md) for report fields.

## Calibration prefix identity

The calibration report identifies the paired FASTQ prefix. Match both the scheme and identifier to verify that two runs used
the same input prefix. The identifier excludes file paths, compression
metadata, the requested limit and all reads outside the observed prefix.

The `citlali-paired-prefix-v1-sha256` scheme hashes the ASCII scheme name and
a zero byte, followed by each decoded pair in order, R1 then R2. Each mate
starts with a role byte (0 for R1, 1 for R2), then the parser's reconstructed
header (including `@`), sequence and quality bytes. Each field has an unsigned
64-bit little-endian byte length before its content. FASTQ line endings and
separator lines are not part of the identifier. An empty prefix hashes only
the scheme marker.
