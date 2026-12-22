# Single-sample JSON and HTML report

Successful `citlali run dna`, `citlali run meth`, and `citlali export` commands publish `citlali.json` and `citlali.html`. The report uses format version 1. Its top-level fields are `format_version`, `mode`, `mapping_summary`, and `execution_summary`. The mode is `dna` or `meth`.

The self-contained HTML report renders its metrics and tables from the same report summary written to JSON. Percentages and other display transformations are calculated for HTML presentation.

## `mapping_summary`

Every run reports the mapping summary. A run without `--no-fragments` stores the mapping data, producer version, and sample and library metadata in `mapping.citlali-fragments`. Export reproduces `mapping_summary` from the stored data independently of the export's selected outputs, output directory, memory budget, and sorting strategy.

| Field | Meaning |
| --- | --- |
| `citlali_version` | CITLALI software version that mapped the fragments |
| `methylation_directionality` | Original WGBS library setting (`directional`, `non-directional`, or `pbat`), or null for DNA |
| `reference_identity` | Canonical reference identity |
| `logical_input_identity` | Semantic FASTQ input-content identity |
| `artifact_integrity` | Completed artifact digest, or null for a run with `--no-fragments` |
| `fragments` | Total FragmentRecords |
| `mapped`, `unmapped` | Fragment-level mapping outcomes |
| `equal_best_distinct_identity` | Mapped fragments with distinct equal-best identities |
| `counts` | Producer-owned physical, search, confidence, and identity counts |
| `measurements` | Mapping resource and timing fields. Each unmeasured value is null. |
| `policies` | Policy names, parameter hashes, and confidence-model binding |
| `adapter` | Per-source effective adapter policy and candidates |
| `sample_library` | `sample_id` and `library_id` from the run catalog, plus `sample_label` and `library_label` when supplied |

The IDs identify the sample and library within the run. Both reports include the labels supplied by `--sample` and `--library` verbatim as text. Leave those options unset if the reports will be shared without those labels. Unset labels are null in JSON.

### `counts.physical`

Physical counts describe the original observations and inferred geometry of each sequenced fragment.

| Field | Meaning |
| --- | --- |
| `paired_fragments` | Fragments with R1 and R2 |
| `direct_overlap_resolved` | R1/R2 physical length resolved directly from raw overlap |
| `adapter_resolved` | Physical length resolved using adapter evidence |
| `reference_resolved` | Length established with reference-supported placement, after reference-free interpretation |
| `unresolved_pairs` | Paired fragments with unresolved physical length |
| `short_insert` | Physical fragment shorter than both original read lengths |
| `adapter_read_through` | Fragments whose physical interpretation used adapter evidence to establish a read-through boundary |
| `overlap_adapter_conflict` | Adapter evidence incompatible or non-unique under the overlap rules |
| `primer_observations`, `technical_observations` | Raw observations annotated with each provenance. Overlapping annotations contribute to both categories. |
| `same_physical_observations` | R1/R2 pairs sampling the same physical nucleotide under a resolved fragment length |

`counts.reads_by_role` reports raw read counts for `r1` and `r2`.

### `counts.search` and confidence

| Field in `counts.search` | Meaning |
| --- | --- |
| `seed_occurrences` | Pooled occurrence counts from the probed words, including rescue probes |
| `retained_anchors` | Anchors kept for placement |
| `genomic_candidates` | Merged reference windows across the considered physical relations |
| `unlocated_occurrences` | Occurrences outside the inspected postings |
| `anchor_budget_reached` | Fragments that reached the anchor allowance |
| `route_anchors` | Retained anchors indexed in R1/R2/shared, forward/reverse, and DNA/C2T/G2A order |

These counts describe the finite search. For example, `genomic_candidates` counts the windows scheduled for the selected physical relations, which can include windows skipped by later score bounds. An observed equal-best placement contributes to `equal_best_distinct_identity`. Search limits can affect confidence even when the mapper observes no tie.

`counts.mapq_status` contains `not_applicable`, `calibrated` and `uncalibrated` fragment counts. `calibrated_mapq` is a numeric MAPQ histogram (JSON object keys are MAPQ values).

`counts.component_confidence` reports `multi_source_fragments`, `components`, `mapq_status`, and `calibrated_mapq` for multi-source fragments. Single-source confidence is included in the fragment-level fields.

`counts.molecule_keys` reports structural key derivability using `complete`, `no_placement`, `equal_best`, `assay_not_enabled`, `endpoint_unresolved`, and `source_unresolved`. These counts are independent of MAPQ and duplicate selection.

## `execution_summary`

Execution data describes the invocation that wrote the report. Re-exporting the same artifact keeps the mapping summary identical and records the new invocation's paths and resource measurements.

Execution wall time begins after opening the prepared reference and, for `run`, the required search indexes. It covers FASTQ input, mapping, optional artifact writing, and downstream output generation for `run`. For `export` it covers artifact reading, verification, and downstream output generation. It ends after output finalization and before report serialization and publication.

Fields for stages and outputs that were skipped are null. In particular, `--emit coverage` leaves BAM paths, digests, and record counts null, and `--emit bam` leaves coverage paths, digest, trace, and methylation metrics null. A stage that ran and observed no events reports zero counts or empty collections.

| Field | Meaning |
| --- | --- |
| `invocation` | `run` or `export` |
| `citlali_version` | CITLALI software version that wrote this report |
| `methylation_settings` | Effective coverage settings when coverage ran |
| `bam_records`, `mapped_bam_records` | BAM record and mapped-record counts |
| `molecule_summary` | Effective grouping and family counts when grouping or methylation processing ran |
| `methylation_details` | Molecule/site and raw-cycle methylation information |
| `mbias` | Optional cycle summaries and primer intervals; present when quantifying methylation unless `--no-mbias` is given |
| `methylation_sites` | Rows emitted to the selected CpG coverage file |
| `unavailable_molecule_keys` | Fragments considered unavailable by the WGBS grouping policy, including partial-endpoint candidates |
| `methylation_confidence_rejected_fragments` | Eligible fragments rejected by the methylation correspondence confidence checks |
| `methylation_evidence_rows` | Cytosine-site rows sent to molecule/site aggregation |
| `molecule_site_calls` | Molecule/site outcomes, including NoCall |
| `methylation_no_calls` | Inconclusive molecule/site calls |
| `artifact` | Saved artifact from a run without `--no-fragments` or input artifact for export. Null for a run that skips saving. |
| `bam`, `bam_index`, `coverage` | Published output paths |
| `bam_sha256`, `bam_index_sha256`, `coverage_sha256` | SHA-256 digests of the corresponding files |
| `memory` | Command-wide memory plan. `budget_bytes` includes resident reference data. `source` is `explicit`, `physical`, `process`, `cgroup` or `fallback`. `detected_ceiling_bytes` is null for explicit and fallback budgets. |
| `mapping_workers` | Active mapping workers for this run. Null on export. |
| `mapper_memory_budget_bytes`, `mapper_memory_budget_high_water_bytes` | Managed working memory limit and peak for the mapping runtime, excluding worker stacks and reference data. Null on export. |
| `downstream_memory_budget_bytes` | Memory available to output stages after streaming has ended and any search indexes have closed |
| `downstream_memory_budget_high_water_bytes` | Managed downstream memory peak |
| `temporary_disk_high_water_bytes` | Whole-execution temporary-file peak. Currently null. |
| `reported_sort_spill_high_water_bytes` | Peak reported for completed external-sort spills when available |
| `streaming_wall_time_ms` | Input through delivery to the output stages, including mapping and any fragment archive writing, or artifact reading on export |
| `molecule_finish_wall_time_ms` | Time to finish grouping molecules and sending the results to the selected outputs |
| `methylation_finish_wall_time_ms`, `bam_finish_wall_time_ms` | Time to finish methylation output and indexed BAM output, respectively |
| `wall_time_ms` | Elapsed workflow milliseconds through output finalization |
| `cpu_time_ms` | Execution CPU time in milliseconds. Currently null. |

The output stages also perform work during streaming and molecule grouping. The finish times cover only the work remaining at each stage. BAM and methylation can finish concurrently, so their finish times can overlap. The managed memory peaks can occur at different times and exclude operating-system caches. Do not add them to estimate process memory. See [memory budgeting](../guide/results.md#memory-budget).

### `molecule_summary`

`policy` is `coordinate` or `none`. With coordinate grouping, `eligible_fragments` counts fragments with complete keys, `groups` counts distinct families, and `duplicates` counts additional members beyond the selected family representatives. `class_size_histogram` maps family size to family count. With policy `none`, each eligible fragment counts as its own unit, `duplicates` is zero, and `class_size_histogram` is null.

### `methylation_settings`

`coverage_target.sample` is the sample ID used for coverage aggregation. `coverage_contexts` records whether each of `cg`, `chg`, and `chh` is emitted to the coverage file. `end_excluded_bases` gives the combined 5′ `trim` and `ignore` lengths in R1,R2 order. `end_excluded_bases_3p`, when nonzero, gives the combined 3′ lengths in the same order. The individual settings appear in the saved mapping annotation policy; `export` reuses that policy.

The settings are null when coverage processing is skipped. When coverage runs and no CpG has a methylated or unmethylated call, the report records zero coverage sites and the coverage file is empty after decompression. The methylated fraction is undefined.

### `methylation_details`

`context_calls` reports `cg`, `chg`, `chh`, and `unresolved` categories. Each holds `methylated`, `unmethylated`, and `no_call` molecule/site counts, plus `callable_sites` for sites with at least one methylated or unmethylated molecule call. The report includes all processed context categories. The coverage file contains CpG sites.

`site_depth_histogram` maps callable molecular depth (M + U) to site counts, including zero-depth sites with only NoCall observations. `chemistry_evidence` counts accepted raw C2T/G2A methylated and unmethylated observations before duplicate selection. `raw_cycle_evidence` indexes accepted raw observations by 1-based sequencing cycle **after** terminal and primer exclusions, but before molecule-site reduction. Its definition is unchanged by `--no-mbias`. Each R1 and R2 array has CG, CHG, and CHH entries with `c2t_m`, `c2t_u`, `g2a_m`, and `g2a_u` counts.

`whole_confidence_rejected_fragments` and `component_confidence_rejected_fragments` partition confidence-only exclusions by fragment topology. Structural ineligibility is accounted separately by `unavailable_molecule_keys`.

`methylation_details` is null when the command skips coverage processing.

When `pat` is selected, `execution_summary.pat` records the pattern and index paths and SHA-256 digests, the number of contributing molecules, the number of distinct pattern rows, and `overlong` (molecules omitted because the CpG span exceeds the PAT limit). Otherwise the field is absent.

When `cytosines` is selected, `execution_summary.cytosines` gives the stranded site table path, SHA-256 digest, and number of callable sites. This optional field is absent otherwise.

When `merged-coverage` is selected, `execution_summary.merged_coverage` gives the same fields for the strand-merged coverage. Its `sites` counts covered CpGs.

When `cpg-report` is selected, `execution_summary.cpg_report` gives the same fields for the genome-wide CpG report. Its `sites` counts all rows, including uncovered CpGs.

### `mbias`

The report includes M-bias when quantifying methylation unless `--no-mbias` is given. The optional object contains two cycle maps with the same R1/R2, CG/CHG/CHH, and C2T/G2A layout as `raw_cycle_evidence`.

- `pre_exclusion` counts each compatible physical observation with a confident saved correspondence before applying methylation end lengths, primer annotations, and molecule-site reduction. Both overlapping mates can count, including across duplicate reads. Bases removed from template evidence, missing or ambiguous correspondences, technical bases, and unresolved sequence contexts do not count.
- `final_support` counts one observation for each final M or U molecule-site call in an identified context. The highest-Phred observation agreeing with the final call is chosen; ties prefer R1 and then the smaller raw cycle. NoCall and unresolved contexts do not count. Summed over mates, cycles, and chemistries, its M and U totals match the corresponding rows of `context_calls`.
- `primer_intervals` lists explicit saved primer annotations by mate and zero-based half-open interval (`start`, `end`), with the number of recorded annotations. The combined `--trim` plus `--ignore` for each end is in `methylation_settings.end_excluded_bases`. Both 5′ and 3′ exclusions apply to either mate observing the same fragment interval.

The two percentages use different denominators and should not be read as estimates from the same set of observations. Neither stage requests or applies automatic trimming. Export uses only the evidence saved in the fragment artifact; positions without a saved correspondence cannot be reconstructed.

## HTML

`citlali.html` is generated from the same completed report as `citlali.json` and displays its counts, histograms, identities, provenance and output metadata. Rates such as mapped fraction and per-context methylated fraction are calculated for presentation only. All metadata is HTML escaped. The file is standalone and requires no network connectivity.

See [Reproducibility & Compatibility](compatibility.md) for report/release versioning.
