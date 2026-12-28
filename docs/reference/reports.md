# Single-sample JSON and HTML report

Successful `citlali run dna`, `citlali run meth`, and `citlali export` commands publish `citlali.json` and [`citlali.html`](#html). The top-level JSON fields are `mode`, `mapping_summary`, and `execution_summary`. The mode is `dna` or `meth`.

## `mapping_summary`

Every run reports the mapping summary. A run without `--no-fragments` stores the mapping data, producer version, and sample and library metadata in `mapping.citlali-fragments`. Export reproduces `mapping_summary` from the stored data independently of the export's selected outputs, output directory, memory budget, and sorting strategy. Only `sample_library` changes if you [replace the names](bam.md#header) on export.

| Field | Meaning |
| --- | --- |
| `citlali_version` | CITLALI software version that mapped the fragments |
| `methylation_directionality` | Original WGBS library setting (`directional`, `non-directional`, or `pbat`), or null for DNA |
| `reference_identity` | Canonical reference identity |
| `fragments` | Total FragmentRecords |
| `mapped`, `unmapped` | Fragment-level mapping outcomes |
| `counts` | Physical, search, component, and identity counts |
| `fragment_mapq` | Counts of mapped fragments by fragment MAPQ, from 0 through 60 |
| `outer_5p_spans` | Binned estimates of outer 5′ span for eligible non-overlapping pairs, omitted for single-end input |
| `fragment_lengths` | Physical length distribution of mapped fragments with a resolved length, before duplicate selection |
| `bisulfite_strands` | OT, CTOT, CTOB and OB counts before duplicate grouping; omitted in DNA mode |
| `end_intervals` | `trim`, `ignore`, `trim_3p` and `ignore_3p` lengths recorded by the original run, each in R1,R2 order, and `end_3p`, where the 3′ lengths start (`read` or `fragment`) |
| `molecule_grouping` | Policy used by the original mapping run: `coordinate` or `none` |
| `max_mate_gap` | Maximum unsequenced gap considered between paired reads, in base pairs; omitted for single-end input |
| `adapter_candidates` | Adapter sequences considered for each input read role |
| `single_end` | True for single-end input; omitted for paired-end libraries. R2 lengths in the fixed-width end arrays are zero for single-end input. |
| `sample_library` | Sample and library names (`sample_label` and `library_label`) when supplied |

Both reports include the labels supplied by `--sample` and `--library` verbatim as text. To share reports under public labels, give those labels to `export` with `--sample` and `--library`. Export can replace a saved label but not clear it. For reports without a label (null in JSON), leave the option unset on `run` and on `export`.

### `counts.physical`

Physical counts describe the original observations and inferred geometry of each sequenced fragment.

| Field | Meaning |
| --- | --- |
| `direct_overlap_resolved` | R1/R2 physical length resolved directly from raw overlap |
| `adapter_resolved` | Fragments with an adapter-supported boundary, including single-end reads with an adapter-determined length. A pair with one mate entirely adapter can have a boundary for that mate without a shared length. |
| `reference_resolved` | Length established with reference-supported placement, after reference-free interpretation |
| `unresolved_pairs` | Pairs with no resolved fragment length or adapter-supported mate boundary |
| `short_insert` | Physical fragment shorter than both original read lengths |
| `technical_observations` | Read bases past the end of the fragment, such as adapter |

### `fragment_mapq`

The array has 61 entries. Index `q` counts mapped fragments with [fragment MAPQ](bam.md#estimated-mapq) equal to `q`. Each single-end read or pair contributes once, even if its alignment is split. Tied placements count at zero. Unmapped fragments are excluded, so the sum equals `mapping_summary.mapped`. A BAM alignment carries the MAPQ of its own source, which can differ from the fragment score.

HTML shows the percentage of mapped fragments with fragment MAPQ ≥ 20 and the number of mapped fragments. The numerator sums entries 20 through 60. With no mapped fragments the percentage is unavailable. MAPQ is an estimate of placement confidence and does not guarantee accuracy at every base.

### `outer_5p_spans`

For paired-end input, the array has 101 entries. Indices 0 through 99 cover 1–10, 11–20, …, 991–1,000 bp. Index 100 includes every span ≥1,001 bp. The sum counts pairs with an estimated span. All entries are zero if no pair qualifies.

A pair contributes once when its physical length is unresolved and both mates map to one untied, nonchimeric source with one aligned piece per mate. The mates must face inward and their reference alignments may touch but cannot overlap. There is no minimum MAPQ. Pairs with a missing alignment, split placement or tie are excluded.

The span is the distance between the two [unclipped outer 5′ ends](bam.md#duplicate-marking). Projecting clipped bases can put either end outside the contig. Clipping and differences between the sample and reference can affect the estimate. These spans describe only the qualifying pairs and never enter `fragment_lengths`. When any pairs qualify, HTML shows their count and the bin containing the median span, using the lower middle observation for an even count.

Both `fragment_mapq` and `outer_5p_spans` count before duplicate selection, including duplicate copies. Output selection and duplicate grouping settings leave both distributions unchanged on run and export. Neither distribution estimates library complexity.

### `fragment_lengths`

`histogram` maps each observed physical length in base pairs to its number of mapped fragments. Each mapped pair with a resolved length contributes once, including duplicate pairs. Fragments with unknown physical length are excluded, not assigned length zero or estimated from genomic span (BAM TLEN). The distribution therefore describes the **resolved subset**, not the entire library.

`resolved` is the sum of the histogram counts; compare it with `mapping_summary.mapped` for the denominator. `p25_bp`, `median_bp`, and `p75_bp` are the observed lengths at the 25th, 50th, and 75th percentiles by nearest rank (the lower middle length for an even-sized median). With no resolved mapped fragments the histogram is empty and all three percentiles are null. The HTML chart groups adjacent lengths into equal-width bins for display; JSON retains the count at each individual length.

### `bisulfite_strands`

Every mapped single-end read or read pair contributes exactly once, before duplicate grouping. The sum of `ot`, `ctot`, `ctob`, `ob`, and `unclassified` equals `mapping_summary.mapped`. Unmapped fragments do not contribute. Two mates on the same source count once, even when they do not overlap. A fragment with only R2 aligned is still classified in the orientation of R1.

The four named strands require a single source with a [MAPQ](bam.md#estimated-mapq) of at least 20. Split or tied placements, and fragments with a lower MAPQ, are unclassified. A strand's percentage is its share of the sum of the four named strands, not of all mapped fragments. Unclassified fragments can still yield methylation observations at a resolved source.

| Strand | R1 orientation against the reference | Reference conversion |
| --- | --- | --- |
| OT | Forward | C→T |
| CTOT | Reverse | C→T |
| CTOB | Forward | G→A |
| OB | Reverse | G→A |

Directional mapping searches OT and OB; PBAT mapping searches CTOT and CTOB. A zero for a strand that was not searched does not measure its frequency in the library. The HTML table is shown for non-directional mapping, which searches all four. Use the observed distribution to check the library protocol, not to identify a kit, estimate conversion efficiency, or select a direction automatically.

### Other counts

| Field in `counts` | Meaning |
| --- | --- |
| `equal_best_distinct_identity` | Mapped fragments with distinct equal-best identities |
| `search_limited` | Number of fragments for which the [search was limited](placement.md#limits-of-the-search). Concordant DNA hits from the ungapped fast path also increment `search_limited`. Each fragment counts once, even if more than one limit applied. |

`counts.component_confidence` reports `multi_source_fragments`, the fragments placed on more than one genomic source, and `components`, the number of sources in them.

## `execution_summary`

Execution data describes the invocation that wrote the report. Re-exporting the same artifact with the same names keeps the mapping summary identical and records the new invocation's paths and resource measurements.

Execution wall time begins after opening the prepared reference and, for `run`, the required search indexes. It covers FASTQ input, mapping, optional artifact writing, and downstream output generation for `run`. For `export` it covers artifact reading, verification, and downstream output generation. It ends after output finalization and before report serialization and publication.

Fields for stages and outputs that were skipped are null. In particular, `--emit coverage` leaves BAM paths, digests, and record counts null, and `--emit bam` leaves coverage paths, digest, and methylation metrics null. A stage that ran and observed no events reports zero counts or empty collections.

| Field | Meaning |
| --- | --- |
| `invocation` | `run` or `export` |
| `citlali_version` | CITLALI software version that wrote this report |
| `reference_format_version` | Format of the prepared reference opened for this invocation |
| `fragment_format_version` | Format of the archive written by `run` or read by `export`. Null for `run --no-fragments`. |
| `methylation_settings` | Effective coverage settings when coverage ran |
| `bam_records`, `mapped_bam_records` | BAM record and mapped-record counts |
| `molecule_grouping` | Policy applied to these outputs. Export inherits the saved policy unless `--dedup` enables or `--no-dedup` disables coordinate grouping. |
| `molecule_summary` | Effective grouping and family counts when grouping or methylation processing ran |
| `per_contig` | Mapped fragments and methylation calls by reference contig |
| `methylation_details` | Molecule-site counts by context, CpG depth and CpG coverage |
| `mbias` | Cycle summaries; omitted for BAM-only output or with `--no-mbias` |
| `methylation_sites` | Rows emitted to the selected CpG coverage file. Zero when methylation was quantified without selecting `coverage`; null when methylation was not quantified. |
| `methylation_confidence_rejected_fragments` | Fragments sent to full methylation processing for which no saved correspondence passes the confidence checks, counted before coordinate duplicate selection. Does not include fragments that never reached methylation processing. |
| `artifact` | Saved artifact from a run without `--no-fragments` or input artifact for export. Null for a run that skips saving. |
| `bam`, `bam_index`, `coverage` | Published output paths |
| `bam_sha256`, `bam_index_sha256`, `coverage_sha256` | SHA-256 digests of the corresponding files |
| `memory` | Command-wide memory plan. `budget_bytes` includes resident reference data. `source` is `explicit`, `physical`, `process`, `cgroup` or `fallback`. `detected_ceiling_bytes` is null for explicit and fallback budgets. |
| `mapping_workers` | Mapping threads used, limited by available memory. The thread that orders results does not count; with one mapping thread, it does both. Null on export. |
| `mapper_memory_budget_bytes`, `mapper_memory_budget_high_water_bytes` | Managed working memory limit and peak for the mapping runtime, excluding worker stacks and reference data. Null on export. |
| `downstream_memory_budget_bytes` | Memory available to output stages after streaming has ended and any search indexes have closed |
| `downstream_memory_budget_high_water_bytes` | Managed downstream memory peak |
| `reported_sort_spill_high_water_bytes` | Peak reported for completed external-sort spills when available |
| `streaming_wall_time_ms` | Input through delivery to the output stages, including mapping and any fragment archive writing, or artifact reading on export |
| `molecule_finish_wall_time_ms` | Time to finish grouping molecules and sending the results to the selected outputs |
| `methylation_finish_wall_time_ms`, `bam_finish_wall_time_ms` | Time to finish methylation output and indexed BAM output, respectively |
| `wall_time_ms` | Elapsed workflow milliseconds through output finalization |

The output stages also perform work during streaming and molecule grouping. The finish times cover only the work remaining at each stage. BAM and methylation can finish concurrently, so their finish times can overlap. The managed memory peaks can occur at different times and exclude operating-system caches. Do not add them to estimate process memory. See [memory budgeting](../guide/results.md#memory-budget).

### `molecule_summary`

With `policy: coordinate`, `eligible_fragments` counts fragments with a duplicate key, `groups` counts distinct families, and `duplicates` counts the other fragments with a key. `class_size_histogram` maps family size to family count. A pair with one placed mate that a [complete pair represents](bam.md#duplicate-marking) counts in `duplicates`, but in no family size, because several pairs can share its end. `key_counts` records the current invocation's keys (`complete`) and the reasons a key was unavailable. Sum the reasons other than `complete` for the number of fragments without a key. These are also the counts used for the HTML duplicate-check note. With `policy: none`, `key_counts` is absent and each mapped fragment forms its own group when quantification runs, even if it contributes no usable cytosine observations. Unmapped fragments are reported in `mapping_summary.unmapped`. Duplicate count is zero, and no family-size histogram is calculated. When grouping is off and only BAM is requested, the whole summary is null; `execution_summary.molecule_grouping` still records the policy.

### `methylation_settings`

`end_excluded_bases` gives the combined 5′ `trim` and `ignore` lengths in R1,R2 order. `end_excluded_bases_3p`, when nonzero, gives the combined 3′ lengths in the same order. The `ignore` and `ignore_3p` fields record the applied ignore lengths, even when zero, and `end_3p` tells where `ignore_3p` starts. `trim_3p` always keeps the start in `mapping_summary.end_intervals`. In an export these may differ from the original values in `mapping_summary.end_intervals`. The HTML Settings section shows both, and the M-bias shading uses the applied combined exclusions.

The settings are null when coverage processing is skipped. When coverage runs and no CpG has a methylated or unmethylated call, the report records zero coverage sites and the coverage file is empty after decompression. The methylated fraction is undefined.

### `per_contig`

`contigs` contains one row per reference contig in reference order, including contigs without any observations. Each row has a `name`, `mapped_fragments`, and `context_calls`.

A sequenced fragment counts once on the contig of its representative placement, before duplicate grouping. If the representative spans contigs, it counts only in `multi_contig_fragments`. Multiple segments on the same contig still count as one fragment. As with the mapping summary, an equal-best alignment uses its deterministic representative for this count. The contig fragment counts plus `multi_contig_fragments` equal `mapping_summary.mapped`.

`context_calls` has the same fields as [genome-wide context counts](#methylation_details). Molecular calls count on the contig of each cytosine, using the same reduction as the coverage and cytosine reports; a cross-contig fragment can contribute calls to more than one contig. Methylated and unmethylated totals match the corresponding contig in `methylation.cov.gz` for CG and `methylation.CX_report.txt.gz` for CG, CHG and CHH, when selected. The cytosine reports [omit some cytosines at contig ends](methylation.md#cpg-report), so their sums can be lower when such a cytosine is covered. Unresolved contexts are counted in JSON but not written to those files. `context_calls` is null when no quantification ran (for example, DNA or methylation BAM-only output), and reports zero when quantification ran with no calls on that contig.

The HTML table shows at most 40 contigs, in descending mapped fragment count, breaking ties in reference order. The complete table is in JSON.

### `methylation_details`

`context_calls` reports `cg`, `chg`, `chh`, and `unresolved` categories. Each holds `methylated`, `unmethylated`, and `no_call` molecule/site counts, plus `callable_sites` for sites with at least one methylated or unmethylated molecule call. Without `cx-report`, individual sites are kept for CpG only, and `callable_sites` is null for the other three contexts, here and in `per_contig`. Their calls are counted in full either way. The report includes all processed context categories, even unresolved contexts not written to a coverage file. Sum `no_call` across the four contexts for the total number of inconclusive molecule/site outcomes, or sum `methylated`, `unmethylated`, and `no_call` across those contexts for all outcomes.

`site_depth_histogram` maps callable molecular depth (M + U) to the number of CpG cytosines, whichever outputs are selected. The two strands of a CpG count separately. Depth zero holds cytosines with only NoCall observations, not those that no molecule reached. The HTML depth and copies-per-molecule charts use wider bins for deep distributions and can pool the upper tail. A label ending in `+` includes every value from that lower bound upward. The JSON histograms retain the exact counts at each value.

`cpg_coverage` tells how much of the reference is covered on each strand.

| Field | Meaning |
| --- | --- |
| `reference_cpgs` | CpGs in the prepared reference, over all contigs. Each CpG within a contig counts once for both strand denominators, including CpGs at either end even if the cytosine reports omit rows. |
| `forward.covered_cpgs`, `reverse.covered_cpgs` | CpGs with at least one methylated or unmethylated molecule call at the C of the forward strand, or at the C of the reverse strand |
| `forward.fraction`, `reverse.fraction` | `covered_cpgs` divided by `reference_cpgs` (0 to 1), or null for a reference without CpGs |

The two `covered_cpgs` add up to `callable_sites` of `cg`. The denominator includes CpGs that no read can be placed on with confidence, so the fraction can stay below 1 at any depth.

When `pat` is selected, `execution_summary.pat` records the pattern and index paths and SHA-256 digests, the number of contributing molecules, the number of distinct pattern rows, and `overlong` (molecules omitted because the CpG span exceeds the PAT limit). Otherwise the field is absent.

When `cx-report` is selected, `execution_summary.cx_report` gives the path of the CX report, its SHA-256 digest, and the number of covered cytosines written. This optional field is absent otherwise.

When `merged-coverage` is selected, `execution_summary.merged_coverage` gives the same fields for the strand-merged coverage. Its `sites` counts covered CpGs.

When `cpg-report` is selected, `execution_summary.cpg_report` gives the same fields for the genome-wide CpG report. Its `sites` counts all rows, including uncovered CpGs.

When export selects `fragment-length-methylation`, `execution_summary.fragment_length_methylation` gives the published `path` and `sha256` digest of [`methylation.fragment-length.tsv`](methylation.md#cpg-calls-by-fragment-length). The field is absent otherwise.

### `mbias`

The report includes M-bias when quantifying methylation unless `--no-mbias` is given. The optional object contains two maps from a 1-based position to counts of raw observations. Each entry has `r1` and `r2` arrays of CG, CHG, and CHH counts, in this order, with `c2t_m`, `c2t_u`, `g2a_m`, and `g2a_u` fields.

- `pre_exclusion` counts compatible physical observations with a confident saved correspondence from fragments passed to methylation processing. It counts before methylation end exclusions and molecule-site reduction, so both overlapping mates and duplicate reads can contribute. Grouping may exclude some mapped fragments before confidence checks. The [tied-placement rules](methylation.md#tied-placements) also apply to these observations. Bases removed from template evidence, missing or ambiguous correspondences, technical bases, and unresolved sequence contexts do not count.
- `far_end` counts the `pre_exclusion` observations of the reads that reach the far end of their fragment, by distance from that end. Key 1 is the last base before the adapter, where the other mate starts. `pre_exclusion` uses the sequencing cycle as its key.

The combined exclusion lengths are in [`methylation_settings`](#methylation_settings). Each applies to the bases of its own read. Both values of `--end-3p` leave out the same bases in `far_end`, which has only reads that reach the fragment end.

These maps count observations, not molecule-site calls. An overlapping mate can still support the same call if a cycle is excluded. To measure the effect of an exclusion without remapping, compare outputs from `citlali export --ignore` or `--ignore-3p`. Export uses only the evidence saved in the fragment artifact; positions without a saved correspondence cannot be reconstructed.

## HTML

`citlali.html` shows the part of the same results that a user checks first: read pairs, mapping, physical fragment lengths, duplicates, methylation by context, CpG depth and coverage by strand, M-bias, bisulfite strands for non-directional runs, output files, settings and checksums. The detailed search, physical-evidence and resource counts are only in `citlali.json`. The file is standalone and needs no network.

The mapping table counts mapped fragments with or without a detected equal-best alternative. Not finding a tie does not imply a unique or high-confidence placement.

When exported, the fragment-length methylation TSV is linked under Files and its digest appears under Checksums.
