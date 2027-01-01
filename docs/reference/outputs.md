# Output files

Paths below are relative to `-o` unless stated otherwise. Both `run` and `export` write reports. The default selection is `bam,coverage` for methylation and `bam` for DNA. An explicit `--emit` list replaces this selection.

| File | Written when | Contents |
| --- | --- | --- |
| `citlali.html` | Always | Browser report with sample summaries and QC |
| `citlali.json` | Always | Mapping and execution summaries |
| `mapping.citlali-fragments` | Run unless `--no-fragments` | Saved mapping for [export](../guide/results.md#export) |
| `alignments.bam` | `bam` | Coordinate-sorted alignments |
| `alignments.bam.bai` or `alignments.bam.csi` | `bam` | CSI if any contig exceeds 536,870,912 bases, otherwise BAI |
| `methylation.cov.gz` | `coverage` | Covered CpG cytosines, strands separate |
| `methylation.merged_CpG.cov.gz` | `merged-coverage` | Covered CpGs, strands combined |
| `methylation.CpG_report.txt.gz` | `cpg-report` | Reference CpGs, including uncovered cytosines |
| `methylation.CX_report.txt.gz` | `cx-report` | Covered CG, CHG and CHH cytosines |
| `methylation.pat.gz` and `methylation.pat.gz.csi` | `pat` | Molecular CpG patterns and CSI index |
| `methylation.fragment-length.tsv` | `fragment-length-methylation` during export | Molecular CpG counts by physical length |

## Reports

The interactive HTML reports embed Apache ECharts and the data they display. Open them offline and use **Export** to save a view as SVG or PNG. The initial theme follows your system. Hold Ctrl while scrolling to zoom, drag to pan and use **Reset** to return to the starting view. Ordinary scrolling moves the page. Fragment length, copies per molecule and CpG depth initially show at least 99.5% of observations. Choose **Full range** to include the tail. A static summary remains available without JavaScript.

With the same inputs, analysis settings and CITLALI version, changing the thread count, memory budget, or output directory leaves `citlali.json` and `citlali.html` byte-for-byte identical. The CLI prints elapsed time to standard error. The reports omit runtime and memory measurements, output checksums and internal file format versions.

For automated analysis, read the complete summaries in `citlali.json`. The HTML report embeds only the data its charts use. The structure of that embedded data can change between releases.

In `citlali.json`, `execution_summary` names output files relative to the report directory. For `export`, `artifact` gives only the input archive’s filename. The archive stays in its original directory. The reference identity appears in `mapping_summary.reference_identity` and under **Settings** in the HTML report.

## BAM tags

The BAM MAPQ describes the genomic source of that record. The JSON histogram `mapping_summary.fragment_mapq` describes complete fragments. The two can differ when alternative placements agree on only part of a molecule. The count `mapping_summary.counts.search_limited` records fragments whose search reached a work limit, irrespective of MAPQ. A search limit alone does not withhold a methylation call.

MAPQ is a heuristic estimate. CITLALI checks agreement on individual cytosines separately. MAPQ 20 is used when choosing a duplicate representative and classifying strands for QC. See [placement confidence](../how-it-works.md#interpret-placement-confidence) for the scoring and counting rules.

BAM uses standard SAM flags, including `0x400` for duplicates and `0x800` for supplementary alignments. Split reads can have several records. **CITLALI does not write Bismark's `XM` tag.** Use the molecular tables for methylation calls.

When close alternatives disagree at a fragment end, the BAM can show a shorter alignment or an unmapped mate. If no supported stretch remains, the whole fragment is unmapped. The archive then stores no selected placement, and the fragment contributes no duplicate endpoints or methylation calls.

| Tag and SAM type | Meaning |
| --- | --- |
| `XG:Z` | Reference conversion, `CT` or `GA`, on mapped methylation records |
| `XR:Z` | Read conversion, the same as `XG` for forward records and the opposite for reverse-complemented records |
| `YD:Z` | Conversion strand, `f` for `XG:Z:CT` and `r` for `XG:Z:GA` |
| `RG:Z` | Read-group ID matching the header's `@RG` entry, default `citlali` |
| `NM:i` | Edit distance to the original reference, including conversion differences |
| `MD:Z` | Reference matches, mismatches and deletions for the mapped sequence |
| `MC:Z` | CIGAR of the mapped mate's primary alignment, when available |
| `SA:Z` | Other alignments of the same split read in SAM supplementary alignment format |
| `ZT:i` | 1 if the reported fragment retains a supported span despite a tie between distinct best placements, otherwise 0 |
| `ZD:Z` | Duplicate grouping status, `singleton`, `resolved_group` or `unresolved`. Use flag `0x400` to identify copies. |
| `ZK:Z` | `component=N` on mapped records from fragments with multiple genomic sources, numbered from zero |

The conversion tags are absent from ordinary DNA and unmapped records. BAM can also use the standard `CG:B:I` array for a CIGAR too long for the BAM core field.

## Methylation tables

The compressed text files are tab-separated without a header. Genomic coordinates are 1-based and inclusive. M and U denote methylated and unmethylated molecular calls.

- **Bismark coverage** (`.cov.gz`) has contig, start, end, percent methylated, M and U. Separate strands use start = end at the reference C or G. Merged rows span the C and G of the CpG.
- **Bismark cytosine reports** have contig, position, strand (`+` or `-`), M, U, context and oriented trinucleotide. Both omit rows where the trinucleotide crosses a contig boundary and reverse-strand cytosines at the final base.
- **wgbstools PAT** (`.pat.gz`) has contig, first global CpG number, pattern and multiplicity. `C` means methylated, `T` unmethylated and `.` a gap between calls.

PAT numbering starts at 1 and follows contigs in reference order. The prepared reference contains `reference/cpg-dictionary.tsv` with columns `contig`, `cpg_count` and `first_cpg` (`.` for a contig without CpGs). Use the same sequence and order for the consuming tool. PAT requires a single unambiguous source and omits patterns spanning more than 4,096 CpGs.

The length TSV has a header with `fragment_length_bin`, `contributing_complete_groups`, `methylated_cpg_calls`, `unmethylated_cpg_calls` and `methylated_fraction`. Bins in bases are `<100`, `100-149`, `150-299`, `>=300` and `unknown_length`. A missing fraction is `.`.

## JSON summary

The top-level `mode` is `meth` or `dna`. Use the following paths relative to the two top-level objects. Depending on the mode and requested products, fields can be absent or null. Preserve that distinction from a measured zero.

### `mapping_summary`

| Field | Value |
| --- | --- |
| `citlali_version`, `reference_identity` | Mapping version and reference identifier |
| `fragments`, `mapped`, `unmapped` | Counts of input pairs or single reads |
| `methylation_directionality` | Selected library orientation for methylation |
| `adapter_selection` | Selection `mode`, decision `status`, selected `kit` (null if none), `sampled_fragments` and per-kit `votes`. See `adapter_candidates` for the sequences used after mate overrides. |
| `read_qc.r1`, `read_qc.r2` | Raw cycle counts (`raw_bases`), Phred sums (`phred_sum`) and `bases` in A, C, G, T, other order. Array index zero is the first cycle. R2 is present for paired input. |
| `read_qc.r1.gc_percent`, `read_qc.r2.gc_percent` | Read counts at rounded GC percentages from 0 to 100, using A+C+G+T as the denominator. Reads without canonical bases count separately in `no_canonical_bases`. |
| `insert_sizes` | Mapped fragments by exact length in bp, combining resolved lengths with unclipped outer spans for untied, disjoint inward pairs with a single placement and one alignment per mate |
| `outer_5p_spans` | Eligible unresolved pairs in 10 bp bins with overflow above 1,000 bp |
| `fragment_lengths.resolved`, `fragment_lengths.median_bp` | Number with known physical length and median of that subset |
| `bisulfite_strands` | Counts keyed by `ot`, `ob`, `ctot`, `ctob` and `unclassified` |

### `execution_summary`

| Field | Value |
| --- | --- |
| `invocation`, `citlali_version` | `run` or `export` and the version writing these products |
| `artifact` | Saved archive filename for `run`, input archive filename for `export` |
| `bam`, `bam_index`, `coverage` | Alignment, index and coverage filenames |
| `pat.path`, `pat.index_path` | Pattern and index filenames |
| `cx_report.path`, `cpg_report.path`, `merged_coverage.path`, `fragment_length_methylation.path` | Optional table filenames |
| `bam_records`, `mapped_bam_records` | Alignment record counts |
| `molecule_summary` | `policy`, `eligible_fragments`, `groups` and `duplicates` |
| `methylation_settings` | Effective `ignore`, `ignore_3p` and `end_3p` for counting |
| `methylation_details.context_calls` | Each of `cg`, `chg` and `chh` provides `methylated`, `unmethylated` and `no_call` |
| `per_contig.contigs[]` | Each entry has `name`, `mapped_fragments` and optional `context_calls` |
| `mbias.pre_exclusion`, `mbias.far_end` | Profiles by 1-based distance from the read start or actual fragment end, then by mate (`r1`, `r2`) |

### Molecule non-conversion

When computing methylation, both commands include `execution_summary.methylation_details.non_conversion`, even with only coverage requested or M-bias disabled. DNA and BAM-only output omit this QC. CH includes resolved CHG and CHH. CpY is the subset with CC or CT on the cytosine strand.

| Field within `non_conversion` | Meaning |
| --- | --- |
| `evaluated_representatives` | All selected representatives before filtering, including those with zero callable sites. Equals `molecule_summary.groups`. |
| `pre_filter.min_retained`, `pre_filter.min_rate` | Fixed minimum of five retained calls and rate of 1/2. Each rate stores the exact reduced `numerator` and `denominator`. |
| `pre_filter.ch`, `pre_filter.cpy` | Each has `meeting_rule` and its `fraction` of all evaluated representatives. Both thresholds include equality. The two sets can overlap. |
| `insufficient_callable_sites` in each context | Representatives with fewer than five callable sites in that context, including zero. This count is independent of any custom filter. |
| `retention_histogram` in each context | Counts of representatives with at least five callable sites before filtering. The 20 bins cover [0%, 5%), [5%, 10%), …, [95%, 100%]. Their sum plus the insufficient count equals the evaluated count. |
| `applied_filter` | Present only when enabled. Reports `context` (`ch` or `cpy`), `min_retained`, `min_rate`, `excluded_representatives` and their `fraction` of all evaluated representatives. |
| `applied_filter.removed_calls` | Each of `cg`, `chg` and `chh` gives `methylated` and `unmethylated` calls lost across the entire excluded molecule. Add each count to the corresponding final call count to recover the unfiltered total. |

All three representative fractions are null when no representative was evaluated. With a positive denominator and zero flagged or excluded, the fraction is zero. The histogram tooltip uses the smaller plotted population. Shading marks the applied rate range only. A molecule must also meet the retained count threshold to be excluded.

Coverage, context and per-contig methylation totals, PAT, depth and length-binned methylation describe survivors. Reference CpG denominators and uncovered rows in the CpG report remain intact. Mapping, BAM records and duplicate flags, confidence rejections, group sizes and both M-bias profiles remain pre-filter. A BAM record or cycle observation can therefore remain for an excluded molecule.

Rust callers can set `workflow::command::OutputRequest::non_conversion_filter` to `Some(workflow::NonConversionFilter::default())` for the default CH rule. Use `None` (the request default) to keep all representatives. Add the field when updating exhaustive request literals.

## Calibration reports

`calibrate meth` writes the offline `calibrate.html` and links to the following tab-separated files. Changing only ignore lengths reuses a placement, including its strand counts. Download figures from the report controls.

| File | Contents |
| --- | --- |
| `calibrate-metadata.tsv` | Protocol, selected adapter kit, reference and prefix identities, requested and observed input counts, grouping and 3′ origin |
| `calibrate.tsv` | Settings, placement IDs, CpG counts and production argument arrays |
| `calibrate-placements.tsv` | Trim values, placement counts and one vote per mapped fragment for OT, CTOT, CTOB, OB or unclassified |
| `calibrate-cycles.tsv` | Raw quality and base counts, M-bias, clipping and mismatch denominators and counts by mate and end |
| `calibrate-distributions.tsv` | Physical fragment lengths, boundary support and contig counts |
| `calibrate-sweep.tsv` | Trim lengths and condition IDs when a sweep was requested |
| `calibrate-changes.tsv` | Placement changes, matched call transitions and unmatched counts when comparisons were measured |
