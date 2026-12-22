# Read and re-export your results

## Output directory

Start with the HTML report for the sample, the BAM for individual alignments, and the CpG table for methylated and unmethylated **molecules**. One paired fragment can produce multiple BAM records; a read overlap or PCR copy is not an extra independent molecule. A successful `run dna`, `run meth`, or `export` publishes its selected outputs and both reports together.

| File | Role |
| --- | --- |
| `alignments.bam` | Coordinate-sorted standard alignment projection when BAM is selected |
| `alignments.bam.bai` or `alignments.bam.csi` | Coordinate index selected for the prepared reference |
| `mapping.citlali-fragments` | Saved mapping result (written by default by `run` unless `--no-fragments` is given) |
| `methylation.cov.gz` | Molecular CpG coverage when selected for WGBS |
| `methylation.merged_CpG.cov.gz` | CpG coverage summed over both strands, when `merged-coverage` is selected |
| `methylation.pat.gz` and `methylation.pat.gz.csi` | Molecular CpG patterns and Tabix index, when `pat` is selected |
| `methylation.cytosines.tsv.gz` | Stranded CG/CHG/CHH sites, when `cytosines` is selected |
| `methylation.CpG_report.txt.gz` | Every reference CpG on both strands in Bismark's cytosine report layout, when `cpg-report` is selected |
| `citlali.json` | Machine-readable mapping and invocation summaries |
| `citlali.html` | Self-contained browser report |

Without an explicit selection, DNA writes indexed BAM and methylation writes indexed BAM and CpG coverage. Use `-e` / `--emit` to select exactly which analysis products to write. DNA workflows accept only `bam`. Use `-e merged-coverage` for [CpG coverage merged across strands](../reference/methylation.md#optional-strand-merged-coverage), or `-e coverage,merged-coverage` for both forms. `-e coverage,pat` writes only CpG coverage and [indexed molecular patterns](../reference/methylation.md#optional-molecular-cpg-patterns), in addition to the reports and any saved run artifact. `-e cytosines` writes the [stranded site table](../reference/methylation.md#optional-stranded-cytosine-table) without a separate coverage file, and `-e cpg-report` writes the [genome-wide CpG report](../reference/methylation.md#optional-genome-wide-cpg-report).

Methylation reports include M-bias by default whenever methylation is quantified. Use `--no-mbias` to omit the profiles without changing the calls. A BAM-only selection does not run methylation quantification.

## Export

Use `citlali export` with a completed fragment artifact saved by either mapping command. Export uses the saved placement, confidence evidence, annotations, and grouping policy. Keep the artifact and matching prepared reference together if you intend to export later.

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -o results/sample-export
```

`-r` or `--ref` selects the matching prepared reference. The completed fragment artifact is positional, and `-o` or `--out` selects a new output directory.

The example reuses the [directional WGBS run](../get-started.md). Export checks the reference identity and contig dictionary and regenerates outputs without FASTQ or search indexes. To change trim or ignore, rerun the FASTQs; export uses the end settings stored with the original mapping. It reuses the mapping summary from the artifact and records the current invocation's downstream measurements. The report names the supplied artifact as input.

For exact formats, see [Fragment Artifact](../reference/fragment-artifact.md), [BAM & Tags](../reference/bam.md), [Methylation Coverage](../reference/methylation.md), and [JSON Report](../reference/reports.md).

Use `--projection quantification` to export `quantification.bam` and its index for external base-counting tools. Supply `--platform` when the sequencing technology is known and the consumer requires read-group platform metadata. Both options require BAM output. See the [quantification projection](../reference/bam.md#quantification-projection).

## Export molecular patterns

To get molecule-level CpG patterns instead of a per-site table, request PAT on the saved directional result:

```sh
citlali export results/sample/mapping.citlali-fragments -r refs/meth -e pat -o results/sample-patterns
```

This writes `methylation.pat.gz` (BGZF) and `methylation.pat.gz.csi`. Use [wgbstools with a matching reference dictionary](../reference/methylation.md#using-pat-with-wgbstools) on a supported assembly. The PAT encodes global CpG ordinals: both tools need the same contigs, in the same order, not just a genome with a similar name.

## Compare samples in MultiQC

Once you have reports from two libraries, you can put them in one MultiQC table with `jq`. Here `results/sample` and `results/pbat` are the [directional](../get-started.md) and [PBAT](pbat.md) output directories; substitute the paths to your reports. The sample names here come from the
parent directories, so use distinct directory names. This is optional:
CITLALI does not need MultiQC to make its own reports.

```bash
jq -n '{
  id: "citlali_mapping",
  section_name: "CITLALI mapping",
  plot_type: "table",
  pconfig: {id: "citlali_pairs", title: "CITLALI input and mapped pairs"},
  headers: {input_pairs: {title: "Input pairs"}, mapped_pairs: {title: "Mapped pairs"}},
  data: ([inputs
    | {(input_filename | split("/")[-2]):
        {input_pairs: .mapping_summary.fragments, mapped_pairs: .mapping_summary.mapped}}
  ] | add)
}' results/sample/citlali.json results/pbat/citlali.json \
  > citlali_mapping_mqc.json
multiqc citlali_mapping_mqc.json -o multiqc-results
```

Open `multiqc-results/multiqc_report.html`. Use the
[MultiQC Custom Content guide](https://docs.seqera.io/multiqc/custom_content/)
to add other metrics from the [CITLALI JSON report](../reference/reports.md).

## Temporary storage and publication

`run` and `export` build their outputs in a private working directory beside the requested output path. External sorting uses a separate scratch directory. By default it is also beside the output path. Use `--tmp` to place the scratch directory under an existing directory.

After the selected outputs and reports are complete, CITLALI publishes the result directory with a single atomic rename to a path that must be new. If a command fails before publication, fix the error and rerun the command. A process killed during execution can leave private temporary files behind.

## Memory budget

Use a machine with **at least 16 GB of installed RAM**. The application budget (`-m` / `--mem`) is not the amount printed on the computer: allow room for the operating system and other jobs. On a dedicated machine start with automatic sizing.

`prepare`, `run` and `export` use the same rule for automatic sizing. CITLALI detects physical memory. On Linux it also considers the process's soft address-space limit and the cgroup memory limit, including limits imposed by parent cgroups. It uses the smallest detected limit and leaves one quarter of it, up to 4 GiB, for other memory use. For example, a 16 GiB limit gives a 12 GiB budget. If detection is unavailable, the budget defaults to 12 GiB.

Set `--mem` to give an explicit budget, especially when sharing a machine with other jobs. CITLALI does not subtract headroom from an explicit budget. The budget covers the loaded reference data and managed working storage for the selected stages, including external sorting. Process memory measurements can also include executable code, allocator overhead and cached pages.

During mapping, CITLALI reserves space for the reference, search indexes, worker stacks and bounded queues. The output stages can use the remaining working memory to hold records for sorting. When mapping ends, CITLALI closes the search indexes and makes the space reserved for them and the mapping workers available to the output stages. Export needs only the canonical reference. Larger budgets can reduce temporary file traffic in both commands. Changing the budget or worker count leaves placements and molecular counts unchanged.
