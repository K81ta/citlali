# Read and re-export your results

## Output directory

Start with the HTML report for the sample, the BAM for individual alignments, and the CpG table for methylated and unmethylated **molecules**. One paired fragment can produce several BAM records. A read overlap or a PCR copy is not an extra molecule.

Every run and export writes both reports:

| File | Content |
| --- | --- |
| `citlali.html` | Report for the browser, in one file |
| `citlali.json` | [The same results and more](../reference/reports.md) for programs |

`run` also saves `mapping.citlali-fragments`, the mapping result that `export` reads. Use `--no-fragments` to omit it.

Select the other outputs with `-e` / `--emit`, separated by commas. A selection replaces the default.

| `--emit` | File | Content |
| --- | --- | --- |
| `bam` (default) | `alignments.bam` and its `.bai` or `.csi` index | [Coordinate-sorted alignments](../reference/bam.md) |
| `coverage` (default for methylation) | `methylation.cov.gz` | [CpG counts](../reference/methylation.md#cpg-coverage), one row per strand |
| `merged-coverage` | `methylation.merged_CpG.cov.gz` | [CpG counts](../reference/methylation.md#strand-merged-coverage) summed over both strands |
| `cpg-report` | `methylation.CpG_report.txt.gz` | [Every reference CpG](../reference/methylation.md#cpg-report) on both strands, in Bismark's layout |
| `cx-report` | `methylation.CX_report.txt.gz` | [Covered CG, CHG and CHH cytosines](../reference/methylation.md#cx-report), in Bismark's layout |
| `pat` | `methylation.pat.gz` and `methylation.pat.gz.csi` | [CpG patterns of single molecules](../reference/methylation.md#molecular-cpg-patterns) |

For example, `-e coverage,pat` writes CpG counts and patterns but no BAM. DNA runs accept only `bam`. The reports include [M-bias](../reference/methylation.md#m-bias) whenever methylation is counted; a BAM-only selection does not count it.

## Export

`citlali export` writes outputs from a saved `mapping.citlali-fragments` without mapping again. It needs the same prepared reference, so keep both if you want to export later.

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -o results/sample-export
```

The output directory must be new. Export does not need the FASTQs or the search indexes. Use `-t` / `--threads` to limit the CPU threads used for output compression (default: available CPUs). By default, export reuses the saved end settings. To change methylation counting after inspecting M-bias, override either ignore length without remapping:

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -o results/recount --ignore 0,6 --ignore-3p 2
```

Here, counting ignores six extra bases at R2’s 5′ end and two at both 3′ ends. An omitted option retains its saved value; an explicit zero removes that ignore mask. Neither the placements nor the fragment file changes. Changing `--trim` or `--trim-3p` requires a new run from the FASTQs. Use one value per option for a single-end methylation artifact. DNA artifacts do not accept ignore options.

Export cannot read fragment files written by CITLALI 0.2.0 or earlier. See [compatibility](../reference/compatibility.md).

Use `--projection quantification` to export `quantification.bam` and its index for external base-counting tools. It requires BAM output. See the [quantification projection](../reference/bam.md#quantification-projection).

## Export molecular patterns

To get molecule-level CpG patterns instead of a per-site table, request PAT on the saved directional result:

```sh
citlali export results/sample/mapping.citlali-fragments -r refs/meth -e pat -o results/sample-patterns
```

To read the file, [set up wgbstools with the same reference](../reference/methylation.md#using-pat-with-wgbstools).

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

`run` and `export` build their outputs in a temporary directory beside the output path. Sorting uses a second temporary directory, also beside the output path. Use `--tmp` to place this one under another existing directory.

The output path must be new. The complete result directory appears there in one step (an atomic rename), so it never holds a partial result. `prepare` works in the same way. If a command fails, fix the error and run it again. A process that was killed can leave temporary files behind.

## Memory budget

Use a machine with **at least 16 GB of installed RAM**. The application budget (`-m` / `--mem`) is not the amount printed on the computer: allow room for the operating system and other jobs. On a dedicated machine start with automatic sizing.

`prepare`, `run` and `export` use the same rule for automatic sizing. CITLALI takes the smallest of these limits:

- the physical memory;
- on Linux, the soft address-space limit of the process;
- on Linux, the cgroup memory limit, including the limits of parent cgroups.

It leaves one quarter of that limit, up to 4 GiB, for other use. For example, a 16 GiB limit gives a 12 GiB budget. If no limit is detected, the budget is 12 GiB.

Set `--mem` when you share a machine with other jobs. CITLALI uses this value as it is. The budget covers the reference and the working memory, including sorting. The memory measured for the process can be higher, because it also includes program code, allocator overhead and cached pages.

A larger budget can reduce temporary file traffic. The budget and the number of threads do not change placements or molecular counts.
