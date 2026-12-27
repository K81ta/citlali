# Read and re-export your results

## Output directory

Start with the HTML report for the sample, the BAM for individual alignments, and the CpG table for methylated and unmethylated **molecules**. One paired fragment can produce several BAM records. A read overlap or a PCR copy is not an extra molecule.

Every run and export writes both reports:

| File | Content |
| --- | --- |
| `citlali.html` | Report for the browser, in one file |
| `citlali.json` | [The same results and more](../reference/reports.md) for programs |

`run` also saves `mapping.citlali-fragments`, the mapping result that `export` reads. Budget disk space for it separately from the BAM, coverage files and temporary sort files. As a sizing example, at 180 bytes per read pair, 30× nominal sequencing depth of a 3.1 Gb genome with 2×150 bp reads would produce about 56 GB of saved fragments. Actual size depends on read length, quality and compression. Use `--no-fragments` if you will not need to re-export.

Select the other outputs with `-e` / `--emit`, separated by commas. A selection replaces the default.

| `--emit` | File | Content |
| --- | --- | --- |
| `bam` (default) | `alignments.bam` and its `.bai` or `.csi` index | [Coordinate-sorted alignments](../reference/bam.md) |
| `coverage` (default for methylation) | `methylation.cov.gz` | [CpG counts](../reference/methylation.md#cpg-coverage), one row per strand |
| `merged-coverage` | `methylation.merged_CpG.cov.gz` | [CpG counts](../reference/methylation.md#strand-merged-coverage) summed over both strands |
| `cpg-report` | `methylation.CpG_report.txt.gz` | [Reference CpGs](../reference/methylation.md#cpg-report) including uncovered sites, in Bismark's layout |
| `cx-report` | `methylation.CX_report.txt.gz` | [Covered CG, CHG and CHH cytosines](../reference/methylation.md#cx-report), in Bismark's layout |
| `pat` | `methylation.pat.gz` and `methylation.pat.gz.csi` | [CpG patterns of single molecules](../reference/methylation.md#molecular-cpg-patterns) |
| `fragment-length-methylation` (export only) | `methylation.fragment-length.tsv` | [Final CpG calls by physical fragment length](../reference/methylation.md#cpg-calls-by-fragment-length) |

Both cytosine reports omit some rows at [contig ends](../reference/methylation.md#cpg-report). A CpG at the start loses its reverse row and one at the end loses both rows. Both still count toward [reference CpG coverage](../reference/reports.md#methylation_details) on each strand.

For example, `-e coverage,pat` writes CpG counts and patterns but no BAM. DNA runs accept only `bam`. The reports include [M-bias](../reference/methylation.md#m-bias) when methylation is counted, unless you use `--no-mbias`. A BAM-only selection does not count methylation.

The HTML per-contig table shows at most 40 contigs. To inspect a spike-in not shown there, use its exact reference name:

```sh
jq --arg contig lambda '
  .execution_summary.per_contig.contigs[]
  | select(.name == $contig)
' results/sample/citlali.json
```

A listed contig with zero observations is different from a contig name absent from the reference. For methylation BAM-only output, `context_calls` is null because no calls were counted.

## Export

`citlali export` writes outputs from a saved `mapping.citlali-fragments` without mapping again. It needs the same prepared reference, so keep both if you want to export later.

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -o results/sample-export
```

The output path must be new or an existing empty directory; non-empty directories and existing files are refused. Export does not need the FASTQs or the search indexes. Use `-t` / `--threads` to limit the CPU threads used to prepare and compress the outputs (default: available CPUs). By default, export reuses the saved end settings. To change methylation counting after inspecting M-bias, override either ignore length without remapping:

```bash
citlali export results/sample/mapping.citlali-fragments -r refs/meth -o results/recount --ignore 0,6 --ignore-3p 2
```

Here, counting ignores six extra bases at R2’s 5′ end and two at both 3′ ends. An omitted option retains its saved value; an explicit zero removes that ignore mask. Neither the placements nor the fragment file changes. Changing `--trim` or `--trim-3p` requires a new run from the FASTQs. `--end-3p` changes [where the 3′ ignore length starts](run.md#where-3-lengths-start), and the saved `--trim-3p` keeps its own start. Use one value per option for a single-end methylation artifact. DNA artifacts do not accept these options.

To export fragment files from CITLALI 0.3.0 or earlier, use the release that wrote them. To use CITLALI 0.4.0, remap the original FASTQs. See [compatibility](../reference/compatibility.md).

Use `--emit bam` for the same alignment projection as `run`, or `--emit coverage` for native molecular CpG counts. External callers can use the ordinary BAM, but follow their own rules for mate overlaps, filtering, and methylation. See [counting with an external caller](../reference/bam.md#counting-with-an-external-caller).

## Export molecular patterns

To get molecule-level CpG patterns instead of a per-site table, request PAT on the saved directional result:

```sh
citlali export results/sample/mapping.citlali-fragments -r refs/meth -e pat -o results/sample-patterns
```

To read the file, [set up wgbstools with the same reference](../reference/methylation.md#using-pat-with-wgbstools).

## Compare samples in MultiQC

Use `jq` to combine CITLALI reports into a MultiQC table. List unique row IDs
in the same order as the report paths. In this example the IDs are `S1` and
`S2`, even though both output directories are named `run`. Counts are
fragments: one read for single-end input or one pair for paired-end input.
Use letters, digits, dots, underscores or hyphens in IDs. The `--fullnames`
flag tells MultiQC to keep suffixes in those IDs. The duplicate percentage is
duplicate fragments divided by fragments eligible for coordinate grouping.
The CpG and CHH percentages use methylated calls divided by methylated plus
unmethylated calls, without NoCall. The example calculates percentages from
JSON counts; a blank means the metric did not apply or its denominator was zero.

```bash
content=$(jq -s --argjson ids '["S1", "S2"]' '
  def percent($numerator; $denominator):
    if $denominator > 0 then 100 * $numerator / $denominator else null end;
  def methylation_percent:
    percent(.methylated; .methylated + .unmethylated);
  ($ids | group_by(.) | map(select(length > 1) | .[0])) as $duplicates
  | if any($ids[]; length == 0 or test("[^[:alnum:]_.-]")) then
      error("Use letters, digits, dots, underscores or hyphens in MultiQC row IDs")
    elif ($duplicates | length) > 0 then
      error("Duplicate MultiQC row IDs: " + ($duplicates | join(", ")))
    elif length != ($ids | length) then
      error("Specify one MultiQC row ID per report")
    else . end
  | {
      id: "citlali_mapping",
      section_name: "CITLALI sample summary",
      plot_type: "table",
      pconfig: {id: "citlali_fragments", title: "CITLALI sample metrics"},
      headers: {
        input_fragments: {title: "Input fragments"},
        mapped_fragments: {title: "Mapped fragments"},
        duplicates_pct: {title: "Duplicates", suffix: "%"},
        cpg_methylation_pct: {title: "CpG methylation", suffix: "%"},
        chh_methylation_pct: {title: "CHH methylation", suffix: "%", format: "{:,.2f}"}
      },
      data: (to_entries | map({
        key: $ids[.key],
        value: (.value
          | .execution_summary.molecule_summary as $molecules
          | .execution_summary.methylation_details.context_calls as $calls
          | {
              input_fragments: .mapping_summary.fragments,
              mapped_fragments: .mapping_summary.mapped,
              duplicates_pct: (if $molecules.policy == "coordinate"
                then percent($molecules.duplicates; $molecules.eligible_fragments)
                else null end),
              cpg_methylation_pct: ($calls.cg | methylation_percent),
              chh_methylation_pct: ($calls.chh | methylation_percent)
            }
          | with_entries(select(.value != null)))
      }) | from_entries)
    }' results/S1/run/citlali.json results/S2/run/citlali.json) &&
printf '%s\n' "$content" > citlali_mapping_mqc.json &&
multiqc citlali_mapping_mqc.json --fullnames -o multiqc-results
```

Open `multiqc-results/multiqc_report.html`. Use the
[MultiQC Custom Content guide](https://docs.seqera.io/multiqc/custom_content/)
to add other metrics from the [CITLALI JSON report](../reference/reports.md).

## Temporary storage and publication

`run` and `export` build their outputs in a temporary directory beside the output path. Sorting uses a second temporary directory, also beside the output path. Use `--tmp` to place this one under another existing directory.

The output path must be new or an existing empty directory; non-empty directories and existing files are refused. The complete result directory appears there in one step (an atomic rename), so it never holds a partial result. If the destination is a mount point, such as a container bind mount at `/out`, specify a subdirectory inside it (for example `/out/sample`) rather than the mount point itself. On Unix, replacing an existing empty directory keeps its mode and group, but not custom ACLs; to keep those on a directory, use a new path inside it. `prepare` works in the same way. If a command fails, fix the error and run it again.

On Unix (including Linux and macOS), Ctrl-C (SIGINT) and SIGTERM ask `prepare`, `run`, `export`, and `calibrate` to stop, discard their unpublished output, and remove their own scratch before exiting with the received signal. If input is blocked on a pipe, also stop its producer. Use a job-private directory for `--tmp` on a scheduler: SIGKILL cannot be handled and can leave scratch and an unpublished stage behind.

## Memory budget

Use a machine with **at least 16 GB of installed RAM**. The application budget (`-m` / `--mem`) is not the amount printed on the computer: allow room for the operating system and other jobs. On a dedicated machine start with automatic sizing.

`prepare`, `run`, `export` and `calibrate` use the same rule for automatic sizing. CITLALI takes the smallest of these limits:

- the physical memory;
- on Linux, the soft address-space limit of the process;
- on Linux, the cgroup memory limit, including the limits of parent cgroups.

It leaves one quarter of that limit, up to 4 GiB, for other use. For example, a 16 GiB limit gives a 12 GiB budget. If no limit is detected, the budget is 12 GiB.

Set `--mem` to a positive size when you share a machine with other jobs. CITLALI uses the explicit budget as given. Sizes without a suffix or with `B` are bytes. The suffixes `K`/`KB`/`KiB`, `M`/`MB`/`MiB`, `G`/`GB`/`GiB`, and `T`/`TB`/`TiB` are case-insensitive and use powers of 1024. The budget covers the reference and the working memory, including sorting. The memory measured for the process can be higher, because it also includes program code, allocator overhead and cached pages.

During mapping, `-t` is an upper bound. CITLALI can use fewer workers on a tight budget to leave room for completed chunks that are waiting for earlier input to be written. A fragment whose estimated search space exceeds its share of memory runs on its own after earlier chunks are delivered. A library of such long reads can therefore use only one mapping worker at a time.

Once CITLALI has identified the candidate reference windows and possible mate overlaps, it releases the temporary storage used to find them. It reserves space for the largest search step, including any repeated score comparisons, and grows the reservation as needed for split placements. A window set aside by score can still affect mapping confidence, so the budget includes competitor scores for the original reads, including adapter tails.

CITLALI keeps the traceback data needed to reconstruct gapped alignments in RAM. Mapping can fail if these data do not fit within the memory budget. Moving the temporary directory with `--tmp` can help with disk space for sorting, but it does not increase the memory available for traceback.

A larger budget can reduce temporary file traffic. The budget and the number of threads do not change placements or molecular counts.
