# CITLALI documentation

**Start with [your first WGBS analysis](get-started.md).** Start with your reference FASTA and paired reads from one library. Prepare the assembly once, map the reads, and check what the report, alignment file and molecular CpG table tell you.

| Task | Guide |
| --- | --- |
| Get the executable | [Installation](install.md) |
| Build an index once and reuse it | [Prepare a reference](guide/reference.md) |
| Pick the library orientation or set end exclusions | [Library settings and fragment ends](guide/run.md) |
| Work with another assay | [PBAT](guide/pbat.md) · [Ordinary DNA](guide/dna.md) |
| Measure the effect of trimming versus ignoring | [Screen methylation end settings](guide/calibrate.md) |
| Reuse the saved placement or hand results to another tool | [Export](guide/results.md#export) · [PAT and wgbstools](guide/results.md#export-molecular-patterns) · [MultiQC](guide/results.md#compare-samples-in-multiqc) |

For definitions, see the [BAM conventions](reference/bam.md), [methylation formats](reference/methylation.md), and [report fields](reference/reports.md). Before interpreting results, read the [known limitations](reference/limitations.md). The [benchmarks](reference/benchmarks.md) compare CITLALI with Bismark and BISCUIT. For a failed command or unexpected result, use [troubleshooting](troubleshooting.md).
