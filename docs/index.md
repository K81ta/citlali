# CITLALI

Analyze short-read methylation libraries from raw FASTQs through molecular CpG counts. CITLALI also maps ordinary DNA. Both workflows accept single-end and paired-end reads and produce an indexed BAM and an HTML report.

!!! important "Do not pre-trim"
    Keep adapters and overlapping mates intact so CITLALI can infer the physical ends of each fragment. [MspI RRBS](guide/map.md#rrbs) needs its own trimming step.

## Moving an existing workflow

| If you use… | What changes with CITLALI |
| --- | --- |
| Bismark | One run handles mapping, duplicate marking and methylation extraction. Use the coverage files directly. BAM has no `XM` tag. |
| bwa-meth | Skip the separate BAM-to-counts step. CITLALI calls each cytosine once per inferred molecule, even when mates overlap. |
| BISCUIT | Request coverage or molecule patterns during mapping. No separate duplicate marking and pileup commands are needed. |

## Find your next step

<div class="grid cards" markdown>

-   **Get started**

    [Install CITLALI](install.md) and [analyze the bundled WGBS sample](get-started.md).

-   **Plan a run**

    [Choose an assay](guide/map.md) and [check for primer and end bias](guide/read-ends.md).

-   **Interpret your data**

    [Review QC and export results](guide/results.md) or read [how CITLALI works](how-it-works.md).

-   **Run a pipeline**

    Check the [command line](reference/cli.md), [output formats](reference/outputs.md) and [troubleshooting guide](troubleshooting.md).

</div>
