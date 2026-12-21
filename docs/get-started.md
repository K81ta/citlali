# Your first WGBS analysis

Start with your reference assembly and paired FASTQs from one methylation library. You will prepare a reference, map the reads, and inspect both the alignments and the molecular CpG counts. The example command assumes a **directional** library.

## Before you start

[Make the executable available](install.md) as `citlali`. From your analysis directory, identify these three files; replace the paths below with yours. You do not need to rename, copy or decompress the original files.

| In the commands below | Supply |
| --- | --- |
| `genome.fa.gz` | The reference FASTA for the assembly and contigs you want to analyse. |
| `sample_R1.fastq.gz` | Original, untrimmed R1 reads for one library. |
| `sample_R2.fastq.gz` | Corresponding R2 reads, in the same pairing order as R1. |

Plain and gzip-compressed inputs are accepted. Confirm the sequenced strand orientation from your library protocol: use `-d directional` for the usual OT/OB directional library; for CTOT/CTOB or both sets of strand orientations, see [library settings](guide/run.md#library-settings). For ordinary, unconverted DNA, use [the DNA workflow](guide/dna.md) instead.

## 1. Prepare your reference once

```sh
citlali prepare genome.fa.gz -i meth -o refs/meth
```

`refs/meth` is the new prepared reference directory. The `-i meth` choice builds the indexes needed for methylation reads. Keep this directory and reuse it for subsequent libraries aligned to the same assembly.

## 2. Map one library

```sh
citlali run meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional -o results/sample
```

Use a new output directory for each sample. CITLALI places the two mates as observations of one fragment, marks PCR duplicates, and counts molecular CpG observations. The unadjusted run above does not prescribe end exclusions. To measure their effects for your own protocol, see [compare methylation end settings](guide/calibrate.md).

## 3. Read the result

Open **`results/sample/citlali.html`** directly in your browser; it is self-contained. Check **Mapping → Fragments** against the number of FASTQ pairs supplied, then inspect **Mapped**, **Molecule grouping**, and **Methylation processing → Coverage sites**. They count different things: an overlapping mate or PCR duplicate is not an additional independent molecule at a CpG. [See an example HTML report](assets/examples/directional-wgbs.html) without downloading or running a dataset. In a source-file browser, download the HTML and open it locally.

| File in `results/sample/` | What you can do with it |
| --- | --- |
| `alignments.bam` and its `.bai` or `.csi` index | Load the same assembly and open the BAM in a genome browser. Keep its index beside the BAM. Inspect the two mates, alignments and duplicate flags. |
| `methylation.cov.gz` | Open as gzip-compressed tabular text. Each row gives a called CpG cytosine coordinate; the last two columns count methylated and unmethylated **molecules**, not reads. [Coverage columns and coordinates](reference/methylation.md#six-column-layout) |
| `citlali.json` | Read the same sample metrics programmatically or [compare samples with MultiQC](guide/results.md#compare-samples-in-multiqc). |
| `mapping.citlali-fragments` | Keep this file and the prepared reference to [export other formats](guide/results.md#export) later without reading FASTQ or remapping. |

For your next library on the same assembly, skip preparation: run step 2 with the new R1, R2, library direction and output path. If the sample has few covered sites, [check the inputs, direction and molecule counts](troubleshooting.md) before interpreting a coverage table.
