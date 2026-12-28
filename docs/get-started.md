# Your first WGBS analysis

Run the small example that comes with CITLALI, then repeat the steps with your own library. Each analysis has three steps: prepare a reference, map the reads, and open the report.

## 1. Run the example

[Install CITLALI](install.md) as `citlali`, then go to the directory that holds `example/`: the extracted release archive or the source checkout. The [example](https://github.com/K81ta/citlali/tree/main/example) is a simulated directional WGBS library of 8,000 read pairs from 100 kb of human chromosome 22.

```sh
citlali prepare example/genome.fa.gz -i meth -o refs/example
citlali run meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz -d directional -o results/example
```

Both commands together take a few seconds. Open **`results/example/citlali.html`** in your browser. You should see:

| Result | Value | Meaning |
| --- | --- | --- |
| Mapped | 99.9% | Almost every read pair was placed, because the reads come from this very sequence (only a few low-complexity homopolymer or dinucleotide-repeat pairs stay unplaced). Real libraries map less completely. |
| Duplicates | 14.3% | Pairs that are further copies of a molecule. They do not count again at a CpG. About 15% of the simulated pairs are copies. |
| CpG methylation | 67.9% | Methylated share of the CpG calls. The simulation methylated 70%. |
| CHH methylation | 0.55% | Cytosines outside CpG that stayed unconverted. The simulation left 0.5% unconverted. |
| M-bias, CpG at the first base of R2 | 4% | The simulation fills in unmethylated bases at the fragment ends, as end repair does in the laboratory. This lowers methylation at the first base of R2 well below the overall 67.9%. The bias fades over the first 12 bases of R2. The last 12 bases of R1 before the adapter show it too, because they are the same part of the fragment. |

If your own library shows such a bias, [compare methylation end settings](guide/calibrate.md) to decide how many bases to exclude.

## 2. Run your own library

The steps are the same. From your analysis directory, identify these three files; replace the paths below with yours. You do not need to rename, copy or decompress the original files.

| In the commands below | Supply |
| --- | --- |
| `genome.fa.gz` | The reference FASTA for the assembly and contigs you want to analyse. |
| `sample_R1.fastq.gz` | Original, untrimmed R1 reads for one library. |
| `sample_R2.fastq.gz` | Corresponding R2 reads, in the same pairing order as R1. |

Plain and gzip-compressed inputs are accepted. Confirm the sequenced strand orientation from your library protocol: use `-d directional` for the usual OT/OB directional library; for CTOT/CTOB or both sets of strand orientations, see [library settings](guide/run.md#library-settings). For ordinary, unconverted DNA, use [the DNA workflow](guide/dna.md) instead.

### Prepare your reference once

```sh
citlali prepare genome.fa.gz -i meth -o refs/meth
```

`refs/meth` is the new prepared reference directory. The `-i meth` choice builds the indexes needed for methylation reads. Keep this directory and reuse it for subsequent libraries aligned to the same assembly.

### Map one library

```sh
citlali run meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional \
  --sample sample-A --library library-A -o results/sample
```

Replace `sample-A` with your biological sample name and `library-A` with the sequencing library name. Reuse the same sample name for different libraries from the same specimen, and use different sample names for different specimens. These [labels are optional](reference/bam.md#header) and are preserved by `export`.

Use a new output directory for each sample. CITLALI places the two mates as observations of one fragment, marks PCR duplicates, and counts molecular CpG observations. The unadjusted run above does not prescribe end exclusions. To measure their effects for your own protocol, see [compare methylation end settings](guide/calibrate.md).

### Read FASTQ from a pipe

Use `-` in place of one FASTQ path to read plain or gzip-compressed FASTQ from standard input.
For example, to read R1 from a pipe and R2 from a file:

```sh
cat sample_R1.fastq.gz | citlali run meth -r refs/meth -1 - -2 sample_R2.fastq.gz -d directional \
  --sample sample-A --library library-A -o results/sample
```

Use `-1 -` by itself for single-end input. For paired-end input, pass `-` for at most
one mate and keep the two streams in the same pairing order. On platforms with
named pipes (FIFOs), pass the FIFO paths as you would file paths. Start the mate
producers independently, or have a single producer open R1 first and R2 second
before it starts writing. Keep both streams moving; do not write an entire mate
stream before starting the other. If an upstream producer stalls after a
downstream error, stop the producer so CITLALI can finish shutting down.

For a single stream of alternating R1 and R2 records, replace both mate options
with `--interleaved pairs.fastq.gz` or `--interleaved -` (stdin). This works
with `run dna`, `run meth`, and `calibrate meth`. No layout is inferred;
`-1 -` alone still means single-end. Concatenated gzip members are supported.

In a POSIX shell, if you only have a read-name-collated BAM, use `samtools fastq`
to write complete pairs to one FASTQ. It writes R1 then R2; `-N` adds the mate
suffix, and `-s /dev/null` and `-0 /dev/null` discard singletons and records
without an unambiguous mate flag.

```sh
samtools fastq -N -s /dev/null -0 /dev/null name-collated.bam > pairs.fastq &&
  citlali run meth -r refs/meth --interleaved pairs.fastq -d directional -o results/sample
```

If your BAM is not already grouped by read name, first use
`samtools collate -o name-collated.bam sample.bam`. This cannot recover bases
that were hard-clipped in the BAM; use the original FASTQ when available.

For paired-end PBAT or non-directional libraries aligned with Bismark, use the
original paired FASTQs: [Bismark can swap the SAM R1/R2 flags for CTOT and CTOB pairs](https://github.com/FelixKrueger/Bismark/pull/1031),
so `samtools fastq` can reverse the original mate order.

### Read the result

Open **`results/sample/citlali.html`** in your browser. Check that **Read pairs** is the number of pairs you supplied, then look at the same values as for the example. The two mates of a pair, and PCR copies of it, count as one molecule at a CpG. The report needs no network and can be sent as a single file. [See the report of the example](assets/examples/directional-wgbs.html).

| File in `results/sample/` | What you can do with it |
| --- | --- |
| `alignments.bam` and its `.bai` or `.csi` index | Load the same assembly and open the BAM in a genome browser. Keep its index beside the BAM. Inspect the two mates, alignments and duplicate flags. |
| `methylation.cov.gz` | Open as gzip-compressed tabular text. Each row gives a called CpG cytosine coordinate; the last two columns count methylated and unmethylated **molecules**, not reads. [Coverage columns and coordinates](reference/methylation.md#cpg-coverage) |
| `citlali.json` | Read the same sample metrics programmatically or [compare samples with MultiQC](guide/results.md#compare-samples-in-multiqc). |
| `mapping.citlali-fragments` | Keep this file and the prepared reference to [export other formats](guide/results.md#export) later without reading FASTQ or remapping. |

For your next library on the same assembly, skip preparation: run the mapping command with the new R1, R2, labels, library direction and output path. If the sample has few covered sites, [check the inputs, direction and molecule counts](troubleshooting.md) before interpreting a coverage table.
