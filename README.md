# CITLALI

Map Illumina reads and count methylation from the same DNA fragments. CITLALI takes single-end or paired-end FASTQ files and a reference genome. One run produces a sorted, indexed BAM, molecular CpG coverage and an HTML quality report. When two mates cover the same cytosine, their evidence contributes to a single call.

> [!IMPORTANT]
> **Do not pre-trim (except RRBS MspI).** Start with the original FASTQs. Adapter sequence and mate overlap help CITLALI find the ends of short fragments. For MspI-digested RRBS, use [protocol-specific trimming](docs/guide/map.md#rrbs) first.

## Try a directional WGBS library

[Install CITLALI](docs/install.md) and open a terminal in the extracted release or repository root. The [example](example/README.md) includes the reference and reads.

```sh
citlali prepare example/genome.fa.gz -i meth -o refs/example
citlali run meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz -d directional -o results/example
```

Open `results/example/citlali.html` and [follow the tutorial](docs/get-started.md) to find a simulated end-repair bias. Keep the fragment file to [change counting settings or export more formats](docs/guide/results.md) without mapping again.

## Choose an assay

| Library | Starting point |
| --- | --- |
| Directional WGBS or EM-seq | `run meth -d directional` |
| PBAT with complementary strands | `run meth -d pbat` and [measure primer lengths](docs/guide/read-ends.md) |
| Non-directional PBAT | `run meth -d non-directional` |
| MspI RRBS | Trim for RRBS, select the protocol's direction and review `--no-dedup` |
| Single-end sequencing | Supply only `-1` in either mode |
| Ordinary DNA | Prepare with `-i dna` and use `run dna` for alignments and QC |

[Documentation](https://k81ta.github.io/citlali/) · [Mapping recipes](docs/guide/map.md) · [Methods and limitations](docs/how-it-works.md) · [Benchmarks](benchmarks/README.md) · [Troubleshooting](docs/troubleshooting.md) · [Issues](https://github.com/K81ta/citlali/issues)

CITLALI is distributed under the [MIT license](LICENSE). Release archives include third-party notices in `THIRDPARTY.yml`.
