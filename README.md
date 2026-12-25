# CITLALI

CITLALI maps untrimmed single-end and paired-end DNA and methylation reads to a linear reference. With paired input, it places R1 and R2 as observations of one fragment, so overlapping mates and PCR copies need not count as separate molecules at a CpG.

CITLALI is under active development.

**[Run your first directional WGBS sample](docs/get-started.md)**. The small dataset in [`example/`](example/README.md) comes with every release: prepare its reference, map its reads and open the report in a few seconds, then do the same with your own data. No Rust, Python, or external aligner is needed to run the executable. See [installation](docs/install.md) for native archives and source builds.

| I have… | What to do |
| --- | --- |
| Paired WGBS or EM-seq reads | Choose the [library orientation](docs/guide/run.md#library-settings) and obtain an indexed BAM and molecular CpG coverage. |
| A PBAT library or ordinary DNA reads | Follow the [PBAT workflow](docs/guide/pbat.md) or the [DNA workflow](docs/guide/dna.md). |
| Uncertain read-end settings | [Compare trim and ignore](docs/guide/calibrate.md) on a FASTQ prefix before mapping the full library. |
| A completed run | [Export other outputs](docs/guide/results.md#export) without remapping the FASTQs. |

[Documentation](docs/index.md) · [Known limitations](docs/reference/limitations.md) · [Benchmarks](docs/reference/benchmarks.md) · [Troubleshooting](docs/troubleshooting.md) · [Build from source](docs/install.md#build-from-source) · [Issues](https://github.com/K81ta/citlali/issues)

CITLALI is distributed under the [MIT License](LICENSE). Release archives also include the [bundled third-party notices](licenses/).
