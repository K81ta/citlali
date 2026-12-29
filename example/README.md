# A directional WGBS practice library

The release includes a small simulation with PCR copies and a known end-repair effect. From the directory containing `example/`, put the CITLALI executable on your path and run both commands.

```sh
citlali prepare example/genome.fa.gz -i meth -o refs/example
citlali run meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz -d directional -o results/example
```

Open `results/example/citlali.html`. CITLALI 0.4 maps 7,995 of 8,000 fragments (5 unmapped) and marks 1,139 duplicates among 7,934 eligible fragments. Look for depressed CpG methylation at the start of R2 and the physical 3′ end of R1. The [tutorial](https://k81ta.github.io/citlali/get-started/) explains the percentages.

## Data provenance

- `genome.fa.gz` contains GRCh38 sequence from UCSC hg38 `chr22:30,000,001-30,100,000`, renamed `chr22_slice`. Coordinates start at 1 within that slice.
- `sample_R1.fastq.gz` and `sample_R2.fastq.gz` contain paired 100-base reads. The simulation targets 70% CpG methylation, 0.5% non-conversion at other cytosines and about 15% PCR copies. End repair fills up to 12 bases with unmethylated sequence.

To regenerate the reads from the source checkout, run `python3 benchmarks/simulate.py example/genome.fa.gz example --example`.
