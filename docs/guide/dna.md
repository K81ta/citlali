# Map ordinary DNA

Use `run dna` for reads that do not encode methylation by conversion. It writes a standard coordinate-sorted BAM for downstream tools; it does not perform assay-specific peak calling.

With your reference FASTA and untrimmed paired FASTQs:

```sh
citlali prepare genome.fa.gz -i dna -o refs/dna
citlali run dna -r refs/dna -1 dna_R1.fastq.gz -2 dna_R2.fastq.gz \
  --sample sample-A --library library-A -o results/dna
```

Use your own sample and library names, or omit the options if unknown. For single-end DNA, pass only the R1 FASTQ and omit `-2`.

Open `results/dna/citlali.html` to see mapped fragments; open `alignments.bam` with its index to inspect mate alignments and duplicate flags. DNA mode does not write a methylation table. A BAM from a DNA assay such as CUT&Tag can be passed to the appropriate downstream software.

If you have already prepared the DNA index for this assembly, skip the first command. To use one prepared reference for DNA and methylation libraries, [prepare both sets of indexes](reference.md#prepare-a-reference) rather than reusing a methylation-only index.

[Choose outputs or export again](results.md) · [BAM conventions](../reference/bam.md)
