# Map your library

Start with the library preparation record. The chemistry determines whether you need `meth` or `dna`. For converted DNA, the strands from which R1 was sequenced determine the direction setting. Paired-end and single-end libraries use the same reference.

!!! important "Keep the raw reads"
    Supply untrimmed FASTQs so CITLALI can recognize adapter read-through and measure insert length. The [MspI RRBS exception](#rrbs) requires special treatment of the bases introduced at restriction sites.

## Prepare the reference once

Choose the assembly and contig set used by your annotations. Keep the original FASTA and record its checksum. A reference with the same assembly name can have different decoys, alternate sequences or chromosome names.

```sh
citlali prepare genome.fa.gz -i meth -o refs/genome
```

CITLALI accepts plain or gzip-compressed FASTA. The output is a directory. Pass the whole directory to `-r`. Use `-i dna` for ordinary DNA alone, or omit `-i` to prepare both modes together. Reuse the result across samples, including samples with different read lengths and orientations.

### Include controls before indexing

If you added unmethylated lambda DNA or methylated pUC19 to the library, include the matching sequences as separate contigs. Otherwise the report cannot give you their individual counts. Use the actual constructs from your experiment and confirm their expected methylation states.

For example, starting with three plain FASTA files that each end in a newline, assemble a combined file and check its names. The last command prints any repeated identifiers.

```sh
cat genome.fa lambda.fa pUC19.fa > with-controls.fa
awk '/^>/{print substr($1,2)}' with-controls.fa | sort | uniq -d
```

Resolve duplicate names and check for duplicate sequence under different names. Some GRCh38 analysis sets already include `chrEBV`. Check before appending an EBV sequence from a control bundle. Two copies can make an otherwise unique fragment ambiguous.

```sh
citlali prepare with-controls.fa -i meth -o refs/with-controls
```

Use `-r refs/with-controls` throughout the following recipes if you prepared that reference. Keep the same contig order across samples, especially when comparing CpG patterns.

## Directional WGBS and EM-seq

Use this recipe when R1 reads the original top or bottom strand (OT or OB). Supply the mates in sequencing order. Give each library its own output directory and labels.

```sh
citlali run meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d directional --sample donor1 --library libA -o results/libA
```

The default outputs include an indexed BAM and strand-specific CpG coverage. Review the [M-bias profiles](read-ends.md) before choosing an exclusion for end repair. When a base still aligns reliably, you can exclude its methylation evidence later.

### Optional molecule filtering

By default CITLALI reports CH and CpY retention and keeps every selected representative. Review [retention and controls](results.md#interpret-molecule-retention) before enabling a filter. For a library where the default CH rule is appropriate, use the following command.

```sh
citlali run meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d directional --filter-non-conversion -o results/libA-filtered
```

This excludes a molecule from methylation counts when it has at least five retained CH calls and at least 50% CH retention. Include at least one methylation product if you set `--emit`. You may include BAM alongside it.

### Combining lanes

List all lanes of the same library together so that duplicate marking spans lanes. Keep the order identical after `-1` and `-2`. Process independently prepared libraries separately, even if they share a donor.

```sh
citlali run meth -r refs/genome -d directional \
  -1 L1_R1.fq.gz L2_R1.fq.gz -2 L1_R2.fq.gz L2_R2.fq.gz \
  -o results/both-lanes
```

For alternating R1 and R2 records, replace both input options with `--interleaved pairs.fq.gz`. Plain FASTQ and gzip are supported. Use `-` for one input stream.

## PBAT

Post-bisulfite adaptor tagging (PBAT) can leave random-primer sequence at the beginning of each mate. Use `-d pbat` when R1 comes from complementary strands (CTOT or CTOB). Check whether the protocol includes further amplification that changes this expectation.

Measure the affected 5′ lengths separately with [calibration](read-ends.md#calibrate-a-pbat-library). Call the R1 length **A** and the R2 length **B**. If only the read starts are affected, use the original FASTQs with `--trim A,B`. CITLALI can use the original ends to infer fragment length before excluding the primer bases from alignment and counting. Cutting both starts off the FASTQs in advance can make the mates appear to extend beyond the opposite ends of a short insert.

If the library also contains copied primer sequence, R1 can read the primer associated with R2 at the far end, and vice versa. When this effect is visible at the physical ends, use `--trim A,B --trim-3p B,A --end-3p fragment`.

Set the shell variables `A` and `B` to your measured integer lengths before running this command.

```sh
citlali run meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d pbat --trim "${A},${B}" --trim-3p "${B},${A}" \
  --end-3p fragment -o results/pbat
```

Mouse PBAT studies illustrate why one preset would be misleading. Some libraries needed `10,10` at the starts, while others needed a non-directional search. Primer length and strand choice answer separate questions. Inspect both even if a published protocol uses the same kit.

## Non-directional PBAT and mixed strands

If R1 can come from original and complementary strands, allow both. This initial run keeps the read ends unchanged so you can inspect the library.

```sh
citlali run meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d non-directional -o results/mixed
```

For a mixed PBAT library, repeat calibration with this direction and apply the measured primer settings to the final run. When construction is uncertain, compare orientations on the same subset. Check the classified strands, confident placements and control methylation together. More mapped fragments alone give little information about which orientation is correct.

## RRBS

For MspI-digested reduced representation bisulfite sequencing, **pre-trim with an RRBS-aware tool** using the protocol's adapter and fill-in rules. The artificial bases near a restriction end can look like genomic sequence. A fixed cut on every read can also remove genuine CpGs. Check which ends your preprocessing already handled to avoid trimming twice.

Many independent restriction fragments share endpoints. Coordinate grouping can collapse them, so consider `--no-dedup` when the protocol fixes fragment boundaries. This leaves actual PCR copies in the counts too. Document the choice. For a directional paired library after RRBS processing, use the following starting point.

```sh
citlali run meth -r refs/genome -1 rrbs_R1.fq.gz -2 rrbs_R2.fq.gz \
  -d directional --no-dedup -o results/rrbs
```

On two-color NextSeq or NovaSeq runs, inspect terminal poly-G stretches and base quality. Signal loss can appear as a string of G calls, especially in R2. Check the frequency of these tails and the fraction of confident placements before attributing poor mapping to the library orientation. Adapter detection alone does not identify every such tail.

## Paired reads with long inserts

For both `run meth` and `run dna`, `--max-mate-gap` limits the unsequenced reference interval between the aligned inner ends of mates placed together. The default is 1,000 bases. For example, two 150-base alignments spanning 1,200 bases leave a gap of 900 bases.

Choose the limit from the expected insert sizes. Increasing it widens the search for a partner and can also lower the penalty for placing the ends at separate genomic origins. Such placements can span more than the specified gap. Keep this setting consistent when comparing libraries with the same preparation.

## Single-end reads

Omit `-2` and use one length per end option. Keep the direction appropriate for the sequenced strand.

```sh
citlali run meth -r refs/genome -1 reads.fq.gz -d directional -o results/single
```

Without a mate, there is less evidence for the opposite physical end. A read that stops inside the insert cannot establish its full length by itself. Check how many lengths are resolved before interpreting the length distribution.

## Ordinary DNA

Use this workflow for unconverted genomic DNA, including ordinary cell-free DNA. **Bisulfite-treated or EM-seq cfDNA uses `run meth`** with the library's direction. The source of the DNA alone does not determine the mapping mode.

```sh
citlali prepare genome.fa.gz -i dna -o refs/dna
citlali run dna -r refs/dna -1 R1.fastq.gz -2 R2.fastq.gz -o results/dna
```

Ordinary DNA produces alignments, duplicate flags and QC without methylation calls.
