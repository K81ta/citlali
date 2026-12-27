# Choose a library orientation and read-end settings

For a single-end library, supply its original FASTQ with `-1` and omit `-2`. The paired-only options `--adapter2` and `--max-mate-gap` do not apply. For a paired-end library, supply the original, untrimmed R1 and R2 FASTQ files, with matching identifiers and in the same order. If a header labels a mate (`/1`, `/2`, or an Illumina read-number comment), it must agree with the record's role. When a producer emits R1 and R2 alternately in a single stream, use `--interleaved FILE` or `--interleaved -` instead of `-1` and `-2`.

## Multiple lanes from one library

List the FASTQs in lane order. The first R1 file is paired with the first R2 file, the second with the second, and so on. Each pair of files must contain the same number of reads.

```bash
citlali run meth -r refs/meth -d directional \
  -1 S1_L001_R1.fastq.gz S1_L002_R1.fastq.gz \
  -2 S1_L001_R2.fastq.gz S1_L002_R2.fastq.gz \
  -o results/S1
```

Map all lanes of one library together so coordinate-based duplicate grouping can group PCR copies across lanes. Use separate runs for independently prepared libraries, even from the same sample. For single-end reads, list only the R1 files; for interleaved pairs, list the files after `--interleaved`. Plain and gzip files can be mixed.

## Library settings

| Reads from… | Use | Strand orientations considered |
| --- | --- | --- |
| Ordinary DNA | [`run dna`](dna.md) | No conversion model |
| Directional WGBS or EM-seq with the same conversion readout | [`run meth -d directional`](../get-started.md) | OT and OB |
| A library retaining CTOT/CTOB rather than OT/OB | [`run meth -d pbat`](pbat.md) | CTOT and CTOB |
| A library that retains both sets of orientations | `run meth -d non-directional` | Both sets |

Choose the direction from the strands retained by the library protocol. `-d` selects eligible strand orientations; it does not change which bases represent methylation. CITLALI tests known Illumina adapters by default. To replace those candidates for one mate, use `--adapter1` or `--adapter2` with a sequence of at least six bases (A, C, G or T, case-insensitive). Use `none` to disable adapter matching on that mate. These settings matter mainly for single-end reads and pairs with an unclear overlap. A clear mate overlap can identify the end even with an unknown adapter. If another program requires the sequencing platform in the BAM header, supply the real technology, for example `--platform ILLUMINA`.

### Single-end MspI RRBS

For standard single-end MspI RRBS with adapters still present, run [Trim Galore with `--rrbs`](https://www.trimgalore.com/modes/rrbs/) before mapping. In directional libraries it removes two additional 3′ bases from adapter-trimmed reads so the library's fill-in bases are not counted as methylation evidence. Follow the library protocol for other orientations or kits. Pass the processed FASTQ to `run meth -1` with `--no-dedup`. Single-end duplicate marking uses the 5′ end, orientation and conversion strand, and the fragment length if the read runs into its adapter. Trimmed reads no longer show that length, so independent molecules starting at the same restriction site can be collapsed, even if they have different lengths. Disabling duplicate marking keeps these molecules separate, but also retains true PCR copies.

## Read ends and fragment intervals

Reads with no bases (for example, after adapter trimming) are kept as unmapped; a nonempty mate can still map.

R1 and R2 start at the two opposite ends of the fragment and read toward each other. The first base (5′ end) of each read is therefore a fragment end. The last base (3′ end) usually is not: the read stops somewhere inside the fragment. Only when the fragment is shorter than the read does it reach the other end, where the other mate starts, and continue into the adapter.

![Two mates overlap inside a longer fragment, whereas a short insert lets R1 continue into an adapter beyond the physical end shared with R2’s 5′ end.](../assets/fragment-ends.svg)

| What to leave out | First bases of each read (5′) | Last bases of each read (3′) |
| --- | --- | --- |
| Alignment **and** methylation counting | `--trim` | `--trim-3p` |
| Methylation counting only; alignment does not change | `--ignore` | `--ignore-3p` |

- Values are bases. Give a single number for single-end input. For paired input, give one number for both mates, or `R1,R2`: `--ignore 0,10` leaves out the first 10 bases of R2. All four are zero by default.
- `ignore` starts after `trim`: `--trim 6 --ignore 4` leaves 6 bases out of alignment and 10 out of methylation counting.
- When a read runs into the adapter, the last bases are counted back from the last base before the adapter.
- Each length leaves out bases of the named read only. If the other mate covers the same place, its base still counts, once.

### Where 3′ lengths start

`--end-3p` applies to both `--trim-3p` and `--ignore-3p`.

| Value | Bases left out | Use |
| --- | --- | --- |
| `read` (default) | The last bases of every read | The safe choice. It also covers adapters too short to recognize and FASTQ files that were trimmed before |
| `fragment` | Bases near the end of the fragment, where that end is known | Keeps the ends of reads that stop inside the fragment |

With `fragment`, a length of 10 removes 7 bases from a read that stops 3 bases before the fragment end. The end is known if the mates overlap or the read runs into a recognized adapter. A read whose fragment end is unknown is not cut.

### One fragment end in both mates

In a short fragment, the end of R1 is the same place as the start of R2. `--ignore 0,10` leaves out the first 10 bases of R2 but keeps the bases that R1 reads there. That is right if only the R2 read is biased. If the molecule itself is biased, for example by end repair or random priming, the R1 bases are biased too. Then name both ends:

| Leave out | Options |
| --- | --- |
| The start of R2, and R1 at the same place | `--ignore 0,10 --ignore-3p 10,0 --end-3p fragment` |
| The start of R1, and R2 at the same place | `--ignore 10,0 --ignore-3p 0,10 --end-3p fragment` |
| Both fragment ends, in both mates | `--ignore 10 --ignore-3p 10 --end-3p fragment` |

The same holds for `--trim` and `--trim-3p`.

The ordinary BAM preserves the original reads. Bases withheld from placement can still have aligned coordinates inferred from the rest of the fragment. To inspect the calls after end masking, use the [molecular coverage table](../reference/methylation.md), not a pileup of every base in the standard BAM. To compare candidate settings, use [`calibrate meth`](calibrate.md).

## Command output and exit status

Normal execution leaves stdout empty. Status, warnings and errors go to stderr. When `run`, `export` or `calibrate meth` finishes, it names every file it wrote, the HTML report first. Help and version go to stdout. Exit status 0 is success; 2 indicates command-line usage and 1 indicates an input, runtime, resource or output failure. See [troubleshooting](../troubleshooting.md).
