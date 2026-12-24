# Choose a library orientation and read-end settings

For a single-end library, supply its original FASTQ with `-1` and omit `-2`. The paired-only options `--adapter2` and `--max-mate-gap` do not apply. For a paired-end library, supply the original, untrimmed R1 and R2 FASTQ files, with matching identifiers and in the same order. If a header labels a mate (`/1`, `/2`, or an Illumina read-number comment), it must agree with the record's role. When a producer emits R1 and R2 alternately in a single stream, use `--interleaved FILE` or `--interleaved -` instead of `-1` and `-2`.

## Library settings

| Reads from… | Use | Strand orientations considered |
| --- | --- | --- |
| Ordinary DNA | [`run dna`](dna.md) | No conversion model |
| Directional WGBS or EM-seq with the same conversion readout | [`run meth -d directional`](../get-started.md) | OT and OB |
| A library retaining CTOT/CTOB rather than OT/OB | [`run meth -d pbat`](pbat.md) | CTOT and CTOB |
| A library that retains both sets of orientations | `run meth -d non-directional` | Both sets |

Choose the direction from the strands retained by the library protocol. `-d` selects eligible strand orientations; it does not change which bases represent methylation. CITLALI tests known Illumina adapters by default. To replace those candidates for one mate, give its adapter sequence with `--adapter1` or `--adapter2`; `none` disables adapter matching on that mate. If another program requires the sequencing platform in the BAM header, supply the real technology, for example `--platform ILLUMINA`.

## Read ends and fragment intervals

R1 and R2 start at the two opposite ends of the fragment and read toward each other. The first base (5′ end) of each read is therefore a fragment end. The last base (3′ end) usually is not: the read stops somewhere inside the fragment. Only when the fragment is shorter than the read does it reach the other end, where the other mate starts, and continue into the adapter.

![Two mates overlap inside a longer fragment, whereas a short insert lets R1 continue into an adapter beyond the physical end shared with R2’s 5′ end.](../assets/fragment-ends.svg)

| What to leave out | First bases of each read (5′) | Last bases of each read (3′) |
| --- | --- | --- |
| Alignment **and** methylation counting | `--trim` | `--trim-3p` |
| Methylation counting only; alignment does not change | `--ignore` | `--ignore-3p` |

- Values are bases. Give a single number for single-end input. For paired input, give one number for both mates, or `R1,R2`: `--ignore 0,10` leaves out the first 10 bases of R2. All four are zero by default.
- `ignore` starts after `trim`: `--trim 6 --ignore 4` leaves 6 bases out of alignment and 10 out of methylation counting.
- When a read runs into the adapter, the last bases are counted back from the last base before the adapter.
- An excluded position is excluded for both mates. If the start of R2 is left out and R1 also reads those positions, the R1 bases do not count either. This needs a known fragment length; otherwise only the named read is cut.
- Lengths that overlap are not added. In the read-through diagram, the end of R1 and the start of R2 are the same place, so `--trim-3p 3,0 --ignore 0,5` leaves 3 bases out of alignment and 5, not 8, out of methylation counting.

Bias at the start of R2, common after end repair, is therefore removed with `--ignore 0,N`, not with `--ignore-3p`.

The ordinary BAM preserves the original reads. Bases withheld from placement can still have aligned coordinates inferred from the rest of the fragment. To inspect the calls after end masking, use the [molecular coverage table](../reference/methylation.md), not a pileup of every base in the standard BAM. To compare candidate settings, use [`calibrate meth`](calibrate.md).

#### Single-end MspI RRBS

Use `run meth -d directional --rrbs-end-mask on` for conventional MspI RRBS with end repair and a 3′ adapter detectable in the original single-end reads. When CITLALI finds a unique adapter boundary, it excludes the last two template bases immediately before the adapter from its own methylation calls. Without a detected boundary it does not mask those bases. Reads that end inside a longer fragment, reads that end exactly at the fragment boundary without exposing an adapter, and reads with ambiguous adapter boundaries get no extra mask.

This is opt-in, not library detection. Do not use it for other chemistries or to repeat an RRBS trim that was already performed. It is not available for paired or non-directional reads. For the usual 5′ fill-in bases in directional paired-end R2, use `--ignore 0,2` instead.

The two-base mask does not add to `--trim-3p` and `--ignore-3p`: where the adapter is detected, the longer of their combined exclusion and two bases applies. Placement, duplicate grouping, both BAM projections, and the pre-exclusion M-bias profiles are unchanged. Do not use the BAM alone to reproduce the mask with an external caller. The fragment file stores the choice. `export` uses it by default; `export --rrbs-end-mask on` or `off` overrides it without remapping.

## Command output and exit status

Normal execution leaves stdout empty. Status, warnings and errors go to stderr. When `run`, `export` or `calibrate meth` finishes, it names every file it wrote, the HTML report first. Help and version go to stdout. Exit status 0 is success; 2 indicates command-line usage and 1 indicates an input, runtime, resource or output failure. See [troubleshooting](../troubleshooting.md).
