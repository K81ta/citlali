# Choose a library orientation and read-end settings

Supply the original, untrimmed R1 and R2 FASTQ files from one library, with matching identifiers and in the same order. If a header labels a mate (`/1`, `/2`, or an Illumina read-number comment), it must agree with the file's role.

## Library settings

| Reads from… | Use | Strand orientations considered |
| --- | --- | --- |
| Ordinary paired-end DNA | [`run dna`](dna.md) | No conversion model |
| Directional WGBS or EM-seq with the same conversion readout | [`run meth -d directional`](../get-started.md) | OT and OB |
| A library retaining CTOT/CTOB rather than OT/OB | [`run meth -d pbat`](pbat.md) | CTOT and CTOB |
| A library that retains both sets of orientations | `run meth -d non-directional` | Both sets |

Choose the direction from the strands retained by the library protocol. `-d` selects eligible strand orientations; it does not change which bases represent methylation. CITLALI tests known Illumina adapters by default. To replace those candidates for one mate, give its adapter sequence with `--adapter1` or `--adapter2`; `none` disables adapter matching on that mate. If another program requires the sequencing platform in the BAM header, supply the real technology, for example `--platform ILLUMINA`.

## Read ends and fragment intervals

A sequencing cycle is a position in a **read**. When a read ends inside a longer fragment, its ordinary 3′ end is not the fragment end. When it reads into an adapter, its template 3′ end is the last base before the adapter, not the last sequencing cycle. An end exclusion identifies a stretch of the **original fragment**. R1 and R2 name the viewpoint; they do not provide independent copies that can undo an exclusion. The arrows below show the direction of sequencing, not the strand of a methylation call.

![Two mates overlap inside a longer fragment, whereas a short insert lets R1 continue into an adapter beyond the physical end shared with R2’s 5′ end.](../assets/fragment-ends.svg)

| What to exclude | Count from the 5′ template end | Count from the 3′ template end |
| --- | --- | --- |
| From placement **and** methylation evidence | `--trim` | `--trim-3p` |
| From methylation only; placement stays fixed | `--ignore` | `--ignore-3p` |

Values are base pairs: use one number for both mates, or `R1,R2`, e.g. `0,5`. With no exclusions all four lengths are zero. At a single end, ignore starts after trim: `--trim 6 --ignore 4` withholds 6 bp from placement and 10 bp from quantification. Across ends, intervals are combined by **union**. In the read-through diagram, `--trim-3p 3,0 --ignore 0,5` removes the last 3 bp of the fragment from placement and the last **5**, not 8, from quantification. Both mates' observations of those positions follow the same rule. If geometry is unresolved, known local exclusions still apply; the program does not guess a corresponding position in the opposite mate.

The ordinary BAM preserves the original reads. Bases withheld from placement can still have aligned coordinates inferred from the rest of the fragment. To inspect the calls after end masking, use the [molecular coverage table](../reference/methylation.md), not a pileup of every base in the standard BAM. To compare candidate settings, use [`calibrate meth`](calibrate.md).

## How CITLALI places a fragment

For the physical interpretation of mate overlap, separated reads, split placement and confidence, see [fragment placement](../reference/placement.md). The [output guide](results.md) explains why fragment counts, BAM records and molecular calls differ.

## Command output and exit status

Normal execution leaves stdout empty. Status, warnings and errors go to stderr. When `run`, `export` or `calibrate meth` finishes, it names every file it wrote, the HTML report first. Help and version go to stdout. Exit status 0 is success; 2 indicates command-line usage and 1 indicates an input, runtime, resource or output failure. See [troubleshooting](../troubleshooting.md).
