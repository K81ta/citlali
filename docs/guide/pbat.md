# Map a PBAT library

Use `run meth -d pbat` for a methylation library sequenced in the CTOT/CTOB orientations. Direction describes the strands present in the reads; a kit name alone does not tell you how many bases to exclude at an end.

Use the same [prepared methylation reference](../get-started.md#prepare-your-reference-once) as other methylation libraries on this assembly. Supply the PBAT sample's own R1 and R2:

```sh
citlali run meth -r refs/meth -1 pbat_R1.fastq.gz -2 pbat_R2.fastq.gz -d pbat \
  --sample sample-A --library library-A -o results/pbat
```

Use your own sample and library names, or omit the options if unknown.

Open `results/pbat/citlali.html`. Check **Mapped**, **Duplicates** and the CpG level. A short fragment may be read by both mates, each continuing into an adapter: two reads covering a CpG do not make two molecules. If a fragment maps across a junction, additional mapped pieces appear as supplementary alignments in the BAM. A split fragment can contribute to CpG coverage without forming one contiguous PAT pattern.

If your protocol introduces random-primer sequence or biased observations at an end, [compare trim and ignore](calibrate.md) before specifying lengths. In a short fragment, each mate also reads the primer of the other mate, so [name both ends](run.md#one-fragment-end-in-both-mates). The [fragment-end diagram](run.md#read-ends-and-fragment-intervals) shows why the 3′ end of a read that entered an adapter is measured from the last **template** base, not the end of the FASTQ sequence.
