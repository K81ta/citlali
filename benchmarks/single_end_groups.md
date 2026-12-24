# Does a measured insert length identify a single-end molecule?
[single_end_groups.py](single_end_groups.py) compares the normal coordinate
key with a trial that adds the measured adapter boundary. Both use the
existing representative ranking (sum of template base qualities, then input
order), junctions and CpG/PAT callers.

To reproduce on commit `ccafc41`, build the ordinary binary and a second
binary from a separate checkout. In the latter, replace the call to
`key.encode_for_grouping()` in `MoleculeConsumer::push` with:

```rust
let (mut encoded, junction_cuts) = key.encode_for_grouping();
if record.r2.is_none() {
    let length = record.physical.fragment_length
        .filter(|_| record.physical.adapter_read_through);
    encoded.extend_from_slice(&length.unwrap_or(0).to_be_bytes());
}
```

Zero denotes no measured end; it is not a projected coordinate. All unknowns
at the same key stay together, separate from every known length. No key
in this comparison uses the length of an untrimmed read. With `samtools` on
`PATH`, run:

```sh
python3 benchmarks/single_end_groups.py /path/to/citlali /path/to/trial results/se-groups
```

The control runs one representative per true family with `--no-dedup`.
Molecular CpG counts are matched by site and state; PAT counts are matched
by chromosome, first CpG and pattern. This isolates grouping from placement
and calling. It is not an independent assessment of the mapper or a
measurement of how common these cases are in a library.

The panel contains 25 reads from 19 known molecules at 10 distinct 5′ ends;
21 reads reach a detectable adapter. Comparing all 20 same-locus read pairs
individually gives 14 pairs of different molecules and six pairs of genuine
copies. In the full panel, the control yields 144 CpG calls and 17 PAT counts.

| Rule | Different-molecule pairs merged / 14 | Copy pairs split / 6 | True families without a representative / 19 | True families with extra representatives / 19 | CpG missing / extra | PAT missing / extra |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5′ coordinate | 14 | 0 | 9 | 0 | 66 / 0 | 8 / 0 |
| 5′ coordinate + adapter length | 3 | 2 | 2 | 2 | 16 / 6 | 2 / 2 |

Length separates the forward, reverse and split placements that differ at
the far end. It also separates molecules with a near-terminal insertion or
deletion but the same reference span, and one with two unaligned bases at
the reference boundary. Yet two copies of E split when only one read reaches
the adapter. Two copies of N *both* reach it, but a sequencing insertion
shifts its observed offset by one base. G/H have the same known length;
M/Q have no measured length. Neither pair can be separated by this key.
Direct runs and replay of the same baseline archive produced identical BAM
records, coverage and PAT for each rule.

**Retain the single-end default.** The trial recovers real collisions in this
constructed panel, but its total of 19 representatives hides two missing
families and two spurious splits. Falling back to the old key only for groups
with unknown lengths would not fix N. Before adopting length-based grouping,
measure that tradeoff on independent single-end molecules whose identities
are known without using their coordinates or lengths.
