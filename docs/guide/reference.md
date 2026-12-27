# Reference Preparation

`citlali prepare` builds the reference directory that `run` and `export` read. It holds the sequence and the search indexes for DNA, methylation or both. Prepare it once for each assembly.

## Prepare a reference

| Command | Contents |
| --- | --- |
| `citlali prepare reference.fa.gz -o ref/reference` | Sequence and the DNA, C2T and G2A indexes, for both workflows |
| `citlali prepare reference.fa.gz -o ref/reference --indexes dna` | Sequence and the DNA index |
| `citlali prepare reference.fa.gz -o ref/reference --indexes meth` | Sequence and the C2T and G2A indexes |

The output path must be new or an existing empty directory. Non-empty directories and existing files are refused, so a completed reference is never replaced.

If mapping reports an incompatible search index, run `citlali prepare` with the original FASTA and a new output path. Pass the new directory to `citlali run` with `-r`. See [compatibility](../reference/compatibility.md).

## FASTA requirements

- Plain or gzip-compressed FASTA is accepted. CITLALI detects compression from file content.
- Start each header with `>` at the beginning of a line. Use LF or CRLF line endings. The final sequence can end without a newline.
- Contig identifiers must be non-empty, unique, and valid SAM reference names.
- Uppercase and lowercase IUPAC bases are equivalent. Soft masking does not change the reference ID, indexes, or results.
- Unsupported sequence bytes stop preparation.

## Resources

| Option | Controls |
| --- | --- |
| `--mem SIZE` | Memory budget. Without it, the [automatic budget](results.md#memory-budget) is used. |
| `--threads N` | Maximum number of CPU threads |

CITLALI builds as many of the selected indexes at the same time as the budget holds. If one index alone does not fit, preparation reports the memory needed. Memory and threads do not change the result.

If preparation fails, run it again from the FASTA. See [temporary storage](results.md#temporary-storage-and-publication) and the [reference format](../reference/reference-artifact.md).
