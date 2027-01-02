"""Comparator pipelines that share an alignment or methylation backend."""

from shlex import join, quote


def run(sh, tool, fasta, reads, out, direction, threads, dedup):
    """Run in a fresh tool directory. Keep the original BAM for placement scoring."""
    ref = quote(str(fasta))
    paths = join(map(str, reads))
    paired = len(reads) == 2
    mates = f'-1 {quote(str(reads[0]))} -2 {quote(str(reads[1]))}' if paired else f'-U {paths}'
    mapped = out / 'mapped.bam'

    if tool == 'abismal':
        mode = {'directional': '', 'pbat': '-P' if paired else '-A', 'non-directional': '-R'}[direction]
        sh(f'abismal idx -t {threads} {ref} genome.idx')
        sh(f'abismal map -t {threads} -B -i genome.idx {mode} -o mapped.bam {paths}')
        # DNMTools combines the overlapping mates of a pair before counting.
        single = '' if paired else '-single-end'
        sh(f'dnmtools format -t {threads} -f abismal {single} -B mapped.bam formatted.bam')
        sh(f'samtools sort -@ {threads} -o sorted.bam formatted.bam')
        if dedup:
            sh(f'dnmtools uniq -s 408 -t {threads} -B sorted.bam dedup.bam')
        source = 'dedup.bam' if dedup else 'sorted.bam'
        sh(f'dnmtools counts -t {threads} -c {ref} -n -r -o counts.tsv {source}')
        return mapped, out / 'counts.tsv', 'dnmtools'

    if tool == 'bwa-meth':
        # bwameth.py interpolates filenames into its own shell pipeline.
        sh(f'ln -s {ref} bwameth.fa')
        for i, read in enumerate(reads, 1):
            sh(f'ln -s {quote(str(read))} bwameth{i}.fq.gz')
        sh('bwameth.py index bwameth.fa')
        paths = 'bwameth1.fq.gz bwameth2.fq.gz' if paired else 'bwameth1.fq.gz'
        align = f'bwameth.py --reference bwameth.fa -t {threads} {paths}'
    elif tool in ('minibwa', 'minibwa-dna'):
        mode = '--meth' if tool == 'minibwa' else ''
        sh(f'minibwa index {mode} -t {threads} {ref}')
        align = f'minibwa map {mode} -t {threads} {ref} {paths}'
    elif tool == 'hisat-3n':
        sh(f'hisat-3n-build --base-change C,T -p {threads} {ref} genome')
        mode = {'directional': '--directional-mapping', 'pbat': '--directional-mapping-reverse',
                'non-directional': ''}[direction]
        align = f'hisat-3n --base-change C,T --no-spliced-alignment {mode} -p {threads} -x genome {mates}'
    elif tool == 'bwa-mem2':
        sh(f'bwa-mem2 index {ref}')
        align = f'bwa-mem2 mem -t {threads} {ref} {paths}'
    elif tool == 'bowtie2':
        sh(f'bowtie2-build --threads {threads} {ref} genome')
        align = f'bowtie2 -p {threads} -x genome {mates}'
    else:
        raise ValueError(f'Unknown aligner {tool}')

    sh(f'{align} | samtools view -b -o mapped.bam -')
    if tool not in ('bwa-meth', 'minibwa'):
        return mapped, None, None

    sh(f'samtools faidx {ref}')
    if paired and dedup:
        collate = 'samtools collate -Ou mapped.bam'
        if tool == 'minibwa':
            # After orienting the input, the reverse and second-mate bits
            # identify the original converted strand for a directional pair.
            collate = r"""samtools view -h mapped.bam | awk 'BEGIN {FS=OFS="\t"}
                /^@/ {print; next}
                {print $0, "ZS:Z:" ((int($2/16) + int($2/128)) % 2 ? "r" : "f")}' | samtools collate -Ou -"""
        sh(f'{collate} | samtools fixmate -mu - - | samtools sort -@ {threads} -o sorted.bam -')
    else:
        sh(f'samtools sort -@ {threads} -o sorted.bam mapped.bam')
    if dedup:
        strand = 'YD' if tool == 'bwa-meth' else 'ZS'
        sh(f'samtools markdup -r --barcode-tag {strand} sorted.bam dedup.bam')
    source = 'dedup.bam' if dedup else 'sorted.bam'
    sh(f'samtools index {source}')
    sh(f'MethylDackel extract -@ {threads} -o calls {ref} {source}')
    return mapped, out / 'calls_CpG.bedGraph', 'bedgraph'
