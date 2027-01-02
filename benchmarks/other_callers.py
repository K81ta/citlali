"""Native CpG pipelines with separate Pixi environments."""

from shlex import quote


def run(sh, tool, fasta, reads, out, direction, threads, dedup):
    """Keep the pre-deduplication BAM and strand-specific counts for scoring."""
    ref = quote(str(fasta))
    r1 = quote(str(reads[0]))
    r2 = quote(str(reads[1])) if len(reads) == 2 else None
    mapped = out / 'mapped.bam'

    if tool == 'bsbolt':
        mate = f'-F2 {r2}' if r2 else ''
        mode = '' if direction == 'directional' else '-UN'
        sh(f'bsbolt Index -G {ref} -DB db')
        sh(f'bsbolt Align -DB db -F1 {r1} {mate} {mode} -t {threads} -O mapped')
        if dedup and r2:
            sh('samtools fixmate -p -m mapped.bam - | samtools sort | samtools markdup --barcode-tag XG - calls.bam')
        else:
            sh('samtools sort -o calls.bam mapped.bam')
        sh('samtools index calls.bam')
        # CallMethylation excludes marked duplicates and resolves overlapping mates.
        sh(f'bsbolt CallMethylation -I calls.bam -DB db -O calls -CG -min 1 -t {threads}')
        return mapped, out / 'calls.CGmap.gz', 'cgmap'

    if tool == 'bsmap':
        # BSMAP 2.90 copies its command line into a short fixed-size buffer.
        sh(f'ln -s {ref} genome.fa && ln -s {r1} R1.fq.gz')
        if r2:
            sh(f'ln -s {r2} R2.fq.gz')
        mate = '-b R2.fq.gz' if r2 else ''
        mode = 0 if direction == 'directional' else 1
        sh(f'bsmap -d genome.fa -a R1.fq.gz {mate} -p {threads} -n {mode} -S 37 | samtools view -b -o mapped.bam -')
        # methratio.py invokes the old "samtools view -X" via an unquoted shell path.
        sh('ln -s "$(dirname "$(command -v bsmap)")" legacy')
        remove = '-r' if dedup else ''
        sh(f'methratio.py -s legacy -d genome.fa -x CG {remove} -o calls.tsv mapped.bam')
        return mapped, out / 'calls.tsv', 'methratio'

    if tool == 'gembs':
        # The standalone GEM utilities on PATH differ from gemBS's bundled versions.
        sh('bin=$(dirname "$(command -v gemBS)")\n'
           '''site=$("$bin/python" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')\n'''
           'ln -s "$site/gemBS/gemBSbinaries" gem')
        sh(f'samtools faidx {ref}')
        sh(f'gem/gem-indexer -i {ref} -o genome -b -t {threads}')
        inputs = f'-p --i1 {r1} --i2 {r2}' if r2 else f'-i {r1}'
        mode = {'directional': 'inferred-C2T-G2A' if r2 else 'C2T',
                'pbat': 'inferred-G2A-C2T' if r2 else 'G2A', 'non-directional': 'non-stranded'}[direction]
        sh(f'gem/gem-mapper -I genome.gem {inputs} --bisulfite-conversion {mode} -t {threads} '
           r"-r '@RG\tID:reads\tSM:reads' | samtools sort --write-index -o mapped.bam -")
        keep = '' if dedup else '--keep-duplicates'
        sh(f'gem/bs_call -r {ref} -n reads -t {threads} {keep} -O b -o calls.bcf mapped.bam')
        sh('bcftools index calls.bcf')
        # Measure observed counts even at low depth, without a genotype confidence cut.
        sh('gem/mextr -T 0 -m strand-specific -o calls.tsv calls.bcf')
        return mapped, out / 'calls.tsv', 'mextr'

    raise ValueError(f'Unknown caller {tool}')
