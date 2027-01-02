"""Adapter comparison on the same reads, without merging or quality trimming."""

import shlex

from simulate import ADAPTERS


def trim(sh, trimmer, reads, out, clips, rrbs, threads):
    """Run in out, keeping both mates only when each retains at least 20 bases.

    Cutadapt supplies the no-adapter control. fastp and AdapterRemoval also
    examine mate overlap. AdapterRemoval applies the fixed cut after alignment.
    Only Trim Galore handles MspI fill-in, including the automatic R2 cut.
    """
    if rrbs and (trimmer != 'trim-galore' or any(clips)):
        raise ValueError('RRBS requires Trim Galore with no extra clips')
    paired = len(reads) == 2
    names = ['reads_val_1.fq.gz', 'reads_val_2.fq.gz'] if paired else ['reads_trimmed.fq.gz']
    a1, a2 = ADAPTERS
    if trimmer == 'trim-galore':
        args = ['trim_galore', '-o', '.', '--basename', 'reads', '--cores', threads, '--length', 20,
                '--quality', 0, '--no_poly_g', '--stringency', 3, '--adapter', a1]
        if paired:
            args += ['--paired', '--adapter2', a2]
        if rrbs:
            args += ['--rrbs']
        for i, clip in enumerate(clips, 1):
            if clip:
                args += [f'--clip_R{i}', clip]
        args += reads
    elif trimmer in ('cutadapt', 'none'):
        args = ['cutadapt', '-j', threads, '-m', 20, '-o', names[0], '-u', clips[0]]
        if paired:
            args += ['-p', names[1], '-U', clips[1]]
        if trimmer == 'cutadapt':
            args += ['-a', a1]
            if paired:
                args += ['-A', a2]
        args += reads
    elif trimmer == 'fastp':
        args = ['fastp', '--thread', threads, '--length_required', 20, '--disable_trim_poly_g',
                '--disable_quality_filtering', '-i', reads[0], '-o', names[0],
                '--adapter_sequence', a1, '--trim_front1', clips[0]]
        if paired:
            args += ['-I', reads[1], '-O', names[1], '--adapter_sequence_r2', a2, '--trim_front2', clips[1]]
    elif trimmer == 'adapterremoval':
        args = ['adapterremoval', '--threads', threads, '--min-length', 20, '--max-ns-fraction', 1,
                '--quality-trimming', 'none', '--pre-trim-polyx', 'off', '--post-trim5p', *clips,
                '--in-file1', reads[0], '--out-file1', names[0], '--adapter1', a1]
        if paired:
            args += ['--in-file2', reads[1], '--out-file2', names[1], '--adapter2', a2]
        else:
            args += ['--min-overlap', 3]
    else:
        raise ValueError(f'Unknown trimmer {trimmer}')
    sh(shlex.join(map(str, args)))
    return [out / name for name in names]
