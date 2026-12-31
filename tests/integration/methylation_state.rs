//! Conversion alone must not decide which molecules contribute methylation calls.
use crate::support::{cli, cli_workflow as workflow, sequence};
use std::{fs, io::Read, path::Path, process::Command};

fn run(root: &Path, args: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_citlali"))
        .current_dir(root)
        .args(args)
        .args(["-t", "1", "-m", "512MiB"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn bases(seed: u32, n: usize) -> Vec<u8> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            b"ACGT"[(x >> 30) as usize]
        })
        .collect()
}

/// Bisulfite-convert the top strand and keep its CpGs if methylated.
fn convert(top: &[u8], methylated: bool) -> Vec<u8> {
    (0..top.len())
        .map(|i| match top[i] {
            b'C' if methylated && top.get(i + 1) == Some(&b'G') => b'C',
            b'C' => b'T',
            base => base,
        })
        .collect()
}

fn prepare_reference(root: &Path, contigs: &[(&str, &[u8])]) {
    let fasta: String = contigs
        .iter()
        .map(|(name, s)| format!(">{name}\n{}\n", std::str::from_utf8(s).unwrap()))
        .collect();
    fs::write(root.join("ref.fa"), fasta).unwrap();
    cli::prepare(&root.join("ref.fa"), &root.join("ref"));
}

type Site = (String, usize, u64, u64);

/// Sites counted for one read as (contig, position, methylated, unmethylated).
fn coverage(contigs: &[(&str, &[u8])], read: &[u8]) -> Vec<Site> {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    run_single(root, contigs, read);
    read_coverage(root)
}

fn run_single(root: &Path, contigs: &[(&str, &[u8])], read: &[u8]) {
    let text = |s: &[u8]| String::from_utf8(s.to_vec()).unwrap();
    prepare_reference(root, contigs);
    fs::write(
        root.join("r.fq"),
        format!("@r\n{}\n+\n{}\n", text(read), "I".repeat(read.len())),
    )
    .unwrap();
    run(
        root,
        &[
            "run",
            "meth",
            "-r",
            "ref",
            "-1",
            "r.fq",
            "-o",
            "out",
            "-e",
            "bam,coverage",
            "-d",
            "directional",
        ],
    );
}

fn read_coverage(root: &Path) -> Vec<Site> {
    let mut coverage = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(root.join("out/methylation.cov.gz")).unwrap())
        .read_to_string(&mut coverage)
        .unwrap();
    coverage
        .lines()
        .map(|line| {
            let cols: Vec<_> = line.split('\t').collect();
            let number = |i: usize| cols[i].parse::<u64>().unwrap();
            (
                cols[0].to_owned(),
                number(1) as usize - 1,
                number(4),
                number(5),
            )
        })
        .collect()
}

/// Sites of `original` counted as (position, methylated, unmethylated).
fn calls(copy: &[u8], original: &[u8], methylated: bool, bottom: bool) -> Vec<(usize, u64, u64)> {
    let source = &original[100..220];
    let read = if bottom {
        convert(&sequence::reverse_complement(source), methylated)
    } else {
        convert(source, methylated)
    };
    on_original(coverage(&[("original", original), ("copy", copy)], &read))
}

fn on_original(sites: Vec<Site>) -> Vec<(usize, u64, u64)> {
    sites
        .into_iter()
        .map(|(contig, position, m, u)| {
            assert_eq!(contig, "original");
            (position, m, u)
        })
        .collect()
}

/// Sequence whose only CpGs start at the given positions.
fn with_cpgs(seed: u32, n: usize, sites: &[usize]) -> Vec<u8> {
    let mut s = bases(seed, n);
    for i in 1..n {
        if s[i - 1] == b'C' && s[i] == b'G' {
            s[i] = b'A';
        }
    }
    for &i in sites {
        s[i - 1] = b'A';
        s[i..i + 2].copy_from_slice(b"CG");
        s[i + 2] = b'A';
    }
    s
}

/// Check the calls of a molecule of the top strand of `original`, and of the
/// bottom strand of the reverse complements. `sites` is what must be counted.
fn check_molecule(
    original: &[u8],
    copy: Option<&[u8]>,
    molecule: &[u8],
    sites: &[usize],
    label: &str,
) {
    for bottom in [false, true] {
        let oriented = |s: &[u8]| {
            if bottom {
                sequence::reverse_complement(s)
            } else {
                s.to_vec()
            }
        };
        let (original, copy) = (oriented(original), copy.map(oriented));
        let mut contigs = vec![("original", original.as_slice())];
        contigs.extend(copy.as_deref().map(|copy| ("copy", copy)));
        for methylated in [false, true] {
            let mut expected: Vec<_> = sites
                .iter()
                .map(|&i| {
                    (
                        if bottom { original.len() - 1 - i } else { i },
                        u64::from(methylated),
                        u64::from(!methylated),
                    )
                })
                .collect();
            expected.sort_unstable();
            assert_eq!(
                on_original(coverage(&contigs, &convert(molecule, methylated))),
                expected,
                "{label}: methylated {methylated}, bottom {bottom}"
            );
        }
    }
}

/// A base that differs from `base` in every methylation state.
fn unlike(base: u8) -> u8 {
    if matches!(base, b'A' | b'G') {
        b'T'
    } else {
        b'A'
    }
}

#[test]
fn paired_non_cpg_retention_does_not_resolve_a_converted_tie() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let mut original = bases(98312345, 260);
    let differences = [24, 73, 185, 231];
    for i in differences {
        original[i..i + 2].copy_from_slice(b"CA");
    }
    let mut copy = original.clone();
    let mut retained = convert(&original, false);
    for i in differences {
        copy[i] = b'T';
        retained[i] = b'C';
    }
    prepare_reference(root, &[("original", &original), ("copy", &copy)]);
    let reference = root.join("ref");

    // At all four CA/TA differences, retention leaves the C2T score unchanged.
    assert_eq!(convert(&original, false), convert(&copy, false));
    let reads = [root.join("r1.fq"), root.join("r2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    let mut placements = Vec::new();
    for (name, molecule) in [
        ("converted", convert(&original, false)),
        ("retained", retained),
    ] {
        workflow::write_pair(
            paths,
            [
                &molecule[..100],
                &sequence::reverse_complement(&molecule[160..]),
            ],
        );
        let out = root.join(name);
        cli::assert_success(&workflow::run_read(
            "meth",
            &reference,
            paths,
            &out,
            &["-d", "directional", "-e", "bam,cx-report"],
        ));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let records: Vec<_> = bam.records().map(Result::unwrap).collect();
        let qualities: Vec<_> = records
            .iter()
            .map(|r| r.mapping_quality().unwrap().get())
            .collect();
        assert_eq!(qualities, [0; 2], "{name}");
        placements.push(
            records
                .iter()
                .map(|r| {
                    (
                        r.reference_sequence_id().transpose().unwrap(),
                        r.alignment_start().transpose().unwrap().map(usize::from),
                    )
                })
                .collect::<Vec<_>>(),
        );

        let mut report = String::new();
        flate2::read::MultiGzDecoder::new(
            fs::File::open(out.join("methylation.CX_report.txt.gz")).unwrap(),
        )
        .read_to_string(&mut report)
        .unwrap();
        assert!(report.is_empty(), "{name}: {report}");
    }
    assert_eq!(placements[0], placements[1]);
}

#[test]
fn single_end_directional_retention_does_not_move_a_tied_bam_record() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let q = b"GGGATTAAGGGAGTGATTATACGGTATGTGGAGAAAAAGGTAGATG";
    let mut first = q.to_vec();
    first[21] = b'T';
    assert_eq!(q[21], b'C');
    prepare_reference(root, &[("first", &first), ("second", q)]);
    let reference = root.join("ref");
    let read = root.join("r1.fq");
    let mut placements = Vec::new();
    for (name, seq) in [("converted", first.as_slice()), ("retained", q.as_slice())] {
        let qual = vec![b'I'; seq.len()];
        fs::write(
            &read,
            format!(
                "@r\n{}\n+\n{}\n",
                std::str::from_utf8(seq).unwrap(),
                std::str::from_utf8(&qual).unwrap()
            ),
        )
        .unwrap();
        let out = root.join(name);
        run(
            root,
            &[
                "run",
                "meth",
                "-r",
                reference.to_str().unwrap(),
                "-1",
                read.to_str().unwrap(),
                "-o",
                out.to_str().unwrap(),
                "-d",
                "directional",
                "-e",
                "bam,cx-report",
            ],
        );
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(out.join("alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let records: Vec<_> = bam.records().map(Result::unwrap).collect();
        assert_eq!(records.len(), 1, "{name}");
        assert_eq!(records[0].mapping_quality().unwrap().get(), 0, "{name}");
        placements.push((
            records[0].reference_sequence_id().transpose().unwrap(),
            records[0]
                .alignment_start()
                .transpose()
                .unwrap()
                .map(usize::from),
        ));
    }
    assert_eq!(placements[0], placements[1]);
}

#[test]
fn a_copy_without_the_cpg_does_not_favour_methylated_reads() {
    // CpGs at 130, 160 and 190 only.
    let original = with_cpgs(98312345, 320, &[130, 160, 190]);
    for bottom in [false, true] {
        let sites = |methylated: bool| {
            [130, 160, 190].map(|i| {
                (
                    i + usize::from(bottom),
                    u64::from(methylated),
                    u64::from(!methylated),
                )
            })
        };
        // The copy lost one CpG by the mutation that conversion imitates.
        let mut twin = original.clone();
        if bottom {
            twin[161] = b'A';
        } else {
            twin[160] = b'T';
        }
        for methylated in [false, true] {
            assert_eq!(
                calls(&twin, &original, methylated, bottom),
                [],
                "{methylated} {bottom}"
            );
        }
        // The mutation is visible on the opposite strand.
        for methylated in [false, true] {
            let read = calls(&twin, &original, methylated, !bottom);
            assert_eq!(read.len(), 3, "{methylated} {bottom}");
        }
        // One more difference, independent of methylation, identifies the source.
        twin[145] = unlike(original[145]);
        for methylated in [false, true] {
            assert_eq!(
                calls(&twin, &original, methylated, bottom),
                sites(methylated),
                "{methylated} {bottom}"
            );
        }
    }
}

#[test]
fn a_shifted_tandem_copy_without_the_cpg_withholds_both_states() {
    // 140 bases of period 40. The copy of the read overlaps it by 60 bases.
    let mut original = with_cpgs(98312345, 400, &[150, 170]);
    for i in 180..280 {
        original[i] = original[i - 40];
    }
    let molecule = |s: &[u8]| s[140..240].to_vec();
    // CpGs at 150, 170, 190, 210 and 230, and past the read at 250 and 270.
    // Only the copy sees the last two.
    original[270] = b'T';
    check_molecule(&original, None, &molecule(&original), &[], "tandem");
    original[262] = unlike(original[262]);
    check_molecule(
        &original,
        None,
        &molecule(&original),
        &[150, 170, 190, 210, 230],
        "tandem with another difference",
    );
}

#[test]
fn gapped_copies_are_compared_along_their_own_path() {
    // The molecule lacks base 150, which both copies have.
    let sites = [130, 190];
    let mut original = with_cpgs(98312345, 320, &sites);
    let deleted = |s: &[u8]| [&s[90..150], &s[151..230]].concat();

    // Past the gap the copy has A for the C, a difference in both states.
    // The base before it is a T, but no path reads the C there.
    original[189] = b'T';
    let mut copy = original.clone();
    copy[190] = b'A';
    check_molecule(
        &original,
        Some(&copy),
        &deleted(&original),
        &sites,
        "T on the wrong diagonal",
    );

    // Here the copy has TpG, and the C before it must not hide that.
    original[189] = b'C';
    let mut copy = original.clone();
    copy[190] = b'T';
    check_molecule(
        &original,
        Some(&copy),
        &deleted(&original),
        &[],
        "C on the wrong diagonal",
    );

    // The same before the gap.
    let mut copy = original.clone();
    copy[130] = b'T';
    check_molecule(
        &original,
        Some(&copy),
        &deleted(&original),
        &[],
        "TpG before the gap",
    );
}

#[test]
fn compensating_gaps_shift_the_compared_bases() {
    // Without base 130 and with another one before 190, the ends of the
    // molecule are on one diagonal and the CpG at 160 on the next.
    let original = with_cpgs(98312345, 320, &[160]);
    let molecule = |s: &[u8]| [&s[70..130], &s[131..190], b"A", &s[190..250]].concat();
    let mut copy = original.clone();
    copy[160] = b'T';
    check_molecule(
        &original,
        Some(&copy),
        &molecule(&original),
        &[],
        "TpG between the gaps",
    );
    copy[170] = unlike(original[170]);
    check_molecule(
        &original,
        Some(&copy),
        &molecule(&original),
        &[160],
        "TpG and another difference",
    );
}

#[test]
fn a_conversion_rival_beyond_four_decoys_withholds_methylation_calls() {
    let sites = [24, 73, 185, 231];
    let origin = with_cpgs(98312345, 260, &sites);
    let read = convert(&origin, true);
    let mut rival = origin.clone();
    for i in sites {
        rival[i] = b'T';
    }
    let decoys = [30, 39, 56, 67].map(|pos| {
        let mut decoy = origin.clone();
        for i in [pos, pos + 150] {
            decoy[i] = unlike(origin[i]);
        }
        decoy
    });
    let mut contigs = vec![("original", origin.as_slice())];
    for (name, decoy) in ["a", "b", "c", "d"].into_iter().zip(&decoys) {
        contigs.push((name, decoy));
    }
    for with_rival in [false, true] {
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        if with_rival {
            contigs.push(("rival", &rival));
        }
        prepare_reference(root, &contigs);
        let reads = [root.join("r1.fq"), root.join("r2.fq")];
        let paths = reads.each_ref().map(|p| p.as_path());
        workflow::write_pair(
            paths,
            [&read[..100], &sequence::reverse_complement(&read[160..])],
        );
        cli::assert_success(&workflow::run_read(
            "meth",
            &root.join("ref"),
            paths,
            &root.join("out"),
            &["-d", "directional", "-e", "bam,coverage,cx-report"],
        ));
        let mut bam = noodles_bam::io::reader::Builder
            .build_from_path(root.join("out/alignments.bam"))
            .unwrap();
        bam.read_header().unwrap();
        let mut records = bam.records();
        for _ in 0..2 {
            let record = records.next().unwrap().unwrap();
            assert_eq!(record.flags().is_unmapped(), with_rival);
            assert_eq!(record.flags().is_mate_unmapped(), with_rival);
            assert_eq!(
                record.reference_sequence_id().transpose().unwrap(),
                (!with_rival).then_some(0)
            );
            assert_eq!(record.cigar().is_empty(), with_rival);
            // The first four decoys carry genuine mismatches. Only the
            // CpG/TpG rival ties with the original under C2T.
            let mapq = record.mapping_quality().unwrap().get();
            if with_rival {
                assert_eq!(mapq, 0);
            } else {
                assert!(mapq >= 20);
            }
        }
        assert!(records.next().is_none());
        for file in ["methylation.cov.gz", "methylation.CX_report.txt.gz"] {
            let mut report = String::new();
            flate2::read::MultiGzDecoder::new(fs::File::open(root.join("out").join(file)).unwrap())
                .read_to_string(&mut report)
                .unwrap();
            if with_rival {
                assert!(report.is_empty(), "{file}: {report}");
            } else if file == "methylation.cov.gz" {
                assert_eq!(report.lines().count(), sites.len(), "{report}");
            } else {
                assert!(!report.is_empty());
            }
        }
    }
}

#[test]
fn a_single_end_conversion_rival_hidden_by_decoys_withholds_calls() {
    let sites = [43, 55, 67, 79];
    let origin = with_cpgs(98312345, 120, &sites);
    let read = convert(&origin, true);
    let mut rival = origin.clone();
    for i in sites {
        rival[i] = b'T';
    }
    let decoys = [26, 39, 56, 71, 82].map(|pos| {
        let mut decoy = origin.clone();
        for i in [pos, pos + 16] {
            decoy[i] = unlike(origin[i]);
        }
        decoy
    });
    let mut contigs = vec![("original", origin.as_slice())];
    for (name, decoy) in ["a", "b", "c", "d", "e"].into_iter().zip(&decoys) {
        contigs.push((name, decoy));
    }
    assert_eq!(coverage(&contigs, &read).len(), sites.len());
    contigs.push(("rival", &rival));
    assert!(coverage(&contigs, &read).is_empty());
}

fn paired_coverage(reference: &[u8], left: &[u8], right: &[u8]) -> Vec<(usize, u64, u64)> {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    run_pair(root, reference, left, &convert(right, true));
    on_original(read_coverage(root))
}

#[test]
fn repeated_ends_identify_one_fragment_without_observing_its_middle() {
    let temp = tempfile::tempdir().unwrap();
    let left = with_cpgs(11072, 85, &[25]);
    let right = with_cpgs(20764, 79, &[50]);
    // Each end has hundreds of identical placements. Only the last contig
    // contains both. Nothing in either read supports the CpGs between them.
    let middle = b"CG".repeat(500);
    let template = [left.as_slice(), &middle, &right].concat();
    let reference = temp.path().join("ref");
    prepare_reference(
        temp.path(),
        &[
            ("left", &left.repeat(512)),
            ("right", &right.repeat(512)),
            ("original", &template),
        ],
    );
    for direction in ["directional", "pbat", "non-directional"] {
        for m in [false, true] {
            let dir = temp.path().join(format!("{direction}-{m}"));
            fs::create_dir(&dir).unwrap();
            let paths = [dir.join("r1.fq"), dir.join("r2.fq")];
            let paths = paths.each_ref().map(|path| path.as_path());
            let a = convert(&left, m);
            let b = sequence::reverse_complement(&convert(&right, m));
            let mut reads = [a.as_slice(), b.as_slice()];
            if direction == "pbat" {
                reads.reverse();
            }
            workflow::write_pair(paths, reads);
            cli::assert_success(&workflow::run_read(
                "meth",
                &reference,
                paths,
                &dir.join("out"),
                &["-d", direction, "--adapter", "none"],
            ));
            let expected =
                [25, left.len() + middle.len() + 50].map(|i| (i, u64::from(m), u64::from(!m)));
            assert_eq!(
                on_original(read_coverage(&dir)),
                expected,
                "{direction}, M={m}"
            );
        }
    }
}

fn run_pair(root: &Path, reference: &[u8], left: &[u8], right_read: &[u8]) {
    prepare_reference(root, &[("original", reference)]);
    let reads = [root.join("r1.fq"), root.join("r2.fq")];
    let paths = reads.each_ref().map(|p| p.as_path());
    workflow::write_pair(
        paths,
        [
            &convert(left, true)[..],
            &sequence::reverse_complement(right_read),
        ],
    );
    cli::assert_success(&workflow::run_read(
        "meth",
        &root.join("ref"),
        paths,
        &root.join("out"),
        &["-d", "directional", "-e", "bam,coverage"],
    ));
}

#[test]
fn an_opposite_strand_conversion_rival_withholds_calls() {
    let sites = [8, 14, 20, 26];
    let origin = with_cpgs(98312345, 100, &sites);
    let read = convert(&origin, true);
    let mut copy = origin.clone();
    for i in sites {
        copy[i] = b'T';
    }
    let rival = sequence::reverse_complement(&copy);
    assert_eq!(coverage(&[("original", &origin)], &read).len(), sites.len());
    assert!(coverage(&[("original", &origin), ("reverse", &rival)], &read).is_empty());
}

#[test]
fn a_conversion_rival_moving_only_r1_preserves_r2_calls() {
    let sites = [21, 38, 56, 73];
    let left = with_cpgs(98312345, 100, &sites);
    let right = with_cpgs(716384, 100, &[47]);
    let mut reference = bases(412376, 520);
    reference[..100].copy_from_slice(&left);
    reference[140..240].copy_from_slice(&left);
    reference[280..380].copy_from_slice(&left);
    reference[420..].copy_from_slice(&right);
    for i in [37, 55] {
        assert_eq!(left[i], b'A');
        reference[280 + i] = unlike(left[i]);
    }
    for i in sites {
        reference[140 + i] = b'T';
    }
    assert_eq!(paired_coverage(&reference, &left, &right), [(467, 1, 0)]);
}

#[test]
fn mate_rescue_keeps_conversion_equivalent_r2_copies() {
    let left = with_cpgs(98312345, 100, &[43]);
    // Fewer than 32 Huffman bits, but enough matching bits for local rescue.
    let right = b"AGTACGAGATCGGAGTA";
    let mut reference = bases(201937, 340);
    reference[..100].copy_from_slice(&left);
    reference[160..160 + right.len()].copy_from_slice(right);
    assert_eq!(
        paired_coverage(&reference, &left, right),
        [(43, 1, 0), (164, 1, 0), (170, 1, 0)]
    );
    reference[260..260 + right.len()].copy_from_slice(&convert(right, false));
    assert_eq!(paired_coverage(&reference, &left, right), [(43, 1, 0)]);
}

#[test]
fn paired_conversion_rival_with_a_net_indel_withholds_r1_calls() {
    let sites = [21, 38, 56, 73];
    let left = with_cpgs(98312345, 100, &sites);
    let right = with_cpgs(716384, 100, &[]);
    let mut control = bases(412376, 380);
    control[..100].copy_from_slice(&left);
    control[280..].copy_from_slice(&right);
    let mut rival = control.clone();
    rival[140..240].copy_from_slice(&left);
    for i in sites {
        rival[140 + i] = b'T';
    }
    for bottom in [false, true] {
        let orient = |s: &[u8]| {
            if bottom {
                sequence::reverse_complement(s)
            } else {
                s.to_vec()
            }
        };
        let (control, rival) = (orient(&control), orient(&rival));
        let mut expected = sites.map(|i| (if bottom { control.len() - 1 - i } else { i }, 1, 0));
        expected.sort_unstable();
        for at in [15, 85, 48] {
            let mut read = convert(&left, true);
            if at == 85 {
                read.insert(at, b'A');
            } else {
                read.remove(at);
            }
            assert_eq!(
                paired_coverage(&control, &read, &right),
                expected,
                "control at {at}, bottom {bottom}"
            );
            assert!(
                paired_coverage(&rival, &read, &right).is_empty(),
                "rival at {at}, bottom {bottom}"
            );
        }
    }
}

#[test]
fn single_end_conversion_rival_with_a_net_indel_withholds_calls() {
    let sites = [21, 38, 56, 73];
    let original = with_cpgs(98312345, 100, &sites);
    let mut copy = original.clone();
    for i in sites {
        copy[i] = b'T';
    }
    let mut deleted = convert(&original, true);
    deleted.remove(48);
    let mut inserted = convert(&original, true);
    inserted.insert(15, b'A');
    for (label, read) in [("deletion", deleted), ("insertion", inserted)] {
        assert_eq!(
            on_original(coverage(&[("original", &original)], &read)),
            sites.map(|i| (i, 1, 0)),
            "{label} control"
        );
        assert!(
            coverage(&[("original", &original), ("copy", &copy)], &read).is_empty(),
            "{label} rival"
        );
    }
}

#[test]
fn mate_rescue_keeps_nearby_conversion_equivalent_r2_copies() {
    let left = with_cpgs(98312345, 100, &[43]);
    let right = b"AGTACGAGATCGGAGTA";
    for (original, copy) in [(160, 180), (180, 160)] {
        let mut reference = bases(201937, 340);
        reference[..100].copy_from_slice(&left);
        reference[original..original + right.len()].copy_from_slice(right);
        assert_eq!(
            paired_coverage(&reference, &left, right),
            [(43, 1, 0), (original + 4, 1, 0), (original + 10, 1, 0)]
        );
        reference[copy..copy + right.len()].copy_from_slice(&convert(right, false));
        assert_eq!(
            paired_coverage(&reference, &left, right),
            [(43, 1, 0)],
            "original at {original}"
        );
    }
}

#[test]
fn a_distinguishing_snp_in_a_repeat_can_win_despite_the_search_budget() {
    use citlali::{
        fragment_record::artifact::ArtifactReader, reference::CanonicalReference,
        runtime::memory::Capacity,
    };

    // The variant is informative in either methylation state. Other keys have
    // many identical hits, but the unvisited copies supply no measured rival.
    let mut repeat = with_cpgs(98312351, 100, &[23, 72]);
    repeat[50] = b'A';
    let mut target = repeat.clone();
    target[50] = b'G';
    let names: Vec<_> = (0..300).map(|i| format!("repeat{i}")).collect();
    let mut contigs: Vec<_> = names
        .iter()
        .map(|name| (name.as_str(), repeat.as_slice()))
        .collect();
    contigs.push(("T", &target));
    for methylated in [true, false] {
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        run_single(root, &contigs, &convert(&target, methylated));
        let reference = CanonicalReference::open(&root.join("ref")).unwrap();
        let memory = Capacity::new(16 << 20).unwrap();
        let mut reader = ArtifactReader::open(
            &root.join("out/mapping.citlali-fragments"),
            &reference,
            &memory,
        )
        .unwrap();
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.sources.len(), 1);
        // One high-quality substitution separates these placements by four
        // nats. Both CpGs remain outside the disputed score window.
        assert_eq!(record.mapq, 17);
        assert_eq!(record.sources[0].mapq, record.mapq);
        assert!(record.search_limited);
        let (m, u) = if methylated { (1, 0) } else { (0, 1) };
        assert_eq!(
            read_coverage(root),
            [("T".into(), 23, m, u), ("T".into(), 72, m, u)]
        );
    }
}

#[test]
fn copies_with_two_differences_remain_rivals_beyond_the_posting_budget() {
    use citlali::{
        fragment_record::artifact::ArtifactReader, reference::CanonicalReference,
        runtime::memory::Capacity,
    };

    // Both differences can fall inside the rarest disjoint keys. The
    // copies are then found only through a third region of the read.
    for sites in [[14, 72], [20, 66], [27, 80], [35, 62]] {
        let mut repeat = with_cpgs(98312351, 100, &[50]);
        let mut target = repeat.clone();
        for i in sites {
            repeat[i] = b'G';
            target[i] = b'A';
        }
        let names: Vec<_> = (0..300).map(|i| format!("repeat{i}")).collect();
        let mut contigs: Vec<_> = names
            .iter()
            .map(|name| (name.as_str(), repeat.as_slice()))
            .collect();
        contigs.push(("T", &target));
        for methylated in [true, false] {
            let temp = tempfile::tempdir().unwrap();
            let root = temp.path();
            run_single(root, &contigs, &convert(&target, methylated));
            let reference = CanonicalReference::open(&root.join("ref")).unwrap();
            let memory = Capacity::new(16 << 20).unwrap();
            let mut reader = ArtifactReader::open(
                &root.join("out/mapping.citlali-fragments"),
                &reference,
                &memory,
            )
            .unwrap();
            let record = reader.next_record().unwrap().unwrap();
            assert_eq!(record.sources.len(), 1);
            // Two high-quality substitutions, not an unrivaled placement.
            assert_eq!(record.mapq, 34, "sites {sites:?}, methylated {methylated}");
            let (m, u) = if methylated { (1, 0) } else { (0, 1) };
            assert_eq!(read_coverage(root), [("T".into(), 50, m, u)]);
        }
    }
}

fn rescued_r2(
    read: &[u8],
    copies: &[&[u8]],
    expected: Option<(usize, u8)>,
) -> Vec<(usize, u64, u64)> {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    // Only the rescued mate can contribute CpG calls.
    let left = with_cpgs(98312345, 100, &[]);
    let mut reference = bases(201937, 380);
    reference[..100].copy_from_slice(&left);
    for (i, copy) in copies.iter().enumerate() {
        let start = 160 + i * 70;
        reference[start..start + copy.len()].copy_from_slice(copy);
    }
    run_pair(root, &reference, &left, read);
    let mut bam = noodles_bam::io::reader::Builder
        .build_from_path(root.join("out/alignments.bam"))
        .unwrap();
    bam.read_header().unwrap();
    let records: Vec<_> = bam.records().map(Result::unwrap).collect();
    assert_eq!(records.len(), 2);
    let r1 = records
        .iter()
        .find(|r| r.flags().is_first_segment())
        .unwrap();
    let r2 = records
        .iter()
        .find(|r| r.flags().is_last_segment())
        .unwrap();
    assert!(!r1.flags().is_unmapped() && !r2.flags().is_mate_unmapped());
    assert_eq!(r1.alignment_start().unwrap().unwrap().get(), 1);
    assert_eq!(r1.flags().is_mate_unmapped(), expected.is_none());
    assert_eq!(r2.flags().is_unmapped(), expected.is_none());
    if let Some((copy, mapq)) = expected {
        assert_eq!(
            r2.alignment_start().unwrap().unwrap().get(),
            161 + copy * 70
        );
        assert_eq!(r2.mapping_quality().unwrap().get(), mapq);
    } else {
        // SAM carries the mapped mate's coordinate for sorting only.
        assert_eq!(r2.alignment_start().unwrap().unwrap().get(), 1);
        assert!(r2.cigar().is_empty());
        assert_eq!(r2.mapping_quality().unwrap().get(), 0);
        assert!(records.iter().all(|r| !r.flags().is_properly_segmented()));
    }
    on_original(read_coverage(root))
}

#[test]
fn symmetric_rescue_preserves_the_converted_leader_in_either_order() {
    let read = b"GTTGTCGTTGACGAAGACGTAGACGGAATA";
    let exact = b"GTTGTTGTTGATGAAGATGTAGATGGAATA";
    let rival = b"GTTGTCGTTGGCGAAGACGAAGACGGAATA";
    // Only C/T differs in the exact copy. The other copy has two
    // nonconvertible substitutions, so swapping their order must move R2.
    assert_eq!(convert(read, false), exact);
    let converted = convert(rival, false);
    let differences: Vec<_> = converted
        .iter()
        .zip(exact)
        .enumerate()
        .filter_map(|(i, (a, b))| (a != b).then_some(i))
        .collect();
    assert_eq!(differences, [10, 19]);
    // Both copies are measured. Two high-quality substitutions give a
    // score lead of 16 (eight nats), so the observed competitor limits MAPQ to 34.
    for molecule in [read, exact] {
        assert!(rescued_r2(molecule, &[exact, rival], Some((0, 34))).is_empty());
        assert!(rescued_r2(molecule, &[rival, exact], Some((1, 34))).is_empty());
    }
}

#[test]
fn symmetric_rescue_leaves_the_tied_mate_unplaced_in_either_order() {
    let read = b"AGTACGAGATCGGAGTA";
    let decoy = convert(read, false);
    for molecule in [read.as_slice(), &decoy] {
        assert!(rescued_r2(molecule, &[&decoy, &decoy, read], None).is_empty());
        assert!(rescued_r2(molecule, &[read, &decoy, &decoy], None).is_empty());
    }
}

#[test]
fn shifted_tandem_conversion_rivals_withhold_r2_calls_in_either_order() {
    let left = with_cpgs(98312345, 100, &[]);
    let right = b"ACGAATGAACGAATGA";
    let mut reference = bases(201937, 340);
    reference[..100].copy_from_slice(&left);
    reference[160..176].copy_from_slice(right);
    assert_eq!(
        paired_coverage(&reference, &left, right),
        [(161, 1, 0), (169, 1, 0)]
    );
    for tandem in [b"ACGAATGAACGAATGAATGA", b"ATGAACGAATGAACGAATGA"] {
        reference[160..180].copy_from_slice(tandem);
        assert!(
            paired_coverage(&reference, &left, right).is_empty(),
            "{tandem:?}"
        );
    }
}
