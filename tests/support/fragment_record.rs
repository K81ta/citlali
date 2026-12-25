use citlali::fragment_record::*;
use citlali::input::ReadRole;

/// The raw offsets of R1 and R2, the coordinate, and whether it is certain.
pub type Column = ([Option<u64>; 2], Option<u64>, bool);

/// A source with these columns, along the ascending reference.
pub fn source(
    contig_id: u64,
    chemistry: ChemistryComparison,
    orientation: GenomicOrientation,
    columns: &[Column],
) -> AlignedSource {
    let mut source = AlignedSource {
        contig_id,
        orientation,
        chemistry,
        mapq: 60,
        tied: false,
        state_dependent: false,
        has_shared_coordinates: false,
        acceptance: Some(BaseAcceptance::Unrivaled),
        intervals: Vec::new(),
    };
    set_columns(&mut source, columns);
    source
}

/// Replaces the intervals by one per column.
pub fn set_columns(source: &mut AlignedSource, columns: &[Column]) {
    let mut next = columns[0].1.expect("starts with an aligned base");
    source.intervals = columns
        .iter()
        .map(|&(raw, coordinate, certain)| {
            let interval = AlignedInterval {
                op: match (raw, coordinate) {
                    ([None, None], _) => AlignedOp::Deletion,
                    (_, None) => AlignedOp::Insertion,
                    _ => AlignedOp::Match { certain },
                },
                length: 1,
                read_start: raw.map(|raw| raw.map(|raw| raw as u32)),
                reference_start: coordinate.unwrap_or(next),
            };
            next = interval.reference_end();
            interval
        })
        .collect();
}

/// The columns of a source with one interval per column.
#[allow(dead_code)]
pub fn columns(source: &AlignedSource) -> Vec<Column> {
    (source.intervals.iter())
        .map(|interval| {
            assert_eq!(interval.length, 1);
            let coordinate =
                (interval.op != AlignedOp::Insertion).then_some(interval.reference_start);
            let raw = interval.read_start.map(|raw| raw.map(u64::from));
            (raw, coordinate, interval.is_certain())
        })
        .collect()
}

/// The confidence that this MAPQ stands for. Zero describes an equal-best tie.
#[allow(dead_code)]
pub fn set_mapq(source: &mut AlignedSource, mapq: u8) {
    source.mapq = mapq;
    source.tied = mapq == 0;
    source.acceptance = if mapq < 20 {
        None
    } else {
        source.acceptance.take().or(Some(BaseAcceptance::Unrivaled))
    };
}

/// Twelve bases of R1 after two unaligned ones.
pub fn record(
    ordinal: u64,
    chemistry: ChemistryComparison,
    raw_prefix: &[u8],
    tie: bool,
) -> FragmentRecord {
    let mut columns: Vec<Column> = (0..12)
        .map(|coordinate| ([Some(coordinate + 2), None], Some(coordinate), true))
        .collect();
    if ordinal == 1 {
        // A different internal I/D representation has the same physical ends.
        columns[5].1 = None;
        columns.insert(6, ([None; 2], Some(5), true));
    }
    let mut source = source(0, chemistry, GenomicOrientation::Forward, &columns);
    if tie {
        source.mapq = 0;
        source.tied = true;
        source.acceptance = None;
    }
    let sequence = [raw_prefix, b"CGCGCGCGCGCG"].concat();
    FragmentRecord {
        ordinal,
        qname: format!("fragment-{ordinal}").into_bytes(),
        r1: RawTemplateRead {
            quality: vec![b'I'; sequence.len()],
            template_end: sequence.len() as u64,
            sequence,
        },
        r2: None,
        physical: Default::default(),
        equal_best_distinct_identity: tie,
        search_limited: false,
        mapq: source.mapq,
        sources: vec![source],
    }
}

/// The other mate.
#[allow(dead_code)]
pub fn other(role: ReadRole) -> ReadRole {
    match role {
        ReadRole::R1 => ReadRole::R2,
        ReadRole::R2 => ReadRole::R1,
    }
}
