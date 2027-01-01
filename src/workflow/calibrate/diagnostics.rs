//! End-resolved raw observations and paired changes between measured placements.
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::ops::Range;
use std::path::Path;

use serde::{Deserialize, Serialize};
use tempfile::{NamedTempFile, TempPath};

use crate::fragment_record::{
    AlignedInterval, AlignedSource, ChemistryComparison, End3p, FragmentEndIntervals,
    FragmentRecord, GenomicOrientation, MappingState, PhysicalResolution, RawObservationKey,
};
use crate::input::ReadRole;
use crate::methylation::aggregation::observation_can_call;
use crate::methylation::context::{reference_context, reference_strand_base, Conversion};
use crate::methylation::CytosineContext;
use crate::reference::CanonicalReference;

const ENDS: [&str; 3] = ["5p", "ordinary-3p", "read-through-3p"];
pub(super) const MATES: [&str; 2] = ["R1", "R2"];

#[derive(Debug, Default, serde::Serialize)]
pub(super) struct DiagnosticCycle {
    pub mate: &'static str,
    pub end: &'static str,
    pub bp: u64,
    /// Rows: CpG, CHG, CHH. Columns: individually callable raw methylated and unmethylated observations.
    pub methylation: [[u64; 2]; 3],
    pub mismatches: u64,
    pub compared: u64,
    pub clipped: u64,
    pub clip_eligible: u64,
}

#[derive(Debug, Default, serde::Serialize)]
pub(super) struct DiagnosticCounts {
    pub bisulfite_strands: crate::report::BisulfiteStrandCounts,
    pub pairs: u64,
    pub mapped: u64,
    pub unmapped: u64,
    pub no_template_reads: u64,
    #[serde(serialize_with = "cycle_rows")]
    pub cycles: [[Vec<DiagnosticCycle>; 3]; 2],
    pub lengths: FragmentLengths,
    #[serde(skip)]
    pub boundary_support: BTreeMap<(&'static str, &'static str, &'static str), u64>,
    /// A split pair counts once on each contig it hits.
    #[serde(skip)]
    pub contigs: Vec<(String, u64)>,
}

fn cycle_rows<S: serde::Serializer>(
    rows: &[[Vec<DiagnosticCycle>; 3]; 2],
    serializer: S,
) -> Result<S::Ok, S::Error> {
    serializer.collect_seq(rows.iter().flatten().flatten())
}

impl DiagnosticCounts {
    pub(super) fn set_contigs(&mut self, reference: &CanonicalReference, counts: Vec<u64>) {
        self.contigs = Vec::with_capacity(counts.iter().filter(|&&n| n != 0).count());
        for (contig, n) in reference.contigs().iter().zip(counts) {
            if n != 0 {
                self.contigs.push((contig.name.clone(), n));
            }
        }
        self.contigs.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    }
}

#[derive(Debug, Default, serde::Serialize)]
pub(super) struct FragmentLengths {
    pub known: crate::report::Histogram,
    pub separated: u64,
    pub unresolved: u64,
}

#[derive(Debug, Default, Clone, Copy, serde::Serialize)]
pub(super) struct PlacementDelta {
    pub gained: u64,
    pub lost: u64,
    pub moved: u64,
    pub same_anchor: u64,
    pub mixed_anchor: u64,
    pub unresolved: u64,
    pub topology_changed: u64,
    pub boundary_changed: [u64; 2],
}

pub(super) struct PlacementProfile {
    pub counts: DiagnosticCounts,
    snapshots: Option<TempPath>,
    max_snapshot: usize,
}

// A run of consecutive confident raw-to-reference correspondences. This compact
// scratch representation permits ordered, exact comparisons without retaining
// reads, alignment matrices, or a per-base map for every trim condition.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct Anchor {
    role: ReadRole,
    start: u64,
    end: u64,
    contig: u64,
    reverse: bool,
    coordinate: u64,
}

impl Anchor {
    fn at(&self, raw: u64) -> Option<u64> {
        let delta = raw - self.start;
        if self.reverse {
            self.coordinate.checked_sub(delta)
        } else {
            self.coordinate.checked_add(delta)
        }
    }

    fn append(
        anchors: &mut Vec<Self>,
        raw: RawObservationKey,
        contig: u64,
        coord: u64,
        orientation: GenomicOrientation,
    ) {
        let reverse = orientation.reverses(raw.role);
        if let Some(last) = anchors.last_mut()
            && last.role == raw.role
            && last.end == raw.raw_offset
            && last.contig == contig
            && last.reverse == reverse
            && last.at(raw.raw_offset) == Some(coord)
        {
            last.end += 1;
        } else {
            anchors.push(Self {
                role: raw.role,
                start: raw.raw_offset,
                end: raw.raw_offset + 1,
                contig,
                reverse,
                coordinate: coord,
            });
        }
    }
}

#[derive(Debug, Serialize, Deserialize)]
struct PairSnapshot {
    ordinal: u64,
    mapped: bool,
    split: bool,
    // Raw template end (exclusive); a 0 denotes an all-technical mate.
    template_end: [u64; 2],
    anchors: Vec<Anchor>,
}

fn anchor_agreement(a: &[Anchor], b: &[Anchor]) -> (bool, bool) {
    let (mut i, mut j) = (0, 0);
    let (mut same, mut different) = (false, false);
    while let (Some(x), Some(y)) = (a.get(i), b.get(j)) {
        if x.role < y.role || (x.role == y.role && x.end <= y.start) {
            i += 1;
            continue;
        }
        if x.role > y.role || y.end <= x.start {
            j += 1;
            continue;
        }
        let start = x.start.max(y.start);
        if x.contig == y.contig && x.reverse == y.reverse && x.at(start) == y.at(start) {
            same = true;
        } else {
            different = true;
        }
        if same && different {
            break;
        }
        i += usize::from(x.end <= y.end);
        j += usize::from(y.end <= x.end);
    }
    (same, different)
}

impl PlacementDelta {
    fn compare_pair(&mut self, a: &PairSnapshot, b: &PairSnapshot) {
        debug_assert_eq!(a.ordinal, b.ordinal);
        for (n, (old, new)) in a.template_end.iter().zip(b.template_end).enumerate() {
            self.boundary_changed[n] += u64::from(*old != new);
        }
        match (a.mapped, b.mapped) {
            (false, true) => self.gained += 1,
            (true, false) => self.lost += 1,
            (false, false) => {}
            (true, true) => {
                self.topology_changed += u64::from(a.split != b.split);
                match anchor_agreement(&a.anchors, &b.anchors) {
                    (true, false) => self.same_anchor += 1,
                    (false, true) => self.moved += 1,
                    (true, true) => self.mixed_anchor += 1,
                    (false, false) => self.unresolved += 1,
                }
            }
        }
    }
}

impl PlacementProfile {
    pub(super) fn compare(&self, newer: &Self) -> Result<PlacementDelta, String> {
        fn open(path: &Path) -> Result<BufReader<File>, String> {
            Ok(BufReader::new(File::open(path).map_err(io)?))
        }
        fn next(
            reader: &mut BufReader<File>,
            bytes: &mut Vec<u8>,
            maximum: usize,
        ) -> Result<PairSnapshot, String> {
            let mut size = [0; 8];
            reader.read_exact(&mut size).map_err(io)?;
            let n = usize::try_from(u64::from_le_bytes(size)).map_err(|e| e.to_string())?;
            if n > maximum {
                return Err("invalid calibration snapshot length".into());
            }
            bytes.resize(n, 0);
            reader.read_exact(bytes).map_err(io)?;
            postcard::from_bytes(bytes).map_err(|e| e.to_string())
        }
        let (Some(before), Some(after)) = (&self.snapshots, &newer.snapshots) else {
            return Err("missing scratch data for calibration placement comparison".into());
        };
        let (mut a, mut b) = (open(before)?, open(after)?);
        let mut delta = PlacementDelta::default();
        let mut bytes = Vec::new();
        for _ in 0..self.counts.pairs {
            delta.compare_pair(
                &next(&mut a, &mut bytes, self.max_snapshot)?,
                &next(&mut b, &mut bytes, newer.max_snapshot)?,
            );
        }
        Ok(delta)
    }
}

pub(super) struct PlacementDiagnostics {
    trim5: [u64; 2],
    trim3: ([u64; 2], End3p),
    counts: DiagnosticCounts,
    journal: Option<BufWriter<NamedTempFile>>,
    max_snapshot: usize,
}

fn io(e: std::io::Error) -> String {
    format!("calibration placement scratch: {e}")
}

fn bin(
    bins: &mut [Vec<DiagnosticCycle>; 3],
    role: ReadRole,
    end: usize,
    bp: usize,
) -> &mut DiagnosticCycle {
    let v = &mut bins[end];
    if v.len() < bp {
        let base = v.len();
        v.extend((base..bp).map(|i| DiagnosticCycle {
            mate: MATES[role.index()],
            end: ENDS[end],
            bp: i as u64 + 1,
            ..Default::default()
        }));
    }
    &mut v[bp - 1]
}

/// Insertions and uncertain matches count for clipping. Only certain matches
/// contribute to anchors and calls, in the same raw read order.
fn aligned_runs(
    record: &FragmentRecord,
    role: ReadRole,
) -> Vec<(&AlignedSource, &AlignedInterval, Range<u64>)> {
    let mut runs: Vec<_> = record
        .sources
        .iter()
        .flat_map(|source| {
            source
                .read_ranges(role)
                .map(move |(interval, raw)| (source, interval, raw))
        })
        .collect();
    runs.sort_unstable_by_key(|(_, _, raw)| raw.start);
    runs
}

#[derive(Clone, Default, Serialize)]
pub(super) struct RawCycle {
    pub bases: [u64; 5],
    pub phred_sum: u64,
    pub raw_bases: u64,
}

#[derive(Default, Serialize)]
pub(super) struct InputCycles(pub [[Vec<RawCycle>; 2]; 2]);

impl InputCycles {
    pub(super) const BYTES_PER_BASE: usize = 2 * size_of::<RawCycle>();

    pub(super) fn with_lengths(lengths: [usize; 2]) -> Self {
        Self(lengths.map(|n| std::array::from_fn(|_| vec![RawCycle::default(); n])))
    }

    pub(super) fn observe(&mut self, record: &FragmentRecord) {
        for (role, read) in [
            (ReadRole::R1, Some(&record.r1)),
            (ReadRole::R2, record.r2.as_ref()),
        ] {
            let Some(read) = read else { continue };
            let [five, three] = &mut self.0[role.index()];
            for (raw, (&base, &quality)) in read.sequence.iter().zip(&read.quality).enumerate() {
                let nucleotide = super::super::read_qc::nucleotide(base);
                for point in [&mut five[raw], &mut three[read.sequence.len() - raw - 1]] {
                    point.bases[nucleotide] += 1;
                    point.phred_sum += u64::from(quality - 33);
                    point.raw_bases += 1;
                }
            }
        }
    }
}

impl PlacementDiagnostics {
    pub(super) fn new(
        scratch: &Path,
        ends: FragmentEndIntervals,
        needs_comparison: bool,
        lengths: [usize; 2],
    ) -> Result<Self, String> {
        Ok(Self {
            trim5: ends.trim.0.map(u64::from),
            trim3: (ends.trim_3p.0.map(u64::from), ends.end_3p),
            counts: DiagnosticCounts {
                cycles: ReadRole::ALL.map(|role| {
                    let n = lengths[role.index()];
                    let mut bins = std::array::from_fn(|_| Vec::with_capacity(n));
                    // Preserve the full 5′ axis even for trimmed or unmapped tails.
                    if n != 0 {
                        bin(&mut bins, role, 0, n);
                    }
                    bins
                }),
                ..Default::default()
            },
            max_snapshot: 0,
            journal: needs_comparison
                .then(|| NamedTempFile::new_in(scratch).map(BufWriter::new))
                .transpose()
                .map_err(io)?,
        })
    }

    pub(super) fn observe(
        &mut self,
        record: &FragmentRecord,
        reference: &CanonicalReference,
        lengths_qc: &mut crate::report::qc::GroupSizes<'_>,
        contig_counts: &mut [u64],
    ) -> Result<(), String> {
        let mapped = record.state() == MappingState::Mapped;
        if let Some(vote) = super::super::strands::BisulfiteStrand::vote(record) {
            self.counts.bisulfite_strands.observe(vote);
        }
        self.counts.pairs += 1;
        self.counts.mapped += u64::from(mapped);
        self.counts.unmapped += u64::from(!mapped);
        let resolution = record.physical.resolution;
        let support = match resolution {
            PhysicalResolution::SingleEnd if record.physical.fragment_length.is_some() => "adapter",
            PhysicalResolution::AdapterSupported => "adapter",
            PhysicalResolution::DirectOverlap => "direct",
            PhysicalResolution::ReferenceSupported => "reference",
            PhysicalResolution::Unresolved | PhysicalResolution::SingleEnd => "unresolved",
        };
        let read_lengths = [
            record.r1.sequence.len(),
            record.r2.as_ref().map_or(0, |r| r.sequence.len()),
        ];
        let template_end = ReadRole::ALL.map(|r| record.raw_template_end(r));
        let three_prime = ReadRole::ALL.map(|role| {
            let i = role.index();
            if template_end[i] == 0 {
                None
            } else if template_end[i] as usize == read_lengths[i] {
                Some(1)
            } else if support == "unresolved" {
                None
            } else {
                Some(2)
            }
        });

        let mut journal = self.journal.as_mut().map(|writer| {
            let snapshot = PairSnapshot {
                ordinal: record.ordinal,
                mapped,
                split: record.sources.len() > 1,
                template_end,
                anchors: Vec::new(),
            };
            (writer, snapshot)
        });
        if mapped {
            let lengths = &mut self.counts.lengths;
            // Mates are only apart if both hold bases of the fragment.
            let both_mates = template_end.iter().all(|&end| end > 0);
            match record.physical.fragment_length {
                Some(bp) => lengths_qc.add(bp)?,
                None if both_mates => lengths.separated += 1,
                None => lengths.unresolved += 1,
            }
            let mut increment = |id: u64| -> Result<(), String> {
                let id = usize::try_from(id).map_err(|e| e.to_string())?;
                *contig_counts
                    .get_mut(id)
                    .ok_or("invalid calibration contig")? += 1;
                Ok(())
            };
            if let [source] = record.sources.as_slice() {
                increment(source.contig_id)?;
            } else {
                let contigs: BTreeSet<_> = record.sources.iter().map(|s| s.contig_id).collect();
                for id in contigs {
                    increment(id)?;
                }
            }
        }

        // Count a soft-clipped raw position only once even when a mate is
        // represented by several supplementary BAM pieces.
        let mask = record.end_mask(self.trim5, &[self.trim3]);
        for (role, read) in [
            (ReadRole::R1, Some(&record.r1)),
            (ReadRole::R2, record.r2.as_ref()),
        ] {
            let Some(read) = read else { continue };
            let i = role.index();
            let end = template_end[i] as usize;
            self.counts.no_template_reads += u64::from(end == 0);
            let label = if end == 0 {
                "no-template"
            } else {
                three_prime[i].map_or("unresolved-3p", |k| ENDS[k])
            };
            *self
                .counts
                .boundary_support
                .entry((MATES[i], label, support))
                .or_default() += 1;
            let runs = aligned_runs(record, role);
            let bins = &mut self.counts.cycles[i];
            if !runs.is_empty() {
                let mut ranges = runs.iter().map(|(_, _, range)| range).peekable();
                let retained = mask.range(role);
                for raw in retained.start as usize..(retained.end as usize).min(read.sequence.len())
                {
                    while ranges.next_if(|r| r.end <= raw as u64).is_some() {}
                    let clipped = ranges.peek().is_none_or(|r| r.start > raw as u64);
                    for (end_id, bp) in [(0, raw + 1)]
                        .into_iter()
                        .chain(three_prime[i].map(|k| (k, end - raw)))
                    {
                        let point = bin(bins, role, end_id, bp);
                        point.clipped += u64::from(clipped);
                        point.clip_eligible += 1;
                    }
                }
            }

            for (source, interval, run) in runs {
                if !interval.is_certain() {
                    continue;
                }
                let orientation = source.orientation;
                let conv = match source.chemistry {
                    ChemistryComparison::C2T => Some(Conversion::C2T),
                    ChemistryComparison::G2A => Some(Conversion::G2A),
                    ChemistryComparison::Dna => None,
                };
                let ctg = reference
                    .contig_by_internal_id(source.contig_id)
                    .map_err(|e| e.to_string())?;
                for raw_offset in run.clone() {
                    let coord = if orientation.reverses(role) {
                        interval.reference_start + (run.end - 1 - raw_offset)
                    } else {
                        interval.reference_start + (raw_offset - run.start)
                    };
                    if !source.accepts(coord) || !mask.retains(role, raw_offset) {
                        continue;
                    }
                    let key = RawObservationKey { role, raw_offset };
                    if let Some((_, snapshot)) = &mut journal {
                        let anchors = &mut snapshot.anchors;
                        Anchor::append(anchors, key, source.contig_id, coord, orientation);
                    }
                    let (Some(raw), Some(conv)) = (record.raw_observation(key), conv) else {
                        continue;
                    };
                    let Some(base) = reference_strand_base(&raw, orientation) else {
                        continue;
                    };
                    let expected = reference
                        .base_at(ctg.base_offset + coord)
                        .map_err(|e| e.to_string())?
                        .to_ascii_uppercase();
                    if !matches!(base, b'A' | b'C' | b'G' | b'T')
                        || !matches!(expected, b'A' | b'C' | b'G' | b'T')
                    {
                        continue;
                    }
                    let (unconverted, converted_base) = conv.bases();
                    let convertible = expected == unconverted;
                    let converted = convertible && base == converted_base;
                    let mismatch = expected != base && !converted;
                    let context =
                        if !mismatch && convertible && observation_can_call(raw.quality - 33) {
                            match reference_context(reference, ctg, coord, conv)
                                .map_err(|e| e.to_string())?
                            {
                                Some(CytosineContext::Cg) => Some(0),
                                Some(CytosineContext::Chg) => Some(1),
                                Some(CytosineContext::Chh) => Some(2),
                                _ => None,
                            }
                        } else {
                            None
                        };
                    let offset = raw.raw_offset;
                    for (end_id, bp) in [(0, offset + 1)]
                        .into_iter()
                        .chain(three_prime[i].map(|k| (k, template_end[i] as usize - offset)))
                    {
                        let point = bin(bins, role, end_id, bp);
                        point.compared += 1;
                        point.mismatches += u64::from(mismatch);
                        if let Some(context) = context {
                            point.methylation[context][usize::from(converted)] += 1;
                        }
                    }
                }
            }
        }

        if let Some((writer, snapshot)) = journal {
            let bytes = postcard::to_allocvec(&snapshot).map_err(|e| e.to_string())?;
            self.max_snapshot = self.max_snapshot.max(bytes.len());
            writer
                .write_all(&(bytes.len() as u64).to_le_bytes())
                .map_err(io)?;
            writer.write_all(&bytes).map_err(io)?;
        }
        Ok(())
    }

    pub(super) fn finish(self) -> Result<PlacementProfile, String> {
        let snapshots = self
            .journal
            .map(|writer| writer.into_inner().map(NamedTempFile::into_temp_path))
            .transpose()
            .map_err(|e| io(e.into_error()))?;
        Ok(PlacementProfile {
            counts: self.counts,
            snapshots,
            max_snapshot: self.max_snapshot,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{AlignedOp, RawTemplateRead};

    fn anchor(start: u64, end: u64, coordinate: u64) -> Anchor {
        Anchor {
            role: ReadRole::R1,
            start,
            end,
            coordinate,
            reverse: false,
            contig: 0,
        }
    }

    /// The raw bases of one aligned interval.
    type Raw<'a> = &'a [(ReadRole, Range<u64>)];

    /// A pair of 12-base mates with the specified intervals of each source.
    fn pair(sources: &[&[Raw<'_>]]) -> FragmentRecord {
        let read = || RawTemplateRead {
            sequence: vec![b'A'; 12],
            quality: vec![b'I'; 12],
            template_end: 12,
        };
        let interval = |raw: &Raw<'_>| {
            let mut read_start = [None; 2];
            for (role, range) in *raw {
                read_start[role.index()] = Some(match role {
                    ReadRole::R1 => range.start,
                    ReadRole::R2 => range.end - 1,
                } as u32);
            }
            AlignedInterval {
                op: AlignedOp::Match { certain: false },
                length: (raw[0].1.end - raw[0].1.start) as u32,
                read_start,
                reference_start: 0,
            }
        };
        let source = |intervals: &&[Raw<'_>]| AlignedSource {
            contig_id: 0,
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::Dna,
            mapq: 0,
            tied: false,
            state_dependent: false,
            has_shared_coordinates: false,
            acceptance: None,
            intervals: intervals.iter().map(interval).collect(),
        };
        FragmentRecord {
            ordinal: 0,
            qname: b"r".to_vec(),
            r1: read(),
            r2: Some(read()),
            physical: Default::default(),
            equal_best_distinct_identity: false,
            search_limited: false,
            mapq: 0,
            sources: sources.iter().map(source).collect(),
        }
    }

    fn observe(record: &FragmentRecord, ends: FragmentEndIntervals) -> PlacementDiagnostics {
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("reference.fa");
        let artifact = temp.path().join("reference");
        std::fs::write(&fasta, ">c\nACGT\n").unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let mut diagnostics = PlacementDiagnostics::new(temp.path(), ends, false, [0; 2]).unwrap();
        let (_tmp, config, capacity, tracker) = crate::report::qc::test_config();
        let mut lengths = crate::report::qc::GroupSizes::new(&config, &capacity, &tracker).unwrap();
        diagnostics
            .observe(record, &reference, &mut lengths, &mut [0])
            .unwrap();
        diagnostics.counts.lengths.known = lengths.finish().unwrap();
        diagnostics
    }

    /// Raw offsets eligible for clipping and actually clipped.
    fn clipping(
        sources: &[&[Raw<'_>]],
        ends: FragmentEndIntervals,
    ) -> [(Vec<usize>, Vec<usize>); 2] {
        observe(&pair(sources), ends).counts.cycles.map(|ends| {
            let offsets = |field: fn(&DiagnosticCycle) -> u64| {
                ends[0]
                    .iter()
                    .enumerate()
                    .filter_map(|(raw, point)| (field(point) == 1).then_some(raw))
                    .collect()
            };
            (offsets(|p| p.clip_eligible), offsets(|p| p.clipped))
        })
    }

    fn clipped(sources: &[&[Raw<'_>]]) -> [Vec<usize>; 2] {
        clipping(sources, Default::default()).map(|(_, clipped)| clipped)
    }

    #[test]
    fn calibration_respects_both_shared_ranges_and_a_source_veto() {
        use crate::fragment_record::BaseAcceptance;
        let mut record = pair(&[&[&[(ReadRole::R1, 0..4)]]]);
        record.r1.sequence[..4].copy_from_slice(b"ACGT");
        let source = &mut record.sources[0];
        source.intervals[0].op = AlignedOp::Match { certain: true };
        source.chemistry = ChemistryComparison::C2T;
        source.acceptance = Some(BaseAcceptance::Shared(vec![1..2, 3..4]));
        let diagnostics = observe(&record, Default::default());
        let cycles = &diagnostics.counts.cycles[0][0];
        assert_eq!(cycles[0].compared, 0);
        assert_eq!(cycles[1].methylation[0], [1, 0]);
        assert_eq!(cycles[2].compared, 0);
        assert_eq!(cycles[3].compared, 1);

        record.sources[0].state_dependent = true;
        for acceptance in [
            record.sources[0].acceptance.take(),
            Some(BaseAcceptance::Unrivaled),
        ] {
            record.sources[0].acceptance = acceptance;
            let diagnostics = observe(&record, Default::default());
            assert!(diagnostics.counts.cycles[0][0]
                .iter()
                .all(|cycle| cycle.compared == 0));
        }
    }

    #[test]
    fn mates_are_separated_only_if_both_hold_template_bases() {
        let mut record = pair(&[&[&[(ReadRole::R1, 0..12)]]]);
        let count = |record: &FragmentRecord| {
            let lengths = observe(record, Default::default()).counts.lengths;
            assert!(lengths.known.iter().next().is_none());
            (lengths.separated, lengths.unresolved)
        };
        assert_eq!(count(&record), (1, 0));
        // R2 is all adapter, and then empty.
        let mate = record.r2.as_mut().unwrap();
        mate.template_end = 0;
        assert_eq!(count(&record), (0, 1));
        let mate = record.r2.as_mut().unwrap();
        mate.sequence.clear();
        mate.quality.clear();
        assert_eq!(count(&record), (0, 1));
        record.r2 = None;
        assert_eq!(count(&record), (0, 1));
    }

    #[test]
    fn clipping_counts_only_the_positions_retained_by_trim() {
        use crate::fragment_record::EndLengths;
        use ReadRole::{R1, R2};
        let ends = FragmentEndIntervals {
            trim: EndLengths([2, 1]),
            trim_3p: EndLengths([2, 3]),
            ..Default::default()
        };
        assert_eq!(
            clipping(&[&[&[(R1, 1..8)], &[(R2, 2..11)]]], ends),
            [((2..10).collect(), vec![8, 9]), ((1..9).collect(), vec![1])],
        );
    }

    #[test]
    fn raw_cycles_count_from_each_reads_own_ends_before_trimming() {
        let mut input = InputCycles::with_lengths([12, 12]);
        let mut record = pair(&[]);
        input.observe(&record);
        record.r1.sequence = b"AC".to_vec();
        record.r1.quality = b"!+".to_vec();
        record.r1.template_end = 1;
        input.observe(&record);
        let [five, three] = &input.0[0];
        assert_eq!(five[0].bases, [2, 0, 0, 0, 0]);
        assert_eq!(three[0].bases, [1, 1, 0, 0, 0]);
        assert_eq!(three[0].phred_sum, 50);
        assert_eq!(three[2].raw_bases, 1);
    }

    #[test]
    fn creates_snapshot_scratch_only_for_placement_comparisons() {
        let scratch = tempfile::tempdir().unwrap();
        let finish = |compare| {
            PlacementDiagnostics::new(scratch.path(), Default::default(), compare, [0; 2])
                .unwrap()
                .finish()
                .unwrap()
        };
        let plain = finish(false);
        assert!(plain.snapshots.is_none());
        assert!(std::fs::read_dir(scratch.path()).unwrap().next().is_none());
        let with_comparison = finish(true);
        let path = with_comparison.snapshots.as_ref().unwrap();
        assert!(path.is_file());
        drop(with_comparison);
        assert!(std::fs::read_dir(scratch.path()).unwrap().next().is_none());
    }

    #[test]
    fn clipped_cycles_lie_outside_every_interval() {
        use ReadRole::{R1, R2};
        // A 20-base fragment split into 2S6M and 1S1M3I5M2S. R1 ends inside
        // the insertion, so bases 10 and 11 are inserted but not clipped.
        assert_eq!(
            clipped(&[&[&[(R1, 2..8)]], &[&[(R1, 9..12)], &[(R2, 2..11)]]]),
            [vec![0, 1, 8], vec![0, 1, 11]]
        );
        // Nested and overlapping intervals can arrive out of read order.
        assert_eq!(
            clipped(&[&[&[(R1, 7..11)], &[(R1, 3..5)]], &[&[(R1, 1..8)]]]),
            [vec![0, 11], vec![]]
        );
        // One source with an interval for each mate.
        assert_eq!(
            clipped(&[&[&[(R1, 1..12)], &[(R2, 3..12)]]]),
            [vec![0], vec![0, 1, 2]]
        );
    }

    #[test]
    fn compare_same_raw_coordinate_not_alignment_endpoint_or_interval_overlap() {
        let original = [anchor(0, 20, 100)];
        assert_eq!(
            anchor_agreement(&original, &[anchor(5, 15, 105)]),
            (true, false)
        );
        assert_eq!(
            anchor_agreement(&original, &[anchor(5, 15, 106)]),
            (false, true)
        );
        assert_eq!(
            anchor_agreement(&original, &[anchor(20, 25, 115)]),
            (false, false)
        );
        assert_eq!(
            anchor_agreement(&original, &[anchor(1, 6, 101), anchor(12, 18, 610)]),
            (true, true)
        );
    }

    #[test]
    fn opposite_strands_are_not_the_same_anchor_and_reverse_runs_extend_safely() {
        let mut mapped = Vec::new();
        for n in 0..3 {
            Anchor::append(
                &mut mapped,
                RawObservationKey {
                    role: ReadRole::R2,
                    raw_offset: n,
                },
                2,
                2 - n,
                GenomicOrientation::Forward,
            );
        }
        assert_eq!(mapped.len(), 1);
        assert_eq!(mapped[0].at(2), Some(0));
        assert_eq!(mapped[0].at(3), None);
        let mut reversed = mapped.clone();
        reversed[0].reverse = false;
        assert_eq!(anchor_agreement(&mapped, &reversed), (false, true));
    }
}
