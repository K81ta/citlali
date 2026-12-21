//! Lossless affine runs for the three repeated observation arrays in the wire record.
use std::{fmt, marker::PhantomData, ops::Range};

use serde::de::{Error as _, SeqAccess, Visitor};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

use super::super::{
    AllBestInvariant, BoundaryInvariant, EditRun, FragmentRelation, GenomicOrientation, RawAtom,
    RawObservationKey, RawReferenceInvariant, RepresentativeAlignment, RepresentativeSegment,
    SamePhysicalInvariant, SegmentTransitionKind,
};
use super::MAX_RECORD;
use crate::input::ReadRole;

type Column = (Option<RawAtom>, Option<u64>);

#[derive(Clone, Copy)]
struct Stride(u8);

impl Stride {
    fn step(start: u64, positive: bool, length: u64) -> Option<u64> {
        if positive {
            start.checked_add(length)
        } else {
            start.checked_sub(length)
        }
    }

    fn raw(self, key: RawObservationKey, length: u64) -> Option<RawObservationKey> {
        let positive = (self.0 & 1 == 0) == (key.role == ReadRole::R1);
        Some(RawObservationKey {
            raw_offset: Self::step(key.raw_offset, positive, length)?,
            ..key
        })
    }

    fn atom(self, atom: RawAtom, length: u64) -> Option<RawAtom> {
        Some(RawAtom {
            first: self.raw(atom.first, length)?,
            second: shift_optional(atom.second, |key| self.raw(key, length))?,
        })
    }

    fn reference(self, coordinate: Option<u64>, length: u64) -> Option<Option<u64>> {
        shift_optional(coordinate, |value| {
            Self::step(value, self.0 & 2 == 0, length)
        })
    }
}

fn shift_optional<T>(value: Option<T>, shift: impl FnOnce(T) -> Option<T>) -> Option<Option<T>> {
    match value {
        Some(value) => shift(value).map(Some),
        None => Some(None),
    }
}

trait Row: Clone + PartialEq {
    fn shift(&self, stride: Stride, offset: u64) -> Option<Self>;
}

impl Row for Column {
    fn shift(&self, stride: Stride, offset: u64) -> Option<Self> {
        Some((
            shift_optional(self.0, |atom| stride.atom(atom, offset))?,
            stride.reference(self.1, offset)?,
        ))
    }
}

impl Row for RawReferenceInvariant {
    fn shift(&self, stride: Stride, offset: u64) -> Option<Self> {
        let same_physical = match self.same_physical {
            SamePhysicalInvariant::Paired(key) => {
                SamePhysicalInvariant::Paired(stride.raw(key, offset)?)
            }
            value => value,
        };
        Some(Self {
            raw: stride.raw(self.raw, offset)?,
            reference_coordinate: stride.reference(self.reference_coordinate, offset)?,
            same_physical,
            ..self.clone()
        })
    }
}

impl Row for BoundaryInvariant {
    fn shift(&self, stride: Stride, offset: u64) -> Option<Self> {
        Some(Self {
            atom: stride.atom(self.atom, offset)?,
            reference_before: stride.reference(self.reference_before, offset)?,
            reference_after: stride.reference(self.reference_after, offset)?,
            ..self.clone()
        })
    }
}

#[derive(Serialize, Deserialize)]
struct Run<T> {
    length: usize,
    stride: u8,
    first: T,
}

#[derive(Clone)]
struct Runs<'a, T>(&'a [T]);

impl<'a, T: Row> Iterator for Runs<'a, T> {
    type Item = Run<&'a T>;

    fn next(&mut self) -> Option<Self::Item> {
        let first = self.0.first()?;
        let stride = self.0.get(1).and_then(|second| {
            (0..4).find(|&bits| first.shift(Stride(bits), 1).as_ref() == Some(second))
        });
        let length = stride.map_or(1, |bits| {
            self.0
                .iter()
                .enumerate()
                .skip(2)
                .take_while(|&(offset, row)| {
                    first.shift(Stride(bits), offset as u64).as_ref() == Some(row)
                })
                .count()
                + 2
        });
        self.0 = &self.0[length..];
        Some(Run {
            length,
            stride: stride.unwrap_or(0),
            first,
        })
    }
}

mod rows {
    use super::*;

    pub(super) fn serialize<T: Row + Serialize, S: Serializer>(
        rows: &[T],
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeSeq;
        let runs = Runs(rows);
        let mut seq = serializer.serialize_seq(Some(runs.clone().count()))?;
        for run in runs {
            seq.serialize_element(&run)?;
        }
        seq.end()
    }

    pub(super) fn deserialize<'de, T: Row + Deserialize<'de>, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Vec<T>, D::Error> {
        let mut rows = Vec::new();
        visit(deserializer, |run: Run<T>| {
            rows.try_reserve(run.length)
                .map_err(|_| "wire run allocation failed")?;
            let stride = Stride(run.stride);
            for i in 0..run.length {
                rows.push(
                    run.first
                        .shift(stride, i as u64)
                        .expect("admitted affine run"),
                );
            }
            Ok(())
        })?;
        Ok(rows)
    }

    pub(super) fn visit<'de, T, D, F>(deserializer: D, on_run: F) -> Result<usize, D::Error>
    where
        T: Row + Deserialize<'de>,
        D: Deserializer<'de>,
        F: FnMut(Run<T>) -> Result<(), &'static str>,
    {
        struct RunsVisitor<T, F>(F, PhantomData<T>);

        impl<'de, T, F> Visitor<'de> for RunsVisitor<T, F>
        where
            T: Row + Deserialize<'de>,
            F: FnMut(Run<T>) -> Result<(), &'static str>,
        {
            type Value = usize;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("bounded affine observation runs")
            }

            fn visit_seq<A: SeqAccess<'de>>(mut self, mut seq: A) -> Result<usize, A::Error> {
                let mut count = 0usize;
                while let Some(run) = seq.next_element::<Run<T>>()? {
                    if run.length == 0 || run.stride >= 4 {
                        return Err(A::Error::custom("invalid wire run"));
                    }
                    // Every row occupied at least one byte in the direct layout.
                    // Keep that ceiling before admitting the expanded allocation.
                    count = count
                        .checked_add(run.length)
                        .filter(|&n| n <= MAX_RECORD)
                        .ok_or_else(|| A::Error::custom("wire run expansion exceeds row limit"))?;
                    if run
                        .first
                        .shift(Stride(run.stride), (run.length - 1) as u64)
                        .is_none()
                    {
                        return Err(A::Error::custom("wire run coordinate overflow"));
                    }
                    (self.0)(run).map_err(A::Error::custom)?;
                }
                Ok(count)
            }
        }

        deserializer.deserialize_seq(RunsVisitor(on_run, PhantomData))
    }
}

pub(super) struct RowCount<T> {
    pub(super) count: usize,
    row: PhantomData<T>,
}

impl<'de, T: Row + Deserialize<'de>> Deserialize<'de> for RowCount<T> {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        Ok(Self {
            count: rows::visit(de, |_: Run<T>| Ok(()))?,
            row: PhantomData,
        })
    }
}

#[derive(Deserialize, Serialize)]
#[serde(remote = "RepresentativeSegment")]
struct WireSegment {
    contig_id: u64,
    orientation: GenomicOrientation,
    reference_range: Range<u64>,
    #[serde(with = "rows")]
    columns: Vec<Column>,
    edit_runs: Vec<EditRun>,
}

mod segments {
    use super::*;

    pub(super) fn serialize<S: Serializer>(
        segments: &[RepresentativeSegment],
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        #[derive(Serialize)]
        #[serde(transparent)]
        struct SegmentRef<'a>(#[serde(with = "WireSegment")] &'a RepresentativeSegment);
        serializer.collect_seq(segments.iter().map(SegmentRef))
    }

    pub(super) fn deserialize<'de, D: Deserializer<'de>>(
        de: D,
    ) -> Result<Vec<RepresentativeSegment>, D::Error> {
        #[derive(Deserialize)]
        #[serde(transparent)]
        struct Segment(#[serde(with = "WireSegment")] RepresentativeSegment);

        struct SegmentVisitor;

        impl<'de> Visitor<'de> for SegmentVisitor {
            type Value = Vec<RepresentativeSegment>;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a sequence of representative segments")
            }

            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
                let mut segments = Vec::new();
                while let Some(Segment(segment)) = seq.next_element()? {
                    segments.push(segment);
                }
                Ok(segments)
            }
        }

        de.deserialize_seq(SegmentVisitor)
    }
}

#[derive(Deserialize, Serialize)]
#[serde(remote = "RepresentativeAlignment")]
struct WireRepresentative {
    relation: FragmentRelation,
    objective_score: i64,
    query_only_insertions: Vec<RawAtom>,
    #[serde(with = "segments")]
    segments: Vec<RepresentativeSegment>,
    transitions: Vec<SegmentTransitionKind>,
}

#[derive(Deserialize, Serialize)]
#[serde(remote = "AllBestInvariant")]
struct WireCommon {
    segment_piece_counts: Option<Vec<usize>>,
    transitions: Option<Vec<SegmentTransitionKind>>,
    #[serde(with = "rows")]
    raw_reference: Vec<RawReferenceInvariant>,
    #[serde(with = "rows")]
    boundaries: Vec<BoundaryInvariant>,
}

macro_rules! optional {
    ($module:ident, $native:ident, $wire:literal) => {
        pub(super) mod $module {
            use super::*;

            pub(in crate::fragment_record::artifact) fn serialize<S: Serializer>(
                value: &Option<$native>,
                serializer: S,
            ) -> Result<S::Ok, S::Error> {
                #[derive(Serialize)]
                #[serde(transparent)]
                struct Borrowed<'a>(#[serde(with = $wire)] &'a $native);
                value.as_ref().map(Borrowed).serialize(serializer)
            }

            pub(in crate::fragment_record::artifact) fn deserialize<'de, D: Deserializer<'de>>(
                de: D,
            ) -> Result<Option<$native>, D::Error> {
                #[derive(Deserialize)]
                #[serde(transparent)]
                struct Owned(#[serde(with = $wire)] $native);
                Option::<Owned>::deserialize(de).map(|value| value.map(|value| value.0))
            }
        }
    };
}
optional!(
    representative,
    RepresentativeAlignment,
    "WireRepresentative"
);
optional!(common, AllBestInvariant, "WireCommon");

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Serialize, Deserialize)]
    #[serde(transparent)]
    struct Columns(#[serde(with = "rows")] Vec<Column>);

    fn key(role: ReadRole, raw_offset: u64) -> RawObservationKey {
        RawObservationKey { role, raw_offset }
    }

    #[test]
    fn affine_runs_preserve_pairs_direction_gaps_and_arbitrary_coordinates() {
        let mut columns: Vec<_> = (0..64)
            .map(|i| {
                (
                    Some(RawAtom {
                        first: key(ReadRole::R1, i),
                        second: Some(key(ReadRole::R2, 63 - i)),
                    }),
                    Some(9_000_000 - i),
                )
            })
            .collect();
        columns.push((None, Some(7)));
        columns.push((None, Some(8)));
        columns.push((
            Some(RawAtom {
                first: key(ReadRole::R2, 15),
                second: None,
            }),
            None,
        ));
        columns.push((
            Some(RawAtom {
                first: key(ReadRole::R2, 14),
                second: None,
            }),
            Some(u64::MAX),
        ));
        columns.push((None, Some(1)));
        let encoded = postcard::to_allocvec(&Columns(columns.clone())).unwrap();
        assert!(encoded.len() < postcard::to_allocvec(&columns).unwrap().len() / 4);
        let count = postcard::from_bytes::<RowCount<Column>>(&encoded)
            .unwrap()
            .count;
        assert_eq!(count, columns.len());
        let decoded = postcard::from_bytes::<Columns>(&encoded).unwrap();
        assert_eq!(decoded.0, columns);
    }

    #[test]
    fn preflight_rejects_invalid_runs_without_expansion() {
        let malformed: [Run<Column>; 5] = [
            Run {
                length: 0,
                stride: 0,
                first: (None, Some(0)),
            },
            Run {
                length: 1,
                stride: 4,
                first: (None, Some(0)),
            },
            Run {
                length: 2,
                stride: 2,
                first: (None, Some(0)),
            },
            Run {
                length: 2,
                stride: 0,
                first: (None, Some(u64::MAX)),
            },
            Run {
                length: MAX_RECORD + 1,
                stride: 0,
                first: (None, None),
            },
        ];
        for run in malformed {
            let encoded = postcard::to_allocvec(&[run].as_slice()).unwrap();
            assert!(postcard::from_bytes::<RowCount<Column>>(&encoded).is_err());
            assert!(postcard::from_bytes::<Columns>(&encoded).is_err());
        }
    }
}
