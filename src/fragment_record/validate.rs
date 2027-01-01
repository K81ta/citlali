//! Checks of FragmentRecords, from a file and before they are written.
//!
//! On reading, the decoder restores SEQ and QUAL from a single length and
//! checks the suffix against it. `validate_decoded` checks intervals against
//! the template bases and `validate_reference_bounds` checks the contig limits.
//! The column decoder has already refused invalid bases and qualities.
//! Neither the order of the intervals nor a base that is aligned twice is
//! looked for. For these a reader relies on the writer and the checksums.
//!
//! On writing, `validate_layout` checks every record. `ArtifactWriter::push`
//! adds `validate` and `validate_bases`, which also finds a base that is aligned
//! twice. Records of the mapper get these two only in debug builds and tests.

use super::artifact::ArtifactContig;
use super::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, FragmentRecord, RawTemplateRead,
};
use crate::input::ReadRole;

impl<B: std::ops::Deref<Target = [u8]>> FragmentRecord<B> {
    /// The structure of the record, without a look at its single bases.
    pub fn validate(&self) -> Result<(), String> {
        self.validate_name()?;
        for read in [Some(&self.r1), self.r2.as_ref()].into_iter().flatten() {
            if read.sequence.len() != read.quality.len() {
                return Err("SEQ and QUAL lengths differ".to_owned());
            }
            if read.template_end > read.sequence.len() as u64 {
                return Err("template end exceeds the read".to_owned());
            }
        }
        self.validate_sources()
    }

    pub(super) fn validate_decoded(&self, contigs: &[ArtifactContig]) -> Result<(), String> {
        self.validate_name()?;
        self.validate_sources()?;
        self.validate_reference_bounds(contigs)
    }

    fn validate_name(&self) -> Result<(), String> {
        if self.qname.is_empty() || self.qname.len() > 254 || self.qname.contains(&0) {
            return Err("invalid read name".to_owned());
        }
        Ok(())
    }

    fn validate_sources(&self) -> Result<(), String> {
        if self.sources.is_empty() && self.equal_best_distinct_identity {
            return Err("an unmapped fragment has a placement tie".to_owned());
        }
        self.sources
            .iter()
            .try_for_each(|s| self.validate_source(s))
    }

    fn validate_source(&self, source: &AlignedSource) -> Result<(), String> {
        if source.tied && !self.equal_best_distinct_identity {
            return Err("a source ties without a placement tie".to_owned());
        }
        if !source.intervals.iter().any(AlignedInterval::is_match) {
            return Err("a source has no aligned base".to_owned());
        }
        if let Some(BaseAcceptance::Shared(ranges)) = &source.acceptance
            && (ranges.is_empty() || ranges.iter().any(|range| range.start >= range.end))
        {
            return Err("invalid shared reference range".to_owned());
        }
        for interval in &source.intervals {
            self.validate_interval(source, interval)?;
        }
        Ok(())
    }

    fn validate_interval(
        &self,
        source: &AlignedSource,
        interval: &AlignedInterval,
    ) -> Result<(), String> {
        let length = u64::from(interval.length);
        if length == 0 || interval.reference_start.checked_add(length).is_none() {
            return Err("invalid aligned interval".to_owned());
        }
        if (interval.op == AlignedOp::Deletion) != (interval.read_start == [None; 2]) {
            return Err("aligned interval conflicts with its operation".to_owned());
        }
        for role in ReadRole::ALL {
            let Some(start) = interval.read_start[role.index()].map(u64::from) else {
                continue;
            };
            let end = self.raw_template_end(role);
            let inside = if source.orientation.reverses(role) {
                start < end && length <= start + 1
            } else {
                start + length <= end
            };
            if !inside {
                return Err("aligned interval exceeds the template bases".to_owned());
            }
        }
        Ok(())
    }

    /// The bytes of the reads, and that no base is aligned twice. The mapper
    /// guarantees both, so its records are checked only in debug builds and tests.
    pub(crate) fn validate_bases(&self) -> Result<(), String> {
        for role in ReadRole::ALL {
            let Some(read) = self.raw_read(role) else {
                continue;
            };
            validate_sequence(read)?;
            let sources = self.sources.iter();
            let mut ranges: Vec<_> = sources
                .flat_map(|source| source.read_ranges(role))
                .map(|(_, range)| range)
                .collect();
            ranges.sort_unstable_by_key(|range| range.start);
            if ranges.windows(2).any(|pair| pair[0].end > pair[1].start) {
                return Err("a read base is aligned twice".to_owned());
            }
        }
        Ok(())
    }

    pub(crate) fn validate_layout(&self, paired: bool) -> Result<(), String> {
        if paired != self.r2.is_some() {
            return Err("record layout differs from the library layout".to_owned());
        }
        Ok(())
    }

    pub(crate) fn validate_reference_bounds(
        &self,
        contigs: &[ArtifactContig],
    ) -> Result<(), String> {
        for source in &self.sources {
            let contig = usize::try_from(source.contig_id)
                .ok()
                .and_then(|index| contigs.get(index))
                .filter(|contig| contig.internal_id == source.contig_id)
                .ok_or("unknown contig ID in fragment record")?;
            if (source.intervals.iter()).any(|interval| interval.reference_end() > contig.length) {
                return Err("aligned interval exceeds contig length".to_owned());
            }
        }
        Ok(())
    }
}

fn validate_sequence(
    read: &RawTemplateRead<impl std::ops::Deref<Target = [u8]>>,
) -> Result<(), String> {
    if !read
        .sequence
        .iter()
        .all(|&base| crate::input::is_iupac_dna(base))
    {
        return Err("SEQ byte is not a valid IUPAC DNA base".to_owned());
    }
    if !quality_in_range(&read.quality) {
        return Err("QUAL byte outside Phred+33 range".to_owned());
    }
    Ok(())
}

/// Whether every quality byte is a Phred+33 character.
pub(super) fn quality_in_range(quality: &[u8]) -> bool {
    // Without an early exit the compiler can use vector instructions.
    quality
        .iter()
        .fold(true, |valid, q| valid & (33..=126).contains(q))
}
