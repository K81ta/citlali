//! Structural, catalog, and reference-bounds validation for untrusted FragmentRecords.

use super::artifact::ArtifactContig;
use super::{
    BaseEvent, EvidenceRole, FragmentRecord, MappingState, MapqEvidence, MapqStatus, RawAtom,
    RawTemplateRead, RunSemanticCatalog, SamePhysicalInvariant,
};

impl super::RepresentativeAlignment {
    pub(super) fn max_validation_observations(&self) -> usize {
        self.segments
            .iter()
            .fold(self.query_only_insertions.len(), |sum, s| {
                sum.saturating_add(s.columns.len())
            })
            .saturating_mul(2)
    }
}

impl FragmentRecord {
    pub fn validate(&self) -> Result<(), String> {
        if self.qname.is_empty() || self.qname.len() > 254 || self.qname.contains(&0) {
            return Err("invalid owned QNAME".to_owned());
        }
        validate_read(&self.r1)?;
        if let Some(r2) = &self.r2 {
            validate_read(r2)?;
        }
        if self.state == MappingState::Unmapped
            && (self.mapq_evidence.is_some() || self.equal_best_distinct_identity)
        {
            return Err("unmapped state carries MAPQ evidence or a placement tie".to_owned());
        }
        let compare_competitor = |evidence: MapqEvidence| {
            evidence
                .best_competitor_score
                .map(|score| score.cmp(&evidence.best_score))
        };
        if let Some(order) = self.mapq_evidence.and_then(compare_competitor) {
            if order.is_gt() {
                return Err("fragment MAPQ competitor score exceeds the selected score".to_owned());
            }
            if order.is_eq() != self.equal_best_distinct_identity {
                return Err(
                    "fragment MAPQ competitor score conflicts with the placement tie".to_owned(),
                );
            }
        }
        if self.state != MappingState::Mapped && self.mapq_status != MapqStatus::NotApplicable {
            return Err("MAPQ status conflicts with placement state".to_owned());
        }
        if self.state == MappingState::Mapped && self.mapq_status == MapqStatus::NotApplicable {
            return Err("Mapped placement lacks MAPQ status".to_owned());
        }
        if matches!(self.state, MappingState::Unmapped) && self.representative.is_some() {
            return Err("unmapped state carries representative alignment".to_owned());
        }
        if self.equal_best_distinct_identity
            && matches!(self.mapq_status, MapqStatus::Calibrated(q) if q > 0)
        {
            return Err("distinct equal-best placement carries nonzero MAPQ".to_owned());
        }
        for annotation in &self.annotations {
            let read = self
                .raw_read(annotation.role)
                .ok_or("annotation lacks raw read")?;
            if annotation.raw_start >= annotation.raw_end
                || annotation.raw_end > read.sequence.len() as u64
                || (annotation.terminal_technical && !annotation.technical)
            {
                return Err("invalid owned observation annotation".to_owned());
            }
        }
        if let Some(representative) = &self.representative {
            if representative.segments.is_empty()
                || representative.transitions.len() != representative.segments.len() - 1
            {
                return Err("invalid representative topology".to_owned());
            }
            let mut observations = Vec::with_capacity(representative.max_validation_observations());
            for segment in &representative.segments {
                if segment.reference_range.start >= segment.reference_range.end
                    || segment.columns.is_empty()
                {
                    return Err("invalid representative segment".to_owned());
                }
                let mut column_index = 0usize;
                for run in &segment.edit_runs {
                    let length = usize::try_from(run.length).map_err(|_| "edit run overflow")?;
                    if length == 0 {
                        return Err("empty representative edit run".to_owned());
                    }
                    let end = column_index
                        .checked_add(length)
                        .ok_or("edit run overflow")?;
                    let columns = segment
                        .columns
                        .get(column_index..end)
                        .ok_or("edit runs exceed representative columns")?;
                    for &(atom, coordinate) in columns {
                        let valid_shape = match run.event {
                            BaseEvent::Insertion => atom.is_some() && coordinate.is_none(),
                            BaseEvent::Deletion => atom.is_none() && coordinate.is_some(),
                            _ => atom.is_some() && coordinate.is_some(),
                        };
                        if !valid_shape
                            || coordinate
                                .is_some_and(|value| !segment.reference_range.contains(&value))
                        {
                            return Err("representative column conflicts with edit event or range"
                                .to_owned());
                        }
                        if let Some(atom) = atom {
                            self.validate_atom(atom)?;
                            observations.extend(atom.observations());
                        }
                    }
                    column_index = end;
                }
                if column_index != segment.columns.len() {
                    return Err("edit runs omit representative columns".to_owned());
                }
            }
            for &atom in &representative.query_only_insertions {
                self.validate_atom(atom)?;
                observations.extend(atom.observations());
            }
            observations.sort_unstable();
            if observations.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err("representative repeats raw evidence".to_owned());
            }
        }
        if let Some(common) = &self.all_best {
            let mut raw: Vec<_> = common.raw_reference.iter().collect();
            raw.sort_unstable_by_key(|value| value.raw);
            if raw.windows(2).any(|pair| pair[0].raw == pair[1].raw) {
                return Err("all-best evidence repeats a raw observation".to_owned());
            }
            for invariant in &common.raw_reference {
                if self.raw_observation(invariant.raw).is_none() {
                    return Err("all-best evidence exceeds Template intervals".to_owned());
                }
                if let SamePhysicalInvariant::Paired(partner) = invariant.same_physical {
                    if partner.role == invariant.raw.role
                        || raw
                            .binary_search_by_key(&partner, |value| value.raw)
                            .ok()
                            .is_none_or(|i| {
                                let other = raw[i];
                                other.same_physical != SamePhysicalInvariant::Paired(invariant.raw)
                                    || other.contig_id != invariant.contig_id
                                    || other.reference_coordinate != invariant.reference_coordinate
                                    || other.orientation != invariant.orientation
                            })
                    {
                        return Err("all-best paired observations are not reciprocal".to_owned());
                    }
                }
            }
            let mut boundaries: Vec<_> = common.boundaries.iter().map(|b| b.atom).collect();
            boundaries.sort_unstable();
            if boundaries.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err("invalid all-best boundary evidence".to_owned());
            }
            for atom in boundaries {
                self.validate_atom(atom)?;
            }
        }
        let invalid_evidence = match self.state {
            MappingState::Mapped => self.representative.is_none() || self.all_best.is_none(),
            MappingState::Unmapped => self.all_best.is_some(),
        };
        if invalid_evidence {
            return Err("owned mapping evidence conflicts with placement state".to_owned());
        }
        let segments = self
            .representative
            .as_ref()
            .map(|placement| &placement.segments[..])
            .unwrap_or(&[]);
        if self.component_confidence.len() != segments.len() {
            return Err("component confidence differs from selected source topology".to_owned());
        }
        for (component, segment) in self.component_confidence.iter().zip(segments) {
            if let Some(order) = compare_competitor(component.evidence.placement) {
                if order.is_gt() {
                    return Err(
                        "component MAPQ competitor score exceeds the selected score".to_owned()
                    );
                }
                if order.is_eq() && !self.equal_best_distinct_identity {
                    return Err(
                        "component MAPQ competitor ties without a fragment placement tie"
                            .to_owned(),
                    );
                }
            }
            if component.mapq_status == MapqStatus::NotApplicable
                || (self.equal_best_distinct_identity
                    && matches!(component.mapq_status, MapqStatus::Calibrated(q) if q > 0))
                || component.assignment.pieces.is_empty()
            {
                return Err("component confidence conflicts with selected placement".to_owned());
            }
            for piece in &component.assignment.pieces {
                if piece.reference_range.is_empty()
                    || piece.reference_range.start < segment.reference_range.start
                    || piece.reference_range.end > segment.reference_range.end
                    || piece.shared_reference_range.as_ref().is_some_and(|shared| {
                        shared.is_empty()
                            || shared.start < piece.reference_range.start
                            || shared.end > piece.reference_range.end
                    })
                    || piece.raw_intervals.is_empty()
                {
                    return Err("invalid component assignment endpoints".to_owned());
                }
                for raw in &piece.raw_intervals {
                    let read = self
                        .raw_read(raw.role)
                        .ok_or("component assignment lacks raw read")?;
                    if raw.interval.start >= raw.interval.end
                        || raw.interval.end > read.sequence.len() as u64
                    {
                        return Err("invalid component raw assignment interval".to_owned());
                    }
                }
            }
        }
        Ok(())
    }

    fn validate_atom(&self, atom: RawAtom) -> Result<(), String> {
        if atom
            .second
            .is_some_and(|second| second <= atom.first || second.role == atom.first.role)
            || atom
                .observations()
                .any(|raw| self.raw_observation(raw).is_none())
        {
            return Err("invalid owned raw atom".to_owned());
        }
        Ok(())
    }

    pub(crate) fn validate_catalog(&self, catalog: &RunSemanticCatalog) -> Result<(), String> {
        let source = catalog
            .source(self.fragment_id.source_id())
            .map_err(|error| error.to_string())?;
        if source.roles.contains(&EvidenceRole::R2) != self.r2.is_some() {
            return Err("owned read roles differ from source catalog".to_owned());
        }
        Ok(())
    }

    pub(crate) fn validate_reference_bounds(
        &self,
        contigs: &[ArtifactContig],
    ) -> Result<(), String> {
        if let Some(representative) = &self.representative {
            for (segment, component) in representative
                .segments
                .iter()
                .zip(&self.component_confidence)
            {
                let length = contig_length(contigs, segment.contig_id)?;
                if segment.reference_range.end > length {
                    return Err("representative segment exceeds contig length".to_owned());
                }
                for piece in &component.assignment.pieces {
                    if piece.reference_range.end > length
                        || piece
                            .shared_reference_range
                            .as_ref()
                            .is_some_and(|shared| shared.end > length)
                    {
                        return Err("component assignment exceeds contig length".to_owned());
                    }
                }
            }
        }
        if let Some(common) = &self.all_best {
            for invariant in &common.raw_reference {
                match (invariant.contig_id, invariant.reference_coordinate) {
                    (Some(contig_id), coordinate) => {
                        let length = contig_length(contigs, contig_id)?;
                        if coordinate.is_some_and(|pos| pos >= length) {
                            return Err(
                                "all-best reference coordinate exceeds contig length".to_owned()
                            );
                        }
                    }
                    (None, Some(_)) => {
                        return Err("all-best reference coordinate lacks contig ID".to_owned());
                    }
                    (None, None) => {}
                }
            }
            for boundary in &common.boundaries {
                match boundary.contig_id {
                    Some(contig_id) => {
                        let length = contig_length(contigs, contig_id)?;
                        if boundary.reference_before.is_some_and(|pos| pos > length)
                            || boundary.reference_after.is_some_and(|pos| pos > length)
                        {
                            return Err(
                                "all-best boundary coordinate exceeds contig length".to_owned()
                            );
                        }
                        if boundary
                            .reference_before
                            .zip(boundary.reference_after)
                            .is_some_and(|(before, after)| before > after)
                        {
                            return Err("all-best boundary coordinates are inverted".to_owned());
                        }
                    }
                    None => {
                        if boundary.reference_before.is_some() || boundary.reference_after.is_some()
                        {
                            return Err("all-best boundary coordinate lacks contig ID".to_owned());
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

fn contig_length(contigs: &[ArtifactContig], contig_id: u64) -> Result<u64, String> {
    let index = usize::try_from(contig_id).map_err(|_| "invalid contig ID".to_owned())?;
    contigs
        .get(index)
        .filter(|contig| contig.internal_id == contig_id)
        .map(|contig| contig.length)
        .ok_or_else(|| "unknown contig ID in fragment record".to_owned())
}

fn validate_read(read: &RawTemplateRead) -> Result<(), String> {
    if read.sequence.is_empty() {
        return Err("owned SEQ is empty".to_owned());
    }
    if read
        .sequence
        .iter()
        .any(|&base| !crate::input::is_iupac_dna(base))
    {
        return Err("owned SEQ byte is not a valid IUPAC DNA base".to_owned());
    }
    if read.sequence.len() != read.quality.len() {
        return Err("owned SEQ/QUAL lengths differ".to_owned());
    }
    if read.quality.iter().any(|&q| !(33..=126).contains(&q)) {
        return Err("owned QUAL byte outside Phred+33 range".to_owned());
    }
    let len = read.sequence.len() as u64;
    let mut previous = 0_u64;
    for range in &read.template_intervals {
        if range.start >= range.end || range.end > len || range.start < previous {
            return Err("owned Template intervals are invalid".to_owned());
        }
        previous = range.end;
    }
    Ok(())
}
