//! Structural, catalog, and reference-bounds validation for untrusted FragmentRecords.

use super::artifact::ArtifactContig;
use super::{
    ChemistryComparison, FragmentRecord, MappingState, MapqEvidence, RawAtom, RawTemplateRead,
    RunSemanticCatalog, SamePhysicalInvariant,
};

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
        if matches!(self.state, MappingState::Unmapped) && self.representative.is_some() {
            return Err("unmapped state carries representative alignment".to_owned());
        }
        for annotation in &self.annotations {
            let read = self
                .raw_read(annotation.role)
                .ok_or("annotation lacks raw read")?;
            if annotation.raw_start >= annotation.raw_end
                || annotation.raw_end > read.sequence.len() as u64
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
            let mut seen = self.per_base(false);
            let mut repeated = false;
            // Call only for an atom that has passed `validate_atom`.
            let mut observe = |atom: RawAtom| {
                for raw in atom.observations() {
                    let base = &mut seen[raw.role.index()][raw.raw_offset as usize];
                    repeated |= std::mem::replace(base, true);
                }
            };
            for segment in &representative.segments {
                if segment.reference_range.start >= segment.reference_range.end
                    || segment.columns.is_empty()
                {
                    return Err("invalid representative segment".to_owned());
                }
                for &(atom, coordinate) in &segment.columns {
                    if atom.is_none() && coordinate.is_none() {
                        return Err("empty representative column".to_owned());
                    }
                    if coordinate.is_some_and(|value| !segment.reference_range.contains(&value)) {
                        return Err("representative column outside segment range".to_owned());
                    }
                    if let Some(atom) = atom {
                        self.validate_atom(atom)?;
                        observe(atom);
                    }
                }
            }
            for &atom in &representative.query_only_insertions {
                self.validate_atom(atom)?;
                observe(atom);
            }
            if repeated {
                return Err("representative repeats raw evidence".to_owned());
            }
        }
        if let Some(common) = &self.all_best
            && !common.raw_reference.is_empty()
        {
            let mut by_base = self.per_base(None);
            for invariant in &common.raw_reference {
                let raw = invariant.raw;
                if self.raw_observation(raw).is_none() {
                    return Err("all-best evidence exceeds Template intervals".to_owned());
                }
                if by_base[raw.role.index()][raw.raw_offset as usize]
                    .replace(invariant)
                    .is_some()
                {
                    return Err("all-best evidence repeats a raw observation".to_owned());
                }
            }
            for invariant in &common.raw_reference {
                if let SamePhysicalInvariant::Paired(partner) = invariant.same_physical {
                    if partner.role == invariant.raw.role
                        || usize::try_from(partner.raw_offset)
                            .ok()
                            .and_then(|offset| *by_base[partner.role.index()].get(offset)?)
                            .is_none_or(|other| {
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
            if component.methylation_withheld
                && component.assignment.chemistry == ChemistryComparison::Dna
            {
                return Err("DNA source cannot withhold methylation evidence".to_owned());
            }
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
            if component.assignment.pieces.is_empty() {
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

    /// One value for each raw base of R1 and R2 up to its Template end. The
    /// intervals must have passed `validate_read`.
    fn per_base<T: Clone>(&self, value: T) -> [Vec<T>; 2] {
        crate::input::ReadRole::ALL
            .map(|role| vec![value.clone(); self.raw_template_end(role) as usize])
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
        if catalog.library().paired != self.r2.is_some() {
            return Err("record layout differs from the library layout".to_owned());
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
            for (role, boundary) in crate::input::ReadRole::ALL
                .into_iter()
                .zip(common.endpoint_boundaries)
            {
                let Some(boundary) = boundary else { continue };
                let raw = self
                    .molecule_observation(role)
                    .and_then(|target| common.raw_reference.iter().find(|r| r.raw == target))
                    .and_then(|raw| raw.contig_id)
                    .ok_or("all-best boundary coordinate lacks contig ID")?;
                if boundary > contig_length(contigs, raw)? {
                    return Err("all-best boundary coordinate exceeds contig length".to_owned());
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
