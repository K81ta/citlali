//! Content-identified mapping policies recorded in the FragmentRecord catalog.
use std::{fmt, str::FromStr};

use serde::{Deserialize, Serialize};

use super::catalog::{invalid, SemanticDigest, SemanticError};

/// Lengths are in raw read order, independent of genomic orientation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EndLengths(pub [u32; 2]);

impl FromStr for EndLengths {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        let parse = |s: &str| {
            s.parse::<u32>().map_err(|_| {
                "expected a nonnegative length or two comma-separated lengths in R1,R2 order"
            })
        };
        Ok(Self(match value.split_once(',') {
            Some((r1, r2)) => [parse(r1)?, parse(r2)?],
            None => [parse(value)?; 2],
        }))
    }
}

impl fmt::Display for EndLengths {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [r1, r2] = self.0;
        write!(f, "{r1}")?;
        if r1 != r2 {
            write!(f, ",{r2}")?;
        }
        Ok(())
    }
}

/// Typed end settings shared by fragment interpretation and CpG exclusion.
/// Only the catalog boundary depends on the v1 policy-name encoding.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct FragmentEndIntervals {
    pub(crate) primer: EndLengths,
    pub(crate) mbias: EndLengths,
    pub(crate) primer_3p: EndLengths,
    pub(crate) mbias_3p: EndLengths,
}

impl FragmentEndIntervals {
    const PREFIX: &str = "fragment-end-intervals-v1/p=";

    pub(crate) fn annotation_name(self) -> String {
        let mut name = format!("{}{}/m={}", Self::PREFIX, self.primer, self.mbias);
        if self.primer_3p != EndLengths::default() || self.mbias_3p != EndLengths::default() {
            use std::fmt::Write as _;
            write!(name, "/p3={}/m3={}", self.primer_3p, self.mbias_3p)
                .expect("writing to a String cannot fail");
        }
        name
    }

    pub(crate) fn from_annotation(policy: &PolicyIdentity) -> Result<Self, &'static str> {
        let Some(settings) = policy.name.strip_prefix(Self::PREFIX) else {
            return Ok(Self::default());
        };
        let invalid = "invalid fragment end-interval policy";
        let (primer, mbias) = settings.split_once("/m=").ok_or(invalid)?;
        let (mbias, three_prime) = mbias
            .split_once("/p3=")
            .map_or((mbias, None), |(value, rest)| (value, Some(rest)));
        let (primer_3p, mbias_3p) = if let Some(settings) = three_prime {
            let (primer, mbias) = settings.split_once("/m3=").ok_or(invalid)?;
            (
                primer.parse().map_err(|_| invalid)?,
                mbias.parse().map_err(|_| invalid)?,
            )
        } else {
            (EndLengths::default(), EndLengths::default())
        };
        Ok(Self {
            primer: primer.parse().map_err(|_| invalid)?,
            mbias: mbias.parse().map_err(|_| invalid)?,
            primer_3p,
            mbias_3p,
        })
    }

    pub(crate) fn methylation_exclusion_3p(self) -> [u64; 2] {
        std::array::from_fn(|i| u64::from(self.primer_3p.0[i]) + u64::from(self.mbias_3p.0[i]))
    }

    pub(crate) fn methylation_exclusion(self) -> [u64; 2] {
        std::array::from_fn(|i| u64::from(self.primer.0[i]) + u64::from(self.mbias.0[i]))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PolicyIdentity {
    pub name: String,
    pub parameters: SemanticDigest,
}

impl PolicyIdentity {
    pub(super) fn validate(&self) -> Result<(), SemanticError> {
        if self.name.is_empty() {
            return Err(invalid("policy identity requires a name"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MappingPolicyProvenance {
    pub calibration: Option<CalibrationProvenance>,
    pub fragment_interpretation: PolicyIdentity,
    pub annotation: PolicyIdentity,
    pub search: PolicyIdentity,
    pub alignment: PolicyIdentity,
    pub decision: PolicyIdentity,
    pub validity_floor: PolicyIdentity,

    pub mapq_policy: PolicyIdentity,
    pub base_event_schema: PolicyIdentity,
}

impl MappingPolicyProvenance {
    pub(super) fn validate(&self) -> Result<(), SemanticError> {
        for revision in [
            &self.fragment_interpretation,
            &self.annotation,
            &self.search,
            &self.alignment,
            &self.decision,
            &self.validity_floor,
            &self.mapq_policy,
            &self.base_event_schema,
        ] {
            revision.validate()?;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalibrationProvenance {
    pub model_sha256: [u8; 32],
    /// Mapping policy used to train the model, distinct from its current application.
    pub training_policy: [u8; 32],
    pub split_sha256: [[u8; 32]; 3],
    pub split_fragments: [u64; 3],
    pub description: String,
}

#[cfg(test)]
mod end_interval_tests {
    use super::*;

    #[test]
    fn policy_preserves_asymmetric_three_prime_settings_on_replay() {
        let original = FragmentEndIntervals {
            primer: EndLengths([6, 7]),
            mbias: EndLengths([1, 2]),
            primer_3p: EndLengths([3, 4]),
            mbias_3p: EndLengths([0, 5]),
        };
        let mut identity = PolicyIdentity {
            name: original.annotation_name(),
            parameters: [0; 32],
        };
        assert_eq!(
            FragmentEndIntervals::from_annotation(&identity),
            Ok(original)
        );
        assert_eq!(original.methylation_exclusion(), [7, 9]);
        assert_eq!(original.methylation_exclusion_3p(), [3, 9]);
        identity.name.truncate(identity.name.find("/m3=").unwrap());
        assert!(FragmentEndIntervals::from_annotation(&identity).is_err());

        let no_three_prime = FragmentEndIntervals {
            primer: original.primer,
            mbias: original.mbias,
            ..FragmentEndIntervals::default()
        };
        identity.name = no_three_prime.annotation_name();
        assert_eq!(
            FragmentEndIntervals::from_annotation(&identity),
            Ok(no_three_prime)
        );
    }
}
