//! Read-end settings recorded in the FragmentRecord catalog.
use std::{fmt, str::FromStr};

use serde::{Deserialize, Serialize};

/// Lengths are in raw read order, independent of genomic orientation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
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

/// Preserve the presence of an explicit R2 value until the input layout is known.
#[derive(Debug, Clone, Copy)]
pub struct EndLengthArg {
    lengths: EndLengths,
    explicit_r2: bool,
}

impl FromStr for EndLengthArg {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        Ok(Self {
            lengths: value.parse()?,
            explicit_r2: value.contains(','),
        })
    }
}

impl EndLengthArg {
    pub(crate) fn for_input(self, paired: bool) -> Result<EndLengths, &'static str> {
        if paired {
            Ok(self.lengths)
        } else if self.explicit_r2 {
            Err("R1,R2 lengths require paired input; specify one length for single-end input")
        } else {
            Ok(EndLengths([self.lengths.0[0], 0]))
        }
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

/// Origin of the extra 3′ methylation exclusion, independent of placement trim.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum Ignore3pFrom {
    #[default]
    Read,
    Fragment,
}

impl Ignore3pFrom {
    pub(crate) fn is_read(&self) -> bool {
        *self == Self::Read
    }
}

/// Lengths left out of placement (trim) and additionally of methylation
/// calls (ignore), counted from the first and the last template base of each
/// read. The last template base precedes the adapter, if the read reaches it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FragmentEndIntervals {
    pub trim: EndLengths,
    pub ignore: EndLengths,
    pub trim_3p: EndLengths,
    pub ignore_3p: EndLengths,
    #[serde(default, skip_serializing_if = "Ignore3pFrom::is_read")]
    pub ignore_3p_from: Ignore3pFrom,
}

impl FragmentEndIntervals {
    pub(crate) fn methylation_exclusion_3p(self) -> [u64; 2] {
        std::array::from_fn(|i| u64::from(self.trim_3p.0[i]) + u64::from(self.ignore_3p.0[i]))
    }

    pub(crate) fn methylation_exclusion(self) -> [u64; 2] {
        std::array::from_fn(|i| u64::from(self.trim.0[i]) + u64::from(self.ignore.0[i]))
    }
}
