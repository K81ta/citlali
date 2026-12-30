//! Exact retained-cytosine thresholds for one molecular representative.

use std::{num::NonZeroU64, str::FromStr};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum NonConversionContext {
    #[default]
    Ch,
    Cpy,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
pub struct NonConversionRate {
    numerator: u64,
    denominator: u64,
}

const RANGE: &str = "expected a positive decimal up to 1 or a percentage up to 100%";
const PRECISION: &str = "rate is too precise to represent exactly";

impl NonConversionRate {
    pub fn new(numerator: u64, denominator: u64) -> Result<Self, &'static str> {
        Self::reduce(numerator.into(), denominator.into())
    }

    fn reduce(numerator: u128, denominator: u128) -> Result<Self, &'static str> {
        if numerator == 0 || numerator > denominator {
            return Err(RANGE);
        }
        let (mut a, mut b) = (numerator, denominator);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        Ok(Self {
            numerator: (numerator / a).try_into().map_err(|_| PRECISION)?,
            denominator: (denominator / a).try_into().map_err(|_| PRECISION)?,
        })
    }

    pub fn ratio(self) -> (u64, u64) {
        (self.numerator, self.denominator)
    }
}

impl std::fmt::Display for NonConversionRate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // CLI rates always terminate. Library callers can also supply e.g. 1/3.
        let denominator = u128::from(self.denominator);
        let scaled = u128::from(self.numerator) * 100;
        let mut value = (scaled / denominator).to_string();
        let mut remainder = scaled % denominator;
        if remainder != 0 {
            value.push('.');
            for _ in 0..64 {
                remainder *= 10;
                value.push(char::from(b'0' + (remainder / denominator) as u8));
                remainder %= denominator;
                if remainder == 0 {
                    break;
                }
            }
            if remainder != 0 {
                return write!(f, "{}/{}", self.numerator, self.denominator);
            }
        }
        write!(f, "{value}%")
    }
}

impl FromStr for NonConversionRate {
    type Err = &'static str;

    fn from_str(input: &str) -> Result<Self, Self::Err> {
        let (value, extra) = input.strip_suffix('%').map_or((input, 0), |s| (s, 2));
        let (whole, fraction) = match value.split_once('.') {
            Some((_, "")) => return Err(RANGE),
            Some(parts) => parts,
            None => (value, ""),
        };
        if !whole
            .bytes()
            .chain(fraction.bytes())
            .all(|b| b.is_ascii_digit())
        {
            return Err(RANGE);
        }
        let fraction = fraction.trim_end_matches('0');
        let digits = fraction.len() + extra;
        if digits > 38 {
            return Err(PRECISION);
        }
        let numerator = whole
            .bytes()
            .chain(fraction.bytes())
            .try_fold(0u128, |n, b| {
                n.checked_mul(10)?.checked_add(u128::from(b - b'0'))
            })
            .ok_or(RANGE)?;
        Self::reduce(numerator, 10u128.pow(digits as u32))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
pub struct NonConversionFilter {
    pub context: NonConversionContext,
    pub min_rate: NonConversionRate,
    pub min_retained: NonZeroU64,
}

impl Default for NonConversionFilter {
    fn default() -> Self {
        Self {
            context: NonConversionContext::Ch,
            min_rate: NonConversionRate {
                numerator: 1,
                denominator: 2,
            },
            min_retained: NonZeroU64::new(5).unwrap(),
        }
    }
}

impl NonConversionFilter {
    pub fn matches(self, retained: u64, callable: u64) -> bool {
        let (a, b) = self.min_rate.ratio();
        callable != 0
            && retained >= self.min_retained.get()
            && u128::from(retained) * u128::from(b) >= u128::from(callable) * u128::from(a)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal_and_percent_are_exact_and_canonical() {
        for (s, expected) in [
            (".5", (1, 2)),
            ("0.50", (1, 2)),
            ("050%", (1, 2)),
            ("1", (1, 1)),
            ("100.00%", (1, 1)),
            ("12.5%", (1, 8)),
            ("0.0000000000000000001", (1, 10_000_000_000_000_000_000)),
            ("0.00000000000363797880709171295166015625", (1, 1 << 38)),
        ] {
            assert_eq!(s.parse::<NonConversionRate>().unwrap().ratio(), expected);
        }
        for s in [
            "",
            ".",
            "1.",
            "%",
            "0",
            "0%",
            "50",
            "1.1",
            "100.1%",
            "NaN",
            "inf",
            "1e-1",
            "-1",
            "+1",
            " 1",
            "1 ",
            "5 %",
            "50%%",
            "1/2",
            "0.00000000000000000001",
            "0.000000000001818989403545856475830078125",
        ] {
            assert!(s.parse::<NonConversionRate>().is_err(), "{s}");
        }
        assert!(NonConversionRate::new(1, 0).is_err());
    }

    #[test]
    fn checks_both_inclusive_thresholds_without_rounding() {
        let mut filter = NonConversionFilter::default();
        for (m, n, expected) in [
            (0, 0, false),
            (4, 4, false),
            (3, 5, false),
            (5, 11, false),
            (5, 10, true),
            (5, 5, true),
            (500, 1001, false),
        ] {
            assert_eq!(filter.matches(m, n), expected);
        }
        filter.min_rate = NonConversionRate::new(u64::MAX - 1, u64::MAX).unwrap();
        assert!(filter.matches(u64::MAX - 1, u64::MAX));
        assert!(!filter.matches(u64::MAX - 2, u64::MAX));
    }
}
