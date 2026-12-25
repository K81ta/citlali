use std::fs::File;
use std::io::Write as _;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::runtime::digest::Sha256Writer;

const BINS: [&str; 5] = ["<100", "100-149", "150-299", ">=300", "unknown_length"];

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub(super) enum LengthBin {
    Under100,
    From100,
    From150,
    From300,
    Unknown,
}

impl LengthBin {
    pub(super) fn of(length: Option<u64>) -> Self {
        match length {
            Some(0..100) => Self::Under100,
            Some(100..150) => Self::From100,
            Some(150..300) => Self::From150,
            Some(_) => Self::From300,
            None => Self::Unknown,
        }
    }
}

/// Fixed-size counters: [groups, M, U].
#[derive(Default)]
pub(super) struct LengthCpg([(u64, u64, u64); BINS.len()]);

impl LengthCpg {
    pub(super) fn record(&mut self, bin: LengthBin, methylated: u64, unmethylated: u64) {
        let bucket = &mut self.0[bin as usize];
        bucket.0 += u64::from(methylated != 0 || unmethylated != 0);
        bucket.1 += methylated;
        bucket.2 += unmethylated;
    }

    pub(super) fn finish(self, path: &Path, expected: [u64; 2]) -> Result<[u8; 32], String> {
        let observed = self
            .0
            .iter()
            .fold([0, 0], |[m, u], &(_, a, b)| [m + a, u + b]);
        if observed != expected {
            return Err(format!(
                "fragment-length CpG totals {observed:?} differ from final totals {expected:?}"
            ));
        }
        let write = || -> std::io::Result<[u8; 32]> {
            let mut file = Sha256Writer::new(File::create_new(path)?);
            writeln!(file, "fragment_length_bin\tcontributing_complete_groups\tmethylated_cpg_calls\tunmethylated_cpg_calls\tmethylated_fraction")?;
            for (bin, (groups, methylated, unmethylated)) in BINS.into_iter().zip(self.0) {
                write!(file, "{bin}\t{groups}\t{methylated}\t{unmethylated}\t")?;
                let total = u128::from(methylated) + u128::from(unmethylated);
                let rounded = u128::from(methylated) * 1_000_000 + total / 2;
                if let Some(scaled) = rounded.checked_div(total) {
                    writeln!(file, "{}.{:06}", scaled / 1_000_000, scaled % 1_000_000)?;
                } else {
                    writeln!(file, ".")?;
                }
            }
            file.get_ref().sync_all()?;
            Ok(file.digest())
        };
        write().map_err(|error| {
            format!(
                "write fragment-length methylation {}: {error}",
                path.display()
            )
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn boundaries_fall_in_the_upper_bin() {
        for (length, bin) in [
            (None, 4),
            (Some(0), 0),
            (Some(99), 0),
            (Some(100), 1),
            (Some(149), 1),
            (Some(150), 2),
            (Some(299), 2),
            (Some(300), 3),
            (Some(u64::MAX), 3),
        ] {
            assert_eq!(LengthBin::of(length) as usize, bin);
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("report.tsv");
        let mut report = LengthCpg::default();
        report.record(LengthBin::Under100, 0, 0);
        report.record(LengthBin::Unknown, 2, 1);
        report.finish(&path, [2, 1]).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("<100\t0\t0\t0\t.\n"));
        assert!(text.contains("unknown_length\t1\t2\t1\t0.666667\n"));
        let mismatch = dir.path().join("mismatch.tsv");
        assert!(LengthCpg::default().finish(&mismatch, [1, 0]).is_err());
        assert!(!mismatch.exists());
    }
}
