use std::fs::File;
use std::io::Write as _;
use std::path::Path;

use crate::runtime::digest::Sha256Writer;

const COMPLETE_BINS: [&str; 5] = ["<100", "100-149", "150-299", ">=300", "unknown_length"];
const PARTIAL: usize = COMPLETE_BINS.len();

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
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

    pub(super) fn from_tag(tag: u8) -> Result<Self, String> {
        match tag {
            0 => Ok(Self::Under100),
            1 => Ok(Self::From100),
            2 => Ok(Self::From150),
            3 => Ok(Self::From300),
            4 => Ok(Self::Unknown),
            _ => Err("invalid temporary fragment-length category".into()),
        }
    }
}

/// Fixed-size counters: [complete groups, M, U]. A partial call has no group count.
#[derive(Default)]
pub(super) struct LengthCpg([(u64, u64, u64); PARTIAL + 1]);

impl LengthCpg {
    pub(super) fn record_complete(&mut self, bin: LengthBin, methylated: u64, unmethylated: u64) {
        let bucket = &mut self.0[bin as usize];
        bucket.0 += u64::from(methylated != 0 || unmethylated != 0);
        bucket.1 += methylated;
        bucket.2 += unmethylated;
    }

    pub(super) fn record_partial(&mut self, methylated: bool) {
        let bucket = &mut self.0[PARTIAL];
        if methylated {
            bucket.1 += 1;
        } else {
            bucket.2 += 1;
        }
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
            for (idx, (groups, methylated, unmethylated)) in self.0.into_iter().enumerate() {
                let bin = COMPLETE_BINS.get(idx).copied().unwrap_or("partial_call");
                write!(file, "{bin}\t")?;
                if idx == PARTIAL {
                    write!(file, ".")?;
                } else {
                    write!(file, "{groups}")?;
                }
                write!(file, "\t{methylated}\t{unmethylated}\t")?;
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
    fn boundaries_and_partial_sites_have_separate_bins() {
        for (length, tag) in [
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
            assert_eq!(LengthBin::of(length), LengthBin::from_tag(tag).unwrap());
        }
        assert!(LengthBin::from_tag(5).is_err());
        assert_eq!(std::mem::size_of::<LengthCpg>(), 144);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("report.tsv");
        let mut report = LengthCpg::default();
        report.record_complete(LengthBin::Under100, 0, 0);
        report.record_complete(LengthBin::Unknown, 2, 1);
        report.record_partial(false);
        report.finish(&path, [2, 2]).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("<100\t0\t0\t0\t.\n"));
        assert!(text.contains("unknown_length\t1\t2\t1\t0.666667\n"));
        assert!(text.contains("partial_call\t.\t0\t1\t0.000000\n"));
        let mismatch = dir.path().join("mismatch.tsv");
        assert!(LengthCpg::default().finish(&mismatch, [1, 0]).is_err());
        assert!(!mismatch.exists());
    }
}
