// The original q-gram solver and its in-memory fixtures are retained for
// differential tests. All serialized components use the syncmer layout.
#[cfg(test)]
pub(crate) mod batch;
#[cfg(test)]
mod builder;
mod cursor;
mod format;
pub(crate) mod meth;
mod runtime;

use std::fmt;
use std::io;

pub const INDEX_FILE_NAME: &str = "index.bin";

#[derive(Debug)]
pub enum SearchError {
    Io(io::Error),
    Resource(String),
    Invalid(String),
}

impl fmt::Display for SearchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "I/O error: {error}"),
            Self::Resource(message) => write!(f, "resource error: {message}"),
            Self::Invalid(message) => f.write_str(message),
        }
    }
}

impl std::error::Error for SearchError {}

impl From<io::Error> for SearchError {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}

pub type Result<T> = std::result::Result<T, SearchError>;

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize,
)]
pub enum SearchSpace {
    Dna,
    C2t,
    G2a,
}

impl SearchSpace {
    pub const ALL: [Self; 3] = [Self::Dna, Self::C2t, Self::G2a];

    pub fn directory_name(self) -> &'static str {
        match self {
            Self::Dna => "dna",
            Self::C2t => "c2t",
            Self::G2a => "g2a",
        }
    }

    #[cfg(test)]
    pub(crate) const fn radix(self) -> u32 {
        match self {
            Self::Dna => 4,
            Self::C2t | Self::G2a => 3,
        }
    }

    pub(crate) fn digit(self, raw: u8) -> Option<u8> {
        match (self, raw.to_ascii_uppercase()) {
            (_, b'A') | (Self::G2a, b'G') => Some(0),
            (_, b'C') | (Self::C2t, b'T') => Some(1),
            (_, b'G') | (Self::G2a, b'T') => Some(2),
            (Self::Dna, b'T') => Some(3),
            _ => None,
        }
    }
}

/// The index may have been omitted during preparation or removed afterwards.
pub(crate) fn index_file_error(
    space: SearchSpace,
    path: &std::path::Path,
    source: io::Error,
) -> io::Error {
    let error = crate::runtime::input_file_error("search index", path, source);
    if error.kind() != io::ErrorKind::NotFound {
        return error;
    }
    let indexes = match space {
        SearchSpace::Dna => "dna",
        SearchSpace::C2t | SearchSpace::G2a => "meth",
    };
    io::Error::new(error.kind(), format!("{error}. Run `citlali prepare --indexes {indexes}` on the original FASTA in a new output directory."))
}

pub(crate) use cursor::ContigCursor;
pub(crate) use format::{build_memory_bound, index_path};
pub(crate) use meth::build_component;
pub use runtime::SearchIndex;
