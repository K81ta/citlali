//! Sample and library identity attached to a sequencing input source.
use super::InputSource;
use std::fmt;
use std::sync::Arc;

#[derive(
    Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd, serde::Serialize, serde::Deserialize,
)]
pub struct SampleId(u64);

impl SampleId {
    pub const fn new(value: u64) -> Self {
        Self(value)
    }

    pub const fn get(self) -> u64 {
        self.0
    }
}

impl fmt::Display for SampleId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

#[derive(
    Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd, serde::Serialize, serde::Deserialize,
)]
pub struct LibraryId(u64);

impl LibraryId {
    pub const fn new(value: u64) -> Self {
        Self(value)
    }

    pub const fn get(self) -> u64 {
        self.0
    }
}

impl fmt::Display for LibraryId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt(f)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SampleLibraryAssignment {
    sample_id: SampleId,
    library_id: LibraryId,
    sample_label: Option<Arc<str>>,
    library_label: Option<Arc<str>>,
}

impl SampleLibraryAssignment {
    pub const fn new(sample_id: SampleId, library_id: LibraryId) -> Self {
        Self {
            sample_id,
            library_id,
            sample_label: None,
            library_label: None,
        }
    }

    pub fn with_sample_label(mut self, label: impl Into<Arc<str>>) -> Self {
        self.sample_label = Some(label.into());
        self
    }

    pub fn with_library_label(mut self, label: impl Into<Arc<str>>) -> Self {
        self.library_label = Some(label.into());
        self
    }

    pub const fn sample_id(&self) -> SampleId {
        self.sample_id
    }

    pub const fn library_id(&self) -> LibraryId {
        self.library_id
    }

    pub fn sample_label(&self) -> Option<&str> {
        self.sample_label.as_deref()
    }

    pub fn library_label(&self) -> Option<&str> {
        self.library_label.as_deref()
    }
}

#[derive(Clone, Debug)]
pub struct IdentifiedInputSource {
    source: InputSource,
    assignment: SampleLibraryAssignment,
}

impl InputSource {
    pub fn with_sample_library(self, assignment: SampleLibraryAssignment) -> IdentifiedInputSource {
        IdentifiedInputSource {
            source: self,
            assignment,
        }
    }
}

impl IdentifiedInputSource {
    pub fn source_id(&self) -> u64 {
        self.source.id()
    }

    pub fn assignment(&self) -> &SampleLibraryAssignment {
        &self.assignment
    }

    pub fn input_source(&self) -> &InputSource {
        &self.source
    }

    pub fn into_input_source(self) -> InputSource {
        self.source
    }
}

impl From<IdentifiedInputSource> for InputSource {
    fn from(value: IdentifiedInputSource) -> Self {
        value.source
    }
}
