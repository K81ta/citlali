//! Mapping and calibration deliver the same bounded, ordered record stream.
use crate::fragment_record::artifact::ArtifactWriter;
use crate::fragment_record::MappingSummary;
use crate::input::FastqInput;
use crate::mapper::runtime::{
    open_captured_input, run_captured_input, MapperRunContext, MappingInput, RuntimeConfig,
    RuntimeError, RuntimeStats,
};

use super::DownstreamConsumers;

pub(super) struct RunOutput<'a> {
    pub(super) downstream: DownstreamConsumers<'a>,
    pub(super) archive: Option<ArtifactWriter>,
    pub(super) tally: MappingSummary,
    pub(super) paired: bool,
}

pub(super) fn mapping_input(
    sources: Vec<FastqInput>,
    config: RuntimeConfig,
) -> Result<MappingInput, String> {
    open_captured_input(sources, config).map_err(|e| e.to_string())
}

impl RunOutput<'_> {
    pub(super) fn map(
        &mut self,
        input: MappingInput,
        context: MapperRunContext<'_>,
    ) -> Result<RuntimeStats, RuntimeError> {
        run_captured_input(input, context, |captured| {
            let record = captured.as_record();
            match &mut self.archive {
                Some(writer) => writer.push_captured(&captured)?,
                None => {
                    record.validate_layout(self.paired)?;
                    self.tally.push(record);
                }
            }
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::record(&captured);
            self.downstream.consume(record)
        })
    }
}
