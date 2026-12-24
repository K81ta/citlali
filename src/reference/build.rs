use super::error::{invalid, resource, Result};
use super::resource::{
    plan_reference_resources, PrepareResourceRequest, ResourcePlanSummary, INDEX_WORKER_STACK_BYTES,
};
use crate::reference::CanonicalReference;
use crate::search::{SearchError, SearchSpace};
use rayon::prelude::*;
use std::path::Path;

pub(super) fn build_with_resources(
    root: &Path,
    resources: &PrepareResourceRequest,
    canonical: &CanonicalReference,
    selected: &[SearchSpace],
) -> Result<ResourcePlanSummary> {
    let plan = plan_reference_resources(canonical.contigs(), selected, resources)?;
    let workers = plan.summary.worker_count;
    let pool = (workers > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .stack_size(INDEX_WORKER_STACK_BYTES)
                .build()
        })
        .transpose()
        .map_err(|error| resource(format!("could not start index workers: {error}")))?;
    let build = |&space: &SearchSpace| {
        crate::search::build_component(root, canonical, space, workers).map_err(|error| match error
        {
            SearchError::Io(error) => error.into(),
            SearchError::Resource(message) => resource(message),
            SearchError::Invalid(message) => invalid(format!(
                "{} search component: {message}",
                space.directory_name()
            )),
        })
    };
    for batch in plan.batches {
        match &pool {
            Some(pool) => pool.install(|| batch.par_iter().try_for_each(build)),
            None => batch.iter().try_for_each(build),
        }?;
    }
    Ok(plan.summary)
}
