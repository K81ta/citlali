use super::error::{invalid, resource, Result};
use super::resource::{plan_reference_resources, PrepareResourceRequest};
use crate::reference::CanonicalReference;
use crate::search::{SearchError, SearchSpace};
use std::path::Path;

pub(super) fn build_with_resources(
    root: &Path,
    resources: &PrepareResourceRequest,
    canonical: &CanonicalReference,
    selected: &[SearchSpace],
) -> Result<()> {
    let plan = plan_reference_resources(canonical.contigs(), selected, resources)?;
    let threads = plan.threads;
    let pool = (threads > 1 || plan.sharded)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .stack_size(2 * 1024 * 1024)
                .build()
        })
        .transpose()
        .map_err(|error| resource(format!("could not start index workers: {error}")))?;
    let build = || {
        selected.iter().try_for_each(|&space| {
            crate::search::build_component(root, canonical, space, threads, plan.sharded).map_err(
                |error| match error {
                    SearchError::Io(error) => error.into(),
                    SearchError::Resource(message) => resource(message),
                    SearchError::Invalid(message) => invalid(format!(
                        "{} search component: {message}",
                        space.directory_name()
                    )),
                },
            )
        })
    };
    match pool {
        Some(pool) => pool.install(build),
        None => build(),
    }
}
