use super::error::{invalid, resource, Result};
use super::resource::{plan_reference_resources, PrepareResourceRequest};
use crate::reference::CanonicalReference;
use crate::search::{SearchError, SearchSpace};
use rayon::prelude::*;
use std::path::Path;

pub(super) fn build_with_resources(
    root: &Path,
    resources: &PrepareResourceRequest,
    canonical: &CanonicalReference,
    selected: &[SearchSpace],
) -> Result<()> {
    let plan = plan_reference_resources(canonical.contigs(), selected, resources)?;
    let threads = plan.threads;
    let pool = (threads > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .stack_size(2 * 1024 * 1024)
                .build()
        })
        .transpose()
        .map_err(|error| resource(format!("could not start index workers: {error}")))?;
    let build = |&space: &SearchSpace| {
        crate::search::build_component(root, canonical, space, threads).map_err(|error| match error
        {
            SearchError::Io(error) => error.into(),
            SearchError::Resource(message) => resource(message),
            SearchError::Invalid(message) => invalid(format!(
                "{} search component: {message}",
                space.directory_name()
            )),
        })
    };
    for group in plan.groups {
        match &pool {
            Some(pool) => pool.install(|| group.par_iter().try_for_each(build)),
            None => group.iter().try_for_each(build),
        }?;
    }
    Ok(())
}
