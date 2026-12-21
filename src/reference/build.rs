use super::contigs::ContigHeader;
use super::error::{invalid, resource, Result};
use super::resource::{
    plan_reference_resources, PrepareResourceRequest, ResourcePlanSummary, INDEX_WORKER_STACK_BYTES,
};
use crate::reference::{CanonicalReference, CompleteSearchComponent, Manifest, SearchComponent};
use crate::search::{SearchError, SearchSpace};
use rayon::prelude::*;
use std::path::Path;

pub(super) fn build_with_resources(
    root: &Path,
    resources: &PrepareResourceRequest,
    manifest: &mut Manifest,
    header: &ContigHeader,
    reference_digest: [u8; 32],
    selected: &[SearchSpace],
) -> Result<ResourcePlanSummary> {
    let plan = plan_reference_resources(header, selected, resources)?;
    let canonical = CanonicalReference::from_generated(root, &manifest.reference, header)?;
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
    let base_count = manifest.reference.base_count;
    let build = |&space: &SearchSpace| {
        crate::search::build_component(
            root,
            &canonical,
            reference_digest,
            space,
            base_count,
            workers,
        )
        .map(|built| (space, built))
        .map_err(|error| match error {
            SearchError::Io(error) => error.into(),
            SearchError::Resource(message) => resource(message),
            SearchError::Invalid(message) => invalid(format!(
                "{} search component: {message}",
                space.directory_name()
            )),
        })
    };
    for batch in plan.batches {
        let built: Result<Vec<_>> = match &pool {
            Some(pool) => pool.install(|| batch.par_iter().map(build).collect()),
            None => batch.iter().map(build).collect(),
        };
        for (space, built) in built? {
            *manifest_component_mut(manifest, space) =
                SearchComponent::Complete(CompleteSearchComponent {
                    bytes: built.bytes,
                    sha256: built.sha256,
                });
        }
    }
    Ok(plan.summary)
}

fn manifest_component_mut(manifest: &mut Manifest, space: SearchSpace) -> &mut SearchComponent {
    match space {
        SearchSpace::Dna => &mut manifest.components.dna,
        SearchSpace::C2t => &mut manifest.components.c2t,
        SearchSpace::G2a => &mut manifest.components.g2a,
    }
}
