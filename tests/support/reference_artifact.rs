use citlali::reference::CanonicalReference;
use citlali::search::{SearchIndex, SearchSpace, INDEX_FILE_NAME};
use std::path::Path;

pub fn check_artifact(root: &Path) -> Result<(String, [bool; 3]), Box<dyn std::error::Error>> {
    let reference = CanonicalReference::open(root)?;
    let mut present = [false; 3];
    for (slot, space) in present.iter_mut().zip(SearchSpace::ALL) {
        let path = root
            .join("search")
            .join(space.directory_name())
            .join(INDEX_FILE_NAME);
        if path.try_exists()? {
            SearchIndex::open(root, space, &reference)?;
            *slot = true;
        }
    }
    Ok((reference.reference_id().to_owned(), present))
}
