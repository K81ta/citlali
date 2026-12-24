//! Atomic staging directory publication.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use tempfile::{Builder, TempDir};

/// A sibling temporary directory that publishes atomically into `target`
/// without overwriting an existing path, and cleans itself up on drop if
/// unpublished.
pub(crate) struct StagedDir {
    temp: TempDir,
    parent: PathBuf,
    target: PathBuf,
}

impl StagedDir {
    pub(crate) fn create(target: impl Into<PathBuf>, prefix: &str) -> io::Result<Self> {
        let target = target.into();
        // Match the final no-replace rename: even a dangling symlink occupies the path.
        match fs::symlink_metadata(&target) {
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    format!("target already exists: {}", target.display()),
                ));
            }
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
        let parent = target
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."))
            .to_path_buf();
        fs::create_dir_all(&parent)?;
        Self::in_parent(target, parent, prefix)
    }

    // Called by prepare after it acquires the lock and verifies filesystem
    // support using its canonical parent and target paths.
    pub(crate) fn in_parent(target: PathBuf, parent: PathBuf, prefix: &str) -> io::Result<Self> {
        let mut builder = Builder::new();
        builder.prefix(prefix);
        // The published directory keeps this mode; the umask still applies.
        #[cfg(unix)]
        builder.permissions(std::os::unix::fs::PermissionsExt::from_mode(0o777));
        let temp = builder.tempdir_in(&parent)?;
        Ok(Self {
            temp,
            parent,
            target,
        })
    }

    pub(crate) fn path(&self) -> &Path {
        self.temp.path()
    }

    pub(crate) fn parent(&self) -> &Path {
        &self.parent
    }

    pub(crate) fn publish(mut self) -> io::Result<()> {
        self.try_publish()
    }

    /// Keep ownership of the staging directory on failure so its caller may
    /// recover a completed file before the rest of the stage is discarded.
    pub(crate) fn try_publish(&mut self) -> io::Result<()> {
        crate::runtime::cancel::check().map_err(io::Error::other)?;
        renamore::rename_exclusive(self.temp.path(), &self.target)?;
        self.temp.disable_cleanup(true);
        // Atomic rename already made the published directory visible.
        // Parent directory sync improves durability where supported, but
        // must not turn a published directory into a reported failure.
        let _ = sync_directory(&self.parent);
        Ok(())
    }
}

#[cfg(unix)]
pub(crate) fn sync_directory(path: &Path) -> io::Result<()> {
    let directory = fs::File::open(path)?;
    match directory.sync_all() {
        Ok(()) => Ok(()),
        Err(error)
            if matches!(
                error.kind(),
                io::ErrorKind::Unsupported | io::ErrorKind::InvalidInput
            ) =>
        {
            Ok(())
        }
        Err(error) => Err(error),
    }
}

#[cfg(not(unix))]
pub(crate) fn sync_directory(_path: &Path) -> io::Result<()> {
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn publish_moves_staged_directory_atomically() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("nested/out");
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        let staged_path = staged.path().to_path_buf();
        fs::write(staged.path().join("result.txt"), b"ok").unwrap();
        assert!(!target.exists());
        staged.publish().unwrap();
        assert!(!staged_path.exists());
        assert_eq!(fs::read(target.join("result.txt")).unwrap(), b"ok");
    }

    #[test]
    fn drop_before_publish_cleans_up_staged_directory() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("out");
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        let staged_path = staged.path().to_path_buf();
        fs::write(staged.path().join("partial.txt"), b"partial").unwrap();
        drop(staged);
        assert!(!staged_path.exists());
        assert!(!target.exists());
    }

    #[test]
    fn create_refuses_preexisting_target() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("existing");
        fs::create_dir(&target).unwrap();
        let error = match StagedDir::create(&target, ".citlali-test-") {
            Ok(_) => panic!("expected AlreadyExists"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
    }
    #[cfg(unix)]
    #[test]
    fn create_refuses_dangling_target_symlink() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("output");
        let missing = root.path().join("missing");
        std::os::unix::fs::symlink(&missing, &target).unwrap();
        let error = match StagedDir::create(&target, ".citlali-test-") {
            Ok(_) => panic!("expected AlreadyExists"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read_link(target).unwrap(), missing);
        assert!(!missing.exists());
    }
}
