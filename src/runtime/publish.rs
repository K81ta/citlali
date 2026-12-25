//! Atomic staging directory publication.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use tempfile::{Builder, TempDir};

/// A sibling temporary directory that publishes atomically into `target`
/// and cleans itself up on drop if unpublished.
pub(crate) struct StagedDir {
    temp: TempDir,
    parent: PathBuf,
    target: PathBuf,
}

impl StagedDir {
    pub(crate) fn create(target: impl Into<PathBuf>, prefix: &str) -> io::Result<Self> {
        let (target, parent) = normalize_target(&target.into())?;
        let existing = require_absent_or_empty_dir(&target)?;
        if let Some(permissions) = &existing {
            require_owner_access(&target, permissions)?;
        }
        fs::create_dir_all(&parent)?;
        let mut builder = Builder::new();
        builder.prefix(prefix);
        // A new directory keeps this mode; the umask still applies. The stage
        // for an existing directory stays private until it takes over that
        // directory's mode, so access is never wider than the user chose.
        #[cfg(unix)]
        if existing.is_none() {
            builder.permissions(std::os::unix::fs::PermissionsExt::from_mode(0o777));
        }
        let temp = builder.tempdir_in(&parent).map_err(|error| {
            if existing.is_some()
                && matches!(
                    error.kind(),
                    io::ErrorKind::PermissionDenied | io::ErrorKind::ReadOnlyFilesystem
                )
            {
                unreplaceable(&target, &error)
            } else {
                error
            }
        })?;
        if let Some(permissions) = existing {
            probe_replaceable(&target, &temp.path().join("probe"))?;
            copy_permissions(temp.path(), permissions)?;
        }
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
        // Plain rename also works on filesystems without RENAME_NOREPLACE.
        // A racing nonempty directory (including a published result) cannot
        // be replaced. An empty directory created after this check can be.
        let existing = require_absent_or_empty_dir(&self.target)?;
        let existed_empty = existing.is_some();
        let staged_permissions = fs::metadata(self.temp.path())?.permissions();
        if let Some(permissions) = existing {
            copy_permissions(self.temp.path(), permissions)?;
        }
        if let Err(error) = publish_rename(self.temp.path(), &self.target, existed_empty) {
            // Recovery and cleanup still need access to the stage.
            let _ = copy_permissions(self.temp.path(), staged_permissions);
            return Err(error);
        }
        self.temp.disable_cleanup(true);
        // Atomic rename already made the published directory visible.
        // Parent directory sync improves durability where supported, but
        // must not turn a published directory into a reported failure.
        let _ = sync_directory(&self.parent);
        Ok(())
    }
}

fn normalize_target(target: &Path) -> io::Result<(PathBuf, PathBuf)> {
    let file_name = target.file_name().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "output path must end in a directory name: {}",
                target.display()
            ),
        )
    })?;
    let parent_opt = target
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty());
    let normalized = match parent_opt {
        Some(parent) => parent.join(file_name),
        None => PathBuf::from(file_name),
    };
    let parent = parent_opt.unwrap_or_else(|| Path::new(".")).to_path_buf();
    Ok((normalized, parent))
}

fn already_exists(target: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::AlreadyExists,
        format!("target already exists: {}", target.display()),
    )
}

pub(crate) fn require_absent(target: &Path) -> io::Result<()> {
    // A dangling symlink occupies the name too.
    match fs::symlink_metadata(target) {
        Ok(_) => Err(already_exists(target)),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error),
    }
}

fn is_plain_dir(metadata: &fs::Metadata) -> bool {
    let file_type = metadata.file_type();
    #[cfg(windows)]
    {
        use std::os::windows::fs::MetadataExt;
        const FILE_ATTRIBUTE_REPARSE_POINT: u32 = 0x0400;
        if (metadata.file_attributes() & FILE_ATTRIBUTE_REPARSE_POINT) != 0 {
            return false;
        }
    }
    file_type.is_dir() && !file_type.is_symlink()
}

fn is_empty_dir(target: &Path) -> io::Result<bool> {
    match fs::read_dir(target)?.next() {
        None => Ok(true),
        Some(Ok(_)) => Ok(false),
        Some(Err(error)) => Err(error),
    }
}

/// Returns the permissions of `target` if it is an existing plain empty
/// directory, `Ok(None)` if absent, and `Err(AlreadyExists)` for any other
/// entry (files, non-empty directories, symlinks, or Windows reparse points).
fn require_absent_or_empty_dir(target: &Path) -> io::Result<Option<fs::Permissions>> {
    match fs::symlink_metadata(target) {
        Ok(metadata) => {
            if is_plain_dir(&metadata) && is_empty_dir(target)? {
                Ok(Some(metadata.permissions()))
            } else {
                Err(already_exists(target))
            }
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(error) => Err(error),
    }
}

/// The stage takes over the mode of an existing directory, so that mode must
/// let its owner list, create, and remove files.
#[cfg(unix)]
fn require_owner_access(target: &Path, permissions: &fs::Permissions) -> io::Result<()> {
    use std::os::unix::fs::PermissionsExt;
    let mode = permissions.mode() & 0o7777;
    if mode & 0o700 == 0o700 {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::PermissionDenied,
        format!(
            "existing output directory {} has mode {mode:04o}, but its owner needs read, write, and search permission",
            target.display()
        ),
    ))
}

#[cfg(not(unix))]
fn require_owner_access(_target: &Path, _permissions: &fs::Permissions) -> io::Result<()> {
    Ok(())
}

#[cfg(unix)]
fn copy_permissions(staged: &Path, permissions: fs::Permissions) -> io::Result<()> {
    // Some filesystems have fixed modes and refuse every change.
    if fs::metadata(staged)?.permissions() == permissions {
        return Ok(());
    }
    fs::set_permissions(staged, permissions)
}

#[cfg(not(unix))]
fn copy_permissions(_staged: &Path, _permissions: fs::Permissions) -> io::Result<()> {
    Ok(())
}

fn unreplaceable(target: &Path, error: &io::Error) -> io::Error {
    io::Error::new(
        error.kind(),
        format!(
            "cannot replace existing output directory {} (if it is a mount point, pass a subdirectory inside it, e.g. {}): {error}",
            target.display(),
            target.join("sample").display()
        ),
    )
}

/// Move the empty `target` to `probe`, inside the stage, and back. A mount
/// point refuses this, as it would refuse the final rename after all the work.
/// Device numbers alone would miss a bind mount from the same filesystem.
fn probe_replaceable(target: &Path, probe: &Path) -> io::Result<()> {
    match fs::rename(target, probe) {
        Ok(()) => fs::rename(probe, target).map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "could not restore the empty output directory {} after checking that it can be replaced: {error}",
                    target.display()
                ),
            )
        }),
        // overlayfs cannot move a directory from a lower layer (such as a
        // container image) but can replace it.
        #[cfg(unix)]
        Err(error)
            if error.kind() == io::ErrorKind::CrossesDevices && on_parent_device(target)? =>
        {
            Ok(())
        }
        Err(error) => Err(unreplaceable(target, &error)),
    }
}

#[cfg(unix)]
fn on_parent_device(target: &Path) -> io::Result<bool> {
    use std::os::unix::fs::MetadataExt;
    let (_, parent) = normalize_target(target)?;
    Ok(fs::symlink_metadata(target)?.dev() == fs::metadata(parent)?.dev())
}

#[cfg(unix)]
fn publish_rename(staged: &Path, target: &Path, _existed_empty: bool) -> io::Result<()> {
    fs::rename(staged, target).map_err(|error| {
        if matches!(
            error.kind(),
            io::ErrorKind::DirectoryNotEmpty
                | io::ErrorKind::AlreadyExists
                | io::ErrorKind::NotADirectory
        ) {
            already_exists(target)
        } else {
            error
        }
    })
}

#[cfg(not(unix))]
fn publish_rename(staged: &Path, target: &Path, existed_empty: bool) -> io::Result<()> {
    if existed_empty {
        match fs::remove_dir(target) {
            Ok(()) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) if error.kind() == io::ErrorKind::DirectoryNotEmpty => {
                return Err(already_exists(target));
            }
            Err(error) => return Err(error),
        }
    }
    match fs::rename(staged, target) {
        Ok(()) => Ok(()),
        Err(error) => {
            if existed_empty && fs::symlink_metadata(target).is_err() {
                let _ = fs::create_dir(target);
            }
            if matches!(
                error.kind(),
                io::ErrorKind::DirectoryNotEmpty
                    | io::ErrorKind::AlreadyExists
                    | io::ErrorKind::NotADirectory
            ) {
                Err(already_exists(target))
            } else {
                Err(error)
            }
        }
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
        let full = root.path().join("full");
        fs::create_dir(&full).unwrap();
        fs::write(full.join("sentinel"), b"keep").unwrap();
        let error = match StagedDir::create(&full, ".citlali-test-") {
            Ok(_) => panic!("expected AlreadyExists"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read(full.join("sentinel")).unwrap(), b"keep");

        let file = root.path().join("file");
        fs::write(&file, b"keep").unwrap();
        let error = match StagedDir::create(&file, ".citlali-test-") {
            Ok(_) => panic!("expected AlreadyExists"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read(&file).unwrap(), b"keep");
    }

    #[test]
    fn publish_replaces_preexisting_empty_directory_including_trailing_slash() {
        let root = tempfile::tempdir().unwrap();
        for (name, with_slash) in [("empty", false), ("empty-slash", true)] {
            let target = root.path().join(name);
            fs::create_dir(&target).unwrap();
            let requested = if with_slash {
                PathBuf::from(format!("{}/", target.display()))
            } else {
                target.clone()
            };
            let staged = StagedDir::create(&requested, ".citlali-test-").unwrap();
            let staged_path = staged.path().to_path_buf();
            fs::write(staged.path().join("result.txt"), b"ok").unwrap();
            staged.publish().unwrap();
            assert!(!staged_path.exists());
            assert_eq!(fs::read(target.join("result.txt")).unwrap(), b"ok");
        }
    }

    #[test]
    fn drop_before_publish_preserves_preexisting_empty_directory() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("empty");
        fs::create_dir(&target).unwrap();
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        let staged_path = staged.path().to_path_buf();
        fs::write(staged.path().join("partial.txt"), b"partial").unwrap();
        drop(staged);
        assert!(!staged_path.exists());
        assert!(target.is_dir());
        assert_eq!(fs::read_dir(&target).unwrap().count(), 0);
    }

    #[test]
    fn publish_refuses_preexisting_empty_directory_that_becomes_nonempty() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("empty");
        fs::create_dir(&target).unwrap();
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        fs::write(staged.path().join("completed"), b"new").unwrap();
        fs::write(target.join("sentinel"), b"keep").unwrap();
        assert_eq!(
            staged.publish().unwrap_err().kind(),
            io::ErrorKind::AlreadyExists
        );
        assert_eq!(fs::read(target.join("sentinel")).unwrap(), b"keep");
        assert!(!target.join("completed").exists());
    }

    #[test]
    fn unreplaceable_directory_is_kept_and_error_suggests_a_subdirectory() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("out");
        fs::create_dir(&target).unwrap();
        let suggestion = target.join("sample").display().to_string();

        let error = probe_replaceable(&target, &root.path().join("missing/probe")).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::NotFound);
        assert!(error.to_string().contains(&suggestion), "{error}");
        assert!(target.is_dir());

        for kind in [
            io::ErrorKind::ResourceBusy,
            io::ErrorKind::CrossesDevices,
            io::ErrorKind::PermissionDenied,
        ] {
            let error = unreplaceable(&target, &io::Error::from(kind));
            assert_eq!(error.kind(), kind);
            let message = error.to_string();
            assert!(message.contains("mount point"), "{message}");
            assert!(message.contains(&suggestion), "{message}");
        }
    }

    #[cfg(unix)]
    fn mode(path: &Path) -> u32 {
        use std::os::unix::fs::PermissionsExt;
        fs::metadata(path).unwrap().permissions().mode() & 0o777
    }

    #[cfg(unix)]
    fn create_dir_with_mode(path: &Path, mode: u32) {
        use std::os::unix::fs::PermissionsExt;
        fs::create_dir(path).unwrap();
        fs::set_permissions(path, fs::Permissions::from_mode(mode)).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn publish_keeps_the_mode_of_an_existing_empty_directory() {
        let root = tempfile::tempdir().unwrap();
        // 0o777 would lose bits if the umask applied.
        for expected in [0o700, 0o750, 0o777] {
            let target = root.path().join(format!("before-{expected:o}"));
            create_dir_with_mode(&target, expected);
            let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
            assert_eq!(mode(staged.path()), expected);
            assert_eq!(fs::read_dir(staged.path()).unwrap().count(), 0);
            assert_eq!(mode(&target), expected);
            fs::write(staged.path().join("result.txt"), b"ok").unwrap();
            staged.publish().unwrap();
            assert_eq!(mode(&target), expected);
            assert_eq!(fs::read(target.join("result.txt")).unwrap(), b"ok");
        }

        let target = root.path().join("during");
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        create_dir_with_mode(&target, 0o700);
        staged.publish().unwrap();
        assert_eq!(mode(&target), 0o700);
    }

    #[cfg(unix)]
    #[test]
    fn create_refuses_an_existing_empty_directory_its_owner_cannot_write() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("read-only");
        create_dir_with_mode(&target, 0o500);
        let error = match StagedDir::create(&target, ".citlali-test-") {
            Ok(_) => panic!("expected PermissionDenied"),
            Err(error) => error,
        };
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert!(error.to_string().contains("mode 0500"), "{error}");
        assert_eq!(mode(&target), 0o500);
        assert_eq!(fs::read_dir(root.path()).unwrap().count(), 1);
    }

    #[test]
    fn create_rejects_paths_without_a_directory_name() {
        for target in ["", ".", "..", "/", "a/.."] {
            let error = match StagedDir::create(target, ".citlali-test-") {
                Ok(_) => panic!("expected InvalidInput for {target:?}"),
                Err(error) => error,
            };
            assert_eq!(error.kind(), io::ErrorKind::InvalidInput, "{target:?}");
        }
    }

    #[test]
    fn publish_preserves_nonempty_targets_and_replaces_empty_dir_created_during_staging() {
        let root = tempfile::tempdir().unwrap();
        let file = root.path().join("file");
        let empty = root.path().join("empty");
        let full = root.path().join("full");
        let [file_stage, empty_stage, full_stage] = [&file, &empty, &full].map(|target| {
            let staged = StagedDir::create(target, ".citlali-test-").unwrap();
            fs::write(staged.path().join("completed"), b"new").unwrap();
            staged
        });

        fs::write(&file, b"keep").unwrap();
        fs::create_dir(&empty).unwrap();
        fs::create_dir(&full).unwrap();
        fs::write(full.join("sentinel"), b"keep").unwrap();
        for staged in [file_stage, full_stage] {
            assert_eq!(
                staged.publish().unwrap_err().kind(),
                io::ErrorKind::AlreadyExists
            );
        }
        empty_stage.publish().unwrap();
        assert_eq!(fs::read(&file).unwrap(), b"keep");
        assert_eq!(fs::read(empty.join("completed")).unwrap(), b"new");
        assert_eq!(fs::read(full.join("sentinel")).unwrap(), b"keep");
        assert!(!full.join("completed").exists());
    }

    #[cfg(unix)]
    #[test]
    fn create_refuses_symlink_to_empty_directory_with_or_without_trailing_slash() {
        let root = tempfile::tempdir().unwrap();
        let real_empty = root.path().join("real-empty");
        fs::create_dir(&real_empty).unwrap();
        let link = root.path().join("link");
        std::os::unix::fs::symlink(&real_empty, &link).unwrap();
        for requested in [link.clone(), PathBuf::from(format!("{}/", link.display()))] {
            let error = match StagedDir::create(&requested, ".citlali-test-") {
                Ok(_) => panic!("expected AlreadyExists for {}", requested.display()),
                Err(error) => error,
            };
            assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        }
        assert!(fs::symlink_metadata(&link)
            .unwrap()
            .file_type()
            .is_symlink());
        assert_eq!(fs::read_dir(&real_empty).unwrap().count(), 0);
    }

    #[cfg(unix)]
    #[test]
    fn publish_preserves_a_dangling_symlink_created_during_staging() {
        let root = tempfile::tempdir().unwrap();
        let target = root.path().join("out");
        let staged = StagedDir::create(&target, ".citlali-test-").unwrap();
        let missing = root.path().join("missing");
        std::os::unix::fs::symlink(&missing, &target).unwrap();
        assert_eq!(
            staged.publish().unwrap_err().kind(),
            io::ErrorKind::AlreadyExists
        );
        assert_eq!(fs::read_link(target).unwrap(), missing);
        assert!(!missing.exists());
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
