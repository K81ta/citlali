pub(crate) mod budget;
pub(crate) mod cancel;
pub(crate) mod digest;
pub mod external_sort;
pub mod memory;
pub(crate) mod parser_io;
pub(crate) mod prefetch;
pub(crate) mod publish;
pub(crate) mod temp_arena;

/// Name the input at the operation that failed, keeping the operating system's reason.
pub(crate) fn input_file_error(
    kind: &str,
    path: &std::path::Path,
    error: std::io::Error,
) -> std::io::Error {
    std::io::Error::new(
        error.kind(),
        format!("cannot read {kind} {}: {error}", path.display()),
    )
}

/// A closed status stream must not prevent a workflow from publishing results.
pub(crate) fn status(message: impl std::fmt::Display) -> Result<(), String> {
    use std::io::{self, Write};

    match writeln!(io::stderr().lock(), "citlali: {message}") {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => Ok(()),
        Err(error) => Err(format!("write status to stderr: {error}")),
    }
}
