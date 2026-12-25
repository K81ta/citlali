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

/// Status lines are informational; a closed or unwritable stderr stream must
/// not abort a workflow or turn a published result into a failed exit code.
pub(crate) fn status(message: impl std::fmt::Display) {
    use std::io::{self, Write};

    let _ = writeln!(io::stderr().lock(), "citlali: {message}");
}
