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
