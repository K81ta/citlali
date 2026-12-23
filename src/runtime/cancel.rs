//! Cooperative CLI cancellation. Library entry points do not install handlers.
#[cfg(target_os = "linux")]
use std::sync::atomic::{AtomicBool, Ordering};

#[cfg(target_os = "linux")]
static REQUESTED: AtomicBool = AtomicBool::new(false);

#[cfg(target_os = "linux")]
pub(crate) fn install() -> std::io::Result<()> {
    use signal_hook::{
        consts::{SIGINT, SIGTERM},
        flag,
    };
    for signal in [SIGINT, SIGTERM] {
        flag::register(signal, &REQUESTED)?;
    }
    Ok(())
}

#[inline]
pub(crate) fn check() -> Result<(), &'static str> {
    #[cfg(target_os = "linux")]
    if REQUESTED.load(Ordering::Relaxed) {
        return Err("workflow cancelled");
    }
    Ok(())
}
