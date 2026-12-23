//! Cooperative CLI cancellation. Library entry points do not install handlers.
#[cfg(target_os = "linux")]
use std::sync::atomic::{AtomicUsize, Ordering};

#[cfg(target_os = "linux")]
static REQUESTED: AtomicUsize = AtomicUsize::new(0);

#[cfg(target_os = "linux")]
pub(crate) fn install() -> std::io::Result<()> {
    use signal_hook::{
        consts::{SIGINT, SIGTERM},
        flag,
    };
    for signal in [SIGINT, SIGTERM] {
        flag::register_usize(signal, &REQUESTED, signal as usize)?;
    }
    Ok(())
}

#[inline]
pub(crate) fn check() -> Result<(), &'static str> {
    #[cfg(target_os = "linux")]
    if REQUESTED.load(Ordering::Relaxed) != 0 {
        return Err("workflow cancelled");
    }
    Ok(())
}

// Called only on CLI failure, after workflow-owned values and workers are gone.
// Preserve the wait status of an interrupted process, not just a nonzero exit
// code. In particular, Bash checks whether its foreground command got SIGINT.
#[cfg(target_os = "linux")]
pub(crate) fn terminate_if_requested() {
    let signal = REQUESTED.load(Ordering::Relaxed);
    if signal != 0 {
        let _ = signal_hook::low_level::emulate_default_handler(signal as i32);
    }
}
