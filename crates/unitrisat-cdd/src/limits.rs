//! Limits for the linear programs of a thread.

use std::{
    cell::RefCell,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

/// When the linear programs within [`limited`] have to end.
#[derive(Clone, Debug, Default)]
pub struct Limits {
    /// At this time.
    pub deadline: Option<Instant>,
    /// Once this is true.
    pub stop: Option<Arc<AtomicBool>>,
}

struct Active {
    limits: Limits,
    /// Whether a linear program was ended.
    reached: bool,
}

thread_local! {
    static ACTIVE: RefCell<Option<Active>> = const { RefCell::new(None) };
}

/// Puts the previous limits back, also when unwinding.
struct Restore(Option<Active>);

impl Drop for Restore {
    fn drop(&mut self) {
        let previous = self.0.take();
        // Fails only while the thread ends, when no limits matter.
        let _ = ACTIVE.try_with(|active| active.replace(previous));
    }
}

fn scope<R>(active: Option<Active>, run: impl FnOnce() -> R) -> (R, bool) {
    let _restore = Restore(ACTIVE.replace(active));
    let result = run();
    let reached = ACTIVE.with_borrow(|active| active.as_ref().is_some_and(|a| a.reached));
    (result, reached)
}

/// Runs `run`, whose calls of [`solve_lp`](crate::solve_lp) on this thread
/// end with [`CddError::Interrupted`](crate::CddError::Interrupted) once one
/// of `limits` is reached. Also returns whether that happened. The limits are
/// checked before each pivot, and replace those of an enclosing call.
pub fn limited<R>(limits: Limits, run: impl FnOnce() -> R) -> (R, bool) {
    let reached = false;
    scope(Some(Active { limits, reached }), run)
}

/// Runs `run` without the limits of an enclosing [`limited`].
pub fn unlimited<R>(run: impl FnOnce() -> R) -> R {
    scope(None, run).0
}

/// Whether the current linear program has to end; remembers a yes.
pub(crate) fn reached() -> bool {
    ACTIVE.with_borrow_mut(|active| {
        let Some(Active { limits, reached }) = active else {
            return false;
        };
        let stop = limits.stop.as_ref();
        let now = stop.is_some_and(|stop| stop.load(Ordering::SeqCst))
            || limits.deadline.is_some_and(|end| Instant::now() >= end);
        *reached |= now;
        now
    })
}
