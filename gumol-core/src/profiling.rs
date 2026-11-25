//! Calling-thread wall times for the opt-in `step-profiling` build.

#[cfg(feature = "step-profiling")]
use std::{
    cell::RefCell,
    collections::BTreeMap,
    marker::PhantomData,
    rc::Rc,
    time::{Duration, Instant},
};

#[cfg(feature = "step-profiling")]
type Sections = BTreeMap<&'static str, (u64, Duration)>;

#[cfg(feature = "step-profiling")]
#[derive(Default)]
struct Totals {
    accounted: Duration,
    sections: Sections,
}

#[cfg(feature = "step-profiling")]
thread_local! { static TOTALS: RefCell<Totals> = RefCell::default(); }

/// A lexical section. Nested sections must finish before their parent.
#[must_use = "keep the guard alive for the duration of the measured operation"]
pub struct Span {
    #[cfg(feature = "step-profiling")]
    name: &'static str,
    #[cfg(feature = "step-profiling")]
    started: Instant,
    #[cfg(feature = "step-profiling")]
    previously_accounted: Duration,
    #[cfg(feature = "step-profiling")]
    thread: PhantomData<Rc<()>>,
}

/// Start a section on this thread. Ordinary builds compile out the clock reads.
#[inline]
pub fn span(name: &'static str) -> Span {
    #[cfg(feature = "step-profiling")]
    {
        let previously_accounted = TOTALS.with_borrow(|totals| totals.accounted);
        Span {
            name,
            started: Instant::now(),
            previously_accounted,
            thread: PhantomData,
        }
    }
    #[cfg(not(feature = "step-profiling"))]
    {
        let _ = name;
        Span {}
    }
}

impl Drop for Span {
    #[inline]
    fn drop(&mut self) {
        #[cfg(feature = "step-profiling")]
        {
            let elapsed = self.started.elapsed();
            TOTALS.with_borrow_mut(|totals| {
                // Child spans already contributed their wall time to the same window.
                let children = totals
                    .accounted
                    .checked_sub(self.previously_accounted)
                    .expect("cumulative section time is monotonic");
                let exclusive = elapsed
                    .checked_sub(children)
                    .expect("profiling spans must finish in reverse opening order");
                totals.accounted += exclusive;
                let (calls, time) = totals.sections.entry(self.name).or_default();
                *calls += 1;
                *time += exclusive;
            });
        }
    }
}

/// Drain this thread's call counts and exclusive durations at a boundary between sections.
#[cfg(feature = "step-profiling")]
pub fn take() -> BTreeMap<&'static str, (u64, Duration)> {
    TOTALS.with_borrow_mut(|totals| std::mem::take(&mut totals.sections))
}

#[cfg(all(test, feature = "step-profiling"))]
mod tests {
    use super::*;

    #[test]
    fn windows_count_nested_work_once_and_isolate_threads() {
        let _ = take();
        let start = Instant::now();
        {
            let _outer = span("force");
            for _ in 0..2 {
                let _inner = span("correction");
                std::thread::sleep(Duration::from_millis(2));
            }
        }
        let elapsed = start.elapsed();
        let sections = take();
        assert_eq!(sections["force"].0, 1);
        assert_eq!(sections["correction"].0, 2);
        assert!(sections["correction"].1 >= Duration::from_millis(4));
        assert!(sections["force"].1 + sections["correction"].1 <= elapsed);
        std::thread::spawn(|| drop(span("worker"))).join().unwrap();
        assert!(take().is_empty());
    }
}
