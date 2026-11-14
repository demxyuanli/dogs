//! `BRepGraph_ParallelPolicy` — workload gate for optional parallel phases.
//!
//! Source: `BRepGraph_ParallelPolicy.hxx` / `.cxx`.

/// `BRepGraph_ParallelPolicy::Workload` (`hxx:32-37`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ParallelWorkload {
    pub primary_items: u32,
    pub auxiliary_items: u32,
    pub interaction_count: u32,
}

/// `BRepGraph_ParallelPolicy` (`hxx:28-70`).
pub struct ParallelPolicy;

impl ParallelPolicy {
    /// `WorkerCount()` (`hxx:40-44`) — logical CPU count, at least 1.
    pub fn worker_count() -> i32 {
        std::thread::available_parallelism()
            .map(|n| n.get() as i32)
            .unwrap_or(1)
            .max(1)
    }

    /// `IsParallelAllowed` (`hxx:47-50`).
    pub fn is_parallel_allowed(allow_parallel: bool) -> bool {
        allow_parallel && Self::worker_count() > 1
    }

    /// `ShouldRun` (`cxx:18-45`).
    pub fn should_run(allow_parallel: bool, workers: i32, workload: ParallelWorkload) -> bool {
        if !allow_parallel || workers <= 1 {
            return false;
        }
        let primary = workload.primary_items as i32;
        if primary <= 1 {
            return false;
        }
        if primary <= workers {
            return false;
        }
        let total = primary as i64
            + workload.auxiliary_items as i64
            + workload.interaction_count as i64;
        let required = workers as i64 * workers as i64;
        total > required
    }

    /// `ShouldRun` overload with lazy worker count (`hxx:66-69`).
    pub fn should_run_auto(allow_parallel: bool, workload: ParallelWorkload) -> bool {
        Self::should_run(allow_parallel, Self::worker_count(), workload)
    }
}
