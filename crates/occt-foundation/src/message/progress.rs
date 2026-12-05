//! `Message_ProgressIndicator` / `Message_ProgressRange` / `Message_ProgressScope`.
//!
//! Sources:
//! - `Message_ProgressIndicator.hxx:60-163` + `.cxx:20-54`
//! - `Message_ProgressRange.hxx:39-137`
//! - `Message_ProgressScope.hxx:194-595`
//!
//! OCCT threads the scope hierarchy through raw pointers (`Message_ProgressScope::myParent`,
//! `myProgress`) and relies on the documented lifetime contract "sub-scope must live shorter
//! than its parent" (`Message_ProgressScope.hxx:44-49`). The port keeps the same numbers, the
//! same portion/step bookkeeping and the same disarm semantics, but stores the shared part of
//! those pointers in `Arc<ScopeData>` so a range that outlives its scope cannot dangle. All
//! arithmetic below is a direct transcription of `localToGlobal` (`hxx:550-565`), `Value`
//! (`hxx:568-593`), `Next` (`hxx:521-537`) and `Close` (`hxx:492-512`).
//!
//! `Message_ProgressSentry` (`Message_ProgressSentry.hxx:26-56`) is only a deprecated alias of
//! `Message_ProgressScope` in OCCT 8.0.1 and is not ported; call sites use [`ProgressScope`].

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, Weak};

use crate::precision::{CONFUSION, INFINITE, REAL_SMALL};

/// Descendant half of `Message_ProgressIndicator`: presentation and user-break hooks.
///
/// OCCT requires `Show()` (`Message_ProgressIndicator.hxx:108`) from the subclass that renders
/// progress, while `UserBreak()` (`hxx:88`) defaults to `false` and `Reset()` (`hxx:112`) is a
/// redefinable call-back of `Start()`.
pub trait ProgressObserver: Send + Sync {
    /// `Message_ProgressIndicator::UserBreak()` (`hxx:88`) — default `false`.
    fn user_break(&self) -> bool {
        false
    }

    /// `Message_ProgressIndicator::Show()` (`hxx:108`).
    fn show(&self, the_scope: &ScopeData, the_is_force: bool) {
        let _ = (the_scope, the_is_force);
    }

    /// `Message_ProgressIndicator::Reset()` (`hxx:112`).
    fn reset(&self) {}
}

/// `Message_ProgressIndicator` state shared with every scope and range of one progress run.
///
/// `myPosition` + `myMutex` (`hxx:138-140`) collapse into one `Mutex<f64>`; `myRootScope`
/// (`hxx:141`) becomes [`Self::root`], which lives as long as the indicator so a range
/// returned by `Start()` always has a live parent, exactly as in OCCT.
struct IndicatorShared {
    /// `myPosition` (`hxx:138`), [0, 1], stored as bits so `GetPosition()` stays lock-free —
    /// OCCT serialises only the update, and `Show()` is called with the lock held
    /// (`hxx:152-162`).
    position: AtomicU64,
    /// `myMutex` (`hxx:139`).
    position_mutex: Mutex<()>,
    observer: Box<dyn ProgressObserver>,
    /// `myRootScope` (`hxx:141`), created with max 1 / portion 1.
    root: Arc<ScopeData>,
}

impl IndicatorShared {
    /// `Message_ProgressIndicator::Increment()` (`hxx:150-163`): update the position and call
    /// `Show()` inside the same critical section, so the observer always sees the value just
    /// stored.
    fn increment(&self, the_step: f64, the_scope: &ScopeData) {
        let _guard = self
            .position_mutex
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        let mut pos = f64::from_bits(self.position.load(Ordering::Relaxed));
        pos = (pos + the_step).min(1.0);
        self.position.store(pos.to_bits(), Ordering::Relaxed);
        self.observer.show(the_scope, false);
    }

    /// `GetPosition()` (`hxx:120`) — deliberately lock-free, as in OCCT.
    fn position(&self) -> f64 {
        f64::from_bits(self.position.load(Ordering::Relaxed))
    }

    /// `myPosition = 0.` from `Start()` (`cxx:41`).
    fn set_position(&self, the_pos: f64) {
        let _guard = self
            .position_mutex
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        self.position.store(the_pos.to_bits(), Ordering::Relaxed);
    }
}

/// `Message_ProgressIndicator` (`Message_ProgressIndicator.hxx:60`).
pub struct ProgressIndicator {
    shared: Arc<IndicatorShared>,
}

impl ProgressIndicator {
    /// `Message_ProgressIndicator()` (`cxx:20-25`): allocates the root scope with
    /// `myStart = 0`, `myPortion = 1`, `myMax = 1`, `myIsActive = true` (`hxx:407-421`).
    pub fn new(the_observer: Box<dyn ProgressObserver>) -> Self {
        Self {
            shared: Arc::new_cyclic(|weak| IndicatorShared {
                position: AtomicU64::new(0.0f64.to_bits()),
                position_mutex: Mutex::new(()),
                observer: the_observer,
                root: Arc::new(ScopeData::root(weak.clone())),
            }),
        }
    }

    /// `Start()` (`cxx:39-46`): reset the position and the root value, call `Reset()`,
    /// `Show()` the root scope, then hand out `myRootScope->Next()`.
    pub fn start(&self) -> ProgressRange {
        self.shared.root.reset_value();
        self.shared.set_position(0.0);
        self.shared.observer.reset();
        self.shared.observer.show(&self.shared.root, false);
        // `return myRootScope->Next();` (`cxx:45`).
        match self.shared.root.advance(1.0) {
            Some((start, delta)) => ProgressRange {
                parent: Some(Arc::clone(&self.shared.root)),
                start,
                delta,
                used: AtomicBool::new(false),
            },
            None => ProgressRange::default(),
        }
    }

    /// `GetPosition()` (`hxx:120`), total progress in [0, 1].
    pub fn position(&self) -> f64 {
        self.shared.position()
    }

    /// `UserBreak()` (`hxx:88`) — asks the observer.
    pub fn user_break(&self) -> bool {
        self.shared.observer.user_break()
    }

    /// `Message_ProgressIndicator::Start(theProgress)` (`cxx:50-54`): a null handle yields an
    /// empty dummy range that algorithms may use safely (`hxx:73-75`).
    pub fn start_range(the_progress: Option<&ProgressIndicator>) -> ProgressRange {
        match the_progress {
            Some(p) => p.start(),
            None => ProgressRange::default(),
        }
    }
}

/// Shared state of one `Message_ProgressScope` — the data behind OCCT's scope fields.
///
/// Mirrors `myProgress`, `myParent`, `myName`, `myStart`, `myPortion`, `myMax`, `myValue`,
/// `myIsActive`, `myIsInfinite` (`Message_ProgressScope.hxx:384-397`). `myValue` and
/// `myIsActive` are atomics rather than cells so a range can be handed to another thread
/// (`hxx:58-68` describes exactly that use), while every mutation still happens through the
/// owning scope.
pub struct ScopeData {
    /// `myProgress` — weak, so scopes never keep the indicator alive.
    progress: Option<Weak<IndicatorShared>>,
    /// `myParent`.
    parent: Option<Arc<ScopeData>>,
    /// `myName` (`hxx:387`).
    name: Option<String>,
    /// `myStart` (`hxx:389`).
    start: f64,
    /// `myPortion` (`hxx:390`).
    portion: f64,
    /// `myMax` (`hxx:393`), already clamped by the ctor.
    max: f64,
    /// `myValue` (`hxx:394`), stored as bits.
    value: AtomicU64,
    /// `myIsActive` (`hxx:395`).
    is_active: AtomicBool,
    /// `myIsInfinite` (`hxx:397`).
    is_infinite: bool,
}

impl ScopeData {
    /// Root scope of an indicator (`Message_ProgressScope.hxx:407-421`).
    fn root(the_progress: Weak<IndicatorShared>) -> Self {
        Self {
            progress: Some(the_progress),
            parent: None,
            name: None,
            start: 0.0,
            portion: 1.0,
            max: 1.0,
            value: AtomicU64::new(0.0f64.to_bits()),
            is_active: AtomicBool::new(true),
            is_infinite: false,
        }
    }

    /// Dummy scope: no indicator attached (`hxx:198-211`).
    fn dummy() -> Self {
        Self {
            progress: None,
            parent: None,
            name: None,
            start: 0.0,
            portion: 1.0,
            max: 1.0,
            value: AtomicU64::new(0.0f64.to_bits()),
            is_active: AtomicBool::new(false),
            is_infinite: false,
        }
    }

    fn value_raw(&self) -> f64 {
        f64::from_bits(self.value.load(Ordering::Relaxed))
    }

    fn set_value_raw(&self, v: f64) {
        self.value.store(v.to_bits(), Ordering::Relaxed);
    }

    /// `myRootScope->myValue = 0.` from `Start()` (`cxx:41`).
    fn reset_value(&self) {
        self.set_value_raw(0.0);
        self.is_active.store(true, Ordering::Relaxed);
    }

    fn indicator(&self) -> Option<Arc<IndicatorShared>> {
        self.progress.as_ref().and_then(|w| w.upgrade())
    }

    /// `IsActive()` (`hxx:317`).
    pub fn is_active(&self) -> bool {
        self.is_active.load(Ordering::Relaxed)
    }

    /// `Name()` (`hxx:322`); `None` for the root scope.
    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    /// `Parent()` (`hxx:326`).
    pub fn parent(&self) -> Option<&ScopeData> {
        self.parent.as_deref()
    }

    /// `MaxValue()` (`hxx:328`).
    pub fn max_value(&self) -> f64 {
        self.max
    }

    /// `IsInfinite()` (`hxx:343`).
    pub fn is_infinite(&self) -> bool {
        self.is_infinite
    }

    /// `GetPortion()` (`hxx:347`).
    pub fn portion(&self) -> f64 {
        self.portion
    }

    /// `UserBreak()` (`hxx:305`).
    pub fn user_break(&self) -> bool {
        self.indicator()
            .map(|i| i.observer.user_break())
            .unwrap_or(false)
    }

    /// `More()` (`hxx:308`).
    pub fn more(&self) -> bool {
        !self.user_break()
    }

    /// `Show()` (`hxx:315`).
    pub fn show(&self) {
        if self.is_active() {
            if let Some(ind) = self.indicator() {
                ind.observer.show(self, true);
            }
        }
    }

    /// `localToGlobal()` (`hxx:550-565`).
    fn local_to_global(&self, the_val: f64) -> f64 {
        if the_val <= 0.0 {
            return 0.0;
        }
        if !self.is_infinite {
            if self.max - the_val < REAL_SMALL {
                return self.portion;
            }
            return self.portion * the_val / self.max;
        }
        let x = the_val / self.max;
        self.portion * x / (1.0 + x)
    }

    /// `Value()` (`hxx:568-593`).
    pub fn value(&self) -> f64 {
        if !self.is_active() {
            return if self.is_infinite { INFINITE } else { self.max };
        }
        let Some(ind) = self.indicator() else {
            return if self.is_infinite { INFINITE } else { self.max };
        };
        let val = ind.position() - self.start;
        if val <= 0.0 {
            return 0.0;
        }
        let dist = self.portion - val;
        if dist <= CONFUSION {
            return if self.is_infinite { INFINITE } else { self.max };
        }
        let denom = if self.is_infinite { dist } else { self.portion };
        if denom <= 0.0 {
            return 0.0;
        }
        (self.max * val / denom - CONFUSION).ceil()
    }

    /// `Next()` (`hxx:521-537`) without the range: returns `(myStart + aCurr, aDelta)`.
    fn advance(&self, the_step: f64) -> Option<(f64, f64)> {
        if !self.is_active() || the_step <= 0.0 {
            return None;
        }
        let a_curr = self.local_to_global(self.value_raw());
        let new_val = self.value_raw() + the_step;
        self.set_value_raw(new_val);
        let a_next = self.local_to_global(new_val);
        let a_delta = a_next - a_curr;
        if a_delta <= 0.0 {
            return None;
        }
        Some((self.start + a_curr, a_delta))
    }

    /// `Close()` (`hxx:492-512`): advance to the end of the scope and disarm it.
    pub fn close(&self) {
        if !self.is_active() {
            return;
        }
        let a_curr = self.local_to_global(self.value_raw());
        self.set_value_raw(if self.is_infinite { INFINITE } else { self.max });
        let a_delta = self.portion - a_curr;
        if a_delta > 0.0 {
            if let Some(ind) = self.indicator() {
                ind.increment(a_delta, self);
            }
        }
        self.is_active.store(false, Ordering::Relaxed);
    }
}

/// `Message_ProgressRange` (`Message_ProgressRange.hxx:39`).
///
/// A range takes the responsibility of advancing the progress by the size of the step
/// allocated by `Next()`; it does so on drop unless a scope consumed it first
/// (`hxx:22-37`).
pub struct ProgressRange {
    /// `myParentScope` (`hxx:99`). OCCT keeps a raw pointer; the port keeps a strong
    /// reference so the range is always safe to drop, and a scope that already closed simply
    /// leaves the range to advance the indicator itself (`hxx:128-136`).
    parent: Option<Arc<ScopeData>>,
    /// `myStart` (`hxx:100`).
    start: f64,
    /// `myDelta` (`hxx:101`).
    delta: f64,
    /// `myWasUsed` (`hxx:103`).
    used: AtomicBool,
}

impl Default for ProgressRange {
    fn default() -> Self {
        Self {
            parent: None,
            start: 0.0,
            delta: 0.0,
            used: AtomicBool::new(false),
        }
    }
}

impl Clone for ProgressRange {
    /// Copy ctor disarms the source (`hxx:52-61`).
    fn clone(&self) -> Self {
        let copy = Self {
            parent: self.parent.clone(),
            start: self.start,
            delta: self.delta,
            used: AtomicBool::new(self.used.load(Ordering::Relaxed)),
        };
        self.used.store(true, Ordering::Relaxed);
        copy
    }
}

impl ProgressRange {
    /// `IsActive()` (`hxx:115-118`).
    pub fn is_active(&self) -> bool {
        !self.used.load(Ordering::Relaxed)
            && self
                .parent
                .as_ref()
                .map(|s| s.indicator().is_some())
                .unwrap_or(false)
    }

    /// `UserBreak()` (`hxx:122-126`).
    ///
    /// Note this deliberately ignores `myWasUsed`, exactly like OCCT: `UserBreak()` only
    /// inspects `myParentScope` and the indicator, so a range that already initialised a
    /// sub-scope still reports the break flag of the caller's context.
    pub fn user_break(&self) -> bool {
        self.parent.as_ref().map(|s| s.user_break()).unwrap_or(false)
    }

    /// `More()` (`hxx:78`).
    pub fn more(&self) -> bool {
        !self.user_break()
    }

    /// `Close()` (`hxx:128-136`).
    pub fn close(&self) {
        if !self.is_active() {
            return;
        }
        let Some(parent) = self.parent.as_ref() else {
            return;
        };
        if let Some(ind) = parent.indicator() {
            ind.increment(self.delta, parent);
        }
        self.used.store(true, Ordering::Relaxed);
    }

    /// Start of the range on the global [0, 1] scale (`myStart`, `hxx:100`).
    pub fn start(&self) -> f64 {
        self.start
    }

    /// Width of the range on the global scale (`myDelta`, `hxx:101`).
    pub fn delta(&self) -> f64 {
        self.delta
    }
}

impl Drop for ProgressRange {
    fn drop(&mut self) {
        self.close();
    }
}

/// `Message_ProgressScope` (`Message_ProgressScope.hxx:194`).
///
/// RAII: dropping the scope closes it and advances the indicator to the end of its portion
/// (`hxx:350-357`). Not `Clone` (OCCT deletes the copy ctor, `hxx:379-380`).
pub struct ProgressScope {
    data: Arc<ScopeData>,
}

impl ProgressScope {
    /// Dummy scope (`hxx:198-211`): safe to pass around, no progress indication.
    pub fn dummy() -> Self {
        Self {
            data: Arc::new(ScopeData::dummy()),
        }
    }

    /// Ctor from a range (`hxx:425-492`), the three OCCT overloads collapsed into one.
    ///
    /// `the_range` is disarmed like `theRange.myWasUsed = true` (`hxx:440`); `the_name` `None`
    /// is the `NullString*` overload (`hxx:472-490`), i.e. a scope without a name.
    ///
    /// The range is taken by shared reference because OCCT's parameter is
    /// `const Message_ProgressRange&` and the disarm happens through the `mutable myWasUsed`
    /// field — callers observe the range as consumed afterwards, exactly as here.
    pub fn new(
        the_range: &ProgressRange,
        the_name: Option<&str>,
        the_max: f64,
        is_infinite: bool,
    ) -> Self {
        let parent = the_range.parent.clone();
        let progress = parent.as_ref().and_then(|p| p.progress.clone());
        let is_active = !the_range.used.load(Ordering::Relaxed)
            && parent
                .as_ref()
                .map(|p| p.indicator().is_some())
                .unwrap_or(false);
        let (start, portion) = (the_range.start, the_range.delta);
        the_range.used.store(true, Ordering::Relaxed);
        Self {
            data: Arc::new(ScopeData {
                progress,
                parent,
                name: the_name.map(|s| s.to_string()),
                start,
                portion,
                // protection against zero range (`hxx:435`)
                max: the_max.max(1e-6),
                value: AtomicU64::new(0.0f64.to_bits()),
                is_active: AtomicBool::new(is_active),
                is_infinite,
            }),
        }
    }

    /// Scope data — the port's replacement for the raw `myParentScope` handle that OCCT passes
    /// to `Message_ProgressIndicator::Show()`.
    pub fn data(&self) -> &ScopeData {
        &self.data
    }

    /// `UserBreak()` (`hxx:305`).
    pub fn user_break(&self) -> bool {
        self.data.user_break()
    }

    /// `More()` (`hxx:308`).
    pub fn more(&self) -> bool {
        self.data.more()
    }

    /// `Next()` with the default step of 1 (`hxx:309`).
    pub fn next_step(&self) -> ProgressRange {
        self.next(1.0)
    }

    /// `Next(theStep)` (`hxx:309`).
    pub fn next(&self, the_step: f64) -> ProgressRange {
        match self.data.advance(the_step) {
            Some((start, delta)) => ProgressRange {
                parent: Some(Arc::clone(&self.data)),
                start,
                delta,
                used: AtomicBool::new(false),
            },
            None => ProgressRange::default(),
        }
    }

    /// `Value()` (`hxx:340`).
    pub fn value(&self) -> f64 {
        self.data.value()
    }

    /// `MaxValue()` (`hxx:328`).
    pub fn max_value(&self) -> f64 {
        self.data.max_value()
    }

    /// `Name()` (`hxx:322`).
    pub fn name(&self) -> Option<&str> {
        self.data.name()
    }

    /// `Parent()` (`hxx:326`).
    pub fn parent(&self) -> Option<&ScopeData> {
        self.data.parent()
    }

    /// `IsActive()` (`hxx:317`).
    pub fn is_active(&self) -> bool {
        self.data.is_active()
    }

    /// `IsInfinite()` (`hxx:343`).
    pub fn is_infinite(&self) -> bool {
        self.data.is_infinite()
    }

    /// `GetPortion()` (`hxx:347`).
    pub fn portion(&self) -> f64 {
        self.data.portion()
    }

    /// `Show()` (`hxx:315`).
    pub fn show(&self) {
        self.data.show();
    }

    /// `Close()` (`hxx:361`) — idempotent.
    pub fn close(&self) {
        self.data.close();
    }
}

impl Drop for ProgressScope {
    fn drop(&mut self) {
        self.data.close();
    }
}
