//! Binder family (`Transfer_Binder` and concrete binders).
//!
//! Control flow follows `Transfer_Binder.cxx` and subclass `.cxx` files.

use std::any::Any;
use std::sync::{Arc, RwLock};

use occt_topo::shape::TopoShape;

use super::status::{CheckStatus, StatusExec, StatusResult, TransferFailure};

/// Shared binder handle.
pub type BinderHandle = Arc<dyn Binder>;

/// `Transfer_Binder` virtual surface.
pub trait Binder: Send + Sync {
    fn has_result(&self) -> bool;
    fn status(&self) -> StatusResult;
    fn status_exec(&self) -> StatusExec;
    fn set_status_exec(&self, st: StatusExec);
    fn set_result_present(&self) -> Result<(), TransferFailure>;
    fn set_already_used(&self);
    fn check_status(&self) -> CheckStatus;
    fn warnings(&self) -> Vec<String>;
    fn fails(&self) -> Vec<String>;
    fn add_warning(&self, msg: &str);
    fn add_fail(&self, msg: &str);
    fn add_warning_orig(&self, msg: &str, orig: &str) {
        let _ = orig;
        self.add_warning(msg);
    }
    fn add_fail_orig(&self, msg: &str, orig: &str) {
        let _ = orig;
        self.add_fail(msg);
    }
    fn result_type_name(&self) -> &str;
    fn is_multiple(&self) -> bool {
        false
    }
    fn next_result(&self) -> Option<BinderHandle>;
    fn set_next_result(&self, next: Option<BinderHandle>);
    /// Detach the next link (used by the iterative drop of a long chain).
    fn take_next_result(&self) -> Option<BinderHandle>;
    /// `AddResult` next-chain (`Binder.cxx:75-104`).
    fn add_next_result(&self, next: BinderHandle);
    fn merge(&self, other: &dyn Binder);
    fn as_any(&self) -> &dyn Any;
    fn as_any_arc(self: Arc<Self>) -> Arc<dyn Any + Send + Sync>;
    fn binder_type_name(&self) -> &str {
        "Transfer_Binder"
    }
    fn is_void_binder(&self) -> bool {
        false
    }
    fn is_simple_transient(&self) -> bool {
        false
    }
    fn is_multiple_binder(&self) -> bool {
        false
    }
}

#[derive(Default)]
struct BinderCore {
    status: StatusResult,
    status_exec: StatusExec,
    warnings: Vec<String>,
    fails: Vec<(String, String)>,
    next: Option<BinderHandle>,
}

impl Drop for BinderCore {
    fn drop(&mut self) {
        // A compound/assembly transfer builds next chains with millions of
        // links; the recursive Arc drop would exhaust the thread stack.
        let mut cur = self.next.take();
        while let Some(b) = cur {
            cur = b.take_next_result();
            // b's next is now detached, so dropping b does not recurse.
        }
    }
}

impl BinderCore {
    fn check_status(&self) -> CheckStatus {
        if !self.fails.is_empty() {
            CheckStatus::CheckFail
        } else if !self.warnings.is_empty() {
            CheckStatus::CheckWarning
        } else {
            CheckStatus::CheckOK
        }
    }

    fn set_result_present(&mut self) -> Result<(), TransferFailure> {
        if self.status == StatusResult::Used {
            return Err(TransferFailure::new(
                "Binder : SetResult, Result is Already Set and Used",
            ));
        }
        self.status_exec = StatusExec::Done;
        self.status = StatusResult::Defined;
        Ok(())
    }

    fn set_already_used(&mut self) {
        if self.status != StatusResult::Void {
            self.status = StatusResult::Used;
        }
    }

    fn merge_from(&mut self, other: &dyn Binder) {
        let other_exec = other.status_exec();
        if (self.status_exec as i32) < (other_exec as i32) {
            self.status_exec = other_exec;
        }
        for w in other.warnings() {
            self.warnings.push(w);
        }
        for f in other.fails() {
            self.fails.push((f, String::new()));
        }
    }
}

macro_rules! impl_binder_core {
    ($ty:ty, $type_name:expr, $is_void:expr, $is_simple:expr, $is_multi:expr) => {
        impl Binder for $ty {
            fn has_result(&self) -> bool {
                self.has_result_impl()
            }
            fn status(&self) -> StatusResult {
                self.core.read().map(|c| c.status).unwrap_or_default()
            }
            fn status_exec(&self) -> StatusExec {
                self.core.read().map(|c| c.status_exec).unwrap_or_default()
            }
            fn set_status_exec(&self, st: StatusExec) {
                if let Ok(mut c) = self.core.write() {
                    c.status_exec = st;
                }
            }
            fn set_result_present(&self) -> Result<(), TransferFailure> {
                self.core
                    .write()
                    .map_err(|_| TransferFailure::new("binder lock"))?
                    .set_result_present()
            }
            fn set_already_used(&self) {
                if let Ok(mut c) = self.core.write() {
                    c.set_already_used();
                }
            }
            fn check_status(&self) -> CheckStatus {
                self.core
                    .read()
                    .map(|c| c.check_status())
                    .unwrap_or(CheckStatus::CheckOK)
            }
            fn warnings(&self) -> Vec<String> {
                self.core
                    .read()
                    .map(|c| c.warnings.clone())
                    .unwrap_or_default()
            }
            fn fails(&self) -> Vec<String> {
                self.core
                    .read()
                    .map(|c| c.fails.iter().map(|(m, _)| m.clone()).collect())
                    .unwrap_or_default()
            }
            fn add_warning(&self, msg: &str) {
                if let Ok(mut c) = self.core.write() {
                    c.warnings.push(msg.to_string());
                }
            }
            fn add_fail(&self, msg: &str) {
                if let Ok(mut c) = self.core.write() {
                    c.status_exec = StatusExec::Error;
                    c.fails.push((msg.to_string(), String::new()));
                }
            }
            fn add_warning_orig(&self, msg: &str, orig: &str) {
                if let Ok(mut c) = self.core.write() {
                    c.warnings.push(if orig.is_empty() {
                        msg.to_string()
                    } else {
                        format!("{msg} [{orig}]")
                    });
                }
            }
            fn add_fail_orig(&self, msg: &str, orig: &str) {
                if let Ok(mut c) = self.core.write() {
                    c.status_exec = StatusExec::Error;
                    c.fails.push((msg.to_string(), orig.to_string()));
                }
            }
            fn result_type_name(&self) -> &str {
                self.result_type_name_impl()
            }
            fn is_multiple(&self) -> bool {
                self.is_multiple_impl()
            }
            fn next_result(&self) -> Option<BinderHandle> {
                self.core.read().ok().and_then(|c| c.next.clone())
            }
            fn set_next_result(&self, next: Option<BinderHandle>) {
                if let Ok(mut c) = self.core.write() {
                    c.next = next;
                }
            }
            fn take_next_result(&self) -> Option<BinderHandle> {
                self.core.write().ok().and_then(|mut c| c.next.take())
            }
            fn add_next_result(&self, next: BinderHandle) {
                add_next_result_chain(self, next);
            }
            fn merge(&self, other: &dyn Binder) {
                if let Ok(mut c) = self.core.write() {
                    c.merge_from(other);
                }
            }
            fn as_any(&self) -> &dyn Any {
                self
            }
            fn as_any_arc(self: Arc<Self>) -> Arc<dyn Any + Send + Sync> {
                self
            }
            fn binder_type_name(&self) -> &str {
                $type_name
            }
            fn is_void_binder(&self) -> bool {
                $is_void
            }
            fn is_simple_transient(&self) -> bool {
                $is_simple
            }
            fn is_multiple_binder(&self) -> bool {
                $is_multi
            }
        }
    };
}

fn add_next_result_chain(me: &dyn Binder, next: BinderHandle) {
    // `AddResult` (`Binder.cxx:75-104`): append at end; skip if already in chain.
    // Guard against a cyclic next-list (assembly TransferSubShape can form one
    // when a prior bind is re-linked), which would spin forever here.
    let mut thenextr = me.next_result();
    if thenextr.is_none() {
        me.set_next_result(Some(next));
        return;
    }
    let mut the_binder = thenextr.take().unwrap();
    let mut seen: Vec<BinderHandle> = Vec::new();
    loop {
        if seen.iter().any(|s| Arc::ptr_eq(s, &the_binder)) {
            return;
        }
        seen.push(the_binder.clone());
        if Arc::ptr_eq(&the_binder, &next) {
            return;
        }
        match the_binder.next_result() {
            None => {
                the_binder.set_next_result(Some(next));
                return;
            }
            Some(n) => the_binder = n,
        }
    }
}

/// `Transfer_VoidBinder`.
#[derive(Default)]
pub struct VoidBinder {
    core: RwLock<BinderCore>,
}

impl VoidBinder {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }
    fn has_result_impl(&self) -> bool {
        self.status() != StatusResult::Void
    }
    fn result_type_name_impl(&self) -> &str {
        "(void)"
    }
    fn is_multiple_impl(&self) -> bool {
        is_multiple_via_next(self)
    }
}
impl_binder_core!(VoidBinder, "Transfer_VoidBinder", true, false, false);

/// `Transfer_SimpleBinderOfTransient`.
pub struct SimpleBinderOfTransient {
    core: RwLock<BinderCore>,
    result: RwLock<Option<Arc<dyn Any + Send + Sync>>>,
    shape: RwLock<Option<TopoShape>>,
    type_name: String,
}

impl SimpleBinderOfTransient {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            core: RwLock::new(BinderCore::default()),
            result: RwLock::new(None),
            shape: RwLock::new(None),
            type_name: "Transient".into(),
        })
    }

    pub fn with_shape(shape: TopoShape) -> Arc<Self> {
        let b = Self::new();
        b.set_shape(shape);
        b
    }

    pub fn set_result(&self, val: Arc<dyn Any + Send + Sync>) {
        let _ = self.set_result_present();
        if let Ok(mut r) = self.result.write() {
            *r = Some(val);
        }
    }

    pub fn result(&self) -> Option<Arc<dyn Any + Send + Sync>> {
        self.result.read().ok().and_then(|r| r.clone())
    }

    pub fn set_shape(&self, shape: TopoShape) {
        let _ = self.set_result_present();
        if let Ok(mut s) = self.shape.write() {
            *s = Some(shape);
        }
    }

    pub fn shape(&self) -> Option<TopoShape> {
        self.shape.read().ok().and_then(|s| s.clone())
    }

    fn has_result_impl(&self) -> bool {
        self.status() != StatusResult::Void
    }
    fn result_type_name_impl(&self) -> &str {
        if !self.has_result_impl() {
            return "(void)";
        }
        &self.type_name
    }
    fn is_multiple_impl(&self) -> bool {
        is_multiple_via_next(self)
    }
}

impl Default for SimpleBinderOfTransient {
    fn default() -> Self {
        Self {
            core: RwLock::new(BinderCore::default()),
            result: RwLock::new(None),
            shape: RwLock::new(None),
            type_name: "Transient".into(),
        }
    }
}
impl_binder_core!(
    SimpleBinderOfTransient,
    "Transfer_SimpleBinderOfTransient",
    false,
    true,
    false
);

/// `Transfer_BinderOfTransientInteger`.
pub struct BinderOfTransientInteger {
    inner: Arc<SimpleBinderOfTransient>,
    integer: RwLock<i32>,
}

impl BinderOfTransientInteger {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            inner: SimpleBinderOfTransient::new(),
            integer: RwLock::new(0),
        })
    }

    pub fn set_integer(&self, value: i32) {
        if let Ok(mut v) = self.integer.write() {
            *v = value;
        }
    }

    pub fn integer(&self) -> i32 {
        self.integer.read().map(|v| *v).unwrap_or(0)
    }

    pub fn simple(&self) -> Arc<SimpleBinderOfTransient> {
        self.inner.clone()
    }
}

impl Default for BinderOfTransientInteger {
    fn default() -> Self {
        Self {
            inner: SimpleBinderOfTransient::new(),
            integer: RwLock::new(0),
        }
    }
}

impl Binder for BinderOfTransientInteger {
    fn has_result(&self) -> bool {
        self.inner.has_result()
    }
    fn status(&self) -> StatusResult {
        self.inner.status()
    }
    fn status_exec(&self) -> StatusExec {
        self.inner.status_exec()
    }
    fn set_status_exec(&self, st: StatusExec) {
        self.inner.set_status_exec(st);
    }
    fn set_result_present(&self) -> Result<(), TransferFailure> {
        self.inner.set_result_present()
    }
    fn set_already_used(&self) {
        self.inner.set_already_used();
    }
    fn check_status(&self) -> CheckStatus {
        self.inner.check_status()
    }
    fn warnings(&self) -> Vec<String> {
        self.inner.warnings()
    }
    fn fails(&self) -> Vec<String> {
        self.inner.fails()
    }
    fn add_warning(&self, msg: &str) {
        self.inner.add_warning(msg);
    }
    fn add_fail(&self, msg: &str) {
        self.inner.add_fail(msg);
    }
    fn result_type_name(&self) -> &str {
        self.inner.result_type_name()
    }
    fn is_multiple(&self) -> bool {
        self.inner.is_multiple()
    }
    fn next_result(&self) -> Option<BinderHandle> {
        self.inner.next_result()
    }
    fn set_next_result(&self, next: Option<BinderHandle>) {
        self.inner.set_next_result(next);
    }
    fn take_next_result(&self) -> Option<BinderHandle> {
        self.inner.take_next_result()
    }
    fn add_next_result(&self, next: BinderHandle) {
        self.inner.add_next_result(next);
    }
    fn merge(&self, other: &dyn Binder) {
        self.inner.merge(other);
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn as_any_arc(self: Arc<Self>) -> Arc<dyn Any + Send + Sync> {
        self
    }
    fn binder_type_name(&self) -> &str {
        "Transfer_BinderOfTransientInteger"
    }
    fn is_simple_transient(&self) -> bool {
        true
    }
}

/// `Transfer_MultipleBinder`.
#[derive(Default)]
pub struct MultipleBinder {
    core: RwLock<BinderCore>,
    items: RwLock<Vec<Arc<dyn Any + Send + Sync>>>,
}

impl MultipleBinder {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn add_result_item(&self, res: Arc<dyn Any + Send + Sync>) {
        if let Ok(mut i) = self.items.write() {
            i.push(res);
        }
    }

    pub fn nb_results(&self) -> i32 {
        self.items.read().map(|i| i.len() as i32).unwrap_or(0)
    }

    pub fn result_value(&self, num: i32) -> Option<Arc<dyn Any + Send + Sync>> {
        self.items
            .read()
            .ok()
            .and_then(|i| i.get((num as usize).wrapping_sub(1)).cloned())
    }

    fn has_result_impl(&self) -> bool {
        self.nb_results() > 0 || self.status() != StatusResult::Void
    }
    fn result_type_name_impl(&self) -> &str {
        "(list)"
    }
    fn is_multiple_impl(&self) -> bool {
        self.nb_results() != 1
    }
}
impl_binder_core!(MultipleBinder, "Transfer_MultipleBinder", false, false, true);

/// `Transfer_TransientListBinder`.
#[derive(Default)]
pub struct TransientListBinder {
    core: RwLock<BinderCore>,
    items: RwLock<Vec<Arc<dyn Any + Send + Sync>>>,
}

impl TransientListBinder {
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    pub fn from_list(list: Vec<Arc<dyn Any + Send + Sync>>) -> Arc<Self> {
        let b = Self::new();
        if !list.is_empty() {
            let _ = b.set_result_present();
            if let Ok(mut i) = b.items.write() {
                *i = list;
            }
        }
        b
    }

    pub fn add_result_item(&self, res: Arc<dyn Any + Send + Sync>) {
        let _ = self.set_result_present();
        if let Ok(mut i) = self.items.write() {
            i.push(res);
        }
    }

    pub fn set_result_at(&self, num: i32, res: Arc<dyn Any + Send + Sync>) {
        if let Ok(mut i) = self.items.write() {
            if num >= 1 && (num as usize) <= i.len() {
                i[(num as usize) - 1] = res;
            }
        }
    }

    pub fn nb_transients(&self) -> i32 {
        self.items.read().map(|i| i.len() as i32).unwrap_or(0)
    }

    pub fn transient(&self, num: i32) -> Option<Arc<dyn Any + Send + Sync>> {
        self.items
            .read()
            .ok()
            .and_then(|i| i.get((num as usize).wrapping_sub(1)).cloned())
    }

    fn has_result_impl(&self) -> bool {
        self.status() != StatusResult::Void
    }
    fn result_type_name_impl(&self) -> &str {
        "list of transient"
    }
    fn is_multiple_impl(&self) -> bool {
        self.nb_transients() > 1
    }
}
impl_binder_core!(
    TransientListBinder,
    "Transfer_TransientListBinder",
    false,
    false,
    false
);

fn is_multiple_via_next(b: &dyn Binder) -> bool {
    let Some(next) = b.next_result() else {
        return false;
    };
    if !b.has_result() {
        return next.is_multiple();
    }
    let mut cur = Some(next);
    while let Some(n) = cur {
        if n.has_result() {
            return true;
        }
        cur = n.next_result();
    }
    false
}

/// `SimpleBinderOfTransient::GetTypedResult` stand-in — walks next chain.
pub fn get_typed_result<T: Any + Send + Sync>(
    bnd: Option<&BinderHandle>,
) -> Option<Arc<T>> {
    let mut bn = bnd.cloned();
    while let Some(cur) = bn {
        bn = cur.next_result();
        if !cur.is_simple_transient() {
            continue;
        }
        let Some(simple) = cur.as_any().downcast_ref::<SimpleBinderOfTransient>() else {
            continue;
        };
        if let Some(r) = simple.result() {
            if let Ok(typed) = Arc::downcast::<T>(r) {
                return Some(typed);
            }
        }
    }
    None
}
