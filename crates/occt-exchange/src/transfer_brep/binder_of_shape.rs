//! `TransferBRep_BinderOfShape` / `TransferBRep_ShapeBinder`.

use std::any::Any;
use std::sync::{Arc, RwLock};

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

use crate::transfer::binder::{Binder, BinderHandle};
use crate::transfer::status::{CheckStatus, StatusExec, StatusResult, TransferFailure};

struct Core {
    status: StatusResult,
    status_exec: StatusExec,
    warnings: Vec<String>,
    fails: Vec<(String, String)>,
    next: Option<BinderHandle>,
    result: Option<TopoShape>,
    used: bool,
}

impl Core {
    fn new() -> Self {
        Self {
            status: StatusResult::Void,
            status_exec: StatusExec::Initial,
            warnings: Vec::new(),
            fails: Vec::new(),
            next: None,
            result: None,
            used: false,
        }
    }
}

/// `TransferBRep_BinderOfShape`.
pub struct BinderOfShape {
    core: RwLock<Core>,
}

impl BinderOfShape {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            core: RwLock::new(Core::new()),
        })
    }

    pub fn with_shape(shape: TopoShape) -> Arc<Self> {
        let b = Self::new();
        b.set_result(shape);
        b
    }

    pub fn set_result(&self, shape: TopoShape) {
        if let Ok(mut c) = self.core.write() {
            c.result = Some(shape);
            c.status = StatusResult::Defined;
        }
    }

    pub fn result(&self) -> Option<TopoShape> {
        self.core.read().ok().and_then(|c| c.result.clone())
    }
}

impl Default for BinderOfShape {
    fn default() -> Self {
        Self {
            core: RwLock::new(Core::new()),
        }
    }
}

impl Binder for BinderOfShape {
    fn has_result(&self) -> bool {
        self.core
            .read()
            .map(|c| c.result.is_some())
            .unwrap_or(false)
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
        Ok(())
    }
    fn set_already_used(&self) {
        if let Ok(mut c) = self.core.write() {
            c.used = true;
            c.status = StatusResult::Used;
        }
    }
    fn check_status(&self) -> CheckStatus {
        let Ok(c) = self.core.read() else {
            return CheckStatus::CheckOK;
        };
        if !c.fails.is_empty() {
            CheckStatus::CheckFail
        } else if !c.warnings.is_empty() {
            CheckStatus::CheckWarning
        } else {
            CheckStatus::CheckOK
        }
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
    fn result_type_name(&self) -> &str {
        "TopoDS_Shape"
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
        if self.next_result().is_none() {
            self.set_next_result(Some(next));
            return;
        }
        let mut cur = self.next_result().unwrap();
        loop {
            if Arc::ptr_eq(&cur, &next) {
                return;
            }
            match cur.next_result() {
                None => {
                    cur.set_next_result(Some(next));
                    return;
                }
                Some(n) => cur = n,
            }
        }
    }
    fn merge(&self, other: &dyn Binder) {
        if let Ok(mut c) = self.core.write() {
            for w in other.warnings() {
                c.warnings.push(w);
            }
            for f in other.fails() {
                c.fails.push((f, String::new()));
            }
        }
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn as_any_arc(self: Arc<Self>) -> Arc<dyn Any + Send + Sync> {
        self
    }
    fn binder_type_name(&self) -> &str {
        "TransferBRep_BinderOfShape"
    }
}

/// `TransferBRep_ShapeBinder` — typed accessors over BinderOfShape.
pub struct ShapeBinder {
    inner: Arc<BinderOfShape>,
}

impl ShapeBinder {
    pub fn new() -> Self {
        Self {
            inner: BinderOfShape::new(),
        }
    }

    pub fn with_shape(shape: TopoShape) -> Self {
        Self {
            inner: BinderOfShape::with_shape(shape),
        }
    }

    pub fn binder(&self) -> Arc<BinderOfShape> {
        self.inner.clone()
    }

    pub fn shape_type(&self) -> ShapeType {
        self.inner
            .result()
            .map(|s| s.shape_type())
            .unwrap_or(ShapeType::Shape)
    }

    pub fn result(&self) -> Option<TopoShape> {
        self.inner.result()
    }

    pub fn as_binder_handle(&self) -> BinderHandle {
        self.inner.clone()
    }
}

impl Default for ShapeBinder {
    fn default() -> Self {
        Self::new()
    }
}
