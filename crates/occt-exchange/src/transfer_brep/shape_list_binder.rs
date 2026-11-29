//! `TransferBRep_ShapeListBinder` (`TransferBRep_ShapeListBinder.cxx`).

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
    shapes: Vec<TopoShape>,
}

impl Core {
    fn new() -> Self {
        Self {
            status: StatusResult::Void,
            status_exec: StatusExec::Initial,
            warnings: Vec::new(),
            fails: Vec::new(),
            next: None,
            shapes: Vec::new(),
        }
    }
}

/// Multi-shape binder.
pub struct ShapeListBinder {
    core: RwLock<Core>,
}

impl ShapeListBinder {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            core: RwLock::new(Core::new()),
        })
    }

    pub fn with_list(list: Vec<TopoShape>) -> Arc<Self> {
        let b = Self::new();
        if let Ok(mut c) = b.core.write() {
            c.shapes = list;
            if !c.shapes.is_empty() {
                c.status = StatusResult::Defined;
            }
        }
        b
    }

    pub fn add_result(&self, shape: TopoShape) {
        if let Ok(mut c) = self.core.write() {
            c.shapes.push(shape);
            c.status = StatusResult::Defined;
        }
    }

    pub fn set_result(&self, num: usize, shape: TopoShape) {
        if let Ok(mut c) = self.core.write() {
            if num < c.shapes.len() {
                c.shapes[num] = shape;
            }
        }
    }

    pub fn nb_shapes(&self) -> usize {
        self.core.read().map(|c| c.shapes.len()).unwrap_or(0)
    }

    pub fn shape(&self, num: usize) -> Option<TopoShape> {
        self.core
            .read()
            .ok()
            .and_then(|c| c.shapes.get(num).cloned())
    }

    pub fn shape_type(&self, num: usize) -> Option<ShapeType> {
        self.shape(num).map(|s| s.shape_type())
    }

    pub fn result(&self) -> Vec<TopoShape> {
        self.core
            .read()
            .map(|c| c.shapes.clone())
            .unwrap_or_default()
    }
}

impl Binder for ShapeListBinder {
    fn has_result(&self) -> bool {
        self.nb_shapes() > 0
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
    fn set_already_used(&self) {}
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
        "list(TopoDS_Shape)"
    }
    fn is_multiple(&self) -> bool {
        self.nb_shapes() > 1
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
        "TransferBRep_ShapeListBinder"
    }
    fn is_multiple_binder(&self) -> bool {
        true
    }
}
