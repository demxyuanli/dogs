//! `Transfer_ProcessForTransient` (`Transfer_ProcessForTransient.hxx` / `_0.cxx`).
//!
//! Starting objects are `EntityId` stand-ins for `Handle(Standard_Transient)`
//! as used by the InterfaceModel layer in this crate.

use std::sync::{Arc, Mutex, RwLock};

use occt_core::message::{ProgressRange, ProgressScope};

use crate::if_select::graph::EntityId;
use crate::if_select::session::model_copier::CheckIterator;

use super::super::actor::ActorOfTransientProcess;
use super::super::binder::{
    get_typed_result, Binder, BinderHandle, MultipleBinder, SimpleBinderOfTransient, VoidBinder,
};
use super::super::status::{StatusExec, StatusResult, TransferFailure};
use super::iterator::IteratorOfProcessForTransient;
use super::TransientProcess;

#[derive(Clone)]
struct MappedEnt {
    ent: EntityId,
    binder: Option<BinderHandle>,
}

/// Actor callback stored to break circular Arc types at construction.
type ActorCb = Arc<dyn ActorOfTransientProcess>;

/// `Transfer_ProcessForTransient`.
pub struct ProcessForTransient {
    errh: RwLock<bool>,
    trace: RwLock<i32>,
    level: RwLock<i32>,
    rootl: RwLock<i32>,
    rootm: RwLock<bool>,
    roots: RwLock<Vec<i32>>,
    last_obj: Mutex<EntityId>,
    last_bnd: Mutex<Option<BinderHandle>>,
    index: Mutex<i32>,
    actor: RwLock<Option<ActorCb>>,
    map: RwLock<Vec<MappedEnt>>,
    messenger_lines: Mutex<Vec<String>>,
}

impl ProcessForTransient {
    /// `Transfer_ProcessForTransient(nb)` (`cxx:48-58`).
    pub fn new(nb: i32) -> Self {
        let _ = nb;
        Self {
            errh: RwLock::new(true),
            trace: RwLock::new(0),
            level: RwLock::new(0),
            rootl: RwLock::new(0),
            rootm: RwLock::new(false),
            roots: RwLock::new(Vec::new()),
            last_obj: Mutex::new(0),
            last_bnd: Mutex::new(None),
            index: Mutex::new(0),
            actor: RwLock::new(None),
            map: RwLock::new(Vec::new()),
            messenger_lines: Mutex::new(Vec::new()),
        }
    }

    pub fn set_actor_callback(&self, actor: Option<ActorCb>) {
        if let Ok(mut a) = self.actor.write() {
            // SetActor cumulation (`cxx:157-181`).
            match (&*a, actor) {
                (None, Some(new_a)) | (Some(_), Some(new_a)) => {
                    *a = Some(new_a);
                }
                (_, None) => {
                    *a = None;
                }
            }
        }
    }

    pub fn clear(&self) {
        *self.level.write().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.rootl.write().unwrap_or_else(|e| e.into_inner()) = 0;
        self.roots.write().unwrap_or_else(|e| e.into_inner()).clear();
        self.map.write().unwrap_or_else(|e| e.into_inner()).clear();
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }

    /// `Clean` (`cxx:91-143`) — rebuild map dropping null binders.
    pub fn clean(&self) {
        let mut map = self.map.write().unwrap_or_else(|e| e.into_inner());
        let unb = map.iter().filter(|e| e.binder.is_none()).count();
        if unb == 0 {
            return;
        }
        let old = std::mem::take(&mut *map);
        let mut remap = vec![0i32; old.len()];
        for (i, ent) in old.into_iter().enumerate() {
            if ent.binder.is_none() {
                continue;
            }
            map.push(ent);
            remap[i] = map.len() as i32;
        }
        let mut roots = self.roots.write().unwrap_or_else(|e| e.into_inner());
        let new_roots: Vec<i32> = roots
            .iter()
            .filter_map(|&j| {
                let u = (j as usize).wrapping_sub(1);
                if u < remap.len() && remap[u] != 0 {
                    Some(remap[u])
                } else {
                    None
                }
            })
            .collect();
        *roots = new_roots;
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = None;
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = 0;
    }

    pub fn set_error_handle(&self, err: bool) {
        *self.errh.write().unwrap_or_else(|e| e.into_inner()) = err;
    }
    pub fn error_handle(&self) -> bool {
        *self.errh.read().unwrap_or_else(|e| e.into_inner())
    }
    pub fn set_trace_level(&self, t: i32) {
        *self.trace.write().unwrap_or_else(|e| e.into_inner()) = t;
    }
    pub fn trace_level(&self) -> i32 {
        *self.trace.read().unwrap_or_else(|e| e.into_inner())
    }
    pub fn nesting_level(&self) -> i32 {
        *self.level.read().unwrap_or_else(|e| e.into_inner())
    }
    pub fn reset_nesting_level(&self) {
        *self.level.write().unwrap_or_else(|e| e.into_inner()) = 0;
    }
    pub fn set_root_management(&self, stat: bool) {
        *self.rootm.write().unwrap_or_else(|e| e.into_inner()) = stat;
    }

    pub fn nb_mapped(&self) -> i32 {
        self.map.read().map(|m| m.len() as i32).unwrap_or(0)
    }

    pub fn mapped(&self, num: i32) -> EntityId {
        self.map
            .read()
            .ok()
            .and_then(|m| m.get((num as usize).wrapping_sub(1)).map(|e| e.ent))
            .unwrap_or(0)
    }

    pub fn map_item(&self, num: i32) -> Option<BinderHandle> {
        self.map
            .read()
            .ok()
            .and_then(|m| m.get((num as usize).wrapping_sub(1)).and_then(|e| e.binder.clone()))
    }

    pub fn map_index(&self, ent: EntityId) -> i32 {
        self.map
            .read()
            .ok()
            .and_then(|m| m.iter().position(|e| e.ent == ent).map(|i| (i + 1) as i32))
            .unwrap_or(0)
    }

    /// `Find` (`cxx:192-209`).
    pub fn find(&self, start: EntityId) -> Option<BinderHandle> {
        let last = *self.last_obj.lock().unwrap_or_else(|e| e.into_inner());
        let idx = *self.index.lock().unwrap_or_else(|e| e.into_inner());
        if last == start && idx > 0 {
            return self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()).clone();
        }
        let index = self.map_index(start);
        if index > 0 {
            return self.map_item(index);
        }
        None
    }

    pub fn is_bound(&self, start: EntityId) -> bool {
        self.find(start).map(|b| b.has_result()).unwrap_or(false)
    }

    pub fn is_already_used(&self, start: EntityId) -> Result<bool, TransferFailure> {
        let Some(binder) = self.find(start) else {
            self.start_trace(None, start, self.nesting_level(), 4);
            return Err(TransferFailure::new(
                "TransferProcess : IsAlreadyUsed, transfer not done cannot be used...",
            ));
        };
        Ok(binder.status() == StatusResult::Used)
    }

    /// `FindAndMask` (`cxx:239-260`).
    fn find_and_mask(&self, start: EntityId) -> Option<BinderHandle> {
        let last = *self.last_obj.lock().unwrap_or_else(|e| e.into_inner());
        let idx = *self.index.lock().unwrap_or_else(|e| e.into_inner());
        if last == start && idx > 0 {
            return self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()).clone();
        }
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = start;
        let index = self.map_index(start);
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = index;
        let bnd = if index > 0 {
            self.map_item(index)
        } else {
            None
        };
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = bnd.clone();
        bnd
    }

    /// `Bind` (`cxx:264-311`).
    pub fn bind(&self, start: EntityId, binder: BinderHandle) {
        let former = self.find_and_mask(start);
        let mut theindex = *self.index.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(ref former) = former {
            if former.is_void_binder() {
                binder.merge(former.as_ref());
                if theindex > 0 {
                    if let Ok(mut m) = self.map.write() {
                        if let Some(slot) = m.get_mut((theindex as usize) - 1) {
                            slot.binder = Some(binder.clone());
                        }
                    }
                }
            } else if former.status() == StatusResult::Used {
                self.start_trace(Some(former.as_ref()), start, self.nesting_level(), 4);
                // OCCT throws; record fail and return.
                binder.add_fail("TransferProcess : Bind, already Bound");
            } else {
                if self.trace_level() > 2 {
                    self.start_trace(Some(former.as_ref()), start, self.nesting_level(), 5);
                }
                for f in former.fails() {
                    binder.add_fail(&f);
                }
                for w in former.warnings() {
                    binder.add_warning(&w);
                }
            }
        }
        let last_null = self
            .last_bnd
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_none();
        if theindex == 0 || last_null {
            if theindex == 0 {
                if let Ok(mut m) = self.map.write() {
                    m.push(MappedEnt {
                        ent: start,
                        binder: Some(binder.clone()),
                    });
                    theindex = m.len() as i32;
                }
                *self.index.lock().unwrap_or_else(|e| e.into_inner()) = theindex;
            } else if let Ok(mut m) = self.map.write() {
                if let Some(slot) = m.get_mut((theindex as usize) - 1) {
                    slot.binder = Some(binder.clone());
                }
            }
            *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = Some(binder);
        } else {
            *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = Some(binder.clone());
            if let Ok(mut m) = self.map.write() {
                if theindex > 0 {
                    if let Some(slot) = m.get_mut((theindex as usize) - 1) {
                        slot.binder = Some(binder);
                    }
                }
            }
        }
    }

    pub fn rebind(&self, start: EntityId, binder: BinderHandle) {
        self.bind(start, binder);
    }

    /// `Unbind` (`cxx:323-358`).
    pub fn unbind(&self, start: EntityId) -> bool {
        let former = self.find_and_mask(start);
        let theindex = *self.index.lock().unwrap_or_else(|e| e.into_inner());
        if theindex == 0 {
            return false;
        }
        let Some(former) = former else {
            return false;
        };
        if former.is_void_binder() {
            return true;
        }
        let last = self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()).clone();
        if let Ok(mut m) = self.map.write() {
            if let Some(slot) = m.get_mut((theindex as usize) - 1) {
                slot.binder = last;
            }
        }
        if let Ok(mut roots) = self.roots.write() {
            if roots.contains(&theindex) {
                roots.retain(|&i| i != theindex);
            }
        }
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = None;
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        true
    }

    pub fn find_else_bind(&self, start: EntityId) -> BinderHandle {
        if let Some(b) = self.find_and_mask(start) {
            return b;
        }
        let binder = VoidBinder::new();
        self.bind(start, binder.clone());
        binder
    }

    pub fn add_fail(&self, start: EntityId, mess: &str, orig: &str) {
        let binder = match self.find_and_mask(start) {
            Some(b) => b,
            None => {
                let b = VoidBinder::new();
                self.bind(start, b.clone());
                b
            }
        };
        binder.add_fail_orig(mess, orig);
        if self.trace_level() > 0 {
            self.start_trace(Some(binder.as_ref()), start, self.nesting_level(), 1);
            self.trace_line(&format!("    --> Fail : {mess}"));
        }
    }

    pub fn add_warning(&self, start: EntityId, mess: &str, orig: &str) {
        let binder = match self.find_and_mask(start) {
            Some(b) => b,
            None => {
                let b = VoidBinder::new();
                self.bind(start, b.clone());
                b
            }
        };
        binder.add_warning_orig(mess, orig);
        if self.trace_level() > 1 {
            self.start_trace(Some(binder.as_ref()), start, self.nesting_level(), 2);
            self.trace_line(&format!("    --> Warning : {mess}"));
        }
    }

    pub fn bind_transient(
        &self,
        start: EntityId,
        res: Arc<dyn std::any::Any + Send + Sync>,
    ) {
        let former = self.find(start);
        if let Some(ref f) = former {
            if let Some(simple) = f.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                if simple.status() == StatusResult::Void {
                    simple.set_result(res);
                    return;
                }
            }
        }
        let binder = SimpleBinderOfTransient::new();
        binder.set_result(res);
        if former.is_none() {
            self.bind(start, binder);
        } else {
            self.rebind(start, binder);
        }
    }

    pub fn find_transient(
        &self,
        start: EntityId,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        let binder = self.find(start)?;
        let simple = binder
            .as_any()
            .downcast_ref::<SimpleBinderOfTransient>()?;
        if !simple.has_result() {
            return None;
        }
        simple.result()
    }

    pub fn bind_multiple(&self, start: EntityId) -> Result<(), TransferFailure> {
        let binder = self.find_and_mask(start);
        if let Some(ref b) = binder {
            if !b.is_multiple_binder() {
                self.start_trace(Some(b.as_ref()), start, self.nesting_level(), 4);
                return Err(TransferFailure::new("TransferProcess : BindMultiple"));
            }
        } else {
            self.bind(start, MultipleBinder::new());
        }
        Ok(())
    }

    pub fn add_multiple(
        &self,
        start: EntityId,
        res: Arc<dyn std::any::Any + Send + Sync>,
    ) -> Result<(), TransferFailure> {
        let binder = self.find_and_mask(start);
        let Some(b) = binder else {
            self.start_trace(None, start, self.nesting_level(), 4);
            return Err(TransferFailure::new(
                "TransferProcess : AddMultiple, nothing bound",
            ));
        };
        let Some(mul) = b.as_any().downcast_ref::<MultipleBinder>() else {
            self.start_trace(Some(b.as_ref()), start, self.nesting_level(), 4);
            return Err(TransferFailure::new(
                "TransferProcess : AddMultiple, Binder not a MultipleBinder",
            ));
        };
        mul.add_result_item(res);
        Ok(())
    }

    pub fn find_typed_transient<T: std::any::Any + Send + Sync>(
        &self,
        start: EntityId,
    ) -> Option<Arc<T>> {
        get_typed_result(self.find(start).as_ref())
    }

    pub fn set_root(&self, start: EntityId) {
        let index = self.map_index(start);
        if index == 0 {
            return;
        }
        if let Ok(mut r) = self.roots.write() {
            if !r.contains(&index) {
                r.push(index);
            }
        }
        if self.trace_level() > 2 {
            self.start_trace(
                self.map_item(index).as_deref(),
                start,
                self.nesting_level(),
                3,
            );
        }
    }

    pub fn nb_roots(&self) -> i32 {
        self.roots.read().map(|r| r.len() as i32).unwrap_or(0)
    }

    pub fn root(&self, num: i32) -> EntityId {
        let ind = self
            .roots
            .read()
            .ok()
            .and_then(|r| r.get((num as usize).wrapping_sub(1)).copied())
            .unwrap_or(0);
        self.mapped(ind)
    }

    pub fn root_item(&self, num: i32) -> Option<BinderHandle> {
        let ind = self
            .roots
            .read()
            .ok()
            .and_then(|r| r.get((num as usize).wrapping_sub(1)).copied())
            .unwrap_or(0);
        self.map_item(ind)
    }

    pub fn root_index(&self, start: EntityId) -> i32 {
        let index = self.map_index(start);
        if index == 0 {
            return 0;
        }
        self.roots
            .read()
            .ok()
            .and_then(|r| r.iter().position(|&i| i == index).map(|i| (i + 1) as i32))
            .unwrap_or(0)
    }

    pub fn recognize(&self, start: EntityId) -> bool {
        let actor = self.actor.read().ok().and_then(|a| a.clone());
        let mut actor = actor;
        while let Some(a) = actor {
            if a.recognize(start) {
                return true;
            }
            actor = a.next();
        }
        false
    }

    /// `Transferring` (`cxx:813-971`).
    ///
    /// Kept without a progress argument for the existing call sites; OCCT's default argument is
    /// `Message_ProgressRange()` (`Transfer_ProcessForTransient.hxx`).
    pub fn transferring(&self, start: EntityId, tp: &TransientProcess) -> Option<BinderHandle> {
        self.transferring_with_progress(start, tp, &ProgressRange::default())
    }

    /// `Transferring(start, theProgress)` (`cxx:813-971`).
    pub fn transferring_with_progress(
        &self,
        start: EntityId,
        tp: &TransientProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        let former = self.find_and_mask(start);
        let mut has_dead_loop = false;
        if let Some(ref former) = former {
            if former.has_result() {
                former.set_already_used();
                return Some(former.clone());
            }
            match former.status_exec() {
                StatusExec::Initial => {}
                StatusExec::Done => return Some(former.clone()),
                StatusExec::Run => {
                    former.set_status_exec(StatusExec::Loop);
                    return Some(former.clone());
                }
                StatusExec::Error => {
                    self.start_trace(
                        Some(former.as_ref()),
                        start,
                        self.nesting_level(),
                        if self.trace_level() != 0 { 0 } else { 4 },
                    );
                    former.add_fail("TransferProcess : Transfer in Error Status");
                    return Some(former.clone());
                }
                StatusExec::Loop => {
                    self.start_trace(
                        Some(former.as_ref()),
                        start,
                        self.nesting_level(),
                        if self.trace_level() != 0 { 0 } else { 4 },
                    );
                    has_dead_loop = true;
                }
            }
            if !has_dead_loop {
                former.set_status_exec(StatusExec::Run);
            }
        }

        let mut newbind = false;
        let binder = if has_dead_loop {
            let binder = former.clone().unwrap();
            binder.add_fail("Transfer: Head of Dead Loop");
            binder.add_fail("Transfer in dead Loop");
            Some(binder)
        } else if self.error_handle() {
            match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                self.transfer_product(start, tp, the_progress)
            })) {
                Ok(b) => b,
                Err(_) => {
                    let mut b = self.find(start);
                    if b.is_none() {
                        let vb = VoidBinder::new();
                        self.bind(start, vb.clone());
                        newbind = true;
                        b = Some(vb);
                    }
                    if let Some(ref binder) = b {
                        binder.add_fail("Transfer stopped by exception raising");
                    }
                    *self.level.write().unwrap_or_else(|e| e.into_inner()) =
                        self.nesting_level(); // keep
                    b
                }
            }
        } else {
            self.transfer_product(start, tp, the_progress)
        };

        // `if (theProgress.UserBreak()) return occ::handle<Transfer_Binder>();` (`cxx:930-933`).
        if the_progress.user_break() {
            return None;
        }

        if !newbind {
            if let Some(ref binder) = binder {
                if former.is_none() {
                    if !self.is_bound(start) {
                        self.bind(start, binder.clone());
                    } else {
                        self.rebind(start, binder.clone());
                    }
                } else {
                    self.rebind(start, binder.clone());
                }
            } else {
                if let Some(ref former) = former {
                    former.set_status_exec(StatusExec::Done);
                }
                return None;
            }
        }

        let level = self.nesting_level();
        let rootl = *self.rootl.read().unwrap_or_else(|e| e.into_inner());
        if rootl >= level {
            *self.rootl.write().unwrap_or_else(|e| e.into_inner()) = 0;
            if *self.rootm.read().unwrap_or_else(|e| e.into_inner()) {
                if let Some(ref b) = binder {
                    if b.status() != StatusResult::Void {
                        self.set_root(start);
                    }
                }
            }
        }
        self.last_bnd
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone()
            .or(binder)
    }

    /// `TransferProduct` (`cxx:975-1024`).
    fn transfer_product(
        &self,
        start: EntityId,
        tp: &TransientProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            *lev += 1;
        }
        // `Message_ProgressScope aScope(theProgress, nullptr, 1, true)` (`cxx:984`).
        let a_scope = ProgressScope::new(the_progress, None, 1.0, true);
        let mut binder = None;
        let mut actor = self.actor.read().ok().and_then(|a| a.clone());
        while let Some(a) = actor {
            if a.recognize(start) {
                // `actor->Transferring(start, this, aScope.Next())` (`cxx:989`).
                binder = a.transfer(start, tp, &a_scope.next_step());
            } else {
                binder = None;
            }
            if binder.is_some() {
                break;
            }
            actor = a.next();
        }
        if binder.is_none() {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            if *lev > 0 {
                *lev -= 1;
            }
            return None;
        }
        if let Some(ref b) = binder {
            let rootl = *self.rootl.read().unwrap_or_else(|e| e.into_inner());
            if rootl == 0 && b.status_exec() == StatusExec::Done {
                let level = *self.level.read().unwrap_or_else(|e| e.into_inner());
                *self.rootl.write().unwrap_or_else(|e| e.into_inner()) = level - 1;
            }
        }
        {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            if *lev > 0 {
                *lev -= 1;
            }
        }
        binder
    }

    pub fn is_looping(&self, alevel: i32) -> bool {
        alevel > self.nb_mapped()
    }

    pub fn root_result(&self, withstart: bool) -> IteratorOfProcessForTransient {
        let mut iter = IteratorOfProcessForTransient::new(withstart);
        let max = self.nb_roots();
        for j in 1..=max {
            let i = self
                .roots
                .read()
                .ok()
                .and_then(|r| r.get((j as usize) - 1).copied())
                .unwrap_or(0);
            let Some(binder) = self.map_item(i) else {
                continue;
            };
            if withstart {
                iter.add_with_start(binder, self.mapped(i));
            } else {
                iter.add(binder);
            }
        }
        iter
    }

    pub fn complete_result(&self, withstart: bool) -> IteratorOfProcessForTransient {
        let mut iter = IteratorOfProcessForTransient::new(withstart);
        for i in 1..=self.nb_mapped() {
            let Some(binder) = self.map_item(i) else {
                continue;
            };
            if withstart {
                iter.add_with_start(binder, self.mapped(i));
            } else {
                iter.add(binder);
            }
        }
        iter
    }

    pub fn abnormal_result(&self) -> IteratorOfProcessForTransient {
        let mut iter = IteratorOfProcessForTransient::new(true);
        for i in 1..=self.nb_mapped() {
            let Some(binder) = self.map_item(i) else {
                continue;
            };
            let statex = binder.status_exec();
            if statex != StatusExec::Initial && statex != StatusExec::Done {
                iter.add_with_start(binder, self.mapped(i));
            }
        }
        iter
    }

    pub fn check_list(&self, erronly: bool) -> CheckIterator {
        let mut list = CheckIterator::default();
        for i in 1..=self.nb_mapped() {
            let Some(binder) = self.map_item(i) else {
                continue;
            };
            let statex = binder.status_exec();
            if statex != StatusExec::Initial
                && statex != StatusExec::Done
                && binder.fails().is_empty()
            {
                binder.add_fail("Transfer in Abnormal Status (!= Initial or Done)");
            }
            if binder.fails().is_empty() && (erronly || binder.warnings().is_empty()) {
                continue;
            }
            for f in binder.fails() {
                list.add_fail(&f);
            }
            list.warnings.extend(binder.warnings());
        }
        list
    }

    pub fn remove_result(&self, start: EntityId, level: i32) {
        let _ = level;
        let ind = self.map_index(start);
        if ind == 0 {
            return;
        }
        // Scope computation UNPORTED (ComputeScopes commented in OCCT).
        // level==0: unbind start only.
        let _ = self.unbind(start);
    }

    pub fn start_trace(
        &self,
        binder: Option<&dyn super::super::binder::Binder>,
        start: EntityId,
        level: i32,
        mode: i32,
    ) {
        let trace = self.trace_level();
        if trace > 3 {
            let mut s = String::new();
            match mode {
                1 => s.push_str("  ###  Fail"),
                2 => s.push_str("  ###  Warning"),
                3 => s.push_str(&format!("  ###  New Root n0 {}", self.nb_roots())),
                4 => s.push_str("  ###  Exception"),
                5 => s.push_str("  ###  Substitution"),
                6 => s.push_str("  ###  Information"),
                _ => {}
            }
            if level > 1 {
                s.push_str(" (nested)");
            }
            if mode >= 0 && mode != 3 {
                s.push_str(&format!(" at {} Roots", self.nb_roots()));
            }
            self.trace_line(&s);
        }
        if start != 0 {
            self.trace_line(&format!(" Type:Entity#{start}"));
        }
        if let Some(binder) = binder {
            let mut bnd = Some(binder as &dyn super::super::binder::Binder);
            // Can't easily walk next from &dyn; use handle if available via status.
            let mut hasres = false;
            let mut types = String::new();
            // Single binder result type; next-chain via Option from a cloned path is limited here.
            if binder.status() != StatusResult::Void {
                types.push_str(binder.result_type_name());
                hasres = true;
            }
            let mut next = binder.next_result();
            while let Some(n) = next {
                if n.status() != StatusResult::Void {
                    if hasres {
                        types.push_str(" , ");
                    } else {
                        // first
                    }
                    types.push_str(n.result_type_name());
                    hasres = true;
                }
                next = n.next_result();
            }
            let _ = bnd;
            if hasres {
                self.trace_line(&format!("  ---  Result Type : {types}"));
            } else if mode > 2 {
                self.trace_line("  ---  No Result recorded");
            }
        }
    }

    fn trace_line(&self, line: &str) {
        if let Ok(mut g) = self.messenger_lines.lock() {
            g.push(line.to_string());
        }
    }

    pub fn messenger_lines(&self) -> Vec<String> {
        self.messenger_lines
            .lock()
            .map(|g| g.clone())
            .unwrap_or_default()
    }
}
