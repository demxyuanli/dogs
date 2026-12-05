//! `Transfer_ProcessForFinder` — same control flow as ProcessForTransient with
//! Finder keys (`Transfer_FindHasher` / Equates).

use std::sync::{Arc, Mutex, RwLock};

use occt_core::message::{ProgressRange, ProgressScope};

use crate::if_select::graph::EntityId;

use super::super::actor::ActorOfFinderProcess;
use super::super::binder::{BinderHandle, SimpleBinderOfTransient, VoidBinder};
use super::super::finder::{Finder, FinderHandle, TransientMapper};
use super::super::status::{StatusExec, StatusResult};
use super::iterator::IteratorOfProcessForFinder;
use super::FinderProcess;

struct MappedFinder {
    finder: FinderHandle,
    binder: Option<BinderHandle>,
}

type ActorCb = Arc<dyn ActorOfFinderProcess>;

/// `Transfer_ProcessForFinder`.
pub struct ProcessForFinder {
    errh: RwLock<bool>,
    trace: RwLock<i32>,
    level: RwLock<i32>,
    rootl: RwLock<i32>,
    rootm: RwLock<bool>,
    roots: RwLock<Vec<usize>>,
    last_obj: Mutex<Option<FinderHandle>>,
    last_bnd: Mutex<Option<BinderHandle>>,
    index: Mutex<i32>,
    actor: RwLock<Option<ActorCb>>,
    map: RwLock<Vec<MappedFinder>>,
}

impl ProcessForFinder {
    pub fn new(nb: i32) -> Self {
        let _ = nb;
        Self {
            errh: RwLock::new(true),
            trace: RwLock::new(0),
            level: RwLock::new(0),
            rootl: RwLock::new(0),
            rootm: RwLock::new(false),
            roots: RwLock::new(Vec::new()),
            last_obj: Mutex::new(None),
            last_bnd: Mutex::new(None),
            index: Mutex::new(0),
            actor: RwLock::new(None),
            map: RwLock::new(Vec::new()),
        }
    }

    pub fn set_actor_callback(&self, actor: Option<ActorCb>) {
        if let Ok(mut a) = self.actor.write() {
            *a = actor;
        }
    }

    pub fn clear(&self) {
        *self.level.write().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.rootl.write().unwrap_or_else(|e| e.into_inner()) = 0;
        self.roots.write().unwrap_or_else(|e| e.into_inner()).clear();
        self.map.write().unwrap_or_else(|e| e.into_inner()).clear();
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = 0;
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = None;
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }

    pub fn set_error_handle(&self, err: bool) {
        *self.errh.write().unwrap_or_else(|e| e.into_inner()) = err;
    }
    pub fn set_trace_level(&self, t: i32) {
        *self.trace.write().unwrap_or_else(|e| e.into_inner()) = t;
    }
    pub fn trace_level(&self) -> i32 {
        *self.trace.read().unwrap_or_else(|e| e.into_inner())
    }

    pub fn nb_mapped(&self) -> i32 {
        self.map.read().map(|m| m.len() as i32).unwrap_or(0)
    }

    pub fn mapped(&self, num: i32) -> Option<FinderHandle> {
        self.map
            .read()
            .ok()
            .and_then(|m| m.get((num as usize).wrapping_sub(1)).map(|e| e.finder.clone()))
    }

    pub fn map_item(&self, num: i32) -> Option<BinderHandle> {
        self.map
            .read()
            .ok()
            .and_then(|m| m.get((num as usize).wrapping_sub(1)).and_then(|e| e.binder.clone()))
    }

    pub fn map_index(&self, finder: &dyn Finder) -> i32 {
        self.map
            .read()
            .ok()
            .and_then(|m| {
                m.iter()
                    .position(|e| e.finder.equates(finder))
                    .map(|i| (i + 1) as i32)
            })
            .unwrap_or(0)
    }

    pub fn find(&self, finder: &dyn Finder) -> Option<BinderHandle> {
        let idx = self.map_index(finder);
        if idx == 0 {
            None
        } else {
            self.map_item(idx)
        }
    }

    fn find_and_mask(&self, finder: FinderHandle) -> Option<BinderHandle> {
        *self.last_obj.lock().unwrap_or_else(|e| e.into_inner()) = Some(finder.clone());
        let index = self.map_index(finder.as_ref());
        *self.index.lock().unwrap_or_else(|e| e.into_inner()) = index;
        let bnd = if index > 0 {
            self.map_item(index)
        } else {
            None
        };
        *self.last_bnd.lock().unwrap_or_else(|e| e.into_inner()) = bnd.clone();
        bnd
    }

    pub fn bind(&self, finder: FinderHandle, binder: BinderHandle) {
        let former = self.find_and_mask(finder.clone());
        let mut theindex = *self.index.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(ref former) = former {
            if former.is_void_binder() {
                binder.merge(former.as_ref());
            } else if former.status() == StatusResult::Used {
                binder.add_fail("TransferProcess : Bind, already Bound");
            } else {
                for f in former.fails() {
                    binder.add_fail(&f);
                }
                for w in former.warnings() {
                    binder.add_warning(&w);
                }
            }
        }
        if theindex == 0 {
            if let Ok(mut m) = self.map.write() {
                m.push(MappedFinder {
                    finder,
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
    }

    pub fn set_root(&self, finder: &dyn Finder) {
        let index = self.map_index(finder);
        if index == 0 {
            return;
        }
        let pos = (index - 1) as usize;
        if let Ok(mut r) = self.roots.write() {
            if !r.contains(&pos) {
                r.push(pos);
            }
        }
    }

    pub fn nb_roots(&self) -> i32 {
        self.roots.read().map(|r| r.len() as i32).unwrap_or(0)
    }

    pub fn root(&self, num: i32) -> Option<FinderHandle> {
        let idx = self
            .roots
            .read()
            .ok()
            .and_then(|r| r.get((num as usize).wrapping_sub(1)).copied())?;
        self.mapped((idx + 1) as i32)
    }

    pub fn root_index(&self, finder: &dyn Finder) -> i32 {
        let map_i = self.map_index(finder);
        if map_i == 0 {
            return 0;
        }
        let pos = (map_i - 1) as usize;
        self.roots
            .read()
            .ok()
            .and_then(|r| r.iter().position(|&i| i == pos).map(|i| (i + 1) as i32))
            .unwrap_or(0)
    }

    pub fn transferring(
        &self,
        finder: FinderHandle,
        fp: &FinderProcess,
    ) -> Option<BinderHandle> {
        self.transferring_with_progress(finder, fp, &ProgressRange::default())
    }

    /// `Transferring(start, theProgress)` (`Transfer_ProcessForFinder_0.cxx:909-985`).
    pub fn transferring_with_progress(
        &self,
        finder: FinderHandle,
        fp: &FinderProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        let former = self.find_and_mask(finder.clone());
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
                    former.add_fail("TransferProcess : Transfer in Error Status");
                    return Some(former.clone());
                }
                StatusExec::Loop => {
                    has_dead_loop = true;
                }
            }
            if !has_dead_loop {
                former.set_status_exec(StatusExec::Run);
            }
        }

        let binder = if has_dead_loop {
            let binder = former.clone().unwrap();
            binder.add_fail("Transfer: Head of Dead Loop");
            binder.add_fail("Transfer in dead Loop");
            Some(binder)
        } else {
            self.transfer_product(finder.clone(), fp, the_progress)
        };

        // `if (theProgress.UserBreak()) return occ::handle<Transfer_Binder>();` (`cxx:938-941`).
        if the_progress.user_break() {
            return None;
        }

        if let Some(ref binder) = binder {
            if former.is_none() {
                self.bind(finder, binder.clone());
            } else {
                self.bind(finder, binder.clone());
            }
        } else if let Some(ref former) = former {
            former.set_status_exec(StatusExec::Done);
            return None;
        }
        binder
    }

    fn transfer_product(
        &self,
        finder: FinderHandle,
        fp: &FinderProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            *lev += 1;
        }
        // `Message_ProgressScope aScope(theProgress, nullptr, 1, true)` (`cxx:997`).
        let a_scope = ProgressScope::new(the_progress, None, 1.0, true);
        let mut binder = None;
        let mut actor = self.actor.read().ok().and_then(|a| a.clone());
        while let Some(a) = actor {
            if a.recognize(finder.as_ref()) {
                // `actor->Transferring(start, this, aScope.Next())` (`cxx:1002`).
                binder = a.transfer(finder.clone(), fp, &a_scope.next_step());
            } else {
                binder = None;
            }
            if binder.is_some() {
                break;
            }
            actor = a.next();
        }
        // `if (aScope.UserBreak()) return occ::handle<Transfer_Binder>();` (`cxx:1014-1017`).
        if a_scope.user_break() {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            if *lev > 0 {
                *lev -= 1;
            }
            return None;
        }
        {
            let mut lev = self.level.write().unwrap_or_else(|e| e.into_inner());
            if *lev > 0 {
                *lev -= 1;
            }
        }
        binder
    }

    pub fn next_mapped_with_attribute(&self, name: &str, num0: i32) -> i32 {
        let start = (num0.max(0) as usize) + 1;
        let nb = self.nb_mapped() as usize;
        for i in start..=nb {
            let Some(f) = self.mapped(i as i32) else {
                continue;
            };
            if f.has_attribute(name) {
                return i as i32;
            }
        }
        0
    }

    pub fn transient_mapper(&self, ent: EntityId) -> FinderHandle {
        // Return existing mapped TransientMapper if present.
        for i in 1..=self.nb_mapped() {
            if let Some(f) = self.mapped(i) {
                if let Some(tm) = f.as_any().downcast_ref::<TransientMapper>() {
                    if tm.value() == ent {
                        return f;
                    }
                }
            }
        }
        TransientMapper::new(ent)
    }

    pub fn find_else_bind(&self, finder: FinderHandle) -> BinderHandle {
        if let Some(b) = self.find_and_mask(finder.clone()) {
            return b;
        }
        let binder = VoidBinder::new();
        self.bind(finder, binder.clone());
        binder
    }

    pub fn bind_transient(
        &self,
        finder: FinderHandle,
        res: Arc<dyn std::any::Any + Send + Sync>,
    ) {
        let binder = SimpleBinderOfTransient::new();
        binder.set_result(res);
        self.bind(finder, binder);
    }

    pub fn start_trace(
        &self,
        _binder: Option<&dyn super::super::binder::Binder>,
        _finder: Option<&dyn Finder>,
        _level: i32,
        _mode: i32,
    ) {
    }

    pub fn root_result(&self, withstart: bool) -> IteratorOfProcessForFinder {
        let mut iter = IteratorOfProcessForFinder::new(withstart);
        for j in 1..=self.nb_roots() {
            if let Some(f) = self.root(j) {
                if let Some(b) = self.find(f.as_ref()) {
                    if withstart {
                        iter.add_with_start(b, f);
                    } else {
                        iter.add(b);
                    }
                }
            }
        }
        iter
    }
}
