//! `XSControl_Reader` (`XSControl_Reader.cxx`).

use std::path::Path;
use std::sync::{Arc, Mutex};

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;

use crate::if_select::enums::{PrintCount, ReturnStatus};
use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;

use super::work_session::XsWorkSession;

/// `XSControl_Reader` facade.
pub struct Reader {
    session: Arc<Mutex<XsWorkSession>>,
    root_sta: bool,
    roots: Vec<EntityId>,
    shapes: Vec<TopoShape>,
}

impl Reader {
    /// `XSControl_Reader()` (`cxx:40-43`).
    pub fn new() -> Self {
        let mut r = Self {
            session: Arc::new(Mutex::new(XsWorkSession::new())),
            root_sta: false,
            roots: Vec::new(),
            shapes: Vec::new(),
        };
        r.set_ws(r.session.clone(), true);
        r
    }

    /// `XSControl_Reader(norm)` (`cxx:47-50`).
    pub fn with_norm(norm: &str) -> Self {
        let mut r = Self::new();
        r.set_norm(norm);
        r
    }

    /// `XSControl_Reader(WS, scratch)` (`cxx:54-57`).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>, scratch: bool) -> Self {
        let mut r = Self {
            session: ws.clone(),
            root_sta: false,
            roots: Vec::new(),
            shapes: Vec::new(),
        };
        r.set_ws(ws, scratch);
        r
    }

    /// `SetNorm` (`cxx:61-74`).
    pub fn set_norm(&mut self, norm: &str) -> bool {
        let Ok(mut sess) = self.session.lock() else {
            return false;
        };
        let stat = sess.select_norm(norm);
        if stat {
            sess.init_transfer_reader(0);
            sess.init_transfer_reader(4);
        }
        stat
    }

    /// `SetWS` (`cxx:78-95`).
    pub fn set_ws(&mut self, ws: Arc<Mutex<XsWorkSession>>, scratch: bool) {
        self.root_sta = false;
        self.roots.clear();
        self.session = ws;
        let Ok(mut sess) = self.session.lock() else {
            return;
        };
        if sess.norm_adaptor().is_none() {
            return;
        }
        if scratch || sess.model().is_none() {
            let _ = sess.new_model();
        }
        sess.init_transfer_reader(0);
        sess.init_transfer_reader(4);
    }

    pub fn ws(&self) -> Arc<Mutex<XsWorkSession>> {
        self.session.clone()
    }

    /// `ReadFile` (`cxx:106-111`).
    pub fn read_file(&mut self, filename: &Path) -> ReturnStatus {
        let Ok(mut sess) = self.session.lock() else {
            return ReturnStatus::RetError;
        };
        let stat = sess.read_file(filename);
        sess.init_transfer_reader(4);
        self.root_sta = false;
        self.roots.clear();
        stat
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.session.lock().ok().and_then(|s| s.model())
    }

    /// `NbRootsForTransfer` (`cxx:162-181`).
    pub fn nb_roots_for_transfer(&mut self) -> i32 {
        if self.root_sta {
            return self.roots.len() as i32;
        }
        self.root_sta = true;
        self.roots.clear();
        let Ok(sess) = self.session.lock() else {
            return 0;
        };
        let Some(g) = sess.base().graph().cloned() else {
            return 0;
        };
        let roots = g.root_entities();
        let tr = sess.transfer_reader();
        for &start in roots.items() {
            if tr.recognize(start) {
                self.roots.push(start);
            }
        }
        self.roots.len() as i32
    }

    pub fn root_for_transfer(&mut self, num: i32) -> Option<EntityId> {
        let nbr = self.nb_roots_for_transfer();
        if num < 1 || num > nbr {
            return None;
        }
        Some(self.roots[(num as usize) - 1])
    }

    pub fn transfer_one_root(&mut self, num: i32) -> bool {
        self.transfer_one_root_with_progress(num, &ProgressRange::default())
    }

    /// `TransferOneRoot(num, theProgress)` (`cxx:200-203`).
    pub fn transfer_one_root_with_progress(&mut self, num: i32, the_progress: &ProgressRange) -> bool {
        let Some(ent) = self.root_for_transfer(num) else {
            return false;
        };
        self.transfer_entity_with_progress(ent, the_progress)
    }

    pub fn transfer_one(&mut self, num: i32) -> bool {
        self.transfer_one_with_progress(num, &ProgressRange::default())
    }

    /// `TransferOne(num, theProgress)` (`cxx:207-210`).
    pub fn transfer_one_with_progress(&mut self, num: i32, the_progress: &ProgressRange) -> bool {
        let Ok(sess) = self.session.lock() else {
            return false;
        };
        if num < 1 || num > sess.base().nb_starting_entities() {
            return false;
        }
        drop(sess);
        self.transfer_entity_with_progress(num, the_progress)
    }

    /// `TransferEntity` (`cxx:214-235`).
    pub fn transfer_entity(&mut self, start: EntityId) -> bool {
        self.transfer_entity_with_progress(start, &ProgressRange::default())
    }

    /// `TransferEntity(theStart, theProgress)` (`cxx:214-235`).
    pub fn transfer_entity_with_progress(
        &mut self,
        start: EntityId,
        the_progress: &ProgressRange,
    ) -> bool {
        if start <= 0 {
            return false;
        }
        let Ok(mut sess) = self.session.lock() else {
            return false;
        };
        let tr = sess.transfer_reader();
        tr.begin_transfer();
        if tr.transfer_one_with_progress(start, true, the_progress) == 0 {
            return false;
        }
        let shape = tr.shape_result(start);
        // Null shapes allowed intentionally (`cxx:231-234`).
        if let Some(sh) = shape {
            self.shapes.push(sh);
        } else {
            // Still count as success with empty placeholder skipped.
            // OCCT appends null shape; we skip push for non-null-only compounds.
        }
        let _ = &mut sess;
        true
    }

    /// `TransferList` (`cxx:239-269`).
    pub fn transfer_list(&mut self, list: &[EntityId]) -> i32 {
        self.transfer_list_with_progress(list, &ProgressRange::default())
    }

    /// `TransferList(theList, theProgress)` (`cxx:239-269`).
    pub fn transfer_list_with_progress(
        &mut self,
        list: &[EntityId],
        the_progress: &ProgressRange,
    ) -> i32 {
        let Ok(sess) = self.session.lock() else {
            return 0;
        };
        let tr = sess.transfer_reader();
        tr.begin_transfer();
        drop(sess);
        self.clear_shapes();
        // `Message_ProgressScope aProgressScope(theProgress, nullptr, theList->Size())`
        // (`cxx:253`).
        let a_ps = ProgressScope::new(the_progress, None, list.len() as f64, false);
        let mut count = 0;
        for &start in list {
            // `i <= theList->Size() && aProgressScope.More()` (`cxx:254`).
            if !a_ps.more() {
                break;
            }
            let Ok(sess) = self.session.lock() else {
                break;
            };
            let tr = sess.transfer_reader();
            if tr.transfer_one_with_progress(start, true, &a_ps.next_step()) == 0 {
                continue;
            }
            if let Some(sh) = tr.shape_result(start) {
                self.shapes.push(sh);
            }
            count += 1;
        }
        count
    }

    /// `TransferRoots` (`cxx:273-298`).
    pub fn transfer_roots(&mut self) -> i32 {
        self.transfer_roots_with_progress(&ProgressRange::default())
    }

    /// `TransferRoots(theProgress)` (`cxx:273-298`).
    pub fn transfer_roots_with_progress(&mut self, the_progress: &ProgressRange) -> i32 {
        self.nb_roots_for_transfer();
        let roots = self.roots.clone();
        let Ok(sess) = self.session.lock() else {
            return 0;
        };
        let tr = sess.transfer_reader();
        tr.begin_transfer();
        drop(sess);
        self.clear_shapes();
        // `Message_ProgressScope aProgressScope(theProgress, "Root", theroots.Size())`
        // (`cxx:282`).
        let a_ps = ProgressScope::new(the_progress, Some("Root"), roots.len() as f64, false);
        let mut count = 0;
        for start in roots {
            // `i <= theroots.Size() && aProgressScope.More()` (`cxx:283`).
            if !a_ps.more() {
                break;
            }
            let Ok(sess) = self.session.lock() else {
                break;
            };
            let tr = sess.transfer_reader();
            if tr.transfer_one_with_progress(start, true, &a_ps.next_step()) == 0 {
                continue;
            }
            if let Some(sh) = tr.shape_result(start) {
                self.shapes.push(sh);
            }
            count += 1;
        }
        count
    }

    pub fn clear_shapes(&mut self) {
        self.shapes.clear();
    }

    pub fn nb_shapes(&self) -> i32 {
        self.shapes.len() as i32
    }

    pub fn shape(&self, num: i32) -> Option<TopoShape> {
        if num < 1 || (num as usize) > self.shapes.len() {
            return None;
        }
        Some(self.shapes[(num as usize) - 1].clone())
    }

    /// `OneShape` (`cxx:330-349`).
    pub fn one_shape(&self) -> Option<TopoShape> {
        if self.shapes.is_empty() {
            return None;
        }
        if self.shapes.len() == 1 {
            return Some(self.shapes[0].clone());
        }
        let b = TopoBuilder::new();
        let compound = b.make_compound_of(&self.shapes);
        Some(compound.0)
    }

    pub fn shapes(&self) -> &[TopoShape] {
        &self.shapes
    }

    pub fn print_check_load(&self, _failsonly: bool, _mode: PrintCount) {
        // Trace print — deferred to messenger.
    }

    pub fn print_stats_transfer(&self, what: i32, mode: i32) {
        if let Ok(sess) = self.session.lock() {
            sess.transfer_reader().print_stats(what, mode);
        }
    }
}

impl Default for Reader {
    fn default() -> Self {
        Self::new()
    }
}
