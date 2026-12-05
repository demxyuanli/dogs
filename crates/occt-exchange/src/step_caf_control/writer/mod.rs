//! `STEPCAFControl_Writer` (`STEPCAFControl_Writer.cxx` / `.hxx`).
//!
//! Write / Transfer control flow into STEP via existing
//! `crate::xcaf::document_to_step` / `crate::step` write paths.

mod modes;
mod transfer;
mod write_attrs;
mod write_dgts;

use std::collections::{HashMap, HashSet};
use std::sync::{Arc, Mutex};

use occt_topo::shape::TopoShape;

use crate::xs_control::XsWorkSession;

use super::actor_write::ActorWrite;
use super::controller::Controller;
use super::extern_file::ExternFile;

pub use transfer::StepModelType;

/// `STEPCAFControl_Writer`.
pub struct CafWriter {
    pub(crate) color_mode: bool,
    pub(crate) name_mode: bool,
    pub(crate) layer_mode: bool,
    pub(crate) props_mode: bool,
    pub(crate) metadata_mode: bool,
    pub(crate) shuo_mode: bool,
    pub(crate) gdt_mode: bool,
    pub(crate) mat_mode: bool,
    pub(crate) vis_mat_mode: bool,
    pub(crate) is_clean_duplicates: bool,

    pub(crate) actor: ActorWrite,
    pub(crate) files: HashMap<String, ExternFile>,
    /// `myLabEF` label -> extern file name.
    pub(crate) lab_ef: HashMap<usize, String>,
    /// `myLabels` label -> shape.
    pub(crate) labels: HashMap<usize, TopoShape>,
    pub(crate) pure_ref_labels: HashMap<usize, TopoShape>,
    pub(crate) root_labels: HashSet<usize>,
    pub(crate) pending_shapes: Vec<TopoShape>,
    /// Serialized STEP text per extern file name. OCCT keeps the same payload
    /// in each `STEPCAFControl_ExternFile`'s work session model, which
    /// `Write` sends with `GetWS()->SendAll` (`STEPCAFControl_Writer.cxx:343`).
    pub(crate) extern_texts: HashMap<String, String>,
    pub(crate) cascade_unit_mm: f64,
    pub(crate) step_text: Option<String>,
    pub(crate) session: Option<Arc<Mutex<XsWorkSession>>>,
}

impl CafWriter {
    /// `STEPCAFControl_Writer()` (`cxx:245-260`).
    pub fn new() -> Self {
        Controller::init();
        let mut w = Self {
            color_mode: true,
            name_mode: true,
            layer_mode: true,
            props_mode: true,
            metadata_mode: true,
            shuo_mode: true,
            gdt_mode: true,
            mat_mode: true,
            vis_mat_mode: false,
            is_clean_duplicates: false,
            actor: ActorWrite::new(),
            files: HashMap::new(),
            lab_ef: HashMap::new(),
            labels: HashMap::new(),
            pure_ref_labels: HashMap::new(),
            root_labels: HashSet::new(),
            pending_shapes: Vec::new(),
            extern_texts: HashMap::new(),
            cascade_unit_mm: 1.0,
            step_text: None,
            session: None,
        };
        w.init(Arc::new(Mutex::new(XsWorkSession::new())), true);
        w
    }

    /// `STEPCAFControl_Writer(WS, scratch)` (`cxx:264-279`).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>, scratch: bool) -> Self {
        Controller::init();
        let mut w = Self {
            color_mode: true,
            name_mode: true,
            layer_mode: true,
            props_mode: true,
            metadata_mode: true,
            shuo_mode: true,
            gdt_mode: true,
            mat_mode: true,
            vis_mat_mode: false,
            is_clean_duplicates: false,
            actor: ActorWrite::new(),
            files: HashMap::new(),
            lab_ef: HashMap::new(),
            labels: HashMap::new(),
            pure_ref_labels: HashMap::new(),
            root_labels: HashSet::new(),
            pending_shapes: Vec::new(),
            extern_texts: HashMap::new(),
            cascade_unit_mm: 1.0,
            step_text: None,
            session: None,
        };
        w.init(ws, scratch);
        w
    }

    /// `Init` (`cxx:283-296`).
    pub fn init(&mut self, ws: Arc<Mutex<XsWorkSession>>, _scratch: bool) {
        // SelectNorm("STEP") — UNPORTED without STEPControl_Controller registration
        // on XsWorkSession (Writer.cxx:286). Geometry write uses document_to_step.
        self.session = Some(ws);
        self.files.clear();
        self.lab_ef.clear();
        self.labels.clear();
        self.pure_ref_labels.clear();
        self.root_labels.clear();
        self.pending_shapes.clear();
        self.extern_texts.clear();
        self.step_text = None;
    }

    /// `ExternFile(label)` (`cxx:538-548`).
    pub fn extern_file_by_label(&self, label: usize) -> Option<&ExternFile> {
        let name = self.lab_ef.get(&label)?;
        self.files.get(name)
    }

    /// `ExternFile(name)` (`cxx:552-562`).
    pub fn extern_file_by_name(&self, name: &str) -> Option<&ExternFile> {
        self.files.get(name)
    }

    pub fn step_text(&self) -> Option<&str> {
        self.step_text.as_deref()
    }

    pub fn pending_shapes(&self) -> &[TopoShape] {
        &self.pending_shapes
    }

    pub fn cascade_unit_mm(&self) -> f64 {
        self.cascade_unit_mm
    }
}

impl Default for CafWriter {
    fn default() -> Self {
        Self::new()
    }
}
