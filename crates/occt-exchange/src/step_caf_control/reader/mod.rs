//! `STEPCAFControl_Reader` (`STEPCAFControl_Reader.cxx` / `.hxx`).
//!
//! Control flow for Read / Transfer / Perform into `XCAFDoc` ShapeTool /
//! Color / Layer / DimTol. Geometry comes from `crate::step::read_step`;
//! attribute entity walks that need a live STEP session are marked UNPORTED.

mod add_shape;
mod bind_labels;
mod expand;
mod gdt;
mod modes;
mod read_attrs;
mod transfer;

use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, Mutex};

use occt_topo::topo_tools::ShapeMapKey;

use crate::if_select::enums::ReturnStatus;
use crate::step::caf_attr_scan::AttrScan;
use crate::step::dim_tol::GdtEntityIndex;
use crate::transfer::process::TransientProcess;
use crate::xs_control::XsWorkSession;

use super::controller::Controller;
use super::extern_file::ExternFile;

pub use add_shape::ProductDefId;
pub use gdt::{
    classify_gdt_type_name, get_tol_type, CreateGdtInput, DatumToXcafInput, DimObjectInput,
    GdtEntKind, GeomTolObjectInput, GeomTolSubtype, ScannedGdtEnt,
};

/// `STEPCAFControl_Reader`.
pub struct CafReader {
    pub(crate) color_mode: bool,
    pub(crate) name_mode: bool,
    pub(crate) layer_mode: bool,
    pub(crate) props_mode: bool,
    pub(crate) meta_mode: bool,
    pub(crate) product_meta_mode: bool,
    pub(crate) shuo_mode: bool,
    pub(crate) gdt_mode: bool,
    pub(crate) mat_mode: bool,
    pub(crate) view_mode: bool,

    /// `myMap` shape -> label.
    pub(crate) shape_map: HashMap<ShapeMapKey, usize>,
    /// `myGDTMap` STEP entity id -> DGT label (`cxx` myGDTMap).
    pub(crate) gdt_map: HashMap<usize, usize>,
    /// STEP entity id -> XCAF shape label (binder stand-in when TP absent).
    pub(crate) entity_labels: HashMap<usize, usize>,
    /// Cached GDT entity index for Shareds walks.
    pub(crate) gdt_index: Option<GdtEntityIndex>,
    /// `myFiles` extern file dictionary.
    pub(crate) files: HashMap<String, ExternFile>,

    pub(crate) file_path: Option<String>,
    pub(crate) content: Option<String>,
    /// `AttrScan` of `content`. `AttrScan::from_content` parses every record,
    /// and the `ReadColors` / `ReadNames` / `ReadLayers` / ... passes all ask
    /// for the same scan, so it is built once and invalidated by `ReadFile` /
    /// `ReadStream` / `Init`.
    pub(crate) attr_scan_cache: std::cell::OnceCell<AttrScan>,
    pub(crate) session: Option<Arc<Mutex<XsWorkSession>>>,
}

impl CafReader {
    /// `STEPCAFControl_Reader()` (`cxx:278-295`).
    pub fn new() -> Self {
        Controller::init();
        Self {
            color_mode: true,
            name_mode: true,
            layer_mode: true,
            props_mode: true,
            meta_mode: true,
            product_meta_mode: false,
            shuo_mode: false,
            gdt_mode: true,
            mat_mode: true,
            view_mode: true,
            shape_map: HashMap::new(),
            gdt_map: HashMap::new(),
            entity_labels: HashMap::new(),
            gdt_index: None,
            files: HashMap::new(),
            file_path: None,
            content: None,
            attr_scan_cache: std::cell::OnceCell::new(),
            session: None,
        }
    }

    /// `STEPCAFControl_Reader(WS, scratch)` (`cxx:299-314`).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>, scratch: bool) -> Self {
        let mut r = Self::new();
        r.init(ws, scratch);
        r
    }

    /// `Init` (`cxx:322-328`).
    pub fn init(&mut self, ws: Arc<Mutex<XsWorkSession>>, _scratch: bool) {
        self.session = Some(ws);
        self.files.clear();
        self.shape_map.clear();
        self.gdt_map.clear();
        self.entity_labels.clear();
        self.gdt_index = None;
        self.attr_scan_cache = std::cell::OnceCell::new();
    }

    /// TransientProcess from the attached work session, when present.
    pub(crate) fn transient_process(&self) -> Option<Arc<TransientProcess>> {
        let ws = self.session.as_ref()?.lock().ok()?;
        ws.transfer_reader().transient_process()
    }

    /// `convertName` (`cxx:332-341`) — UTF-8 path; NoConversion page copies as-is.
    pub fn convert_name(&self, the_name: &str) -> String {
        the_name.to_string()
    }

    /// `ReadFile` (`cxx:345-348`).
    pub fn read_file(&mut self, the_file_name: &str) -> ReturnStatus {
        match std::fs::read_to_string(Path::new(the_file_name)) {
            Ok(content) => {
                self.file_path = Some(the_file_name.to_string());
                self.content = Some(content);
                self.attr_scan_cache = std::cell::OnceCell::new();
                ReturnStatus::RetDone
            }
            Err(_) => ReturnStatus::RetError,
        }
    }

    /// `ReadStream` (`cxx:360-364`) — content already in memory.
    pub fn read_stream(&mut self, the_name: &str, content: &str) -> ReturnStatus {
        self.file_path = Some(the_name.to_string());
        self.content = Some(content.to_string());
        self.attr_scan_cache = std::cell::OnceCell::new();
        ReturnStatus::RetDone
    }

    /// `NbRootsForTransfer` (`cxx:368-371`) — after read, root count from STEP.
    pub fn nb_roots_for_transfer(&self) -> i32 {
        let Some(content) = &self.content else {
            return 0;
        };
        match crate::step::read_step(content) {
            Ok(m) => m.shapes.len() as i32,
            Err(_) => 0,
        }
    }

    /// `Perform` (`cxx:394-403`).
    pub fn perform(&mut self, filename: &str, doc: &mut crate::xcaf_doc::XcafDocument) -> bool {
        if self.read_file(filename) != ReturnStatus::RetDone {
            return false;
        }
        self.transfer(doc)
    }

    /// `ExternFiles` (`cxx:448-452`).
    pub fn extern_files(&self) -> &HashMap<String, ExternFile> {
        &self.files
    }

    /// `ExternFile` (`cxx:456-466`).
    pub fn extern_file(&self, name: &str) -> Option<&ExternFile> {
        self.files.get(name)
    }

    pub fn file_path(&self) -> Option<&str> {
        self.file_path.as_deref()
    }

    pub fn content(&self) -> Option<&str> {
        self.content.as_deref()
    }
}

impl Default for CafReader {
    fn default() -> Self {
        Self::new()
    }
}
