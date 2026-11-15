//! `STEPConstruct_ExternRefs` (`STEPConstruct_ExternRefs.cxx`).
//!
//! Record-table inventory of external file references (AP214 ADR / AP203 PDWAD).
//! `FileName` resolves relative paths via WorkSession::LoadedFile and reports
//! missing files through TransientProcess. `WriteExternRefs` binds write roots
//! into a live [`ModelTable`] via `AddWithRefs` / `ReplaceEntity`.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use crate::if_select::interface::{ModelEntity, ModelTable};
use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;
use crate::xs_control::XsWorkSession;

use super::tool::ConstructTool;

/// One loaded external reference slot (1-based accessors).
#[derive(Debug, Clone, Default)]
pub struct ExternRefSlot {
    /// AppliedDocumentReference id (AP214) or 0.
    pub aeia_or_adr: Option<usize>,
    pub role: Option<usize>,
    pub format_pdr: Option<usize>,
    /// ProductDefinition / PDWAD shape anchor.
    pub shape: Option<usize>,
    pub doc_type: Option<usize>,
    pub is_ap214: bool,
    pub doc_file: Option<usize>,
    /// Cached relative / assigned name before AbsolutePath.
    pub file_name: String,
    pub format: String,
}

/// One write-side root chain produced by `AddExternRef` (`cxx:708-715` / AP203 arm).
#[derive(Clone)]
pub struct ExternWriteRoot {
    pub aeia: ModelEntity,
    pub role: Option<ModelEntity>,
    pub format: Option<ModelEntity>,
    pub shape: Option<ModelEntity>,
    pub typ: Option<ModelEntity>,
    /// AP203 `myReplaceNum` — replace PD with PDWAD when writing schema 3.
    pub replace_num: Option<i32>,
}

/// `STEPConstruct_ExternRefs`.
#[derive(Clone, Default)]
pub struct ExternRefs {
    pub slots: Vec<ExternRefSlot>,
    pub shared_prpc: Option<ModelEntity>,
    pub shared_doc_type: Option<ModelEntity>,
    pub shared_pdc: Option<ModelEntity>,
    pub shared_pc: Option<ModelEntity>,
    pub apd: Option<ModelEntity>,
    /// Write roots in AEIA order (`myAEIAs` / roles / formats / shapes / types).
    pub write_roots: Vec<ExternWriteRoot>,
    /// Legacy draft list kept for callers that inspect pending types.
    pub pending_records: Vec<(String, Vec<String>)>,
    tool: ConstructTool,
}

impl ExternRefs {
    pub fn new() -> Self {
        Self::default()
    }

    /// `STEPConstruct_ExternRefs(WS)` (`hxx` + Tool ctor).
    pub fn with_session(ws: Arc<Mutex<XsWorkSession>>) -> Self {
        let mut e = Self::new();
        let _ = e.init(ws);
        e
    }

    /// `Init` / `SetWS` (`Tool.cxx:34-62`).
    pub fn init(&mut self, ws: Arc<Mutex<XsWorkSession>>) -> bool {
        self.tool.set_ws(ws)
    }

    pub fn tool(&self) -> &ConstructTool {
        &self.tool
    }

    pub fn tool_mut(&mut self) -> &mut ConstructTool {
        &mut self.tool
    }

    pub fn clear(&mut self) {
        self.slots.clear();
        self.shared_prpc = None;
        self.shared_doc_type = None;
        self.shared_pdc = None;
        self.shared_pc = None;
        self.apd = None;
        self.write_roots.clear();
        self.pending_records.clear();
    }

    pub fn nb_extern_refs(&self) -> usize {
        self.slots.len()
    }

    /// `LoadExternRefs` (`cxx:165-325`) over a record map.
    pub fn load_extern_refs(&mut self, records: &HashMap<usize, Record>) -> bool {
        self.slots.clear();
        let mut adr_ids = Vec::new();
        let mut pdwad_ids = Vec::new();
        let mut ids: Vec<usize> = records.keys().copied().collect();
        ids.sort_unstable();
        for id in ids {
            let Some(rec) = records.get(&id) else {
                continue;
            };
            let ty = type_upper(&rec.type_name);
            if ty == "APPLIED_DOCUMENT_REFERENCE" {
                adr_ids.push(id);
            } else if ty == "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS" {
                pdwad_ids.push(id);
            }
        }

        let sharings = build_sharings(records);
        let shareds = build_shareds(records);

        let mut exclude: Vec<usize> = Vec::new();
        for &adr in &adr_ids {
            if let Some(pdwad) = find_pdwad_from_adr(adr, records, &shareds, &sharings) {
                exclude.push(pdwad);
            }
        }
        pdwad_ids.retain(|p| !exclude.contains(p));

        for &adr in &adr_ids {
            let mut slot = ExternRefSlot {
                aeia_or_adr: Some(adr),
                is_ap214: true,
                ..Default::default()
            };
            if let Some(refs) = sharings.get(&adr) {
                for &r in refs {
                    if type_is(records, r, "ROLE_ASSOCIATION") {
                        slot.role = Some(r);
                    }
                }
            }
            if let Some(refs) = shareds.get(&adr) {
                for &r in refs {
                    if type_contains(records, r, "PRODUCT_DEFINITION")
                        && !type_is(records, r, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
                    {
                        slot.shape = Some(r);
                    }
                }
            }
            let pdwad = find_pdwad_from_adr(adr, records, &shareds, &sharings);
            let doc_src = pdwad.unwrap_or(adr);
            let mut doc_file = None;
            if let Some(refs) = shareds.get(&doc_src) {
                for &r in refs {
                    if type_is(records, r, "DOCUMENT_FILE") {
                        doc_file = Some(r);
                        break;
                    }
                }
            }
            let Some(df) = doc_file else {
                continue;
            };
            slot.doc_file = Some(df);
            if let Some(refs) = sharings.get(&df) {
                for &r in refs {
                    if type_is(records, r, "PROPERTY_DEFINITION") {
                        if let Some(pdrs) = sharings.get(&r) {
                            for &pdr in pdrs {
                                if type_contains(records, pdr, "PROPERTY_DEFINITION_REPRESENTATION")
                                {
                                    if let Some(urep) = opt_ref(
                                        records.get(&pdr).and_then(|x| x.args.get(1)).map(String::as_str),
                                    ) {
                                        if type_contains(records, urep, "SHAPE_REPRESENTATION") {
                                            slot.format_pdr = Some(pdr);
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if type_is(records, r, "DOCUMENT_REPRESENTATION_TYPE") {
                        slot.doc_type = Some(r);
                    }
                }
            }
            slot.file_name = resolve_assigned_name(records, &slot, &sharings);
            slot.format = format_from_pdr(records, slot.format_pdr);
            self.slots.push(slot);
        }

        for &pdwad in &pdwad_ids {
            let mut slot = ExternRefSlot {
                shape: Some(pdwad),
                is_ap214: false,
                ..Default::default()
            };
            slot.file_name = file_name_from_pdwad(records, pdwad);
            self.slots.push(slot);
        }

        !self.slots.is_empty()
    }

    /// `FileName` (`cxx:336-535`) — 1-based; live AbsolutePath + TP AddFail/Warn.
    pub fn file_name(&self, num: usize) -> String {
        let Some(slot) = self.slots.get(num.wrapping_sub(1)) else {
            return String::new();
        };
        self.resolve_file_name_live(slot)
    }

    /// Cached relative name without AbsolutePath / TP side effects.
    pub fn file_name_cached(&self, num: usize) -> &str {
        self.slots
            .get(num.wrapping_sub(1))
            .map(|s| s.file_name.as_str())
            .unwrap_or("")
    }

    pub fn prod_def(&self, num: usize) -> Option<usize> {
        self.slots.get(num.wrapping_sub(1)).and_then(|s| s.shape)
    }

    pub fn doc_file(&self, num: usize) -> Option<usize> {
        self.slots.get(num.wrapping_sub(1)).and_then(|s| s.doc_file)
    }

    pub fn format(&self, num: usize) -> &str {
        self.slots
            .get(num.wrapping_sub(1))
            .map(|s| s.format.as_str())
            .unwrap_or("")
    }

    /// `AddExternRef` (`cxx:586+`) — builds write roots for later `WriteExternRefs`.
    pub fn add_extern_ref(&mut self, filename: &str, pd: usize, format: &str) -> usize {
        let is_203 = format.contains("203");
        if is_203 {
            let pdwad = ModelEntity::new(
                "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS",
                Arc::new(format!("PDWAD:{pd}:{filename}")),
            );
            let doc = ModelEntity::new("DOCUMENT", Arc::new(filename.to_string()));
            let doc_type =
                ModelEntity::new("DOCUMENT_TYPE", Arc::new("cad_filename".to_string()));
            self.pending_records.push((
                "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS".into(),
                vec![quote(filename)],
            ));
            self.write_roots.push(ExternWriteRoot {
                aeia: pdwad,
                role: Some(doc),
                format: None,
                shape: None,
                typ: Some(doc_type),
                replace_num: Some(pd as i32),
            });
            self.slots.push(ExternRefSlot {
                shape: Some(pd),
                is_ap214: false,
                file_name: filename.to_string(),
                format: format.to_string(),
                ..Default::default()
            });
            return self.write_roots.len();
        }

        // AP214 DocumentFile + AEIA + Role + Type (+ optional format PDR).
        let df = ModelEntity::new("DOCUMENT_FILE", Arc::new(filename.to_string()));
        let aeia = ModelEntity::new(
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT",
            Arc::new(filename.to_string()),
        );
        let role = ModelEntity::new("ROLE_ASSOCIATION", Arc::new("mandatory".to_string()));
        let typ = ModelEntity::new(
            "DOCUMENT_REPRESENTATION_TYPE",
            Arc::new("digital".to_string()),
        );
        let shape = ModelEntity::new("PRODUCT_DEFINITION", Arc::new(pd));
        let format_ent = if format.is_empty() {
            None
        } else {
            Some(ModelEntity::new(
                "PROPERTY_DEFINITION_REPRESENTATION",
                Arc::new(format.to_string()),
            ))
        };

        self.pending_records.push((
            "DOCUMENT_FILE".into(),
            vec![
                quote(filename),
                "''".into(),
                ".F.".into(),
                "''".into(),
                "$".into(),
                "''".into(),
                ".F.".into(),
                "''".into(),
            ],
        ));
        self.pending_records.push((
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT".into(),
            vec![quote(filename), "$".into(), "$".into()],
        ));

        self.write_roots.push(ExternWriteRoot {
            aeia,
            role: Some(role),
            format: format_ent,
            shape: Some(shape),
            typ: Some(typ),
            replace_num: None,
        });
        // DocumentFile is shared via AEIA items; also push as pending doc entity.
        let _ = df;

        self.slots.push(ExternRefSlot {
            shape: Some(pd),
            is_ap214: true,
            file_name: filename.to_string(),
            format: format.to_string(),
            ..Default::default()
        });
        self.write_roots.len()
    }

    /// `WriteExternRefs` (`cxx:867-917`) — bind write roots into `model`.
    ///
    /// `num == 3` selects the AP203 replace path (`ReplaceEntity` + AddWithRefs
    /// for role/type). Other schema numbers use AddWithRefs for every root.
    pub fn write_extern_refs(&self, model: &mut ModelTable, num: i32) -> usize {
        if num == 3 {
            for root in &self.write_roots {
                if let Some(rn) = root.replace_num {
                    model.replace_entity(rn, root.aeia.clone());
                } else {
                    model.add_with_refs(root.aeia.clone(), -1, false);
                }
                if let Some(role) = &root.role {
                    model.add_with_refs(role.clone(), -1, false);
                }
                if let Some(typ) = &root.typ {
                    model.add_with_refs(typ.clone(), -1, false);
                }
            }
        } else {
            for root in &self.write_roots {
                model.add_with_refs(root.aeia.clone(), -1, false);
                if let Some(role) = &root.role {
                    model.add_with_refs(role.clone(), -1, false);
                }
                if let Some(fmt) = &root.format {
                    model.add_with_refs(fmt.clone(), -1, false);
                }
                if let Some(shape) = &root.shape {
                    model.add_with_refs(shape.clone(), -1, false);
                }
                if let Some(typ) = &root.typ {
                    model.add_with_refs(typ.clone(), -1, false);
                }
            }
        }
        if let Some(apd) = &self.apd {
            model.add_with_refs(apd.clone(), -1, false);
        }
        if let Some(prpc) = &self.shared_prpc {
            model.add_with_refs(prpc.clone(), -1, false);
        }
        self.write_roots.len()
    }

    /// Count of write roots (stand-in when no model is available).
    pub fn write_extern_refs_count(&self) -> usize {
        self.write_roots.len()
    }

    pub fn set_ap214_apd(&mut self, apd: ModelEntity) {
        self.apd = Some(apd);
    }

    /// `checkAP214Shared` residual — ensure shared stubs exist as write entities.
    pub fn check_ap214_shared(&mut self) {
        if self.shared_doc_type.is_none() {
            let e = ModelEntity::new("DOCUMENT_TYPE", Arc::new("".to_string()));
            self.pending_records
                .push(("DOCUMENT_TYPE".into(), vec!["''".into()]));
            self.shared_doc_type = Some(e);
        }
        if self.shared_pdc.is_none() {
            let e = ModelEntity::new(
                "PRODUCT_DEFINITION_CONTEXT",
                Arc::new("part definition".to_string()),
            );
            self.pending_records.push((
                "PRODUCT_DEFINITION_CONTEXT".into(),
                vec!["'part definition'".into(), "$".into(), "'design'".into()],
            ));
            self.shared_pdc = Some(e);
        }
        if self.shared_pc.is_none() {
            let e = ModelEntity::new("PRODUCT_CONTEXT", Arc::new("mechanical".to_string()));
            self.pending_records.push((
                "PRODUCT_CONTEXT".into(),
                vec!["''".into(), "$".into(), "'mechanical'".into()],
            ));
            self.shared_pc = Some(e);
        }
        if self.shared_prpc.is_none() {
            let e = ModelEntity::new(
                "PRODUCT_RELATED_PRODUCT_CATEGORY",
                Arc::new("part".to_string()),
            );
            self.pending_records.push((
                "PRODUCT_RELATED_PRODUCT_CATEGORY".into(),
                vec!["'part'".into(), ".F.".into(), "$".into(), "()".into()],
            ));
            self.shared_prpc = Some(e);
        }
    }

    /// Live `FileName` resolution (`cxx:403-534`).
    fn resolve_file_name_live(&self, slot: &ExternRefSlot) -> String {
        let mut name = slot.file_name.clone();
        let mut old_file_name: Option<String> = None;
        let loaded = self.tool.loaded_file();
        let dpath = parent_dir(loaded);

        if !name.is_empty() {
            let full = absolute_extern_path(&dpath, &name);
            if !path_exists(&full) {
                old_file_name = Some(name.clone());
                name.clear();
            }
        }

        if name.is_empty() {
            // DocFile Id / Name fallback already stored in slot.file_name for
            // load path; if AEIA name failed existence, keep DocFile name.
            if let Some(old) = &old_file_name {
                // Prefer DocFile-side name when distinct — already in slot when
                // load used DocFile Id; otherwise restore AEIA name for TP msg.
                if slot.file_name.is_empty() {
                    name = old.clone();
                } else if slot.file_name != *old {
                    name = slot.file_name.clone();
                } else {
                    name = old.clone();
                }
            } else if !slot.file_name.is_empty() {
                name = slot.file_name.clone();
            } else {
                return String::new();
            }
        }

        let full = absolute_extern_path(&dpath, &name);
        let exists = path_exists(&full);
        if let Some(tp) = self.tool.transient_process() {
            let doc_id = slot.doc_file.unwrap_or(0) as i32;
            if !exists {
                let mess = format!("Can not read external file {name}");
                tp.add_fail(doc_id.max(1), &mess);
            } else if let Some(old) = &old_file_name {
                if old != &name {
                    let mess = format!(
                        "External file with name from entity AEIA ({old}) not existed => use file name from DocumentFile entity - {name}"
                    );
                    tp.add_warning(doc_id.max(1), &mess);
                }
            }
        }
        // OCCT returns the relative/assigned CString, not the absolute path.
        name
    }
}

/// Join `loaded_file` directory with relative extern name (`cxx:457-510` AbsolutePath).
pub fn absolute_extern_path(loaded_file: &str, relative: &str) -> PathBuf {
    if relative.is_empty() {
        return PathBuf::new();
    }
    let rel = Path::new(relative);
    if rel.is_absolute() {
        return rel.to_path_buf();
    }
    let main = Path::new(loaded_file);
    match main.parent() {
        Some(dir) if !dir.as_os_str().is_empty() => dir.join(rel),
        _ => {
            // When loaded_file is a directory string already (dpath), join directly.
            if loaded_file.is_empty() {
                rel.to_path_buf()
            } else {
                Path::new(loaded_file).join(rel)
            }
        }
    }
}

fn parent_dir(loaded_file: &str) -> String {
    if loaded_file.is_empty() {
        return String::new();
    }
    Path::new(loaded_file)
        .parent()
        .map(|p| p.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn path_exists(p: &Path) -> bool {
    p.as_os_str().is_empty() == false && p.exists()
}

fn quote(s: &str) -> String {
    format!("'{s}'")
}

fn type_is(records: &HashMap<usize, Record>, id: usize, ty: &str) -> bool {
    records
        .get(&id)
        .map(|r| type_upper(&r.type_name) == ty)
        .unwrap_or(false)
}

fn type_contains(records: &HashMap<usize, Record>, id: usize, ty: &str) -> bool {
    records
        .get(&id)
        .map(|r| type_upper(&r.type_name).contains(ty))
        .unwrap_or(false)
}

fn build_shareds(records: &HashMap<usize, Record>) -> HashMap<usize, Vec<usize>> {
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&id, rec) in records {
        out.insert(id, collect_refs(rec));
    }
    out
}

fn build_sharings(records: &HashMap<usize, Record>) -> HashMap<usize, Vec<usize>> {
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&id, rec) in records {
        for r in collect_refs(rec) {
            out.entry(r).or_default().push(id);
        }
    }
    out
}

fn collect_refs(rec: &Record) -> Vec<usize> {
    let mut out = crate::step::dim_tol::parse_util::collect_refs_in_args(&rec.args);
    for (_, margs) in &rec.members {
        out.extend(crate::step::dim_tol::parse_util::collect_refs_in_args(margs));
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn find_pdwad_from_adr(
    adr: usize,
    records: &HashMap<usize, Record>,
    shareds: &HashMap<usize, Vec<usize>>,
    sharings: &HashMap<usize, Vec<usize>>,
) -> Option<usize> {
    let docs = shareds.get(&adr)?;
    for &doc in docs {
        if !type_contains(records, doc, "DOCUMENT") {
            continue;
        }
        let Some(d_refs) = sharings.get(&doc) else {
            continue;
        };
        for &dpe in d_refs {
            if !type_is(records, dpe, "DOCUMENT_PRODUCT_EQUIVALENCE") {
                continue;
            }
            let Some(dpe_shared) = shareds.get(&dpe) else {
                continue;
            };
            for &pdf in dpe_shared {
                if !type_contains(records, pdf, "PRODUCT_DEFINITION_FORMATION") {
                    continue;
                }
                if let Some(pdf_refs) = sharings.get(&pdf) {
                    for &pdwad in pdf_refs {
                        if type_is(records, pdwad, "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS") {
                            return Some(pdwad);
                        }
                    }
                }
            }
        }
    }
    None
}

fn resolve_assigned_name(
    records: &HashMap<usize, Record>,
    slot: &ExternRefSlot,
    sharings: &HashMap<usize, Vec<usize>>,
) -> String {
    let mut name = String::new();
    if let Some(df) = slot.doc_file {
        if let Some(refs) = sharings.get(&df) {
            for &r in refs {
                if type_is(records, r, "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT") {
                    if let Some(rec) = records.get(&r) {
                        let id = req_str(rec.args.first().map(String::as_str));
                        if !id.is_empty() && !id.starts_with('#') {
                            name = id;
                            break;
                        }
                    }
                }
            }
        }
        if name.is_empty() {
            if let Some(rec) = records.get(&df) {
                let id = req_str(rec.args.first().map(String::as_str));
                if !id.is_empty() {
                    name = id;
                } else {
                    name = req_str(rec.args.get(1).map(String::as_str));
                }
            }
        }
    }
    name
}

fn file_name_from_pdwad(records: &HashMap<usize, Record>, pdwad: usize) -> String {
    let Some(rec) = records.get(&pdwad) else {
        return String::new();
    };
    for a in &rec.args {
        for id in crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str())) {
            if let Some(drec) = records.get(&id) {
                if type_contains(records, id, "DOCUMENT") {
                    let name = req_str(drec.args.get(1).map(String::as_str));
                    if !name.is_empty() {
                        return name;
                    }
                    let idn = req_str(drec.args.first().map(String::as_str));
                    if !idn.is_empty() {
                        return idn;
                    }
                }
            }
        }
    }
    String::new()
}

fn format_from_pdr(records: &HashMap<usize, Record>, pdr: Option<usize>) -> String {
    let Some(pdr) = pdr else {
        return String::new();
    };
    let Some(rec) = records.get(&pdr) else {
        return String::new();
    };
    let Some(rep) = opt_ref(rec.args.get(1).map(String::as_str)) else {
        return String::new();
    };
    let Some(rrec) = records.get(&rep) else {
        return String::new();
    };
    let items = crate::step::dim_tol::parse_util::ref_or_list(rrec.args.get(1).map(String::as_str));
    for item in items {
        if let Some(irec) = records.get(&item) {
            if type_upper(&irec.type_name).contains("DESCRIPTIVE_REPRESENTATION_ITEM") {
                return req_str(irec.args.get(1).map(String::as_str));
            }
        }
    }
    String::new()
}
