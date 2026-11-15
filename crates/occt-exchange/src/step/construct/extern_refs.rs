//! `STEPConstruct_ExternRefs` (`STEPConstruct_ExternRefs.cxx`).
//!
//! Record-table inventory of external file references (AP214 ADR / AP203 PDWAD).
//! Write-side `AddExternRef` / `WriteExternRefs` emit record drafts without a
//! live WorkSession Model()->AddWithRefs.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;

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
    /// Resolved file name (relative or absolute).
    pub file_name: String,
    pub format: String,
}

/// `STEPConstruct_ExternRefs` table stand-in.
#[derive(Debug, Clone, Default)]
pub struct ExternRefs {
    pub slots: Vec<ExternRefSlot>,
    /// Shared AP214 write helpers (checkAP214Shared residual).
    pub shared_prpc: Option<usize>,
    pub shared_doc_type: Option<usize>,
    pub shared_pdc: Option<usize>,
    pub shared_pc: Option<usize>,
    pub apd: Option<usize>,
    /// Pending write entities produced by AddExternRef.
    pub pending_records: Vec<(String, Vec<String>)>,
}

impl ExternRefs {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.slots.clear();
        self.shared_prpc = None;
        self.shared_doc_type = None;
        self.shared_pdc = None;
        self.shared_pc = None;
        self.apd = None;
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

        // Reverse index: referenced id -> referrers.
        let sharings = build_sharings(records);
        let shareds = build_shareds(records);

        // Exclude PDWADs already chained from ADR (`findPDWADandExcludeExcess`).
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
            // RoleAssociation sharings of ADR (`cxx:207-214`).
            if let Some(refs) = sharings.get(&adr) {
                for &r in refs {
                    if type_is(records, r, "ROLE_ASSOCIATION") {
                        slot.role = Some(r);
                    }
                }
            }
            // ProductDefinition shareds (`cxx:216-223`).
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
                                    if let Some(urep) =
                                        opt_ref(records.get(&pdr).and_then(|x| x.args.get(1)).map(String::as_str))
                                    {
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
            slot.file_name = self.resolve_file_name_for_slot(records, &slot, &sharings, &shareds);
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

    /// `FileName` (`cxx:336-535`) — 1-based.
    pub fn file_name(&self, num: usize) -> &str {
        self.slots
            .get(num.wrapping_sub(1))
            .map(|s| s.file_name.as_str())
            .unwrap_or("")
    }

    /// `ProdDef` stand-in — shape entity id.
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

    /// `AddExternRef` (`cxx:586+`) — draft AP214 DocumentFile + AEIA chain.
    pub fn add_extern_ref(&mut self, filename: &str, pd: usize, format: &str) -> usize {
        let is_203 = format.contains("203");
        if is_203 {
            // AP203 PDWAD arm — append shape-only slot; full entity graph UNPORTED.
            self.slots.push(ExternRefSlot {
                shape: Some(pd),
                is_ap214: false,
                file_name: filename.to_string(),
                format: format.to_string(),
                ..Default::default()
            });
            return self.slots.len();
        }
        // AP214 DocumentFile (`cxx:600-606`).
        self.pending_records.push((
            "DOCUMENT_TYPE".into(),
            vec!["''".into()],
        ));
        self.pending_records.push((
            "DOCUMENT_FILE".into(),
            vec![
                quote(filename),
                "''".into(),
                ".F.".into(),
                "''".into(),
                "$".into(), // DT
                "''".into(),
                ".F.".into(),
                "''".into(),
            ],
        ));
        self.pending_records.push((
            "APPLIED_EXTERNAL_IDENTIFICATION_ASSIGNMENT".into(),
            vec![quote(filename), "$".into(), "$".into()],
        ));
        self.slots.push(ExternRefSlot {
            shape: Some(pd),
            is_ap214: true,
            file_name: filename.to_string(),
            format: format.to_string(),
            ..Default::default()
        });
        self.slots.len()
    }

    /// `WriteExternRefs` (`cxx:867+`) — returns count of pending drafts.
    pub fn write_extern_refs(&self, _num: i32) -> usize {
        self.pending_records.len()
    }

    pub fn set_ap214_apd(&mut self, apd: usize) {
        self.apd = Some(apd);
    }

    /// `checkAP214Shared` residual — ensure shared stubs exist as pending drafts.
    pub fn check_ap214_shared(&mut self) {
        if self.shared_doc_type.is_none() {
            self.pending_records
                .push(("DOCUMENT_TYPE".into(), vec!["''".into()]));
            self.shared_doc_type = Some(0);
        }
        if self.shared_pdc.is_none() {
            self.pending_records.push((
                "PRODUCT_DEFINITION_CONTEXT".into(),
                vec!["'part definition'".into(), "$".into(), "'design'".into()],
            ));
            self.shared_pdc = Some(0);
        }
        if self.shared_pc.is_none() {
            self.pending_records.push((
                "PRODUCT_CONTEXT".into(),
                vec!["''".into(), "$".into(), "'mechanical'".into()],
            ));
            self.shared_pc = Some(0);
        }
        if self.shared_prpc.is_none() {
            self.pending_records.push((
                "PRODUCT_RELATED_PRODUCT_CATEGORY".into(),
                vec!["'part'".into(), ".F.".into(), "$".into(), "()".into()],
            ));
            self.shared_prpc = Some(0);
        }
    }

    fn resolve_file_name_for_slot(
        &self,
        records: &HashMap<usize, Record>,
        slot: &ExternRefSlot,
        sharings: &HashMap<usize, Vec<usize>>,
        _shareds: &HashMap<usize, Vec<usize>>,
    ) -> String {
        let mut name = String::new();
        if let Some(df) = slot.doc_file {
            // AEIA AssignedId via sharings of DocumentFile (`cxx:406-417`).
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
        Some(dir) => dir.join(rel),
        None => rel.to_path_buf(),
    }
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
        let refs = collect_refs(rec);
        out.insert(id, refs);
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

/// `findPDWADandExcludeExcess` residual (`cxx:101-`).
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

fn file_name_from_pdwad(records: &HashMap<usize, Record>, pdwad: usize) -> String {
    let Some(rec) = records.get(&pdwad) else {
        return String::new();
    };
    // DocIds list — last args often hold document refs; take Name of DOCUMENT.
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
