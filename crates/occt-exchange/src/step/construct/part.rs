//! `STEPConstruct_Part` (`STEPConstruct_Part.cxx`).
//!
//! MakeSDR / ReadSDR and product-context accessors as record drafts. Live
//! StepData entity handles are represented by draft indices.

use std::collections::HashMap;

use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;

/// Draft entity written by MakeSDR.
#[derive(Debug, Clone)]
pub struct PartDraft {
    pub type_name: String,
    pub args: Vec<String>,
}

/// `STEPConstruct_Part` state after MakeSDR / ReadSDR.
#[derive(Debug, Clone, Default)]
pub struct Part {
    pub done: bool,
    /// ShapeDefinitionRepresentation draft index or loaded entity id.
    pub sdr: Option<usize>,
    pub prpc: Option<usize>,
    pub drafts: Vec<PartDraft>,
    /// Cached field strings for setters/getters without full EXPRESS graph.
    pub pc_name: String,
    pub pc_discipline: String,
    pub ac_application: String,
    pub pdc_name: String,
    pub pdc_stage: String,
    pub product_id: String,
    pub product_name: String,
    pub product_desc: String,
    pub pdf_id: String,
    pub pdf_desc: String,
    pub pd_id: String,
    pub pd_desc: String,
    pub pds_name: String,
    pub pds_desc: String,
    pub write_schema: i32,
    pub shape_repr: Option<usize>,
    pub application_context: Option<usize>,
}

impl Part {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn sdr_value(&self) -> Option<usize> {
        self.sdr
    }

    pub fn sr_value(&self) -> Option<usize> {
        self.shape_repr
    }

    /// `MakeSDR` (`cxx:52-176`).
    pub fn make_sdr(
        &mut self,
        shape_repr: usize,
        name: &str,
        application_context: usize,
        write_schema: i32,
    ) {
        self.clear_drafts();
        self.write_schema = write_schema;
        self.shape_repr = Some(shape_repr);
        self.application_context = Some(application_context);
        self.product_name = name.to_string();
        self.product_id = name.to_string();
        self.product_desc.clear();
        self.pc_name.clear();
        self.pc_discipline = "mechanical".into();
        self.pdc_stage = "design".into();
        self.pd_id = "design".into();
        self.pd_desc.clear();
        self.pdf_id.clear();
        self.pdf_desc.clear();
        self.pds_name.clear();
        self.pds_desc.clear();

        // ProductContext / MechanicalContext (`cxx:61-80`).
        let pc_ty = match write_schema {
            3 | 1 => "MECHANICAL_CONTEXT",
            _ => "PRODUCT_CONTEXT",
        };
        let pc = self.push(
            pc_ty,
            vec![
                "''".into(),
                format!("#{application_context}"),
                "'mechanical'".into(),
            ],
        );

        // Product (`cxx:83-88`).
        let product = self.push(
            "PRODUCT",
            vec![
                quote(name),
                quote(name),
                "''".into(),
                format!("(#{pc})"),
            ],
        );

        // PDF (`cxx:91-108`).
        let pdf_ty = if write_schema == 3 {
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE"
        } else {
            "PRODUCT_DEFINITION_FORMATION"
        };
        let mut pdf_args = vec!["''".into(), "''".into(), format!("#{product}")];
        if write_schema == 3 {
            pdf_args.push(".NOT_KNOWN.".into());
        }
        let pdf = self.push(pdf_ty, pdf_args);

        // PDC (`cxx:111-128`).
        let (pdc_ty, pdc_name) = match write_schema {
            3 => ("DESIGN_CONTEXT", "''"),
            _ => ("PRODUCT_DEFINITION_CONTEXT", "'part definition'"),
        };
        self.pdc_name = pdc_name.trim_matches('\'').to_string();
        let pdc = self.push(
            pdc_ty,
            vec![
                pdc_name.into(),
                format!("#{application_context}"),
                "'design'".into(),
            ],
        );

        // PD (`cxx:131-134`).
        let pd = self.push(
            "PRODUCT_DEFINITION",
            vec![
                "'design'".into(),
                "''".into(),
                format!("#{pdf}"),
                format!("#{pdc}"),
            ],
        );

        // PDS (`cxx:137-142`).
        let pds = self.push(
            "PRODUCT_DEFINITION_SHAPE",
            vec!["''".into(), "''".into(), format!("#{pd}")],
        );

        // SDR (`cxx:145-148`).
        let sdr = self.push(
            "SHAPE_DEFINITION_REPRESENTATION",
            vec![format!("#{pds}"), format!("#{shape_repr}")],
        );
        self.sdr = Some(sdr);

        // PRPC (`cxx:151-173`).
        let (prpc_ty, prpc_name) = match write_schema {
            1 => ("PRODUCT_TYPE", "'part'"),
            3 => ("PRODUCT_RELATED_PRODUCT_CATEGORY", "'detail'"),
            _ => ("PRODUCT_RELATED_PRODUCT_CATEGORY", "'part'"),
        };
        let prpc = self.push(
            prpc_ty,
            vec![
                prpc_name.into(),
                ".F.".into(),
                "$".into(),
                format!("(#{product})"),
            ],
        );
        self.prpc = Some(prpc);
        self.done = true;
    }

    /// `ReadSDR` (`cxx:180-184`).
    pub fn read_sdr(&mut self, sdr: usize) {
        self.sdr = Some(sdr);
        self.done = true;
    }

    /// Bind accessors by walking a loaded SDR chain in `records`.
    pub fn bind_from_records(&mut self, records: &HashMap<usize, Record>, sdr: usize) -> bool {
        self.read_sdr(sdr);
        let Some(sdr_rec) = records.get(&sdr) else {
            return false;
        };
        if !type_upper(&sdr_rec.type_name).contains("SHAPE_DEFINITION_REPRESENTATION") {
            return false;
        }
        self.shape_repr = opt_ref(sdr_rec.args.get(1).map(String::as_str));
        let Some(pds) = opt_ref(sdr_rec.args.first().map(String::as_str)) else {
            return true;
        };
        let Some(pds_rec) = records.get(&pds) else {
            return true;
        };
        self.pds_name = req_str(pds_rec.args.first().map(String::as_str));
        self.pds_desc = req_str(pds_rec.args.get(1).map(String::as_str));
        let Some(pd) = opt_ref(pds_rec.args.get(2).map(String::as_str)) else {
            return true;
        };
        let Some(pd_rec) = records.get(&pd) else {
            return true;
        };
        self.pd_id = req_str(pd_rec.args.first().map(String::as_str));
        self.pd_desc = req_str(pd_rec.args.get(1).map(String::as_str));
        if let Some(pdf) = opt_ref(pd_rec.args.get(2).map(String::as_str)) {
            if let Some(pdf_rec) = records.get(&pdf) {
                self.pdf_id = req_str(pdf_rec.args.first().map(String::as_str));
                self.pdf_desc = req_str(pdf_rec.args.get(1).map(String::as_str));
                if let Some(prod) = opt_ref(pdf_rec.args.get(2).map(String::as_str)) {
                    if let Some(prod_rec) = records.get(&prod) {
                        self.product_id = req_str(prod_rec.args.first().map(String::as_str));
                        self.product_name = req_str(prod_rec.args.get(1).map(String::as_str));
                        self.product_desc = req_str(prod_rec.args.get(2).map(String::as_str));
                    }
                }
            }
        }
        if let Some(pdc) = opt_ref(pd_rec.args.get(3).map(String::as_str)) {
            if let Some(pdc_rec) = records.get(&pdc) {
                self.pdc_name = req_str(pdc_rec.args.first().map(String::as_str));
                self.pdc_stage = req_str(pdc_rec.args.get(2).map(String::as_str));
                self.application_context = opt_ref(pdc_rec.args.get(1).map(String::as_str));
            }
        }
        true
    }

    // ---- accessors mirroring cxx getters / setters ----

    pub fn pc_name(&self) -> &str {
        &self.pc_name
    }
    pub fn set_pc_name(&mut self, v: &str) {
        self.pc_name = v.to_string();
    }
    pub fn pc_discipline_type(&self) -> &str {
        &self.pc_discipline
    }
    pub fn set_pc_discipline_type(&mut self, v: &str) {
        self.pc_discipline = v.to_string();
    }
    pub fn ac_application(&self) -> &str {
        &self.ac_application
    }
    pub fn set_ac_application(&mut self, v: &str) {
        self.ac_application = v.to_string();
    }
    pub fn pdc_name(&self) -> &str {
        &self.pdc_name
    }
    pub fn set_pdc_name(&mut self, v: &str) {
        self.pdc_name = v.to_string();
    }
    pub fn pdc_stage(&self) -> &str {
        &self.pdc_stage
    }
    pub fn set_pdc_stage(&mut self, v: &str) {
        self.pdc_stage = v.to_string();
    }
    pub fn product_id(&self) -> &str {
        &self.product_id
    }
    pub fn set_product_id(&mut self, v: &str) {
        self.product_id = v.to_string();
    }
    pub fn product_name(&self) -> &str {
        &self.product_name
    }
    pub fn set_product_name(&mut self, v: &str) {
        self.product_name = v.to_string();
    }
    pub fn product_description(&self) -> &str {
        &self.product_desc
    }
    pub fn set_product_description(&mut self, v: &str) {
        self.product_desc = v.to_string();
    }
    pub fn pdf_id(&self) -> &str {
        &self.pdf_id
    }
    pub fn set_pdf_id(&mut self, v: &str) {
        self.pdf_id = v.to_string();
    }
    pub fn pdf_description(&self) -> &str {
        &self.pdf_desc
    }
    pub fn set_pdf_description(&mut self, v: &str) {
        self.pdf_desc = v.to_string();
    }
    pub fn pd_id(&self) -> &str {
        &self.pd_id
    }
    pub fn set_pd_id(&mut self, v: &str) {
        self.pd_id = v.to_string();
    }
    pub fn pd_description(&self) -> &str {
        &self.pd_desc
    }
    pub fn set_pd_description(&mut self, v: &str) {
        self.pd_desc = v.to_string();
    }
    pub fn pds_name(&self) -> &str {
        &self.pds_name
    }
    pub fn set_pds_name(&mut self, v: &str) {
        self.pds_name = v.to_string();
    }
    pub fn pds_description(&self) -> &str {
        &self.pds_desc
    }
    pub fn set_pds_description(&mut self, v: &str) {
        self.pds_desc = v.to_string();
    }

    fn clear_drafts(&mut self) {
        self.drafts.clear();
        self.sdr = None;
        self.prpc = None;
        self.done = false;
    }

    fn push(&mut self, type_name: &str, args: Vec<String>) -> usize {
        self.drafts.push(PartDraft {
            type_name: type_name.to_string(),
            args,
        });
        self.drafts.len()
    }
}

fn quote(s: &str) -> String {
    format!("'{s}'")
}
