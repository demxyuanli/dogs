//! `STEPConstruct_ContextTool` (`STEPConstruct_ContextTool.cxx`).

use std::collections::HashMap;

use crate::step::dim_tol::parse_util::{req_str, type_upper};
use crate::step::transfer::Record;

use super::ap203_context::Ap203Context;

/// Application protocol definition draft / loaded fields.
#[derive(Debug, Clone, Default)]
pub struct ApdFields {
    pub status: String,
    pub schema_name: String,
    pub year: i32,
    pub application: String,
    pub entity_id: Option<usize>,
}

/// `STEPConstruct_ContextTool`.
#[derive(Debug, Clone, Default)]
pub struct ContextTool {
    pub apd: ApdFields,
    pub schema: i32,
    pub product_name: String,
    pub level_stack: Vec<i32>,
    pub global_length_factor: f64,
    pub ap203: Ap203Context,
    pub default_axis_draft: Option<usize>,
    pub pending: Vec<(String, Vec<String>)>,
    /// `STEPConstruct_Assembly::MakeRelationship` NAUO id counter
    /// (`STEPConstruct_Assembly.cxx:96-97`: `static int id = 0; ... (++id)`).
    ///
    /// OCCT keeps it in a function-local `static`, so the numbering runs on
    /// across every assembly one process writes. The requirement stated at that
    /// line ("TR10: writing unique names for NAUOs") is uniqueness inside the
    /// file, and each file has its own entity space, so the port scopes the
    /// counter to the writer and a second write does not inherit ids.
    pub nauo_id: usize,
}

impl ContextTool {
    pub fn new() -> Self {
        Self {
            global_length_factor: 1.0,
            ..Default::default()
        }
    }

    /// `SetModel` (`cxx:59-79`) — scan for APD + schema/product name.
    pub fn set_model(
        &mut self,
        records: &HashMap<usize, Record>,
        write_schema: i32,
        write_product_name: &str,
    ) {
        self.apd = ApdFields::default();
        self.schema = write_schema;
        self.product_name = write_product_name.to_string();
        let mut ids: Vec<_> = records.keys().copied().collect();
        ids.sort_unstable();
        for id in ids {
            let Some(rec) = records.get(&id) else {
                continue;
            };
            if type_upper(&rec.type_name).contains("APPLICATION_PROTOCOL_DEFINITION") {
                self.apd.entity_id = Some(id);
                // EXPRESS attribute order for `application_protocol_definition`
                // (ISO 10303-41): inherited `name`, then `status`, then
                // `application_interpreted_model_schema_name`. OCCT's
                // `StepBasic_ApplicationProtocolDefinition::Init` reads them in
                // that order, so positions 1 and 2 are status then schema name.
                self.apd.status = req_str(rec.args.first().map(String::as_str));
                self.apd.schema_name = req_str(rec.args.get(1).map(String::as_str));
                if let Ok(y) = req_str(rec.args.get(2).map(String::as_str)).parse::<i32>() {
                    self.apd.year = y;
                }
                break;
            }
        }
    }

    pub fn set_global_factor(&mut self, factor: f64) {
        self.global_length_factor = factor;
    }

    pub fn get_apd(&self) -> &ApdFields {
        &self.apd
    }

    /// `AddAPD` (`cxx:97-163`).
    pub fn add_apd(&mut self, enforce: bool) {
        if self.apd.entity_id.is_some() && !enforce {
            return;
        }
        match self.schema {
            2 => {
                self.apd.year = 1998;
                self.apd.status = "draft international standard".into();
                self.apd.schema_name = "automotive_design".into();
                self.apd.application =
                    "core data for automotive mechanical design processes".into();
            }
            3 => {
                self.apd.year = 1994;
                self.apd.status = "international standard".into();
                self.apd.schema_name = "config_control_design".into();
                self.apd.application =
                    "configuration controlled 3D designs of mechanical parts and assemblies"
                        .into();
            }
            4 => {
                self.apd.year = 2000;
                self.apd.status = "international standard".into();
                self.apd.schema_name = "automotive_design".into();
                self.apd.application =
                    "core data for automotive mechanical design processes".into();
            }
            5 => {
                self.apd.year = 2013;
                self.apd.status = "international standard".into();
                self.apd.schema_name = "ap242_managed_model_based_3d_engineering".into();
                self.apd.application = "Managed model based 3d engineering".into();
            }
            _ => {
                self.apd.year = 1997;
                self.apd.status = "committee draft".into();
                self.apd.schema_name = "automotive_design".into();
                self.apd.application =
                    "core data for automotive mechanical design processes".into();
            }
        }
        let ac = self.push(
            "APPLICATION_CONTEXT",
            vec![quote(&self.apd.application)],
        );
        let apd = self.push(
            "APPLICATION_PROTOCOL_DEFINITION",
            vec![
                quote(&self.apd.status),
                quote(&self.apd.schema_name),
                self.apd.year.to_string(),
                format!("#{ac}"),
            ],
        );
        self.apd.entity_id = Some(apd);
    }

    pub fn is_ap203(&self) -> bool {
        self.apd.schema_name.eq_ignore_ascii_case("config_control_design")
    }

    pub fn is_ap214(&self) -> bool {
        self.apd.schema_name.eq_ignore_ascii_case("automotive_design")
    }

    pub fn is_ap242(&self) -> bool {
        self.apd
            .schema_name
            .eq_ignore_ascii_case("ap242_managed_model_based_3d_engineering")
    }

    pub fn get_ac_status(&self) -> &str {
        &self.apd.status
    }
    pub fn get_ac_schema_name(&self) -> &str {
        &self.apd.schema_name
    }
    pub fn get_ac_year(&self) -> i32 {
        if self.apd.entity_id.is_none() {
            1998
        } else {
            self.apd.year
        }
    }
    pub fn get_ac_name(&self) -> &str {
        &self.apd.application
    }

    pub fn set_ac_status(&mut self, s: &str) {
        self.apd.status = s.to_string();
    }
    pub fn set_ac_schema_name(&mut self, s: &str) {
        self.apd.schema_name = s.to_string();
    }
    pub fn set_ac_year(&mut self, y: i32) {
        self.apd.year = y;
    }
    pub fn set_ac_name(&mut self, s: &str) {
        self.apd.application = s.to_string();
    }

    pub fn level(&self) -> i32 {
        self.level_stack.len() as i32
    }

    pub fn next_level(&mut self) {
        self.level_stack.push(1);
    }

    pub fn prev_level(&mut self) {
        self.level_stack.pop();
    }

    pub fn set_level(&mut self, lev: i32) {
        let lev = lev.max(0) as usize;
        while self.level_stack.len() > lev {
            self.level_stack.pop();
        }
        while self.level_stack.len() < lev {
            self.level_stack.push(1);
        }
    }

    pub fn index(&self) -> i32 {
        self.level_stack.last().copied().unwrap_or(0)
    }

    pub fn next_index(&mut self) {
        if let Some(v) = self.level_stack.last_mut() {
            *v += 1;
        }
    }

    pub fn prev_index(&mut self) {
        if let Some(v) = self.level_stack.last_mut() {
            *v -= 1;
        }
    }

    pub fn set_index(&mut self, ind: i32) {
        if let Some(v) = self.level_stack.last_mut() {
            *v = ind;
        }
    }

    /// `GetProductName` (`cxx:430-`).
    pub fn get_product_name(&self) -> String {
        if !self.product_name.is_empty() {
            return self.product_name.clone();
        }
        let mut name = String::from("Product");
        for &idx in &self.level_stack {
            name.push('.');
            name.push_str(&idx.to_string());
        }
        name
    }

    pub fn ap203_context(&self) -> &Ap203Context {
        &self.ap203
    }

    pub fn ap203_context_mut(&mut self) -> &mut Ap203Context {
        &mut self.ap203
    }

    fn push(&mut self, type_name: &str, args: Vec<String>) -> usize {
        self.pending.push((type_name.to_string(), args));
        self.pending.len()
    }
}

fn quote(s: &str) -> String {
    format!("'{s}'")
}
