//! `StepAP242_GeometricItemSpecificUsage` / DMIA.

use crate::step::dim_tol::parse_util::{opt_ref, opt_str, ref_or_list, req_str, type_upper};
use crate::step::transfer::Record;

/// `StepAP242_ItemIdentifiedRepresentationUsage` fields (`RW`: 5 params).
#[derive(Debug, Clone, Default)]
pub struct ItemIdentifiedRepresentationUsage {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub definition: Option<usize>,
    pub used_representation: Option<usize>,
    pub identified_item: Vec<usize>,
}

pub type GeometricItemSpecificUsage = ItemIdentifiedRepresentationUsage;
pub type DraughtingModelItemAssociation = ItemIdentifiedRepresentationUsage;

impl ItemIdentifiedRepresentationUsage {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        let u = type_upper(&rec.type_name);
        if u != "GEOMETRIC_ITEM_SPECIFIC_USAGE"
            && u != "DRAUGHTING_MODEL_ITEM_ASSOCIATION"
            && u != "ITEM_IDENTIFIED_REPRESENTATION_USAGE"
        {
            return None;
        }
        Some(Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            definition: opt_ref(rec.args.get(2).map(String::as_str)),
            used_representation: opt_ref(rec.args.get(3).map(String::as_str)),
            identified_item: ref_or_list(rec.args.get(4).map(String::as_str)),
        })
    }

    pub fn nb_identified_item(&self) -> usize {
        self.identified_item.len()
    }

    pub fn is_gisu(&self) -> bool {
        type_upper(&self.type_name) == "GEOMETRIC_ITEM_SPECIFIC_USAGE"
    }

    pub fn is_dmia(&self) -> bool {
        type_upper(&self.type_name) == "DRAUGHTING_MODEL_ITEM_ASSOCIATION"
    }
}
