//! `IGESBasic_Tool*` — ReadOwnParams / WriteOwnParams / OwnShared / OwnCheck / OwnDump.
#![allow(dead_code)]

mod external_ref;
mod group;
mod properties;
mod subfigure;

pub use external_ref::*;
pub use group::*;
pub use properties::*;
pub use subfigure::*;

use crate::iges_read::iges_data_iges_model::EntityData;
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::entities::BasicEntity;

/// Dispatch non-HIT `ReadOwnParams` by protocol case number
/// (`IGESBasic_ReadWriteModule::ReadOwnParams`).
pub fn read_own_params(
    cn: i32,
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<BasicEntity, String> {
    match cn {
        1 => Ok(BasicEntity::AssocGroupType(read_assoc_group_type(pr)?)),
        2 => Ok(BasicEntity::ExternalRefFile(read_external_ref_file(pr)?)),
        3 => Ok(BasicEntity::ExternalRefFileIndex(
            read_external_ref_file_index(pr)?,
        )),
        4 => Ok(BasicEntity::ExternalRefFileName(read_external_ref_file_name(
            form_number,
            pr,
        )?)),
        5 => Ok(BasicEntity::ExternalRefLibName(read_external_ref_lib_name(
            pr,
        )?)),
        6 => Ok(BasicEntity::ExternalRefName(read_external_ref_name(pr)?)),
        7 => Ok(BasicEntity::ExternalReferenceFile(
            read_external_reference_file(pr)?,
        )),
        10 => Ok(BasicEntity::Hierarchy(read_hierarchy(pr)?)),
        11 => Ok(BasicEntity::Name(read_name(pr)?)),
        _ => Err(format!("IGESBasic unknown non-HIT case number {cn}")),
    }
}

/// HIT cases map onto existing `EntityData` variants (extend, do not duplicate).
pub fn read_hit_own_params(cn: i32, pr: &mut ParamReader<'_>) -> Result<EntityData, String> {
    match cn {
        8 | 9 | 12 | 13 => read_group(pr),
        14 => read_single_parent(pr),
        15 => read_singular_subfigure(pr),
        16 => read_subfigure_def(pr),
        _ => Err(format!("IGESBasic unknown HIT case number {cn}")),
    }
}

pub fn is_hit_case(cn: i32) -> bool {
    matches!(cn, 8 | 9 | 12 | 13 | 14 | 15 | 16)
}

/// `OwnShared` pointer list for shared-graph marking.
pub fn own_shared(ent: &BasicEntity) -> Vec<usize> {
    match ent {
        BasicEntity::ExternalRefFileIndex(e) => own_shared_external_ref_file_index(e),
        _ => Vec::new(),
    }
}

/// Parameter text for `WriteOwnParams` (DE placeholders as `#k` indices into refs).
pub fn write_own_params(ent: &BasicEntity) -> (String, Vec<usize>) {
    match ent {
        BasicEntity::AssocGroupType(e) => write_assoc_group_type(e),
        BasicEntity::ExternalRefFile(e) => write_external_ref_file(e),
        BasicEntity::ExternalRefFileIndex(e) => write_external_ref_file_index(e),
        BasicEntity::ExternalRefFileName(e) => write_external_ref_file_name(e),
        BasicEntity::ExternalRefLibName(e) => write_external_ref_lib_name(e),
        BasicEntity::ExternalRefName(e) => write_external_ref_name(e),
        BasicEntity::ExternalReferenceFile(e) => write_external_reference_file(e),
        BasicEntity::Hierarchy(e) => write_hierarchy(e),
        BasicEntity::Name(e) => write_name(e),
    }
}

pub fn own_check(ent: &BasicEntity) -> Vec<&'static str> {
    match ent {
        BasicEntity::AssocGroupType(e) => own_check_assoc_group_type(e),
        BasicEntity::ExternalRefFileName(e) => own_check_external_ref_file_name(e),
        BasicEntity::Hierarchy(e) => own_check_hierarchy(e),
        BasicEntity::Name(e) => own_check_name(e),
        _ => Vec::new(),
    }
}

pub fn own_dump(ent: &BasicEntity) -> String {
    match ent {
        BasicEntity::AssocGroupType(e) => format!(
            "IGESBasic_AssocGroupType type={} name={}",
            e.assoc_type, e.name
        ),
        BasicEntity::ExternalRefFile(e) => {
            format!("IGESBasic_ExternalRefFile fileId={}", e.file_id)
        }
        BasicEntity::ExternalRefFileIndex(e) => {
            format!("IGESBasic_ExternalRefFileIndex entries={}", e.entries.len())
        }
        BasicEntity::ExternalRefFileName(e) => format!(
            "IGESBasic_ExternalRefFileName fileId={} ref={}",
            e.file_id, e.reference_name
        ),
        BasicEntity::ExternalRefLibName(e) => format!(
            "IGESBasic_ExternalRefLibName lib={} ref={}",
            e.library_name, e.reference_name
        ),
        BasicEntity::ExternalRefName(e) => {
            format!("IGESBasic_ExternalRefName ref={}", e.reference_name)
        }
        BasicEntity::ExternalReferenceFile(e) => {
            format!("IGESBasic_ExternalReferenceFile names={}", e.names.len())
        }
        BasicEntity::Hierarchy(e) => format!(
            "IGESBasic_Hierarchy nbProp={} lineFont={}",
            e.nb_property_values, e.line_font
        ),
        BasicEntity::Name(e) => format!("IGESBasic_Name value={}", e.value),
    }
}

pub(super) fn push_opt(v: &mut Vec<usize>, p: Option<usize>) {
    if let Some(i) = p {
        v.push(i);
    }
}

pub(super) fn emit_ptr(refs: &mut Vec<usize>, params: &mut String, p: Option<usize>) {
    match p {
        Some(i) => {
            let k = refs.len();
            refs.push(i);
            if !params.is_empty() {
                params.push(',');
            }
            params.push_str(&format!("#{k}"));
        }
        None => {
            if !params.is_empty() {
                params.push(',');
            }
            params.push('0');
        }
    }
}

pub(super) fn emit_int(params: &mut String, n: i32) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&n.to_string());
}

pub(super) fn emit_real(params: &mut String, r: f64) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{r}"));
}

pub(super) fn emit_xyz(params: &mut String, p: [f64; 3]) {
    emit_real(params, p[0]);
    emit_real(params, p[1]);
    emit_real(params, p[2]);
}

pub(super) fn emit_text(params: &mut String, s: &str) {
    if !params.is_empty() {
        params.push(',');
    }
    params.push_str(&format!("{}H{s}", s.len()));
}
