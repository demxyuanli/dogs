//! `IGESBasic_ToolExternalRef*` / `ToolExternalReferenceFile`.

use super::super::entities::{
    ExternalRefFile, ExternalRefFileIndex, ExternalRefFileIndexEntry, ExternalRefFileName,
    ExternalRefLibName, ExternalRefName, ExternalReferenceFile,
};
use crate::iges_read::iges_data_param_reader::ParamReader;

use super::{emit_int, emit_ptr, emit_text, push_opt};

/// `IGESBasic_ToolExternalRefFile::ReadOwnParams` (`cxx:35-48`).
pub fn read_external_ref_file(pr: &mut ParamReader<'_>) -> Result<ExternalRefFile, String> {
    Ok(ExternalRefFile {
        file_id: pr.read_text().unwrap_or_default(),
    })
}

pub fn write_external_ref_file(e: &ExternalRefFile) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_text(&mut params, &e.file_id);
    (params, Vec::new())
}

/// `IGESBasic_ToolExternalRefFileIndex::ReadOwnParams` (`cxx:41-78`).
pub fn read_external_ref_file_index(
    pr: &mut ParamReader<'_>,
) -> Result<ExternalRefFileIndex, String> {
    let num = pr.read_integer()?;
    if num <= 0 {
        return Err("Number of index entries: Not Positive".into());
    }
    let mut entries = Vec::with_capacity(num as usize);
    for _ in 0..num {
        let name = pr.read_text().unwrap_or_default();
        let entity = pr.read_entity(true)?;
        entries.push(ExternalRefFileIndexEntry { name, entity });
    }
    Ok(ExternalRefFileIndex { entries })
}

pub fn write_external_ref_file_index(e: &ExternalRefFileIndex) -> (String, Vec<usize>) {
    let mut params = String::new();
    let mut refs = Vec::new();
    emit_int(&mut params, e.entries.len() as i32);
    for entry in &e.entries {
        emit_text(&mut params, &entry.name);
        emit_ptr(&mut refs, &mut params, entry.entity);
    }
    (params, refs)
}

pub fn own_shared_external_ref_file_index(e: &ExternalRefFileIndex) -> Vec<usize> {
    let mut v = Vec::new();
    for entry in &e.entries {
        push_opt(&mut v, entry.entity);
    }
    v
}

/// `IGESBasic_ToolExternalRefFileName::ReadOwnParams` (`cxx:35-52`).
pub fn read_external_ref_file_name(
    form_number: i32,
    pr: &mut ParamReader<'_>,
) -> Result<ExternalRefFileName, String> {
    Ok(ExternalRefFileName {
        form_number,
        file_id: pr.read_text().unwrap_or_default(),
        reference_name: pr.read_text().unwrap_or_default(),
    })
}

pub fn write_external_ref_file_name(e: &ExternalRefFileName) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_text(&mut params, &e.file_id);
    emit_text(&mut params, &e.reference_name);
    (params, Vec::new())
}

pub fn own_check_external_ref_file_name(e: &ExternalRefFileName) -> Vec<&'static str> {
    let mut msgs = Vec::new();
    if e.form_number == 1 {
        msgs.push("Invalid Form Number");
    }
    msgs
}

/// `IGESBasic_ToolExternalRefLibName::ReadOwnParams` (`cxx:35-52`).
pub fn read_external_ref_lib_name(pr: &mut ParamReader<'_>) -> Result<ExternalRefLibName, String> {
    Ok(ExternalRefLibName {
        library_name: pr.read_text().unwrap_or_default(),
        reference_name: pr.read_text().unwrap_or_default(),
    })
}

pub fn write_external_ref_lib_name(e: &ExternalRefLibName) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_text(&mut params, &e.library_name);
    emit_text(&mut params, &e.reference_name);
    (params, Vec::new())
}

/// `IGESBasic_ToolExternalRefName::ReadOwnParams` (`cxx:35-48`).
pub fn read_external_ref_name(pr: &mut ParamReader<'_>) -> Result<ExternalRefName, String> {
    Ok(ExternalRefName {
        reference_name: pr.read_text().unwrap_or_default(),
    })
}

pub fn write_external_ref_name(e: &ExternalRefName) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_text(&mut params, &e.reference_name);
    (params, Vec::new())
}

/// `IGESBasic_ToolExternalReferenceFile::ReadOwnParams` (`cxx:39-65`).
pub fn read_external_reference_file(
    pr: &mut ParamReader<'_>,
) -> Result<ExternalReferenceFile, String> {
    let num = pr.read_integer()?;
    if num <= 0 {
        return Err("Number of list entries: Not Positive".into());
    }
    let mut names = Vec::with_capacity(num as usize);
    for _ in 0..num {
        names.push(pr.read_text().unwrap_or_default());
    }
    Ok(ExternalReferenceFile { names })
}

pub fn write_external_reference_file(e: &ExternalReferenceFile) -> (String, Vec<usize>) {
    let mut params = String::new();
    emit_int(&mut params, e.names.len() as i32);
    for name in &e.names {
        emit_text(&mut params, name);
    }
    (params, Vec::new())
}
