//! Public API: the `IGESControl_Writer` entry points.
use super::*;

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Serialize the whole model to an IGES file (ANSI Y14.26M).
///
/// Default `write.iges.brep.mode = 0` (Faces). Use [`write_iges_with_mode`] for
/// the BRep arm (`myWriteMode != 0`, `IGESControl_Writer.cxx:119-123`).
pub fn write_iges(model: &BRepModel) -> String {
    write_iges_with_mode(model, 0)
}

/// Serialize with an explicit `write.iges.brep.mode` value.
pub fn write_iges_with_mode(model: &BRepModel, write_mode: i32) -> String {
    let mut w = IgesWriter::with_write_mode(write_mode);
    for ms in &model.shapes {
        w.emit_shape(&ms.shape);
    }
    w.finish()
}

/// Serialize the model to an IGES file on disk.
pub fn write_iges_file(path: &str, model: &BRepModel) -> std::io::Result<()> {
    std::fs::write(path, write_iges(model))
}

/// Serialize a single shape (wrapped in a one-shape model).
pub fn write_shape_iges(shape: &TopoShape) -> String {
    let mut model = BRepModel::new();
    model.add("Shape", shape.clone());
    write_iges(&model)
}

/// `IGESControl_ActorWrite` TransferShape root DE after BRepToIGES
/// (`IGESControl_ActorWrite.cxx:37-150` BR0/BR1). Returns the last root
/// directory-entry index produced by Faces (`write_mode==0`) or BRep mode.
pub fn transfer_shape_root_de(shape: &TopoShape, write_mode: i32) -> Option<i32> {
    let mut w = super::writer::IgesWriter::with_write_mode(write_mode);
    w.emit_shape(shape);
    w.roots.last().copied().map(|r| r as i32)
}

/// BRepToIGES then `InterfaceModel::AddWithRefs` into a shared write model.
/// Returns the model entity number of the last transferred root.
pub fn transfer_shape_add_with_refs(
    shape: &TopoShape,
    write_mode: i32,
    model: &crate::if_select::interface::SharedModelTable,
) -> Option<i32> {
    let mut w = super::writer::IgesWriter::with_write_mode(write_mode);
    w.emit_shape(shape);
    let root = *w.roots.last()?;
    let base = model.nb_entities() as usize;
    for e in &w.entities {
        let mut shared: Vec<i32> = e
            .refs
            .iter()
            .map(|r| (base + *r) as i32)
            .collect();
        if let Some(t) = e.trsf {
            shared.push((base + t) as i32);
        }
        let handle: crate::if_select::interface::EntityHandle =
            std::sync::Arc::new(IgesTransferredEnt {
                type_number: e.ty,
                form_number: e.form,
            });
        model.add_entity(
            crate::if_select::interface::ModelEntity::new("IGESData_IGESEntity", handle)
                .with_shared(shared),
        );
    }
    Some((base + root) as i32)
}

/// Payload stored on write-model entity handles (type/form from BRepToIGES).
#[derive(Debug, Clone, Copy)]
pub struct IgesTransferredEnt {
    pub type_number: i32,
    pub form_number: i32,
}

/// Count `(geometry entities, total records)` for testing.
///
/// Geometry entities are directory entries whose type number falls in the
/// geometric range (100–199: point/line/arc/plane/revolution/trimmed/MSBO, or
/// 500–599: B-rep face/shell). Total records is the number of directory
/// entries (D-section lines / 2).
pub fn iges_entity_counts(text: &str) -> (usize, usize) {
    // The section letter sits in column 73 and the entity type in columns 1-8
    // (`IGESData_IGESWriter.cxx:836-859`).
    let d_lines: Vec<&str> = text
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .collect();
    let total = d_lines.len() / 2;
    let mut geo = 0usize;
    for (i, l) in d_lines.iter().enumerate() {
        if i % 2 == 0 {
            let ty: i32 = l.get(0..8).unwrap_or("0").trim().parse().unwrap_or(0);
            if (100..200).contains(&ty) || (500..600).contains(&ty) {
                geo += 1;
            }
        }
    }
    (geo, total)
}
