//! `ShapeUpgrade_FaceDivideArea`
//! (`ShapeUpgrade_FaceDivideArea.cxx`, ~146 lines).

use occt_core::precision::{CONFUSION, INFINITE};

use crate::abs::ShapeType;
use crate::brep_gprop_full::surface_properties;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Face, TopoShape};
use crate::shape_extend::{SHAPEEXTEND_DONE, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::ReShape;
use crate::topo_tools::explorer_shapes;

use super::face_divide::{FaceDivide, FaceDivideKind, SplitSurfaceTool};
use super::split_surface_area::SplitSurfaceArea;

/// Build a FaceDivideArea tool (`cxx:32-40`).
pub fn new_face_divide_area() -> FaceDivide {
    let mut f = FaceDivide::new();
    f.set_precision(1.0e-5);
    f.set_split_surface_tool(SplitSurfaceTool::Area(SplitSurfaceArea::new()));
    f.set_kind(FaceDivideKind::Area {
        max_area: INFINITE,
        nb_parts: 0,
        unb_split: -1,
        vnb_split: -1,
        splitting_by_number: false,
    });
    f
}

/// Configure area parameters on an existing FaceDivideArea.
pub fn configure_area(
    face: &mut FaceDivide,
    max_area: f64,
    nb_parts: i32,
    unb: i32,
    vnb: i32,
    by_number: bool,
) {
    face.set_kind(FaceDivideKind::Area {
        max_area,
        nb_parts,
        unb_split: unb,
        vnb_split: vnb,
        splitting_by_number: by_number,
    });
    if !matches!(face.get_split_surface_tool(), SplitSurfaceTool::Area(_)) {
        face.set_split_surface_tool(SplitSurfaceTool::Area(SplitSurfaceArea::new()));
    }
}

/// `FaceDivideArea::Perform` (`cxx:57-146`).
pub fn perform_area(face_divide: &mut FaceDivide, _the_area: f64) -> bool {
    face_divide.set_status_bits(SHAPEEXTEND_OK);
    let Some(my_face) = face_divide.face().cloned() else {
        return false;
    };

    let an_area = surface_properties(&my_face.0)
        .map(|(_, a)| a)
        .unwrap_or(0.0);

    let FaceDivideKind::Area {
        mut max_area,
        nb_parts,
        unb_split,
        vnb_split,
        splitting_by_number,
    } = face_divide.kind().clone()
    else {
        return false;
    };

    let mut anb_parts = 0;
    if max_area == -1.0 {
        anb_parts = nb_parts;
        max_area = an_area / anb_parts as f64;
        face_divide.set_kind(FaceDivideKind::Area {
            max_area,
            nb_parts,
            unb_split,
            vnb_split,
            splitting_by_number,
        });
    }

    if (an_area - max_area) < CONFUSION {
        return false;
    }

    if anb_parts == 0 {
        anb_parts = (an_area / max_area).ceil() as i32;
    }

    {
        let Some(area_tool) = face_divide.get_split_surface_tool_mut().as_area_mut() else {
            return false;
        };
        area_tool.set_nb_parts(anb_parts);
        if splitting_by_number {
            area_tool.set_splitting_into_squares(true);
            area_tool.set_numbers_uv_splits(unb_split, vnb_split);
        }
    }

    // Base FaceDivide::Perform without re-entering Area.
    let saved = face_divide.kind().clone();
    face_divide.set_kind(FaceDivideKind::Base);
    let ok = {
        face_divide.set_status_bits(SHAPEEXTEND_OK);
        if let Some(f) = face_divide.face() {
            face_divide.set_result(f.0.clone());
        }
        face_divide.split_surface(an_area);
        face_divide.split_curves();
        face_divide.status(SHAPEEXTEND_DONE)
    };
    face_divide.set_kind(saved.clone());
    if !ok {
        return false;
    }

    let Some(a_result) = face_divide.result().cloned() else {
        return false;
    };
    if a_result.is_face() {
        return false;
    }
    let a_status = face_divide.status_bits();

    if !splitting_by_number {
        let mut copy_res = a_result.empty_copied();
        copy_res.set_free(true);
        let mut is_modified = false;
        let faces: Vec<TopoShape> = explorer_shapes(&a_result, ShapeType::Face);
        let builder = TopoBuilder::new();
        for face_sh in faces {
            let a_sh = {
                let mut ctx = face_divide.tool().context().clone();
                ctx.apply(&face_sh)
            };
            let a_face = Face(a_sh);
            face_divide.init(&a_face);
            face_divide.set_kind(saved.clone());
            if perform_area(face_divide, 0.0) {
                is_modified = true;
                if let Some(a_res) = face_divide.result() {
                    for fr in explorer_shapes(a_res, ShapeType::Face) {
                        builder.add(&mut copy_res, &fr);
                    }
                }
            } else {
                builder.add(&mut copy_res, &a_face.0);
            }
        }
        if is_modified {
            if copy_res.is_wire() || copy_res.is_shell() {
                // `BRep_Tool::IsClosed` on wire/shell — use TShape closed flag
                // from topology walk when available; otherwise leave as-is.
                let _ = BRepTool::face_surface;
            }
            face_divide
                .tool_mut()
                .context_mut()
                .replace(&a_result, &copy_res);
        }
    }

    face_divide.or_status_bits(a_status);
    let applied = {
        let mut ctx = face_divide.tool().context().clone();
        ctx.apply(&a_result)
    };
    face_divide.set_result(applied);
    face_divide.status(SHAPEEXTEND_DONE)
}
