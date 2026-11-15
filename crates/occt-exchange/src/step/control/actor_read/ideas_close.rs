//! I-DEAS open-shell close and closed-shell solid reconstruction.
//!
//! `STEPControl_ActorRead.cxx:1166-1229` plus helpers
//! `closeIDEASShell` (`cxx:2554-2624`) and `computeIDEASClosings`
//! (`cxx:2633-2666`).

use occt_topo::abs::ShapeType;
use occt_topo::brep_check::{self, Status};
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Shell, Solid, TopoShape};
use occt_topo::topo_tools::{explorer_shapes, is_same};

use crate::step::step_to_topo_ds::NmTool;

/// `cxx:1166-1229` after NM `ProcessShape`: optional I-DEAS close, then
/// reconstruct solids from shells whose `Closed` flag is set.
pub(crate) fn apply_ideas_close_and_reconstruct(nm: &NmTool, shape: &TopoShape) -> TopoShape {
    let mut comp = shape.clone();

    // `cxx:1166-1205`.
    if nm.is_ideas_case() {
        comp = ideas_open_shell_close(nm, &comp);
    }

    // `cxx:1209-1229`.
    reconstruct_solids_from_closed_shells(&comp)
}

/// `cxx:1166-1205` I-DEAS open-shell close walk.
fn ideas_open_shell_close(nm: &NmTool, comp: &TopoShape) -> TopoShape {
    let shell_closings_map = compute_ideas_closings(nm, comp);
    let bld = TopoBuilder::new();
    let mut with_closings: Vec<TopoShape> = Vec::new();

    for (shell, closing) in &shell_closings_map {
        let adjusted = close_ideas_shell(shell, closing);
        with_closings.push(adjusted);
    }

    for current in explorer_shapes(comp, ShapeType::Shell) {
        let in_map = shell_closings_map
            .iter()
            .any(|(k, _)| is_same(k, &current));
        if !nm.is_pure_nm_shell(&current) && !in_map {
            with_closings.push(current);
        }
    }

    bld.make_compound_of(&with_closings).0
}

/// `computeIDEASClosings` (`cxx:2633-2666`).
fn compute_ideas_closings(nm: &NmTool, comp: &TopoShape) -> Vec<(TopoShape, Vec<TopoShape>)> {
    let shells = explorer_shapes(comp, ShapeType::Shell);
    let mut map: Vec<(TopoShape, Vec<TopoShape>)> = Vec::new();

    for shell_a in &shells {
        let mut closing: Vec<TopoShape> = Vec::new();
        for shell_b in &shells {
            if is_same(shell_a, shell_b) {
                continue;
            }
            if nm.is_suspected_as_closing(shell_a, shell_b) {
                closing.push(shell_b.clone());
            }
        }
        if !closing.is_empty() {
            map.push((shell_a.clone(), closing));
        }
    }
    map
}

/// `closeIDEASShell` (`cxx:2554-2624`).
fn close_ideas_shell(shell: &TopoShape, closing_shells: &[TopoShape]) -> TopoShape {
    let bld = TopoBuilder::new();
    let mut result = Shell::new().0;

    for face in explorer_shapes(shell, ShapeType::Face) {
        bld.add(&mut result, &face);
    }

    let mut closing_faces: Vec<TopoShape> = Vec::new();
    for current_closing in closing_shells {
        for face in explorer_shapes(current_closing, ShapeType::Face) {
            bld.add(&mut result, &face);
            closing_faces.push(face);
        }
    }

    // `BRepCheck_Shell::Closed` (`cxx:2591-2600`).
    if !shell_closed_no_error(&result) {
        return shell.clone();
    }
    result.set_closed(true);

    // Try to remove redundant closing faces (`cxx:2602-2621`).
    for face in &closing_faces {
        bld.remove(&mut result, face);
        if !shell_closed_no_error(&result) {
            bld.add(&mut result, face);
        }
    }

    result
}

/// `BRepCheck_Shell::Closed() == BRepCheck_NoError`.
fn shell_closed_no_error(shell: &TopoShape) -> bool {
    let check = brep_check::check_shell(&Shell(shell.clone()));
    check.statuses.len() == 1 && check.statuses[0] == Status::NoError
}

/// `cxx:1209-1229` reconstruct solids from closed shells.
fn reconstruct_solids_from_closed_shells(comp: &TopoShape) -> TopoShape {
    let bld = TopoBuilder::new();
    let mut parts: Vec<TopoShape> = Vec::new();

    for sub in explorer_shapes(comp, ShapeType::Shell) {
        if sub.shape_type() == ShapeType::Shell && sub.is_closed() {
            let mut solid = Solid::new().0;
            bld.add(&mut solid, &sub);
            parts.push(solid);
        } else if sub.shape_type() == ShapeType::Shell {
            parts.push(sub);
        }
    }

    bld.make_compound_of(&parts).0
}
