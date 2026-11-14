//! `GetShells` (`ShapeFix_Shell.cxx:308-648`).

use std::collections::{HashMap, HashSet};

use crate::brep_tool::BRepTool;
use crate::shape::TopoShape;
use crate::topo_tools::{is_same, shape_map_key, ShapeMapKey};

use super::helpers::{
    add_face_to_shell, connected_face_groups, edge_face_index, empty_shell, face_rec,
    shell_face_count, FaceRec,
};

/// Result of one `GetShells` pass.
pub(super) struct GetShellsOut {
    pub done: bool,
    /// Faces still unprocessed (inout `theLfaces`).
    pub remain_faces: Vec<TopoShape>,
    pub shells: Vec<TopoShape>,
    pub face_shells: HashMap<ShapeMapKey, TopoShape>,
    pub err_faces: Vec<TopoShape>,
}

/// `GetShells` (`cxx:308-648`).
///
/// `multi_edges` is `theMapMultiConnectEdges` (`cxx:310`); empty disables the
/// multi-connectivity early-close / skip-edge branches.
pub(super) fn get_shells(lfaces: &[TopoShape], multi_edges: &HashSet<ShapeMapKey>) -> GetShellsOut {
    let mut out = GetShellsOut {
        done: false,
        remain_faces: Vec::new(),
        shells: Vec::new(),
        face_shells: HashMap::new(),
        err_faces: Vec::new(),
    };
    if lfaces.is_empty() {
        return out;
    }

    let faces: Vec<FaceRec> = lfaces.iter().cloned().map(face_rec).collect();
    let edge_faces = edge_face_index(&faces);
    let connected = connected_face_groups(&faces, &edge_faces);
    if connected.is_empty() {
        return out;
    }

    let an_is_multi = !multi_edges.is_empty();
    let mut processed: HashMap<ShapeMapKey, (bool, bool)> = HashMap::new();
    // 0-based face indices of the largest connected group (`cxx:408`).
    let mut processing = connected[0].clone();
    let mut nshell = empty_shell();
    // 1-based aFaceIdx mirrored as 0-based index into `processing`.
    let mut face_idx = 0usize;
    let mut faces_in_shell = 1usize;
    let mut seq_unconnect: Vec<TopoShape> = Vec::new();

    while face_idx < processing.len() {
        let fi = processing[face_idx];
        let mut bad = 0i32;
        let mut good = 0i32;
        let mut temp: HashMap<ShapeMapKey, (bool, bool)> = HashMap::new();

        for e in &faces[fi].edges {
            // `cxx:424-429`: skip multi-connectivity edges in multi mode.
            if an_is_multi && multi_edges.contains(&e.key) {
                continue;
            }
            if let Some(mut pair) = processed.get(&e.key).copied() {
                let (is_direct, is_reversed) = pair;
                if (e.forward && is_direct) || (e.reversed && is_reversed) {
                    bad += 1;
                } else if (e.forward && is_reversed) || (e.reversed && is_direct) {
                    good += 1;
                }
                if is_direct {
                    pair.0 = false;
                } else if is_reversed {
                    pair.1 = false;
                }
                if !pair.0 && !pair.1 {
                    processed.remove(&e.key);
                } else {
                    processed.insert(e.key.clone(), pair);
                }
            } else if let Some(t) = temp.get_mut(&e.key) {
                t.0 |= e.forward;
                t.1 |= e.reversed;
            } else {
                temp.insert(e.key.clone(), (e.forward, e.reversed));
            }
        }

        // `cxx:485-488`.
        if bad == 0 && good == 0 && temp.is_empty() {
            // Fall through to single-face rollback check with current index,
            // then advance (`for` increment).
            let at_last = face_idx + 1 == processing.len();
            if at_last && !processing.is_empty() && faces_in_shell <= 2 {
                rollback_singleton(
                    &mut nshell,
                    &mut out.face_shells,
                    &mut seq_unconnect,
                    &mut faces_in_shell,
                );
                face_idx = 0;
                continue;
            }
            face_idx += 1;
            continue;
        }

        // Mobius: both orientations already accepted (`cxx:492-497`).
        if good != 0 && bad != 0 {
            out.err_faces.push(faces[fi].shape.clone());
            processing.remove(face_idx);
            faces_in_shell += 1;
            // No aFaceIdx reset; `for` increments. After Remove, same index
            // is the next face — do not increment.
            let at_last = face_idx == processing.len() && !processing.is_empty();
            if at_last && faces_in_shell <= 2 {
                rollback_singleton(
                    &mut nshell,
                    &mut out.face_shells,
                    &mut seq_unconnect,
                    &mut faces_in_shell,
                );
                face_idx = 0;
            }
            continue;
        }

        // Addition of face to shell (`cxx:503-568`).
        if good != 0 || bad != 0 || faces_in_shell == 1 {
            let mut f1 = faces[fi].shape.clone();
            if bad != 0 {
                f1.reverse();
                for (k, pair) in &temp {
                    processed.insert(k.clone(), (!pair.0, !pair.1));
                }
                out.done = true;
            } else {
                for (k, pair) in &temp {
                    processed.insert(k.clone(), *pair);
                }
            }
            faces_in_shell += 1;
            add_face_to_shell(&mut nshell, &f1);
            out.face_shells.insert(shape_map_key(&f1), nshell.clone());
            processing.remove(face_idx);

            // Multi-connex closed shell cut (`cxx:555-566`).
            if an_is_multi && BRepTool::is_closed(&nshell) {
                nshell.set_closed(true);
                out.shells.push(nshell);
                nshell = empty_shell();
                faces_in_shell = 1;
            }

            face_idx = 0;
            // After reset, OCCT `for` increments to 1; our while starts at 0
            // which matches the next iteration's first face (same as
            // aFaceIdx=0 then ++ -> 1 in 1-based terms for Value).
            // Existing single-shell port used face_idx = 0 without a phantom
            // increment; keep that (`orient_shell_faces` / cxx comment at
            // `:553,:568`).
            continue;
        }

        // Not added: advance, then maybe rollback (`cxx:570-586`).
        let at_last = face_idx + 1 == processing.len();
        if at_last && !processing.is_empty() && faces_in_shell <= 2 {
            rollback_singleton(
                &mut nshell,
                &mut out.face_shells,
                &mut seq_unconnect,
                &mut faces_in_shell,
            );
            face_idx = 0;
            continue;
        }
        face_idx += 1;
    }

    // Append trailing shell if not already recorded (`cxx:588-619`).
    let mut is_contains = false;
    for s in &out.shells {
        if is_same(s, &nshell) {
            is_contains = true;
            break;
        }
    }
    if !is_contains {
        let (num_face, a_face) = shell_face_count(&nshell);
        if num_face > 1 {
            if !an_is_multi {
                nshell.set_closed(BRepTool::is_closed(&nshell));
            }
            out.shells.push(nshell);
        } else if num_face == 1 {
            if let Some(af) = a_face {
                out.face_shells.remove(&shape_map_key(&af));
                // `aProcessingFaces.Append(aFace)` (`cxx:617`).
                processing.push(usize::MAX); // placeholder; remain uses af
                let _ = processing.pop();
                out.remain_faces.push(af);
            }
        }
    }

    // Unprocessed connected groups (2nd+) (`cxx:621-637`).
    for g in connected.iter().skip(1) {
        for &fi in g {
            seq_unconnect.push(faces[fi].shape.clone());
        }
    }

    // Remain = leftover processing faces + unconnected (`cxx:639-645`).
    // Faces already pushed for the numFace==1 arm stay first.
    for &fi in &processing {
        if fi != usize::MAX {
            out.remain_faces.push(faces[fi].shape.clone());
        }
    }
    for f in seq_unconnect {
        out.remain_faces.push(f);
    }

    out
}

/// Single-face shell rollback (`cxx:570-586`).
fn rollback_singleton(
    nshell: &mut TopoShape,
    face_shells: &mut HashMap<ShapeMapKey, TopoShape>,
    seq_unconnect: &mut Vec<TopoShape>,
    faces_in_shell: &mut usize,
) {
    let (num, face_opt) = shell_face_count(nshell);
    if num >= 1 {
        if let Some(af) = face_opt {
            seq_unconnect.push(af.clone());
            face_shells.remove(&shape_map_key(&af));
        }
    }
    *nshell = empty_shell();
    *faces_in_shell = 1;
}
