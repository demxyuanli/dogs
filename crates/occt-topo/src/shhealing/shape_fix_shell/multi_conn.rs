//! Multi-connectivity helpers of `ShapeFix_Shell::FixFaceOrientation`
//! (`ShapeFix_Shell.cxx:650-1421`).

use std::collections::{HashMap, HashSet};

use occt_core::bnd::BndBox;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::TopoShape;
use crate::topo_tools::{explorer_shapes, is_same, shape_map_key, ShapeMapKey};

use super::get_shells::get_shells;
use super::helpers::{add_face_to_shell, empty_shell, get_free_edges};

/// `BoxIn` (`ShapeFix_Shell.cxx:919-942`).
fn box_in(box1: &BndBox, box2: &BndBox) -> i32 {
    let Some((xmin1, ymin1, zmin1, xmax1, ymax1, zmax1)) = box1.get() else {
        return 0;
    };
    let Some((xmin2, ymin2, zmin2, xmax2, ymax2, zmax2)) = box2.get() else {
        return 0;
    };
    if xmin1 == xmin2
        && xmax1 == xmax2
        && ymin1 == ymin2
        && ymax1 == ymax2
        && zmin1 == zmin2
        && zmax1 == zmax2
    {
        0
    } else if xmin1 >= xmin2
        && xmax1 <= xmax2
        && ymin1 >= ymin2
        && ymax1 <= ymax2
        && zmin1 >= zmin2
        && zmax1 <= zmax2
    {
        1
    } else if xmin1 <= xmin2
        && xmax1 >= xmax2
        && ymin1 <= ymin2
        && ymax1 >= ymax2
        && zmin1 <= zmin2
        && zmax1 >= zmax2
    {
        2
    } else {
        0
    }
}

/// `GetClosedShells` (`cxx:950-986`).
fn get_closed_shells(shells: &[TopoShape]) -> Vec<TopoShape> {
    let mut boxes: Vec<BndBox> = Vec::with_capacity(shells.len());
    for s in shells {
        let mut b = BndBox::new();
        crate::brep_bnd_lib::add_close(s, &mut b);
        boxes.push(b);
    }
    let mut drop: HashSet<usize> = HashSet::new();
    for j in 0..boxes.len() {
        for k in (j + 1)..boxes.len() {
            match box_in(&boxes[j], &boxes[k]) {
                1 => {
                    drop.insert(k);
                }
                2 => {
                    drop.insert(j);
                }
                _ => {}
            }
        }
    }
    shells
        .iter()
        .enumerate()
        .filter(|(i, _)| !drop.contains(i))
        .map(|(_, s)| s.clone())
        .collect()
}

/// `AddMultiConexityFaces` (`cxx:656-913`).
#[allow(clippy::too_many_arguments)]
pub(super) fn add_multi_conexity_faces(
    lface: &mut Vec<TopoShape>,
    multi_edges: &HashSet<ShapeMapKey>,
    seq_shells: &mut Vec<TopoShape>,
    face_shells: &HashMap<ShapeMapKey, TopoShape>,
    edge_faces: &HashMap<ShapeMapKey, Vec<TopoShape>>,
    err_faces: &mut Vec<TopoShape>,
    non_manifold: bool,
) -> bool {
    let mut done = false;
    let mut ll_posible: Vec<TopoShape> = Vec::new();
    let mut add_shapes: Vec<TopoShape> = Vec::new();

    // Finds faces having only multiconnexity boundary (`cxx:671-706`).
    for a_shape in lface.iter() {
        let mut a_nb_mult_edges = 0i32;
        // Wire iterator without cumOri (`cxx:679`).
        let wires = a_shape
            .tshape
            .read()
            .expect("poisoned TShape lock")
            .children
            .clone();
        for wire in wires {
            if wire.shape_type() != ShapeType::Wire {
                continue;
            }
            let mut a_nb_edges = 0i32;
            let edges = wire
                .tshape
                .read()
                .expect("poisoned TShape lock")
                .children
                .clone();
            for edge in edges {
                if edge.shape_type() != ShapeType::Edge {
                    continue;
                }
                a_nb_edges += 1;
                if !multi_edges.contains(&shape_map_key(&edge)) {
                    continue;
                }
                a_nb_mult_edges += 1;
            }
            if a_nb_mult_edges == 0 {
                continue;
            }
            if a_nb_mult_edges == a_nb_edges {
                add_shapes.push(a_shape.clone());
            } else {
                ll_posible.push(a_shape.clone());
            }
        }
    }

    // Attempt shells from partial multi-boundary faces (`cxx:708-740`).
    if !ll_posible.is_empty() {
        let empty_multi: HashSet<ShapeMapKey> = HashSet::new();
        let tmp = get_shells(&ll_posible, &empty_multi);
        if tmp.done {
            for a_sh in &tmp.shells {
                let (has_free, map_edges) = get_free_edges(a_sh);
                if !has_free {
                    continue;
                }
                let mut nbedge = 0i32;
                for e in &map_edges {
                    if multi_edges.contains(&shape_map_key(e)) {
                        nbedge += 1;
                    }
                }
                if nbedge != 0 && nbedge as usize == map_edges.len() {
                    add_shapes.push(a_sh.clone());
                }
            }
        }
    }

    // Add chosen faces to shells (`cxx:742-911`).
    for a_sh in &add_shapes {
        let mut map_other_shells: HashMap<ShapeMapKey, i32> = HashMap::new();
        let mut dire: HashSet<ShapeMapKey> = HashSet::new();
        let mut reve: HashSet<ShapeMapKey> = HashSet::new();
        let (has_free, map_edges) = get_free_edges(a_sh);
        if !has_free {
            continue;
        }
        let mut lfaces: Vec<TopoShape> = Vec::new();
        for edge in &map_edges {
            if !multi_edges.contains(&shape_map_key(edge)) {
                continue;
            }
            match edge.orientation() {
                Orientation::Forward => {
                    dire.insert(shape_map_key(edge));
                }
                _ => {
                    reve.insert(shape_map_key(edge));
                }
            }
            if let Some(lf) = edge_faces.get(&shape_map_key(edge)) {
                lfaces.extend(lf.iter().cloned());
            }
        }

        for a_f in &lfaces {
            let Some(a_other) = face_shells.get(&shape_map_key(a_f)) else {
                continue;
            };
            let other_key = shape_map_key(a_other);
            if map_other_shells.contains_key(&other_key) {
                continue;
            }
            if !non_manifold && BRepTool::is_closed(a_other) {
                continue;
            }
            let (_, map_shell_edges) = get_free_edges(a_other);
            let mut is_add = true;
            for e in &map_edges {
                if !map_shell_edges.iter().any(|se| is_same(se, e)) {
                    is_add = false;
                    break;
                }
            }
            if !is_add {
                continue;
            }
            let mut nbdir = 0i32;
            let mut nbrev = 0i32;
            for edge_s in &map_shell_edges {
                if !multi_edges.contains(&shape_map_key(edge_s)) {
                    continue;
                }
                let ek = shape_map_key(edge_s);
                if (edge_s.orientation() == Orientation::Forward && dire.contains(&ek))
                    || (edge_s.orientation() == Orientation::Reversed && reve.contains(&ek))
                {
                    nbrev += 1;
                } else if (edge_s.orientation() == Orientation::Forward && reve.contains(&ek))
                    || (edge_s.orientation() == Orientation::Reversed && dire.contains(&ek))
                {
                    nbdir += 1;
                }
            }
            if nbdir != 0 && nbrev != 0 {
                err_faces.push(a_sh.clone());
                continue;
            }
            if nbdir != 0 || nbrev != 0 {
                let is_reverse = if nbrev != 0 { 1 } else { 0 };
                map_other_shells.insert(other_key, is_reverse);
            }
        }
        if map_other_shells.is_empty() {
            continue;
        }

        // Adds face to open shells (`cxx:852-897`).
        done = true;
        let mut first_rev = 0i32;
        let mut first_ind: Option<usize> = None;
        let mut ind = 0i32;
        let mut l = 0usize;
        while l < seq_shells.len() {
            let shell_key = shape_map_key(&seq_shells[l]);
            let Some(&is_rev) = map_other_shells.get(&shell_key) else {
                l += 1;
                continue;
            };
            ind += 1;
            let anew = if is_rev != 0 {
                let mut r = a_sh.clone();
                r.reverse();
                r
            } else {
                a_sh.clone()
            };
            if ind == 1 || !non_manifold {
                if ind == 1 {
                    first_rev = is_rev;
                    first_ind = Some(l);
                }
                for face in explorer_shapes(&anew, ShapeType::Face) {
                    add_face_to_shell(&mut seq_shells[l], &face);
                }
            } else if non_manifold {
                // `(isRev || FirstRev) && (!(isRev) || !FirstRev)` (`cxx:887`).
                let is_reversed = ((is_rev != 0) || (first_rev != 0))
                    && ((is_rev == 0) || (first_rev == 0));
                let fi = first_ind.unwrap_or(l);
                let children = seq_shells[l]
                    .tshape
                    .read()
                    .expect("poisoned TShape lock")
                    .children
                    .clone();
                for child in children {
                    let n_f = if is_reversed {
                        let mut c = child;
                        c.reverse();
                        c
                    } else {
                        child
                    };
                    add_face_to_shell(&mut seq_shells[fi], &n_f);
                }
                seq_shells.remove(l);
                continue;
            }
            l += 1;
        }

        // Remove consumed faces from Lface (`cxx:901-910`).
        for face in explorer_shapes(a_sh, ShapeType::Face) {
            lface.retain(|lf| !is_same(lf, &face));
        }
        // Also remove a_sh itself when it is a lone face.
        lface.retain(|lf| !is_same(lf, a_sh));
    }
    done
}

/// `GlueClosedCandidate` (`cxx:992-1164`).
pub(super) fn glue_closed_candidate(
    open_shells: &mut Vec<TopoShape>,
    multi_edges: &HashSet<ShapeMapKey>,
    seq_new_shells: &mut Vec<TopoShape>,
) {
    let mut i = 0usize;
    while i + 1 < open_shells.len() {
        let a_shell = open_shells[i].clone();
        let (has_free, map_edges1) = get_free_edges(&a_shell);
        if !has_free {
            i += 1;
            continue;
        }
        let mut dire: HashSet<ShapeMapKey> = HashSet::new();
        let mut reve: HashSet<ShapeMapKey> = HashSet::new();
        let mut broke = false;
        for edge1 in &map_edges1 {
            if !multi_edges.contains(&shape_map_key(edge1)) {
                broke = true;
                break;
            }
            match edge1.orientation() {
                Orientation::Forward => {
                    dire.insert(shape_map_key(edge1));
                }
                Orientation::Reversed => {
                    reve.insert(shape_map_key(edge1));
                }
                _ => {}
            }
        }
        if broke || map_edges1.len() > dire.len() + reve.len() {
            i += 1;
            continue;
        }

        let mut map_other: HashMap<ShapeMapKey, bool> = HashMap::new();
        for j in (i + 1)..open_shells.len() {
            let a_shell2 = &open_shells[j];
            let (has2, map_edges2) = get_free_edges(a_shell2);
            if !has2 {
                continue;
            }
            let mut is_add_shell = true;
            let mut is_reversed = false;
            for edge2 in &map_edges2 {
                if !multi_edges.contains(&shape_map_key(edge2)) {
                    is_add_shell = false;
                    break;
                }
                let ek = shape_map_key(edge2);
                is_add_shell = dire.contains(&ek) || reve.contains(&ek);
                if !is_add_shell {
                    break;
                }
                if (edge2.orientation() == Orientation::Forward && dire.contains(&ek))
                    || (edge2.orientation() == Orientation::Reversed && reve.contains(&ek))
                {
                    is_reversed = true;
                }
            }
            if !is_add_shell {
                continue;
            }
            map_other.insert(shape_map_key(a_shell2), is_reversed);
        }
        if map_other.is_empty() {
            i += 1;
            continue;
        }

        // Compsolid candidate pairs (`cxx:1074-1131`). The OCCT `else` arm at
        // `:1132-1159` is unreachable after the empty-check `continue`.
        let mut seq_candidate: Vec<TopoShape> = vec![open_shells[i].clone()];
        for j in (i + 1)..open_shells.len() {
            if map_other.contains_key(&shape_map_key(&open_shells[j])) {
                seq_candidate.push(open_shells[j].clone());
            }
        }
        let mut tmp_seq: Vec<TopoShape> = Vec::new();
        for k in 0..seq_candidate.len() {
            for l in (k + 1)..seq_candidate.len() {
                let mut a_new = empty_shell();
                let children = seq_candidate[k]
                    .tshape
                    .read()
                    .expect("poisoned TShape lock")
                    .children
                    .clone();
                for child in children {
                    add_face_to_shell(&mut a_new, &child);
                }
                let mut is_rev = *map_other
                    .get(&shape_map_key(&seq_candidate[l]))
                    .unwrap_or(&false);
                if k != 0 {
                    let kr = *map_other
                        .get(&shape_map_key(&seq_candidate[k]))
                        .unwrap_or(&false);
                    is_rev = is_rev == kr;
                }
                for face in explorer_shapes(&seq_candidate[l], ShapeType::Face) {
                    let f = if is_rev {
                        let mut r = face;
                        r.reverse();
                        r
                    } else {
                        face
                    };
                    add_face_to_shell(&mut a_new, &f);
                }
                tmp_seq.push(a_new);
            }
        }
        let remain = get_closed_shells(&tmp_seq);
        seq_new_shells.extend(remain);

        let mut j = i + 1;
        while j < open_shells.len() {
            if map_other.contains_key(&shape_map_key(&open_shells[j])) {
                open_shells.remove(j);
            } else {
                j += 1;
            }
        }
        open_shells.remove(i);
        // `i--` then for++ keeps same i; do not increment.
    }
}

/// `CreateNonManifoldShells` (`cxx:1171-1320`).
pub(super) fn create_non_manifold_shells(
    seq_shells: &mut Vec<TopoShape>,
    multi_edges: &HashSet<ShapeMapKey>,
) {
    // edge key -> list of shells containing that multi edge (`cxx:1175-1205`).
    let mut a_map: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
    for shell in seq_shells.iter() {
        let mut medeg: HashSet<ShapeMapKey> = HashSet::new();
        for e in explorer_shapes(shell, ShapeType::Edge) {
            medeg.insert(shape_map_key(&e));
        }
        for ae in multi_edges {
            if medeg.contains(ae) {
                a_map.entry(ae.clone()).or_default().push(shell.clone());
            }
        }
    }

    // oldShell -> newShell merge map (`cxx:1206-1295`).
    let mut map_shells: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
    for (_ae, lshells) in a_map {
        let mut a_new = empty_shell();
        let mut map_merge: HashSet<ShapeMapKey> = HashSet::new();
        let mut ismerged = false;
        for (num, alit) in lshells.iter().enumerate() {
            let alit_key = shape_map_key(alit);
            if !map_shells.contains_key(&alit_key) {
                for face in explorer_shapes(alit, ShapeType::Face) {
                    add_face_to_shell(&mut a_new, &face);
                }
                ismerged = true;
                map_merge.insert(alit_key);
            } else if ismerged {
                let mut arshell = map_shells.get(&alit_key).cloned().unwrap();
                while let Some(ss) = map_shells.get(&shape_map_key(&arshell)).cloned() {
                    if is_same(&ss, &arshell) {
                        break;
                    }
                    arshell = ss;
                }
                let ar_key = shape_map_key(&arshell);
                if !map_merge.contains(&ar_key) {
                    for face in explorer_shapes(&arshell, ShapeType::Face) {
                        add_face_to_shell(&mut a_new, &face);
                    }
                    map_merge.insert(ar_key);
                }
            } else {
                let mut arshell = map_shells.get(&alit_key).cloned().unwrap();
                while let Some(ss) = map_shells.get(&shape_map_key(&arshell)).cloned() {
                    if is_same(&ss, &arshell) {
                        break;
                    }
                    arshell = ss;
                }
                let ar_key = shape_map_key(&arshell);
                if num == 0 {
                    for face in explorer_shapes(&arshell, ShapeType::Face) {
                        add_face_to_shell(&mut a_new, &face);
                    }
                    map_merge.insert(ar_key);
                } else if !map_merge.contains(&ar_key) {
                    for face in explorer_shapes(&arshell, ShapeType::Face) {
                        add_face_to_shell(&mut a_new, &face);
                    }
                    map_merge.insert(ar_key);
                }
            }
        }
        if map_merge.len() > 1 || ismerged {
            for old_key in map_merge {
                // Bind each old shell key to aNewShell (`cxx:1292`).
                // Resolve old shell shape from seq for key identity.
                if let Some(old) = seq_shells.iter().find(|s| shape_map_key(s) == old_key) {
                    map_shells.insert(shape_map_key(old), a_new.clone());
                } else {
                    map_shells.insert(old_key, a_new.clone());
                }
            }
        }
    }

    let mut map_new: Vec<TopoShape> = Vec::new();
    let mut nn = 0usize;
    while nn < seq_shells.len() {
        let key = shape_map_key(&seq_shells[nn]);
        if let Some(mut a_new) = map_shells.get(&key).cloned() {
            while let Some(ss) = map_shells.get(&shape_map_key(&a_new)).cloned() {
                if is_same(&ss, &a_new) {
                    break;
                }
                a_new = ss;
            }
            if !map_new.iter().any(|s| is_same(s, &a_new)) {
                map_new.push(a_new);
            }
            seq_shells.remove(nn);
        } else {
            nn += 1;
        }
    }
    seq_shells.extend(map_new);
    let _ = TopoBuilder::new();
}

/// `CreateClosedShell` (`cxx:1327-1421`).
pub(super) fn create_closed_shell(
    open_shells: &mut Vec<TopoShape>,
    multi_edges: &HashSet<ShapeMapKey>,
) {
    let mut a_new_shells: Vec<TopoShape> = Vec::new();
    glue_closed_candidate(open_shells, multi_edges, &mut a_new_shells);

    let mut i = 0usize;
    while i + 1 < open_shells.len() {
        let mut a_shell = open_shells[i].clone();
        let mut j = i + 1;
        while j < open_shells.len() {
            let (has1, map_edges1) = get_free_edges(&a_shell);
            if !has1 {
                break;
            }
            let mut dire: HashSet<ShapeMapKey> = HashSet::new();
            let mut reve: HashSet<ShapeMapKey> = HashSet::new();
            for edge1 in &map_edges1 {
                if !multi_edges.contains(&shape_map_key(edge1)) {
                    continue;
                }
                match edge1.orientation() {
                    Orientation::Forward => {
                        dire.insert(shape_map_key(edge1));
                    }
                    Orientation::Reversed => {
                        reve.insert(shape_map_key(edge1));
                    }
                    _ => {}
                }
            }
            if dire.is_empty() && reve.is_empty() {
                break;
            }
            let a_shell2 = open_shells[j].clone();
            let (has2, map_edges2) = get_free_edges(&a_shell2);
            if !has2 {
                j += 1;
                continue;
            }
            let mut is_add_shell = false;
            let mut is_reversed = false;
            for edge2 in &map_edges2 {
                if !multi_edges.contains(&shape_map_key(edge2)) {
                    continue;
                }
                let ek = shape_map_key(edge2);
                if !dire.contains(&ek) && !reve.contains(&ek) {
                    continue;
                }
                is_add_shell = true;
                if (edge2.orientation() == Orientation::Forward && dire.contains(&ek))
                    || (edge2.orientation() == Orientation::Reversed && reve.contains(&ek))
                {
                    is_reversed = true;
                }
            }
            if !is_add_shell {
                j += 1;
                continue;
            }
            for face in explorer_shapes(&open_shells[j], ShapeType::Face) {
                let f = if is_reversed {
                    let mut r = face;
                    r.reverse();
                    r
                } else {
                    face
                };
                add_face_to_shell(&mut a_shell, &f);
            }
            open_shells[i] = a_shell.clone();
            open_shells.remove(j);
            // keep j at same index after remove
        }
        i += 1;
    }
    open_shells.extend(a_new_shells);
}
