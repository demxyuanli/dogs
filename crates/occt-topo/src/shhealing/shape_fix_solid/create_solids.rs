//! `CreateSolids` / `CollectSolids` (`ShapeFix_Solid.cxx:115-456`, `:577-640`).

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::brep_class3d::SolidClassifier;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::fclass2d::FaceState;
use crate::shape::{Shell, Solid, TopoShape};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::{edges_of, faces_of, is_same, vertex_position, vertices_of};

struct ShellHoles {
    shell: TopoShape,
    holes: Vec<TopoShape>,
}

fn contains_shape(list: &[TopoShape], shape: &TopoShape) -> bool {
    list.iter().any(|item| is_same(item, shape))
}

fn find_holes(map: &[ShellHoles], shell: &TopoShape) -> Option<usize> {
    map.iter().position(|item| is_same(&item.shell, shell))
}

fn classify_infinite(shell: &TopoShape) -> FaceState {
    let trial = shell.clone();
    if !trial.free() {
        trial.set_free(true);
    }
    let solid = TopoBuilder::new().make_solid(&[Shell(trial)]);
    let mut sc = SolidClassifier::new();
    sc.load(solid.0);
    sc.perform_infinite_point(CONFUSION);
    sc.state()
}

fn status_of(state: FaceState) -> i32 {
    match state {
        FaceState::In => 1,
        FaceState::Out => 2,
        _ => 0,
    }
}

fn state_of(status: i32) -> FaceState {
    if status == 1 {
        FaceState::In
    } else if status == 2 {
        FaceState::Out
    } else {
        FaceState::Unknown
    }
}

/// `CollectSolids` (`cxx:115-302`). The status map is `theMapStatus`.
///
/// `RECORD_PHASE=1` prints the same `COLLECT` lines as the probe's `--collect`
/// replay of `CollectSolids`, so the two sides can be diffed pair by pair.
fn collect_solids(shells: &[TopoShape]) -> (Vec<ShellHoles>, Vec<(TopoShape, i32)>) {
    let trace = crate::debug_flags::record_phase();
    let signature = |shell: &TopoShape| {
        let b = crate::brep_bnd_lib::shape_bnd_box(shell);
        // Occurrences, not distinct shapes: the probe's `--collect` counts with
        // `TopExp_Explorer`, which yields a seam/shared edge once per face.
        let faces = crate::topo_tools::explorer_shapes(shell, ShapeType::Face).len();
        let edges = crate::topo_tools::explorer_shapes(shell, ShapeType::Edge).len();
        let text = match b.get() {
            Some((x0, x1, y0, y1, z0, z1)) => {
                format!("{faces} edges={edges} bbox=[{x0:.6} {y0:.6} {z0:.6} {x1:.6} {y1:.6} {z1:.6}]")
            }
            None => format!("{faces} edges={edges} bbox=[none]"),
        };
        text
    };
    let mut map: Vec<ShellHoles> = shells
        .iter()
        .map(|shell| ShellHoles {
            shell: shell.clone(),
            holes: Vec::new(),
        })
        .collect();
    let mut holes = Vec::new();
    let mut status: Vec<(TopoShape, i32)> = Vec::new();
    if trace {
        eprintln!("COLLECT group shells={}", shells.len());
    }
    for (i, shell1) in shells.iter().enumerate() {
        // cxx:135 `BRep_Tool::IsClosed(aShell1)` — edge-fold, not Closed flag.
        let closed = BRepTool::is_closed(shell1);
        if !closed || edges_of(shell1).is_empty() {
            if trace {
                // Why the shell cannot be a root: cxx:134-137 has no print, so
                // name the unpaired edge occurrences the fold leaves behind.
                // `BRepTool::is_closed` folds *occurrences* (`TopExp_Explorer`),
                // so the walk here must not use the distinct-shape helper.
                let occurrences = crate::topo_tools::explorer_shapes(shell1, ShapeType::Edge);
                let mut folded: Vec<TopoShape> = Vec::new();
                let mut excluded = 0usize;
                for e in &occurrences {
                    let deg = BRepTool::is_degenerated(&crate::shape::Edge(e.clone()));
                    if deg
                        || matches!(
                            e.orientation(),
                            crate::abs::Orientation::Internal | crate::abs::Orientation::External
                        )
                    {
                        excluded += 1;
                        continue;
                    }
                    match folded.iter().position(|f| is_same(f, e)) {
                        Some(k) => {
                            folded.remove(k);
                        }
                        None => folded.push(e.clone()),
                    }
                }
                eprintln!(
                    "COLLECT i={i} skip closed={} faces={} edge_occ={} excluded={} left={}",
                    closed,
                    faces_of(shell1).len(),
                    occurrences.len(),
                    excluded,
                    folded.len()
                );
                for e in folded.iter().take(6) {
                    let bbox = crate::brep_bnd_lib::shape_bnd_box(e);
                    let ori = e.orientation();
                    let key = crate::topo_tools::shape_map_key(e);
                    eprintln!(
                        "COLLECT i={i} left ori={ori:?} key=({},{:?}) bbox={bbox:?}",
                        key.0, key.1
                    );
                }
            }
            continue;
        }
        let st = if let Some((_, found)) = status.iter().find(|(s, _)| is_same(s, shell1)) {
            *found
        } else {
            let t_cls = std::time::Instant::now();
            let st = status_of(classify_infinite(shell1));
            if crate::debug_flags::record_phase() {
                eprintln!(
                    "PHASE cs-classify faces={} st={st} {:.3}s",
                    faces_of(shell1).len(),
                    t_cls.elapsed().as_secs_f64()
                );
            }
            status.push((shell1.clone(), st));
            st
        };
        if st == 0 {
            if trace {
                eprintln!("COLLECT i={i} {} st=0", signature(shell1));
            }
            continue;
        }
        if trace {
            eprintln!("COLLECT i={i} {} st={st}", signature(shell1));
        }
        let infin = state_of(st);
        let solid = {
            let trial = shell1.clone();
            if !trial.free() {
                trial.set_free(true);
            }
            TopoBuilder::new().make_solid(&[Shell(trial)]).0
        };
        let mut sc = SolidClassifier::new();
        sc.load(solid);
        let t_loop = std::time::Instant::now();
        for (j, shell2) in shells.iter().enumerate() {
            // cxx:180 `BRep_Tool::IsClosed(aShell2)`.
            if i == j || !BRepTool::is_closed(shell2) || contains_shape(&holes, shell2) {
                continue;
            }
            if let Some(idx) = find_holes(&map, shell2) {
                if contains_shape(&map[idx].holes, shell1) {
                    continue;
                }
            }
            let mut point = FaceState::Unknown;
            let mut decided = GpPnt::zero();
            let mut numon = 0;
            let mut tested = 0usize;
            let mut nvert = 0usize;
            for vertex in vertices_of(shell2).into_iter().take(10) {
                nvert += 1;
                if point != FaceState::Unknown && !(point == FaceState::On && numon < 3) {
                    break;
                }
                let world = BRepTool::vertex_point_world(&vertex);
                decided = world;
                sc.perform(&vertex_position(&vertex), CONFUSION);
                tested += 1;
                point = sc.state();
                if point == FaceState::On {
                    numon += 1;
                }
            }
            if numon == 3 && point == FaceState::On {
                point = FaceState::Out;
            }
            if trace {
                let b2 = crate::brep_bnd_lib::shape_bnd_box(shell2);
                let box_text = match b2.get() {
                    Some((x0, x1, y0, y1, z0, z1)) => format!(
                        "b2=[{x0:.6} {y0:.6} {z0:.6} {x1:.6} {y1:.6} {z1:.6}]"
                    ),
                    None => "b2=[none]".to_string(),
                };
                // Frame provenance: the classifier's solid is built from the raw
                // shell occurrence, while the query points come from the
                // cumulated walk. If these two flags differ, the pair line mixes
                // frames and its verdict is not comparable with the probe's.
                eprintln!(
                    "COLLECT pair i={i} j={j} nvert={nvert} tested={tested} pt={} on={numon} hole={} p={:.17},{:.17},{:.17} l1={} l2={} {box_text}",
                    point as i32,
                    (point != infin) as u8,
                    decided.x(),
                    decided.y(),
                    decided.z(),
                    !shell1.location().is_identity(),
                    !shell2.location().is_identity()
                );
            }
            if point != infin {
                if let Some(idx) = find_holes(&map, shell1) {
                    map[idx].holes.push(shell2.clone());
                }
                if let Some(pos) = holes.iter().position(|item| is_same(item, shell2)) {
                    holes.remove(pos);
                } else {
                    holes.push(shell2.clone());
                }
            }
        }
        if crate::debug_flags::record_phase() {
            eprintln!(
                "PHASE cs-pairs faces={} {:.3}s",
                faces_of(shell1).len(),
                t_loop.elapsed().as_secs_f64()
            );
        }
    }
    let mut nested = Vec::new();
    for item in &map {
        if contains_shape(&holes, &item.shell) || item.holes.is_empty() {
            continue;
        }
        for hole in &item.holes {
            if !contains_shape(&holes, hole) {
                continue;
            }
            if let Some(idx) = find_holes(&map, hole) {
                nested.extend(map[idx].holes.clone());
            }
        }
    }
    holes.retain(|hole| !contains_shape(&nested, hole));
    map.retain(|item| !contains_shape(&holes, &item.shell));
    let mut ordered = Vec::new();
    for shell in shells {
        if let Some(idx) = find_holes(&map, shell) {
            ordered.push(ShellHoles {
                shell: map[idx].shell.clone(),
                holes: map[idx].holes.clone(),
            });
        }
    }
    (ordered, status)
}

fn cached_state(status: &[(TopoShape, i32)], shell: &TopoShape) -> Option<FaceState> {
    status
        .iter()
        .find(|(item, _)| is_same(item, shell))
        .map(|(_, st)| state_of(*st))
}

/// Hole status (`cxx:383-386`): a bound `0` is `OUT`, unlike the outer shell.
fn hole_state(status: &[(TopoShape, i32)], shell: &TopoShape) -> Option<FaceState> {
    status
        .iter()
        .find(|(item, _)| is_same(item, shell))
        .map(|(_, st)| {
            if *st == 1 {
                FaceState::In
            } else {
                FaceState::Out
            }
        })
}

fn explorer_solids(shape: &TopoShape) -> Vec<TopoShape> {
    match shape.shape_type() {
        ShapeType::Solid => vec![shape.clone()],
        ShapeType::CompSolid | ShapeType::Compound => {
            let children = shape.tshape.read().expect("lock").children.clone();
            children.iter().flat_map(explorer_solids).collect()
        }
        _ => Vec::new(),
    }
}

/// `CreateSolids` (`cxx:306-456`). `None` is `isDone == false`.
pub fn create_solids(shape: &TopoShape) -> Option<Vec<TopoShape>> {
    let shells = {
        let mut out = Vec::new();
        fn walk(shape: &TopoShape, out: &mut Vec<TopoShape>) {
            if shape.shape_type() == ShapeType::Shell {
                out.push(shape.clone());
                return;
            }
            let children = shape.tshape.read().expect("lock").children.clone();
            for child in children {
                walk(&child, out);
            }
        }
        walk(shape, &mut out);
        out
    };
    let (roots, status) = collect_solids(&shells);
    if crate::debug_flags::record_phase() {
        eprintln!("PHASE cs-collect roots={}", roots.len());
    }
    let mut shell_solid: Vec<(TopoShape, TopoShape)> = Vec::new();
    let mut done = false;
    for root in &roots {
        let shell = &root.shell;
        // cxx:326 `BRep_Tool::IsClosed(aShell)` — open shells stay shells.
        if !BRepTool::is_closed(shell) || edges_of(shell).is_empty() {
            shell_solid.push((shell.clone(), shell.clone()));
            done = true;
            continue;
        }
        let infin = cached_state(&status, shell).unwrap_or_else(|| classify_infinite(shell));
        let mut body = shell.clone();
        if infin == FaceState::In {
            done = true;
            if !body.free() {
                body.set_free(true);
            }
            body.reverse();
        }
        if !body.free() {
            body.set_free(true);
        }
        let mut solid = TopoBuilder::new().make_solid(&[Shell(body)]);
        for hole in &root.holes {
            let hole_state = hole_state(&status, hole).unwrap_or_else(|| classify_infinite(hole));
            let mut piece = hole.clone();
            if hole_state == FaceState::Out {
                if !piece.free() {
                    piece.set_free(true);
                }
                piece.reverse();
                done = true;
            }
            if !piece.free() {
                piece.set_free(true);
            }
            TopoBuilder::new().add_shell(&mut solid, &Shell(piece));
        }
        shell_solid.push((shell.clone(), solid.0));
    }
    let mut face_shells: Vec<(TopoShape, Vec<TopoShape>)> = Vec::new();
    for shell in &shells {
        for face in faces_of(shell) {
            if let Some(slot) = face_shells
                .iter_mut()
                .find(|(key, _)| is_same(key, &face.0))
            {
                if !contains_shape(&slot.1, shell) {
                    slot.1.push(shell.clone());
                }
            } else {
                face_shells.push((face.0, vec![shell.clone()]));
            }
        }
    }
    if crate::debug_flags::record_phase() {
        eprintln!("PHASE cs-faceshells distinct={}", face_shells.len());
    }
    for (_, owners) in &face_shells {
        if owners.len() < 2 {            continue;
        }
        done = shape.shape_type() != ShapeType::CompSolid || done;
        let mut solids = Vec::new();
        for owner in owners {
            if let Some((_, value)) = shell_solid.iter().find(|(key, _)| is_same(key, owner)) {
                solids.extend(explorer_solids(value));
            }
        }
        if solids.len() > 1 {
            let builder = TopoBuilder::new();
            let typed: Vec<_> = solids
                .iter()
                .filter_map(|s| Solid::wrap(s.clone()))
                .collect();
            let comp = builder.make_compsolid(&typed).0;
            for owner in owners {
                if let Some(slot) = shell_solid.iter_mut().find(|(key, _)| is_same(key, owner)) {
                    slot.1 = comp.clone();
                }
            }
        }
    }
    let mut out = Vec::new();
    for (_, value) in &shell_solid {
        if !contains_shape(&out, value) {
            out.push(value.clone());
        }
    }
    done = out.len() > 1 || done;
    if done {
        Some(out)
    } else {
        None
    }
}

/// Wrap a shell-shaped CreateSolids piece as a solid (`cxx:587-593`, `:617-624`).
fn wrap_shell_as_solid(piece: &TopoShape, mark_open: bool) -> TopoShape {
    let body = piece.clone();
    if mark_open {
        body.set_closed(false);
    }
    if !body.free() {
        body.set_free(true);
    }
    TopoBuilder::new().make_solid(&[Shell(body)]).0
}

/// `ShapeFix_Solid::Perform` multi-shell arm (`cxx:577-640`).
/// Returns whether `CreateSolids` succeeded (`cxx:581`); on false `mySolid`
/// must stay unset.
pub fn replace_multi_shell(
    shape: &TopoShape,
    ctx: &mut SharedReShape,
    create_open_solid_mode: bool,
) -> bool {
    let Some(solids) = create_solids(shape) else {
        return false;
    };
    if solids.len() == 1 {
        let a_res_sol = &solids[0];
        let my_solid = if shape.shape_type() == ShapeType::Shell && create_open_solid_mode {
            wrap_shell_as_solid(a_res_sol, false)
        } else {
            a_res_sol.clone()
        };
        ctx.replace(shape, &my_solid);
        true
    } else if solids.len() > 1 {
        let mut compound = TopoShape::new(ShapeType::Compound);
        compound.set_free(true);
        let builder = TopoBuilder::new();
        for item in &solids {
            let piece = if shape.shape_type() == ShapeType::Shell && create_open_solid_mode {
                wrap_shell_as_solid(item, true)
            } else {
                item.clone()
            };
            builder.add(&mut compound, &piece);
        }
        ctx.replace(shape, &compound);
        true
    } else {
        false
    }
}
