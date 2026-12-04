//! `ShapeFix_Shell::Perform` / `FixFaceOrientation` / `GetShells` and the
//! single-shell arm of `ShapeFix_Solid::Perform` / `SolidFromShell`.
//!
//! `ShapeFix_Shell.cxx:101-173`, `:308-648`, `:656-1421`, `:1425-1653` and
//! `ShapeFix_Solid.cxx:520-570`, `:655-702`.

mod get_shells;
mod helpers;
mod multi_conn;

use std::collections::{HashMap, HashSet};

use crate::abs::ShapeType;
use crate::brep_class3d::SolidClassifier;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::fclass2d::FaceState;
use crate::shape::{Face, Shell, TopoShape};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_fix_face::ShapeFixFace;
use crate::shhealing::shape_fix_shape_modes::ShapeFixShellModes;
use crate::topo_tools::{
    explorer_shapes, is_same, map_shapes_and_ancestors, shape_map_key, ShapeMapKey,
};

use get_shells::get_shells;
use helpers::{
    composed_faces, shell_analysis_has_free_edges, shell_has_free_edge,
};
use multi_conn::{
    add_multi_conexity_faces, create_closed_shell, create_non_manifold_shells,
};

// Diagnostic only (DOGS_FIX_TIME): `ShapeFix_Shell::Perform` (`cxx:101-173`)
// splits into the per-face `myFixFace` loop (`cxx:112-129`), the
// `FixFaceOrientation` call (`cxx:139-143`) and the closed-flag rewrite
// (`cxx:145-163`). The shape-fix budget must be attributed before any branch is
// rewritten, so the three stages are counted separately.
mod sfs_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(super) static N: AtomicU64 = AtomicU64::new(0);
    pub(super) static FACES: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_FACELOOP: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_ORIENT: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_CLOSED: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_TOTAL: AtomicU64 = AtomicU64::new(0);

    pub(super) fn add(c: &AtomicU64, t: std::time::Instant) {
        c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }

    pub(super) fn dump() {
        if !crate::debug_flags::do_s_fix_time() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "DOGS_FIXS shells={} faces={} faceloop={:.2}s orient={:.2}s closed={:.2}s total={:.2}s",
            N.load(Ordering::Relaxed),
            FACES.load(Ordering::Relaxed),
            s(&T_FACELOOP),
            s(&T_ORIENT),
            s(&T_CLOSED),
            s(&T_TOTAL)
        );
    }
}

/// Print the `ShapeFix_Shell::Perform` stage totals.
pub fn dump_fix_shell_time() {
    sfs_time::dump();
}

/// Result branch of `ShapeFix_Shell::FixFaceOrientation`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellFaceOrientationStatus {
    Unchanged,
    Oriented,
    MultiConnected,
    Disconnected,
    Mobius,
}

/// `ShapeFix_Shell` (`ShapeFix_Shell.hxx` / `cxx:101-173` `Perform`).
pub struct ShapeFixShell {
    /// `myShell`.
    pub shell: Option<TopoShape>,
    /// `ShapeFix_Root::myContext`.
    pub context: SharedReShape,
    /// Mode fields (`ShapeFix_Shell.hxx:125-128`).
    pub modes: ShapeFixShellModes,
    /// `myFixFace`.
    pub fix_face: ShapeFixFace,
    /// Aggregated `ShapeExtend_DONE1` from the face loop / orientation.
    status: bool,
    /// `myNbShells` (`ShapeFix_Shell.cxx:74`, `:96`, `:1618-1630`).
    nb_shells: i32,
}

impl Default for ShapeFixShell {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixShell {
    /// `ShapeFix_Shell()` (`cxx:68-88`).
    pub fn new() -> Self {
        Self {
            shell: None,
            context: SharedReShape::new(),
            modes: ShapeFixShellModes::default(),
            fix_face: ShapeFixFace::default(),
            status: false,
            nb_shells: 0,
        }
    }

    /// `Init(shell)` / `Load` (`cxx:92-97`).
    pub fn init(&mut self, shell: &TopoShape) {
        self.shell = Some(shell.clone());
        self.status = false;
        self.nb_shells = 0;
    }

    /// `SetContext`.
    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.context = ctx;
    }

    /// `SetNonManifoldFlag` (`ShapeFix_Shell.cxx:1724-1726`).
    pub fn set_non_manifold_flag(&mut self, is_non_manifold: bool) {
        self.modes.non_manifold = is_non_manifold;
    }

    /// `NbShells()` (`cxx:1717-1720`).
    pub fn nb_shells(&self) -> i32 {
        self.nb_shells
    }

    /// `Perform` (`ShapeFix_Shell.cxx:101-173`): per-face `myFixFace` loop, then
    /// orientation and closed-flag write-back.
    pub fn perform(&mut self) -> bool {
        let mut status = false;
        let ft = crate::debug_flags::do_s_fix_time();
        let t_all = std::time::Instant::now();
        self.fix_face.set_context(self.context.clone());

        let mut d_faceloop = 0.0f64;
        if self.modes.need_fix_face() {
            let Some(shell) = self.shell.clone() else {
                return false;
            };
            // `TopoDS_Shape S = Context()->Apply(myShell);` then
            // `TopoDS_Iterator` over direct children (`cxx:112-129`).
            let applied = self.context.apply(&shell);
            let phase = crate::debug_flags::record_phase();
            let t_loop = std::time::Instant::now();
            let mut nb_face = 0usize;
            for child in shell_direct_faces(&applied) {
                let t0 = std::time::Instant::now();
                self.fix_face.init(&child);
                if self.fix_face.perform() {
                    status = true;
                }
                nb_face += 1;
                if phase {
                    let el = t0.elapsed().as_secs_f64();
                    if el > 0.05 {
                        eprintln!("PHASE fixface#{nb_face} {el:.3}s");
                    }
                    if nb_face % 200 == 0 {
                        eprintln!(
                            "PHASE fixface-progress n={nb_face} tot={:.1}s",
                            t_loop.elapsed().as_secs_f64()
                        );
                    }
                }
            }
            d_faceloop = t_loop.elapsed().as_secs_f64();
            if ft {
                sfs_time::FACES.fetch_add(nb_face as u64, std::sync::atomic::Ordering::Relaxed);
                sfs_time::T_FACELOOP
                    .fetch_add((d_faceloop * 1e9) as u64, std::sync::atomic::Ordering::Relaxed);
            }
        }

        let Some(shell) = self.shell.clone() else {
            return status;
        };
        let newsh = self.context.apply(&shell);
        let t_orient = std::time::Instant::now();
        if self.modes.need_fix_orientation() && newsh.shape_type() == ShapeType::Shell {
            // `FixFaceOrientation(TopoDS::Shell(newsh), true, myNonManifold)`
            // (`cxx:139-143`). `myNbShells` is written even when orientation
            // reports unchanged (`cxx:1614-1631` before the `done` return).
            let (changed, nb) = fix_face_orientation_with_context_nb(
                &newsh,
                &mut self.context,
                true,
                self.modes.non_manifold,
            );
            self.nb_shells = nb;
            let _ = changed;
        }
        if ft {
            sfs_time::add(&sfs_time::T_ORIENT, t_orient);
        }

        // `cxx:145-163`: closed shells that still expose free edges clear the flag.
        let t_closed = std::time::Instant::now();
        let a_newsh = self.context.apply(&newsh);
        if a_newsh.shape_type() == ShapeType::Shell {
            clear_shell_closed_if_analysis_free(&a_newsh);
        } else {
            for sh in explorer_shapes(&a_newsh, ShapeType::Shell) {
                clear_shell_closed_if_analysis_free(&sh);
            }
        }
        if ft {
            sfs_time::add(&sfs_time::T_CLOSED, t_closed);
            let n = sfs_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            sfs_time::add(&sfs_time::T_TOTAL, t_all);
            if n % 50 == 0 {
                sfs_time::dump();
            }
        }

        self.status = status;
        status
    }

    /// Whether the last [`Self::perform`] reported a face-level DONE.
    pub fn status(&self) -> bool {
        self.status
    }
}

/// Direct face children of a shell after `Context()->Apply` (`TopoDS_Iterator`).
fn shell_direct_faces(shape: &TopoShape) -> Vec<Face> {
    let stored = shape
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone();
    stored
        .into_iter()
        .filter(|c| c.shape_type() == ShapeType::Face)
        .filter_map(Face::wrap)
        .collect()
}

/// Detailed callable path for the `UnifyEdges` shell-orientation tail.
pub fn fix_shell_face_orientation_detailed(
    shell: TopoShape,
) -> (TopoShape, ShellFaceOrientationStatus) {
    fix_face_orientation(shell, true, false)
}

/// `ShapeFix_Shell::FixFaceOrientation` when it produces a replacement shape
/// (`cxx:1425-1653`). `is_account_multi_conex` defaults to `true` at the
/// `Perform` call site (`cxx:142`); `non_manifold` follows `myNonManifold`.
pub fn fix_shell_face_orientation(shell: TopoShape) -> TopoShape {
    fix_shell_face_orientation_detailed(shell).0
}

/// `ShapeFix_Shell::FixFaceOrientation` (`cxx:1425-1653`).
pub fn fix_face_orientation(
    shell: TopoShape,
    is_account_multi_conex: bool,
    non_manifold: bool,
) -> (TopoShape, ShellFaceOrientationStatus) {
    if shell.shape_type() != ShapeType::Shell {
        return (shell, ShellFaceOrientationStatus::Unchanged);
    }

    let mut done = false;
    let mut seq_shells: Vec<TopoShape> = Vec::new();
    let mut err_faces: Vec<TopoShape> = Vec::new();
    let mut lface: Vec<TopoShape> = Vec::new();
    let mut face_shells: HashMap<ShapeMapKey, TopoShape> = HashMap::new();

    // Dedup faces from shell iterator (`cxx:1439-1450`).
    let mut added: HashSet<ShapeMapKey> = HashSet::new();
    let mut nb_f = 0usize;
    for f in composed_faces(&shell) {
        nb_f += 1;
        let key = shape_map_key(&f);
        if added.insert(key) {
            lface.push(f);
        }
    }
    if lface.len() < nb_f {
        done = true;
    }

    // Edge -> ancestor faces (`cxx:1452-1473`).
    let edge_anc = map_shapes_and_ancestors(&shell, ShapeType::Edge, ShapeType::Face);
    let mut multi_edges: HashSet<ShapeMapKey> = HashSet::new();
    let mut is_free_boundaries = false;
    for (ek, faces) in &edge_anc {
        let face_count = faces.len();
        if !is_free_boundaries && face_count == 1 {
            // Recover an edge shape from any face occurrence for Degenerated.
            if let Some(edge) = find_edge_on_faces(&shell, ek.clone()) {
                if !BRepTool::is_degenerated(&crate::shape::Edge(edge)) {
                    is_free_boundaries = true;
                }
            }
        } else if is_account_multi_conex && face_count > 2 {
            multi_edges.insert(ek.clone());
        }
    }

    // Closed-flag write-back (`cxx:1474-1480`):
    // `IsClosed(myShell) ? isFreeBoundaries : !isFreeBoundaries`.
    if BRepTool::is_closed(&shell) == is_free_boundaries {
        shell.set_closed(!is_free_boundaries);
    }

    // Gets possible shells (`cxx:1481-1495`).
    let mut is_get_shells = true;
    while is_get_shells && !lface.is_empty() {
        let pass = get_shells(&lface, &multi_edges);
        if pass.done {
            done = true;
        }
        is_get_shells = !pass.shells.is_empty();
        if is_get_shells {
            seq_shells.extend(pass.shells);
        }
        for (k, v) in pass.face_shells {
            face_shells.insert(k, v);
        }
        err_faces.extend(pass.err_faces);
        lface = pass.remain_faces;
    }
    if !done {
        done = seq_shells.len() > 1;
    }

    let mut a_is_done = false;
    if !lface.is_empty() && !seq_shells.is_empty() {
        for jj in &lface {
            face_shells.remove(&shape_map_key(jj));
        }
        a_is_done = add_multi_conexity_faces(
            &mut lface,
            &multi_edges,
            &mut seq_shells,
            &face_shells,
            &edge_anc,
            &mut err_faces,
            non_manifold,
        );
    }

    let a_num_mult_shell = seq_shells.len();
    if !err_faces.is_empty() {
        // Mobius / error faces (`cxx:1522-1570`).
        let builder = TopoBuilder::new();
        let mut err_comp = builder.make_compound_of(&err_faces).0;
        let _ = &mut err_comp; // myErrFaces analogue not exposed.
        let mut comp_shells: Vec<TopoShape> = Vec::new();
        for s in &seq_shells {
            comp_shells.push(s.clone());
        }
        for ef in &err_faces {
            let mut one = helpers::empty_shell();
            helpers::add_face_to_shell(&mut one, ef);
            comp_shells.push(one);
        }
        let shape = builder.make_compound_of(&comp_shells).0;
        return (shape, ShellFaceOrientationStatus::Mobius);
    }

    if a_num_mult_shell > 1 {
        let mut open_shells: Vec<TopoShape> = Vec::new();
        let mut i1 = 0usize;
        while i1 < seq_shells.len() {
            if !BRepTool::is_closed(&seq_shells[i1]) {
                open_shells.push(seq_shells.remove(i1));
            } else {
                i1 += 1;
            }
        }
        if open_shells.len() > 1 {
            create_closed_shell(&mut open_shells, &multi_edges);
        }
        seq_shells.extend(open_shells);
    }

    // Lone remain faces become one-face shells (`cxx:1594-1605`).
    if !lface.is_empty() {
        for f in &lface {
            let mut one = helpers::empty_shell();
            helpers::add_face_to_shell(&mut one, f);
            seq_shells.push(one);
        }
    }

    if non_manifold && seq_shells.len() > 1 {
        create_non_manifold_shells(&mut seq_shells, &multi_edges);
    }

    if !done {
        done = seq_shells.len() > 1 || a_is_done;
    }

    let status = if !done {
        ShellFaceOrientationStatus::Unchanged
    } else if !multi_edges.is_empty() && seq_shells.len() > 1 {
        ShellFaceOrientationStatus::MultiConnected
    } else if seq_shells.len() > 1 {
        ShellFaceOrientationStatus::Disconnected
    } else {
        ShellFaceOrientationStatus::Oriented
    };

    if seq_shells.len() == 1 {
        let my_shell = seq_shells.remove(0);
        if done {
            (my_shell, status)
        } else {
            (shell, ShellFaceOrientationStatus::Unchanged)
        }
    } else if seq_shells.is_empty() {
        (shell, ShellFaceOrientationStatus::Unchanged)
    } else {
        let shape = TopoBuilder::new().make_compound_of(&seq_shells).0;
        if done {
            (shape, status)
        } else {
            (shell, ShellFaceOrientationStatus::Unchanged)
        }
    }
}

/// `FixFaceOrientation` with `Context()->Replace` (`cxx:1632-1638`).
pub fn fix_face_orientation_with_context(
    shell: &TopoShape,
    ctx: &mut SharedReShape,
    is_account_multi_conex: bool,
    non_manifold: bool,
) -> bool {
    fix_face_orientation_with_context_nb(shell, ctx, is_account_multi_conex, non_manifold).0
}

/// Same as [`fix_face_orientation_with_context`], also returning the
/// `myNbShells` count `FixFaceOrientation` would have written
/// (`cxx:1614-1631`).
pub fn fix_face_orientation_with_context_nb(
    shell: &TopoShape,
    ctx: &mut SharedReShape,
    is_account_multi_conex: bool,
    non_manifold: bool,
) -> (bool, i32) {
    let (shape, status) =
        fix_face_orientation(shell.clone(), is_account_multi_conex, non_manifold);
    let nb = match shape.shape_type() {
        ShapeType::Shell => 1,
        _ => explorer_shapes(&shape, ShapeType::Shell).len().max(1) as i32,
    };
    if status == ShellFaceOrientationStatus::Unchanged {
        return (false, nb);
    }
    if !is_same(&shape, shell) {
        ctx.replace(shell, &shape);
    }
    (true, nb)
}

/// `ShapeFix_Shell::FixFaceOrientation` closed-flag update
/// (`ShapeFix_Shell.cxx:1474-1479`): `Closed` becomes the opposite of
/// "a non-degenerate edge meets exactly one face".
pub fn align_shell_closed_to_free_bounds(shell: &TopoShape) {
    if shell.shape_type() != ShapeType::Shell {
        return;
    }
    let closed = !shell_has_free_edge(shell);
    if shell.is_closed() != closed {
        shell.set_closed(closed);
    }
}

/// `ShapeFix_Shell::Perform` after orientation (`ShapeFix_Shell.cxx:145-163`).
pub fn clear_shell_closed_if_analysis_free(shell: &TopoShape) {
    if shell.shape_type() != ShapeType::Shell {
        return;
    }
    if shell.is_closed() && shell_analysis_has_free_edges(shell) {
        shell.set_closed(false);
    }
}

/// True when `ShapeAnalysis_FreeBounds` would report an open shell for the
/// single-shell arm (`ShapeFix_Solid.cxx:528-541`).
pub fn shell_open_by_free_edge(shell: &TopoShape) -> bool {
    shell_analysis_has_free_edges(shell)
}

/// Outcome of the single-shell arm / `SolidFromShell`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolidFromOneShellResult {
    /// Orientation already correct; no reshape.
    Unchanged,
    /// Infinite-point was IN; shell reversed (`ShapeExtend_DONE2`).
    OrientationFixed,
    /// Open shell replaced the solid (`ShapeExtend_DONE3`).
    OpenShellReplaced,
}

/// Single-shell arm of `ShapeFix_Solid::Perform` (`ShapeFix_Solid.cxx:520-570`)
/// followed by `SolidFromShell` (`:655-702`).
pub fn fix_solid_from_one_shell(
    solid: &TopoShape,
    shell: &TopoShape,
    ctx: &mut SharedReShape,
    create_open_solid_mode: bool,
) -> SolidFromOneShellResult {
    let is_closed = !shell_open_by_free_edge(shell);
    shell.set_closed(is_closed);
    if !is_closed && !create_open_solid_mode {
        ctx.replace(solid, shell);
        return SolidFromOneShellResult::OpenShellReplaced;
    }
    let sh = shell.clone();
    if !sh.free() {
        sh.set_free(true);
    }
    let builder = TopoBuilder::new();
    let trial = builder.make_solid(&[Shell(sh)]);
    let mut sc = SolidClassifier::new();
    sc.load(trial.0);
    sc.perform_infinite_point(occt_core::precision::CONFUSION);
    if sc.state() != FaceState::In {
        return SolidFromOneShellResult::Unchanged;
    }
    let mut rev = shell.clone();
    if !rev.free() {
        rev.set_free(true);
    }
    rev.reverse();
    let soli2 = builder.make_solid(&[Shell(rev)]);
    ctx.replace(solid, &soli2.0);
    SolidFromOneShellResult::OrientationFixed
}

fn find_edge_on_faces(shell: &TopoShape, key: ShapeMapKey) -> Option<TopoShape> {
    for e in crate::topo_tools::explorer_shapes(shell, ShapeType::Edge) {
        if shape_map_key(&e) == key {
            return Some(e);
        }
    }
    None
}
