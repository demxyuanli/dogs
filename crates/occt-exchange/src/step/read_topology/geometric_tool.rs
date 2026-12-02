//! `StepToTopoDS_GeometricTool` (`IsSeamCurve` / `IsLikeSeam` / `PCurve`) with `TranslateEdge::MakePCurve` and the `TranslateEdgeLoop` seam-pcurve ordering (`cxx:699-734`).
use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

// Diagnostic only (`DOGS_STEP_PCURVE_TIME`, implies `DOGS_STEP_FACE_TIME`): how
// the `associate_edge_pcurve` budget splits, so the per-edge cost recorded by
// `translate_face.rs` can be attributed instead of guessed.
pub(super) static PC_N: AtomicU64 = AtomicU64::new(0);
pub(super) static PC_T_LIES: AtomicU64 = AtomicU64::new(0);
pub(super) static PC_T_MAKE: AtomicU64 = AtomicU64::new(0);
pub(super) static PC_T_SEAM: AtomicU64 = AtomicU64::new(0);
pub(super) static PC_T_STORE: AtomicU64 = AtomicU64::new(0);

fn pc_time_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("DOGS_STEP_PCURVE_TIME").is_some())
}

pub(super) fn pc_add(counter: &AtomicU64, start: Option<std::time::Instant>) {
    if let Some(t) = start {
        counter.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
}

pub(super) fn pc_secs(c: &AtomicU64) -> f64 {
    c.load(Ordering::Relaxed) as f64 / 1e9
}

use crate::if_select::interface::Static;
use crate::step::step_to_topo_ds::make_pcurve_by_id_in;
use occt_geom::surface_kind::is_plane_type;

impl<'a> Resolver<'a> {
    /// `TranslateEdgeLoop.cxx:233` / `DESTEP_Parameters::ReadSurfaceCurveMode`.
    pub(super) fn read_surface_curve_mode(&self) -> i32 {
        Static::ival("read.surfacecurve.mode")
    }

    /// `StepToTopoDS_TranslateFace.cxx:479-491` — SolidWorks torus with a
    /// negative major radius is treated as a reversed `Face_Surface`.
    pub(in crate::step) fn step_surface_is_reversed(&self, surf_id: usize) -> bool {
        let Ok(rec) = self.record(surf_id) else {
            return false;
        };
        match rec.type_name.as_str() {
            "RECTANGULAR_TRIMMED_SURFACE" => rec
                .args
                .get(1)
                .and_then(|s| parse_ref(s))
                .map(|basis| self.step_surface_is_reversed(basis))
                .unwrap_or(false),
            "TOROIDAL_SURFACE" => rec
                .args
                .get(2)
                .and_then(|s| parse_f64(s).ok())
                .map(|maj| maj < 0.0)
                .unwrap_or(false),
            _ => false,
        }
    }

    /// True when `assoc_ref` is a `PCURVE` whose basis surface is `surf_ref`
    /// (`StepToTopoDS_GeometricTool.cxx:57-63` / `:94-97` / `:143-146`).
    pub(super) fn pcurve_lies_on(&self, assoc_ref: usize, surf_ref: usize) -> bool {
        matches!(self.resolve_pcurve(assoc_ref), Ok((basis, _)) if basis == surf_ref)
    }

    /// The raw STEP origin and direction ratios of a `PCURVE` whose underlying
    /// 2D curve is a `LINE` (`StepToTopoDS_GeometricTool.cxx:167-181`), as
    /// `(Pnt.X, Pnt.Y, Dir.X, Dir.Y)`. `None` for any other entity.
    pub(super) fn step_2d_line(&self, assoc_ref: usize) -> Option<(f64, f64, f64, f64)> {
        let rec = self.record(assoc_ref).ok()?;
        if rec.type_name != "PCURVE" {
            return None;
        }
        let dri = parse_ref(&rec.args[2])?;
        let dri_rec = self.record(dri).ok()?;
        if dri_rec.type_name != "DEFINITIONAL_REPRESENTATION" {
            return None;
        }
        let line_ref = *parse_ref_list(&dri_rec.args[1]).first()?;
        let line = self.record(line_ref).ok()?;
        if line.type_name != "LINE" {
            return None;
        }
        let pnt = self.record(parse_ref(&line.args[1])?).ok()?;
        let dir = self.record(parse_ref(&line.args[2])?).ok()?;
        if pnt.type_name != "CARTESIAN_POINT" || dir.type_name != "DIRECTION" {
            return None;
        }
        let p = parse_xy(&pnt.args[1]).ok()?;
        let d = parse_xy(&dir.args[1]).ok()?;
        Some((p.0, p.1, d.0, d.1))
    }

    /// `StepToTopoDS_GeometricTool::IsSeamCurve` (`cxx:78-121`). `nb_oe` is how
    /// many oriented edges of the loop reference the same step edge.
    pub(super) fn is_seam_curve(&self, curve_ref: usize, surf_ref: usize, nb_oe: usize) -> bool {
        if let Ok(rec) = self.record(curve_ref) {
            if rec.type_name == "SEAM_CURVE" {
                return true;
            }
        }
        let assoc = self
            .surface_curve_pcurves
            .borrow()
            .get(&curve_ref)
            .cloned()
            .unwrap_or_default();
        if assoc.len() != 2 {
            return false;
        }
        if !self.pcurve_lies_on(assoc[0], surf_ref) || !self.pcurve_lies_on(assoc[1], surf_ref) {
            return false;
        }
        // `cxx:104-116`: two oriented edges of the same wire share this edge.
        nb_oe == 2
    }

    /// `StepToTopoDS_GeometricTool::IsLikeSeam` (`cxx:133-218`): the two pcurves
    /// lie on the same surface but the edge is used once by the loop, and both
    /// are `LINE`s sharing an origin coordinate and a direction (CATIA BRep).
    pub(super) fn is_like_seam(&self, curve_ref: usize, surf_ref: usize, nb_oe: usize) -> bool {
        let assoc = self
            .surface_curve_pcurves
            .borrow()
            .get(&curve_ref)
            .cloned()
            .unwrap_or_default();
        if assoc.len() != 2 {
            return false;
        }
        if !self.pcurve_lies_on(assoc[0], surf_ref) || !self.pcurve_lies_on(assoc[1], surf_ref) {
            return false;
        }
        // `cxx:160-165`: the two oriented edges are not in the same wire.
        if nb_oe != 1 {
            return false;
        }
        let (Some(l1), Some(l2)) = (self.step_2d_line(assoc[0]), self.step_2d_line(assoc[1]))
        else {
            return false;
        };
        // `cxx:183-196`, `preci2d = Precision::PConfusion()`.
        let preci2d = occt_core::precision::PCONFUSION;
        let delta_x = (l1.0 - l2.0).abs();
        let delta_y = (l1.1 - l2.1).abs();
        let delta_dir_x = (l1.2 - l2.2).abs();
        let delta_dir_y = (l1.3 - l2.3).abs();
        if delta_x < preci2d || delta_y < preci2d {
            delta_dir_x < preci2d && delta_dir_y < preci2d
        } else {
            false
        }
    }

    /// `TranslateEdgeLoop.cxx:699-734`: order the two seam pcurves so the first
    /// entry is the FORWARD one. `ShapeAnalysis_Curve::SelectForwardSeam`, then
    /// flip when the cumulative edge/wire/face orientation is reversed.
    pub(super) fn order_seam_pcurves(
        &self,
        edge: &Edge,
        matched: &mut [Arc<dyn Curve2d>],
        face_ori: Orientation,
        wire_o: Orientation,
    ) {
        if matched.len() != 2 {
            return;
        }
        // WireO is FaceBound->Orientation (`cxx:272`), not the post-sameSense wire.
        let mut fwd =
            occt_topo::pcurve_full::select_forward_seam(matched[0].as_ref(), matched[1].as_ref());
        let dbg = std::env::var("PCSEAM").is_ok();
        let describe = |c: &Arc<dyn Curve2d>| {
            let (a, b) = (c.first_parameter(), c.last_parameter());
            let (a, b) = if a.is_finite() && b.is_finite() {
                (a, b)
            } else {
                (0.0, 1.0)
            };
            let p0 = c.d0(a);
            let p1 = c.d0(b);
            format!("({:.9},{:.9})->({:.9},{:.9})", p0.x(), p0.y(), p1.x(), p1.y())
        };
        if dbg {
            eprintln!(
                "PCSEAM raw fwd={fwd} c0={} c1={}",
                describe(&matched[0]),
                describe(&matched[1])
            );
        }
        if fwd != 0 {
            let edge_o = edge.0.orientation();
            let cumul = Orientation::compose(edge_o, wire_o);
            let cumul = Orientation::compose(cumul, face_ori);
            if dbg {
                eprintln!(
                    "PCSEAM ori edge={edge_o:?} wire={wire_o:?} face={face_ori:?} cumul={cumul:?}"
                );
            }
            if cumul != Orientation::Forward {
                fwd = 3 - fwd;
            }
            if fwd == 2 {
                matched.swap(0, 1);
            }
        }
    }

    /// Match a wire edge's SURFACE_CURVE pcurve to `surf_ref` and attach its 2D
    /// curve to the edge for `face_key`. Source:
    /// `StepToTopoDS_GeometricTool::PCurve` + `StepToTopoDS_TranslateEdge::MakePCurve`.
    ///
    /// `nb_oe` is the number of oriented edges of the current loop that
    /// reference this edge; it selects the seam arm
    /// (`TranslateEdgeLoop.cxx:611-667`, `:689-767`, `:779-796`).
    ///
    /// `geom_surf` is the face `Geom_Surface` (ConvSurf after RTS peel,
    /// `cxx:261-267` / `:576`). `ReadSurfaceCurveMode` arms (`cxx:233-234`,
    /// `:585-591`):
    /// - `3` (`3DUse_Preferred`): ignore file pcurves (`ComputePCurve(true)`).
    /// - `2` / `-2` (`2DUse_Preferred` / `2DUse_Forced`): take file pcurves
    ///   (cxx has no distinct short-circuit; falls through to SurfaceCurve).
    /// - else (`0`/`1`/`-3`): follow the SurfaceCurve / Pcurve code path.
    pub(in crate::step) fn associate_edge_pcurve(
        &self,
        edge: &Edge,
        surf_ref: usize,
        face_key: usize,
        face_ori: Orientation,
        wire_o: Orientation,
        nb_oe: usize,
        geom_surf: &Arc<dyn occt_geom::Surface>,
    ) -> Result<(), String> {
        let mode = self.read_surface_curve_mode();
        // `TranslateEdgeLoop.cxx:233-234` / `:585-591` ReadSurfaceCurveMode arms:
        // 2 / -2 take file pcurves; 3 ignores them (ComputePCurve).
        match mode {
            3 => return Ok(()),
            2 | -2 => {}
            _ => {}
        }
        // `cxx:605-608`: plane faces never keep file pcurves here.
        if is_plane_type(geom_surf.as_ref()) {
            return Ok(());
        }

        let key = Arc::as_ptr(&edge.0.tshape) as usize;
        let Some(&curve_ref) = self.edge_curve_ref.borrow().get(&key) else {
            return Ok(());
        };
        let Some(pcurves) = self.surface_curve_pcurves.borrow().get(&curve_ref).cloned() else {
            return Ok(());
        };
        let pto = pc_time_on();
        if pto {
            PC_N.fetch_add(1, Ordering::Relaxed);
        }
        // `cxx:261-267`: RectangularTrimmedSurface -> BasisSurface for MakePCurve.
        let conv_surf = geom_surf
            .rectangular_trimmed_basis()
            .unwrap_or_else(|| geom_surf.clone());

        // Each associated_geometry entry is a pcurve_or_surface: a PCURVE (with
        // a 2D curve) or a SURFACE (intersection curve). Only PCURVEs carry the
        // pcurve; a SURFACE entry fails to resolve and is skipped.
        let mut matched: Vec<Arc<dyn Curve2d>> = Vec::new();
        for pc in pcurves {
            let t_lies = if pto { Some(std::time::Instant::now()) } else { None };
            let lies = self.pcurve_lies_on(pc, surf_ref);
            pc_add(&PC_T_LIES, t_lies);
            if !lies {
                continue;
            }
            // `TranslateEdge::MakePCurve` (`cxx:576`) on ConvSurf.
            let t_make = if pto { Some(std::time::Instant::now()) } else { None };
            let made = make_pcurve_by_id_in(self, pc, &conv_surf);
            pc_add(&PC_T_MAKE, t_make);
            if let Some(c2d) = made {
                matched.push(c2d);
            }
        }
        let t_seam = if pto { Some(std::time::Instant::now()) } else { None };
        let is_seam = self.is_seam_curve(curve_ref, surf_ref, nb_oe);
        let is_like_seam = !is_seam && self.is_like_seam(curve_ref, surf_ref, nb_oe);
        pc_add(&PC_T_SEAM, t_seam);
        let stored: Vec<Arc<dyn Curve2d>> = if is_seam {
            // `cxx:736-767`: a seam edge carries two pcurves on the same face
            // (one per side of the seam, e.g. the cone's `u = 0` and `u = 2pi`),
            // stored forward-then-reversed so the wire assembly can hand each
            // traversal its own side.
            self.order_seam_pcurves(edge, &mut matched, face_ori, wire_o);
            matched
        } else if is_like_seam {
            // `cxx:748-767`: `else UpdateEdge(E, C2d2, Face, 0.)` - only the
            // forward pcurve is stored for CATIA-like seams.
            self.order_seam_pcurves(edge, &mut matched, face_ori, wire_o);
            matched.into_iter().take(1).collect()
        } else {
            // `cxx:645-667` walks every matching pcurve and keeps the last, then
            // `cxx:786-793` does `B.UpdateEdge(E, C2d, Face, 0.)` with it.
            matched.pop().into_iter().collect()
        };
        if !stored.is_empty() {
            let t_store = if pto { Some(std::time::Instant::now()) } else { None };
            GeometryRegistry::global().set_edge_pcurves(&edge.0, face_key, stored);
            pc_add(&PC_T_STORE, t_store);
        }
        Ok(())
    }

}
