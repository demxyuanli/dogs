//! `StepToTopoDS_TranslateFace`: `ADVANCED_FACE` resolution - surface, bounds, natural bound, vertex-loop detection. Source: `StepToTopoDS_TranslateFace.cxx`.
use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

// Diagnostic only (`DOGS_STEP_FACE_TIME`): per-phase totals for `ADVANCED_FACE`
// translation, so a slow representation can be attributed to surface, bound
// loop, pcurve or check work instead of guessed. Off by default; the counters
// cost one relaxed add each when enabled and nothing when disabled.
static FACE_N: AtomicU64 = AtomicU64::new(0);
static FACE_T_SURF: AtomicU64 = AtomicU64::new(0);
static FACE_T_BOUNDS: AtomicU64 = AtomicU64::new(0);
static FACE_T_MAKE: AtomicU64 = AtomicU64::new(0);
static FACE_T_PCURVE: AtomicU64 = AtomicU64::new(0);
static FACE_T_PROJAUX: AtomicU64 = AtomicU64::new(0);
static FACE_T_CHECK: AtomicU64 = AtomicU64::new(0);

fn face_time_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var_os("DOGS_STEP_FACE_TIME").is_some()
            || std::env::var_os("RECORD_PHASE").is_some()
    })
}

fn add(counter: &AtomicU64, start: Option<std::time::Instant>) {
    if let Some(t) = start {
        counter.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
}

pub(in crate::step) fn dump_face_time() {
    if !face_time_on() {
        return;
    }
    let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
    eprintln!(
        "STEP_FACE_TIME faces={} surf={:.3}s bounds={:.3}s make_face={:.3}s pcurve={:.3}s projaux={:.3}s check={:.3}s",
        FACE_N.load(Ordering::Relaxed),
        secs(&FACE_T_SURF),
        secs(&FACE_T_BOUNDS),
        secs(&FACE_T_MAKE),
        secs(&FACE_T_PCURVE),
        secs(&FACE_T_PROJAUX),
        secs(&FACE_T_CHECK)
    );
    let g = super::geometric_tool::pc_secs;
    eprintln!(
        "STEP_PCURVE_TIME edges={} lies_on={:.3}s make_pcurve={:.3}s seam={:.3}s store={:.3}s",
        super::geometric_tool::PC_N.load(Ordering::Relaxed),
        g(&super::geometric_tool::PC_T_LIES),
        g(&super::geometric_tool::PC_T_MAKE),
        g(&super::geometric_tool::PC_T_SEAM),
        g(&super::geometric_tool::PC_T_STORE)
    );
}

/// Face counters sampled before a shell is resolved, so the shell line can
/// report that solid's own translate_face split instead of the file total.
#[derive(Clone, Copy, Default)]
pub(in crate::step) struct FaceTimeSnapshot {
    n: u64,
    surf: u64,
    bounds: u64,
    make: u64,
    pcurve: u64,
    projaux: u64,
    check: u64,
}

pub(in crate::step) fn face_time_snapshot() -> FaceTimeSnapshot {
    FaceTimeSnapshot {
        n: FACE_N.load(Ordering::Relaxed),
        surf: FACE_T_SURF.load(Ordering::Relaxed),
        bounds: FACE_T_BOUNDS.load(Ordering::Relaxed),
        make: FACE_T_MAKE.load(Ordering::Relaxed),
        pcurve: FACE_T_PCURVE.load(Ordering::Relaxed),
        projaux: FACE_T_PROJAUX.load(Ordering::Relaxed),
        check: FACE_T_CHECK.load(Ordering::Relaxed),
    }
}

/// (faces, [surf, bounds, make_face, pcurve, projaux, check]) since the
/// snapshot.
pub(in crate::step) fn face_time_since(s: &FaceTimeSnapshot) -> (u64, [f64; 6]) {
    let d = |now: u64, then: u64| now.saturating_sub(then) as f64 / 1e9;
    (
        FACE_N.load(Ordering::Relaxed).saturating_sub(s.n),
        [
            d(FACE_T_SURF.load(Ordering::Relaxed), s.surf),
            d(FACE_T_BOUNDS.load(Ordering::Relaxed), s.bounds),
            d(FACE_T_MAKE.load(Ordering::Relaxed), s.make),
            d(FACE_T_PCURVE.load(Ordering::Relaxed), s.pcurve),
            d(FACE_T_PROJAUX.load(Ordering::Relaxed), s.projaux),
            d(FACE_T_CHECK.load(Ordering::Relaxed), s.check),
        ],
    )
}

impl<'a> Resolver<'a> {
    pub(in crate::step) fn resolve_face(&self, rec: &'a Record) -> Result<TopoShape, String> {
        // Two argument layouts occur in the wild:
        //  * STEP-214 (ISO standard, written by OCCT/FreeCAD and by this port's
        //    writer since the cylinder-validation fix): surface is the third
        //    argument — `ADVANCED_FACE(name, bounds, surface, same_sense)`.
        //  * legacy files from this port's earlier writer: surface is the
        //    second argument — `ADVANCED_FACE('', #surface, (bounds), .T.)`.
        // Detect by checking which argument holds a surface reference.
        let surf_ref = if let Some(r) = parse_ref(&rec.args[2]) {
            r
        } else {
            parse_ref(&rec.args[1]).ok_or("ADVANCED_FACE: bad surface ref")?
        };
        let fto = face_time_on();
        if fto {
            FACE_N.fetch_add(1, Ordering::Relaxed);
        }
        let t_surf = if fto { Some(std::time::Instant::now()) } else { None };
        let surface = self.resolve_surface(surf_ref)?;
        // StepToTopoDS_TranslateFace.cxx:557-567: a B-spline surface STEP face
        // is forced periodic when geometrically closed (ShapeCustom_Surface::
        // ConvertToPeriodic). Without it a pcurve running once around the closed
        // direction leaves the parameter window and is extrapolated.
        let is_bspline_surface_entity = self
            .record(surf_ref)
            .map(|r| {
                r.type_name == "B_SPLINE_SURFACE" || r.type_name == "B_SPLINE_SURFACE_WITH_KNOTS"
            })
            .unwrap_or(false);
        let surface = if is_bspline_surface_entity {
            occt_topo::shape_custom_surface::convert_to_periodic(&surface, self.precision())
                .unwrap_or(surface)
        } else {
            surface
        };
        add(&FACE_T_SURF, t_surf);
        // Bounds are the other of the two leading arguments.
        let bounds = if rec.args.get(2).map(|s| s.starts_with('(')).unwrap_or(false) {
            parse_ref_list(&rec.args[2])
        } else {
            parse_ref_list(&rec.args[1])
        };
        // `StepToTopoDS_TranslateFace.cxx:572-573` / `716-752`.
        let same_sense = parse_logical(rec.args.last().map(String::as_str), true);
        let same_sense_val = if self.step_surface_is_reversed(surf_ref) {
            !same_sense
        } else {
            same_sense
        };
        // `StepToTopoDS_TranslateFace.cxx:608-634` — a lone VertexLoop on a
        // sphere / BSpline / revolution is the whole closed surface; add
        // `BRepLib_MakeFace` natural bounds and skip the vertex loop itself.
        // `cxx:629` passes `Precision()`, the translator's `myPrecision`
        // (`STEPControl_ActorRead.cxx:2370-2384`) = file uncertainty x
        // `LengthFactor` (`step_precision`), not `Precision::Confusion()`.
        if bounds.len() == 1
            && self.bound_loop_is_vertex_loop(bounds[0])
            && (surface.gp_sphere().is_some()
                || surface.is_bspline_surface()
                || surface.is_surface_of_revolution())
        {
            let t_early = if fto { Some(std::time::Instant::now()) } else { None };
            let mut face =
                occt_topo::brep_lib_make_face::make_face_from_surface(surface, self.precision());
            face.0.set_orientation(if same_sense {
                Orientation::Forward
            } else {
                Orientation::Reversed
            });
            add(&FACE_T_MAKE, t_early);
            return Ok(face.0);
        }
        let mut wires = Vec::with_capacity(bounds.len());
        let t_bounds = if fto { Some(std::time::Instant::now()) } else { None };
        // `TranslateEdgeLoop.cxx:272`: `ForwardWire = FaceBound->Orientation()`
        // for SelectForwardSeam Compose — captured before sameSense reverse.
        let mut wire_bound_oris = Vec::with_capacity(bounds.len());
        // Provisional face for `TranslatePolyLoop` (`cxx:580` MakeFace then
        // `:669` orientation before Init).
        let mut poly_face = self
            .b
            .make_face_with_tolerance(surface.clone(), &[], occt_core::precision::CONFUSION);
        poly_face.0.set_orientation(if same_sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        for &b in &bounds {
            if let Some(loop_id) = self.bound_loop_poly_loop_id(b) {
                // `cxx:666-682`: PolyLoop arm — face orientation from SameSense
                // already on `poly_face`; wire orientation is FaceBound only.
                let loop_rec = self.record(loop_id)?;
                let mut s = self.resolve_poly_loop(loop_id, loop_rec, &surface, &poly_face)?;
                if !s.is_wire() {
                    return Err(format!("#{loop_id}: PolyLoop did not map to wire"));
                }
                let bound_ori = self.face_bound_orientation(b);
                if !bound_ori {
                    s.set_orientation(Orientation::Reversed);
                } else {
                    s.set_orientation(Orientation::Forward);
                }
                wire_bound_oris.push(s.orientation());
                // PolyLoop wire is NOT flipped again by sameSense (`cxx:681`).
                wires.push(Wire(s));
                continue;
            }
            // `StepToTopoDS_TranslateFace.cxx:608-662` VertexLoop arm (lone
            // sphere/BSpline/revolution natural-bound case already returned).
            if self.bound_loop_is_vertex_loop(b) {
                // `cxx:637-639`: torus — skip the vertex loop.
                if surface.gp_torus().is_some() {
                    continue;
                }
                // `cxx:644-647`: plane — ignore with warning (BUC60809).
                if occt_geom::surface_kind::is_plane_type(surface.as_ref()) {
                    self.warn("VertexLoop on plane is ignored".into());
                    continue;
                }
                // `cxx:650-660`: TranslateVertexLoop; Add on success, warn else.
                match self.resolve_shape(b) {
                    Ok(mut s) if s.is_wire() => {
                        wire_bound_oris.push(s.orientation());
                        // EdgeLoop/FaceBound sameSense reverse (`cxx:714-723`).
                        if !same_sense_val {
                            s.reverse();
                        }
                        wires.push(Wire(s));
                    }
                    Ok(_) | Err(_) => {
                        self.warn(" a VertexLoop not mapped to TopoDS".into());
                    }
                }
                continue;
            }
            // `cxx:692-742`: EdgeLoop arm — fail is AddFail + continue so the
            // face stays live for FixPeriodicDegenerated / FixMissingSeam
            // (sphere poles / cone apex after null-geometry edges were skipped).
            match self.resolve_shape(b) {
                Ok(mut s) if s.is_wire() => {
                    wire_bound_oris.push(s.orientation());
                    // Bound orientation is already on the wire from
                    // `resolve_outer_bound`. A reversed `Face_Surface` (or
                    // negative-major torus) flips it again so the stored wire
                    // matches CAS.CADE (`cxx:714-723`).
                    if !same_sense_val {
                        s.reverse();
                    }
                    wires.push(Wire(s));
                }
                Ok(_) | Err(_) => {
                    // `cxx:733`: AddFail; `cxx:741`: continue.
                    self.warn("FAIL: EdgeLoop not mapped to TopoDS".into());
                    // `cxx:737-740`: OuterBound missing is still only a warning.
                    if self.bound_is_face_outer_bound(b) {
                        self.warn("No Outer Bound : Face not done".into());
                    }
                    continue;
                }
            }
        }
        // Kept for `TranslateEdgeLoop` MakePCurve / mode arms (`cxx:261-267`,
        // `:576`) after `make_face` takes ownership of `surface`.
        let geom_surf = surface.clone();
        add(&FACE_T_BOUNDS, t_bounds);
        let t_make = if fto { Some(std::time::Instant::now()) } else { None };
        let mut face = self.b.make_face(surface, &wires);
        face.0.set_orientation(if same_sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        let face_key = GeometryRegistry::shape_key(&face.0);
        add(&FACE_T_MAKE, t_make);
        // `TranslateEdgeLoop.cxx:233` / `:588-591`: mode 3 forces ComputePCurve
        // and skips file pcurves + EdgeProjAux (`cxx:844`).
        let modepcurve = self.read_surface_curve_mode();
        let compute_pcurve = modepcurve == 3;
        // `TranslateEdgeLoop.cxx:875` -> `CheckPCurves` only. `ShapeFix_Face::Perform`
        // (first wire round / FixPeriodicDegenerated / FixMissingSeam / second
        // round) runs once from `ShapeFix_Shell` / `ShapeFix_Solid` under
        // `FromSTEP.exec.op = FixShape` (`ShapeFix_Shell.cxx:112-129`,
        // `ShapeFix_Solid.cxx:483-500`). Doing the same Perform here *and* in
        // the shell pass double-applied FixDegenerated/FixLacking and left
        // TDB BREP->STEP->read at E+1; a single Perform path is E+0.
        let mut wire_modes =
            occt_topo::shhealing::WireFixModes::from_parameters(&self.heal_parameters());
        wire_modes.topo_mode = true;
        let first_round = wire_modes.first_wire_round();
        let face_ori = face.0.orientation();
        for (w, &wire_o) in wires.iter_mut().zip(wire_bound_oris.iter()) {
            // EdgeO is ORIENTED_EDGE storage (`cxx:700`), not wire-composed.
            // Iterate EDGE_LOOP order so last seam UpdateEdge matches cxx.
            let loop_edges = edges_stored_on_wire(w);
            // `StepToTopoDS_GeometricTool.cxx:104-116`: the seam test counts how
            // many oriented edges of the loop reference the same step edge.
            let loop_refs: Vec<usize> = loop_edges
                .iter()
                .map(|x| {
                    self.edge_curve_ref
                        .borrow()
                        .get(&(Arc::as_ptr(&x.0.tshape) as usize))
                        .copied()
                        .unwrap_or(0)
                })
                .collect();
            for e in &loop_edges {
                let key = Arc::as_ptr(&e.0.tshape) as usize;
                let curve_ref = self.edge_curve_ref.borrow().get(&key).copied().unwrap_or(0);
                let nb_oe = loop_refs.iter().filter(|&&r| r == curve_ref).count();
                let t_pc = if fto { Some(std::time::Instant::now()) } else { None };
                self.associate_edge_pcurve(
                    e,
                    surf_ref,
                    face_key,
                    face_ori,
                    wire_o,
                    nb_oe,
                    &geom_surf,
                )?;
                add(&FACE_T_PCURVE, t_pc);
            }
            // `TranslateEdgeLoop.cxx:844-868` EdgeProjAux before CheckPCurves.
            // `TranslateEdgeLoop.cxx:236` `preci = Precision()`.
            let preci = self.precision();
            // Mode 3 sets `ComputePCurve(true)` (`cxx:588-591`), so EdgeProjAux
            // is skipped.
            if !compute_pcurve {
                let t_pa = if fto { Some(std::time::Instant::now()) } else { None };
                occt_topo::shhealing::project_wire_pcurve_ranges(w, &face, preci);
                add(&FACE_T_PROJAUX, t_pa);
            }
            // `StepToTopoDS_TranslateEdgeLoop.cxx:875` -> `CheckPCurves`
            // (`cxx:114-186`) only — not `ShapeFix_Wire::Perform`.
            let t_chk = if fto { Some(std::time::Instant::now()) } else { None };
            occt_topo::shhealing::check_pcurves_and_shift(w, &face, preci, &first_round);
            add(&FACE_T_CHECK, t_chk);
        }
        Ok(face.0)
    }

    /// True when `bound_id` is a `FACE_BOUND` / `FACE_OUTER_BOUND` whose loop
    /// is a `VERTEX_LOOP` (`StepToTopoDS_TranslateFace.cxx:608`).
    pub(super) fn bound_loop_is_vertex_loop(&self, bound_id: usize) -> bool {
        let Ok(rec) = self.record(bound_id) else {
            return false;
        };
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => parse_ref(&rec.args[1])
                .and_then(|id| self.record(id).ok())
                .map(|r| r.type_name == "VERTEX_LOOP")
                .unwrap_or(false),
            "VERTEX_LOOP" => true,
            _ => false,
        }
    }

    /// `FACE_BOUND` / `FACE_OUTER_BOUND` whose loop is a `POLY_LOOP`, returning
    /// the loop entity id (`StepToTopoDS_TranslateFace.cxx:666`).
    pub(super) fn bound_loop_poly_loop_id(&self, bound_id: usize) -> Option<usize> {
        let rec = self.record(bound_id).ok()?;
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => {
                let loop_id = parse_ref(&rec.args[1])?;
                let loop_rec = self.record(loop_id).ok()?;
                if loop_rec.type_name == "POLY_LOOP" {
                    Some(loop_id)
                } else {
                    None
                }
            }
            "POLY_LOOP" => Some(bound_id),
            _ => None,
        }
    }

    /// `StepShape_FaceBound::Orientation` (`cxx:681`).
    pub(super) fn face_bound_orientation(&self, bound_id: usize) -> bool {
        let Ok(rec) = self.record(bound_id) else {
            return true;
        };
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => {
                parse_logical(rec.args.get(2).map(String::as_str), true)
            }
            _ => true,
        }
    }

    /// `aFaceBound->IsKind(STANDARD_TYPE(StepShape_FaceOuterBound))` (`cxx:737`).
    fn bound_is_face_outer_bound(&self, bound_id: usize) -> bool {
        self.record(bound_id)
            .map(|r| r.type_name == "FACE_OUTER_BOUND")
            .unwrap_or(false)
    }
}
