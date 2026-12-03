use super::super::prelude::*;
use super::super::*;

use super::bspline_convert::{bounded_bspline_of_curve, bounded_bspline_surface, curve_to_bspline};
use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::{
    write_unit_length_mm, StepDataFactors, StepWriteParams,
};
use crate::step::geom_to_step::{
    length_scale, prepare_pcurve_for_step, radian_to_degree, rectangular_trimmed_uv_scale,
    MakeCurve2d,
};
use occt_topo::boptools_2d::curve_on_surface_oriented;
use occt_topo::brep_class3d::outer_shell;
use occt_topo::iterator::cumulated_children;
use occt_topo::topo_tools::{explorer_shapes, is_same, shape_map_key, ShapeMapKey};

use super::surface_params::children_of_type;

/// Length unit entity for `WriteUnit` (`UnitContext.cxx:81-151`).
fn emit_length_unit(w: &mut StepWriter, write_unit: i32) -> usize {
    match write_unit {
        6 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.))".into()),
        7 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.METRE.))".into()),
        9 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MICRO.,.METRE.))".into()),
        10 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.))".into()),
        1 | 4 | 5 | 8 | 11 => {
            let (name, scale) = match write_unit {
                1 => ("INCH", 25.4),
                4 => ("FOOT", 304.8),
                5 => ("MILE", 1_609_344.0),
                8 => ("MIL", 0.0254),
                _ => ("MICROINCH", 0.0000254),
            };
            let si_base =
                w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into());
            let dim = w.emit("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)".into());
            let measure = w.emit(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({scale}),#{si_base})"
            ));
            w.emit(format!(
                "(CONVERSION_BASED_UNIT('{name}',#{dim},#{measure}) LENGTH_UNIT() NAMED_UNIT(#{dim}))"
            ))
        }
        // 2 = MM (default)
        _ => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into()),
    }
}

/// Internal writer state: the entity writer plus identity maps so shared
/// vertices/edges/curves are emitted exactly once.
pub(crate) struct WriteCtx {
    pub(crate) w: StepWriter,
    pub(crate) vertex_ids: HashMap<usize, usize>,
    pub(crate) edge_ids: HashMap<usize, usize>,
    pub(crate) curve_ids: HashMap<usize, usize>,
    /// Emitted topological item for XCAF subshape presentation styles.
    pub(crate) shape_item_ids: HashMap<ShapeMapKey, usize>,
    /// Edge TShape key -> `SURFACE_CURVE` / `SEAM_CURVE` entity id (pcurve wrap).
    pub(crate) surf_curve_ids: HashMap<usize, usize>,
    /// `SURFACE_CURVE` id -> 3d curve id + seam flag + filled PCURVE slots.
    pub(crate) surf_curve_state: HashMap<usize, SurfCurveState>,
    /// `APPLICATION_CONTEXT` id (`STEPConstruct_ContextTool::AddAPD`).
    pub(crate) app_ctx: usize,
    /// 3D `GEOMETRIC_REPRESENTATION_CONTEXT` id, emitted lazily once the
    /// written shape's tolerance is known (`ActorWrite.cxx:1110` / `:1882`).
    pub(crate) geom_ctx: Option<usize>,
    /// Length / angle / solid-angle unit entity ids for the 3D context.
    pub(crate) len_unit: usize,
    pub(crate) ang_unit: usize,
    pub(crate) sol_unit: usize,
    /// `UsedTolerance(aStepModel, mytoler, theShape)` (`ActorWrite.cxx:664-691`).
    pub(crate) write_tol: Option<f64>,
    /// Internal write parameters (unit + precision mode for `UsedTolerance`).
    pub(crate) params: StepWriteParams,
    pub(crate) prod_ctx: usize,
    pub(crate) def_ctx: usize,
    /// `AddAPD` is once per model (`ContextTool.cxx`); gate duplicate emits.
    pub(crate) apd_emitted: bool,
    /// When true, non-analytic curves/surfaces are written as B-splines
    /// (sampled + fitted) instead of the tangent-line / plane fallbacks.
    pub(crate) splines: bool,
    /// `write.step.scaling.trsf` / `TransferSubShape` (`ActorWrite.cxx`): when
    /// false, scaled placements stay on the IDT axis-pair arm.
    pub(crate) write_scaling_trsf: bool,
    /// `write.surfacecurve.mode` / `TopoDSToStep_Tool::PCurveMode` (default On=1).
    pub(crate) pcurve_mode: i32,
    /// Face being written (`MakeStepFace` sets CurrentFace before wires/edges).
    pub(crate) current_face: Option<Face>,
    /// `STEPConstruct_Assembly::MakeRelationship` NAUO id counter
    /// (`STEPConstruct_Assembly.cxx:96-97`: `static int id = 0; ...
    /// new TCollection_HAsciiString(++id)`).
    ///
    /// OCCT keeps this in a function-local `static`, so the numbering runs on
    /// across every assembly written by one process. The stated requirement in
    /// that code ("TR10: writing unique names for NAUOs") is uniqueness inside
    /// the file, and each file has its own entity space, so the port scopes the
    /// counter to the writer: a second write in the same process does not
    /// inherit ids, which keeps the output reproducible.
    pub(crate) nauo_id: usize,
}

/// Mutable `SURFACE_CURVE` / `SEAM_CURVE` OwnParams filled by `MakeStepFace`.
pub(crate) struct SurfCurveState {
    pub(crate) curve3d: usize,
    pub(crate) is_seam: bool,
    pub(crate) assoc: Vec<usize>,
}

impl WriteCtx {
    /// Scaffolding mirrors `STEPControl_ActorWrite` / `STEPConstruct_Part` /
    /// `ContextTool::AddAPD` (AP214): application string, product contexts,
    /// and a unit-bearing geom representation context complex.
    pub(crate) fn new() -> Self {
        let params = StepWriteParams::from_statics();
        Self::with_params(&params)
    }

    /// `STEPConstruct_UnitContext::Init` scaffolding (`cxx:61-191`).
    pub(crate) fn with_params(params: &StepWriteParams) -> Self {
        let mut w = StepWriter::new();
        // `STEPConstruct_ContextTool.cxx` AP214 application name (schema 4).
        let app_ctx = w.emit(
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')".into(),
        );
        let prod_ctx = w.emit(format!("PRODUCT_CONTEXT('',#{app_ctx},'mechanical')"));
        // `STEPConstruct_Part.cxx`: PDC frame_of_reference is the PRODUCT_CONTEXT.
        let def_ctx = w.emit(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{prod_ctx},'design')"
        ));
        let len_unit = emit_length_unit(&mut w, params.write_unit);
        let ang_unit = w.emit(
            "(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))".into(),
        );
        let sol_unit = w.emit(
            "(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())".into(),
        );
        Self {
            w,
            vertex_ids: HashMap::new(),
            edge_ids: HashMap::new(),
            curve_ids: HashMap::new(),
            shape_item_ids: HashMap::new(),
            surf_curve_ids: HashMap::new(),
            surf_curve_state: HashMap::new(),
            app_ctx,
            geom_ctx: None,
            len_unit,
            ang_unit,
            sol_unit,
            write_tol: None,
            params: params.clone(),
            prod_ctx,
            def_ctx,
            apd_emitted: false,
            splines: false,
            write_scaling_trsf: params.write_scaling_trsf,
            pcurve_mode: 1,
            current_face: None,
            nauo_id: 0,
        }
    }

    /// `UsedTolerance(aStepModel, mytoler, theShape)` (`ActorWrite.cxx:664-691`)
    /// for the shape about to be written. The first call latches the value that
    /// the single shared 3D context carries.
    pub(crate) fn set_write_tolerance_from(&mut self, shape: &TopoShape) {
        if self.write_tol.is_none() {
            self.write_tol = Some(crate::step::control::actor_write::helpers::used_tolerance(
                &self.params,
                0.0,
                shape,
            ));
        }
    }

    /// `STEPConstruct_UnitContext::Init(Tol, aStepModel, theLocalFactors)`
    /// (`cxx:61-191`): the 3D context complex with its
    /// `UNCERTAINTY_MEASURE_WITH_UNIT` (`cxx:170-188`). Emitted on first use so
    /// the uncertainty carries the written shape's tolerance instead of a
    /// fixed default.
    pub(crate) fn ensure_geom_ctx(&mut self) -> usize {
        if let Some(id) = self.geom_ctx {
            return id;
        }
        let tol = self.write_tol.unwrap_or(1.0e-7);
        let lf = write_unit_length_mm(self.params.write_unit);
        let unc_val = tol / if lf > 0.0 { lf } else { 1.0 };
        let unc = self.w.emit(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({unc_val}),#{},\
             'distance_accuracy_value','confusion accuracy')",
            self.len_unit
        ));
        // `data/Cylinder.step:135-143`.
        let id = self.w.emit(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc})) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{},#{})) \
             REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))",
            self.len_unit, self.ang_unit, self.sol_unit
        ));
        self.geom_ctx = Some(id);
        id
    }

    pub(crate) fn finish(self) -> String {
        self.w.finish()
    }

    pub(crate) fn emit_vertex(&mut self, v: &Vertex) -> usize {
        let key = Arc::as_ptr(&v.0.tshape) as usize;
        if let Some(&id) = self.vertex_ids.get(&key) {
            self.shape_item_ids.insert(shape_map_key(&v.0), id);
            return id;
        }
        let p = GeometryRegistry::global().vertex_point(&v.0);
        let pid = self.w.add_cartesian_point(&p);
        let id = self.w.emit(format!("VERTEX_POINT('',#{pid})"));
        self.vertex_ids.insert(key, id);
        self.shape_item_ids.insert(shape_map_key(&v.0), id);
        id
    }

    pub(crate) fn emit_edge(&mut self, e: &Edge) -> usize {
        let key = Arc::as_ptr(&e.0.tshape) as usize;
        if let Some(&id) = self.edge_ids.get(&key) {
            self.shape_item_ids.insert(shape_map_key(&e.0), id);
            return id;
        }
        let (v1, v2) = match edge_vertices(e) {
            (Some(a), Some(b)) => (a, b),
            _ => {
                // Degenerate edge without vertex children: synthesize from the
                // curve endpoints so the STEP file stays well-formed.
                let (a, b) = GeometryRegistry::global().edge_parameters(&e.0);
                let curve = GeometryRegistry::global().edge_curve(&e.0);
                let p1 = curve.as_ref().map(|c| c.d0(a)).unwrap_or_default();
                let p2 = curve.as_ref().map(|c| c.d0(b)).unwrap_or_default();
                let bld = TopoBuilder::new();
                (bld.make_vertex(p1, 0.0), bld.make_vertex(p2, 0.0))
            }
        };
        let vid1 = self.emit_vertex(&v1);
        let vid2 = self.emit_vertex(&v2);
        // `TopoDSToStep_MakeStepEdge.cxx:345` passes `MkCurve.Value()`, which is a
        // null handle when `GeomToStep_MakeCurve` left `done = false`
        // (`MakeCurve.cxx:100-103`); the STEP geometry attribute is then unset,
        // which this writer spells `$`.
        let geom = match self.emit_edge_curve(e) {
            Some(id) => {
                // `MakeStepEdge.cxx:332-353`: wrap 3d in SURFACE_CURVE / SEAM_CURVE.
                // Associated geometry starts empty; `emit_face` fills PCURVE
                // slots (`MakeStepFace.cxx:329-460`).
                if self.pcurve_mode != 0 {
                    let is_seam = self
                        .current_face
                        .as_ref()
                        .map(|f| edge_is_seam_on_face(e, f))
                        .unwrap_or(false);
                    let ty = if is_seam {
                        "SEAM_CURVE"
                    } else {
                        "SURFACE_CURVE"
                    };
                    let sc_id = self
                        .w
                        .emit(format!("{ty}('',#{id},($,$),.PCURVE_S1.)"));
                    self.surf_curve_ids.insert(key, sc_id);
                    self.surf_curve_state.insert(
                        sc_id,
                        SurfCurveState {
                            curve3d: id,
                            is_seam,
                            assoc: Vec::new(),
                        },
                    );
                    format!("#{sc_id}")
                } else {
                    format!("#{id}")
                }
            }
            None => "$".to_string(),
        };
        let id = self.w.emit(format!("EDGE_CURVE('',#{vid1},#{vid2},{geom},.T.)"));
        self.edge_ids.insert(key, id);
        self.shape_item_ids.insert(shape_map_key(&e.0), id);
        id
    }

    pub(crate) fn emit_edge_curve(&mut self, e: &Edge) -> Option<usize> {
        // `TopoDSToStep_MakeStepEdge.cxx:194-196` branches on
        // `BRepAdaptor_Curve(aEdge).Curve()` being null, which is the case for a
        // **degenerate** edge (`BRep_Tool::Curve` has no 3D curve). This port
        // stores a point-curve stand-in for those, so the degeneracy flag is what
        // routes to the "edge without 3d curve; creating..." branch below.
        let degenerate = occt_topo::brep_tool::BRepTool::is_degenerated(e)
            || GeometryRegistry::global().is_degenerated_edge(&e.0);
        let curve = if degenerate {
            None
        } else {
            GeometryRegistry::global().edge_curve(&e.0)
        };
        let Some(curve) = curve else {
            // Degenerate apex edges (same vertex twice) have no 3d curve in OCCT
            // (`MakeStepEdge` leaves MkCurve null → `$`). Inventing a LINE through
            // coincident points produces a bogus generator that ruins cone/sphere
            // apex topology in viewers.
            if degenerate {
                return None;
            }
            // `TopoDSToStep_MakeStepEdge.cxx:263-309` ("edge without 3d curve;
            // creating..."): plane+line pcurve → `Geom_Line` from adaptor ends;
            // else degree-1 `Geom_BSplineCurve` through Nbpt=21 surface samples
            // (`cxx:287-308`; comment mentions GeomAPI but code builds degree 1).
            return self.emit_curve_from_pcurve(e);
        };
        let ckey = Arc::as_ptr(&curve) as *const () as usize;
        if let Some(&id) = self.curve_ids.get(&ckey) {
            return Some(id);
        }
        let id = self.emit_curve_entity(curve.as_ref());
        if let Some(id) = id {
            self.curve_ids.insert(ckey, id);
        }
        id
    }

    /// `MakeStepEdge.cxx:263-309` — synthesize 3d from pcurve on `current_face`.
    fn emit_curve_from_pcurve(&mut self, e: &Edge) -> Option<usize> {
        const NBPT: usize = 21;
        let face = self.current_face.as_ref()?;
        let surf = GeometryRegistry::global().face_surface(&face.0)?;
        let (c2d, u1, u2) = curve_on_surface_oriented(e, face, false)?;
        let plane_line = surf.gp_pln().is_some() && c2d.gp_lin2d().is_some();
        if plane_line {
            let p1 = {
                let uv = c2d.d0(u1);
                surf.value(uv.x(), uv.y())
            };
            let p2 = {
                let uv = c2d.d0(u2);
                surf.value(uv.x(), uv.y())
            };
            if p1.distance(&p2) < occt_core::precision::CONFUSION {
                return None;
            }
            let d = GpDir::from_vec(&GpVec::from_pnts(&p1, &p2)).unwrap_or(dir_x());
            let pid = self.w.add_cartesian_point(&p1);
            let vid = self.w.add_vector(&d, 1.0);
            return Some(self.w.emit(format!("LINE('',#{pid},#{vid})")));
        }
        let mut poles = Vec::with_capacity(NBPT);
        let mut knots = Vec::with_capacity(NBPT);
        let mut mults = vec![1i32; NBPT];
        for i in 0..NBPT {
            let u = u1 + (i as f64) * (u2 - u1) / ((NBPT - 1) as f64);
            let uv = c2d.d0(u);
            poles.push(surf.value(uv.x(), uv.y()));
            knots.push(u);
        }
        mults[0] = 2;
        mults[NBPT - 1] = 2;
        let bs = GeomBSplineCurve::from_poles_knots_mults(poles, knots, mults, 1).ok()?;
        write_bspline_curve(&mut self.w, &bs).ok()
    }

    pub(crate) fn emit_curve_entity(&mut self, c: &dyn Curve) -> Option<usize> {
        // `GeomToStep_MakeCurve.cxx:50-104` dispatch order:
        // `Geom_Line` → `Geom_Conic` → `Geom_TrimmedCurve` → `Geom_BoundedCurve`
        // → `done = false`. The family comes from the curve's own type
        // (`IsKind`), never from sampling: the previous body classified by six
        // `|d²|` samples with a `(max-min)/max < 0.02` threshold that OCCT has
        // nowhere (audit A3).
        if let Some(l) = c.gp_line() {
            let pid = self.w.add_cartesian_point(&l.location());
            let vid = self.w.add_vector(&l.direction(), 1.0);
            return Some(self.w.emit(format!("LINE('',#{pid},#{vid})")));
        }
        if let Some(circ) = c.gp_circ() {
            return Some(emit_circle_entity(&mut self.w, &circ));
        }
        if let Some(e) = c.gp_ellipse() {
            return Some(emit_ellipse_entity(&mut self.w, &e));
        }
        if let Some(h) = c.gp_hyperbola() {
            return Some(emit_hyperbola_entity(&mut self.w, &h));
        }
        if let Some(p) = c.gp_parabola() {
            return Some(emit_parabola_entity(&mut self.w, &p));
        }
        // `MakeCurve.cxx:66-92`: a `Geom_TrimmedCurve` is written through its
        // **basis** curve. For a conic basis the `gp_*` queries above already
        // returned the basis (the port's `GeomTrimmedCurve` forwards them), so
        // only the remaining non-BSpline/Bezier bases need the recursion here.
        // A B-spline basis is cut first (`cxx:71-76`):
        // `BS = B->Copy(); BS->Segment(T->FirstParameter(), T->LastParameter())`.
        // A Bezier basis is cut the same way (`cxx:77-82`):
        // `Bez = B->Copy(); Bez->Segment(...); CurveToBSplineCurve(Bez)`.
        if c.is_geom_trimmed() {
            // `T->FirstParameter()` / `LastParameter()` are basis U
            // (`Geom_TrimmedCurve.cxx`); the port's remapped view reports
            // `[0,1]` from `first_parameter`, so Segment uses `bf`/`bl`.
            if let Some((basis, bf, bl)) = c.untrimmed_basis() {
                if let (Some(poles), Some(knots), Some(deg)) = (
                    basis.bspline_poles(),
                    basis.bspline_knots(),
                    basis.nurbs_degree(),
                ) {
                    let bs = match basis.bspline_weights() {
                        Some(w) if w.len() == poles.len() => GeomBSplineCurve::rational(
                            poles.to_vec(),
                            w.to_vec(),
                            knots.to_vec(),
                            deg,
                        ),
                        _ => GeomBSplineCurve::new(poles.to_vec(), knots.to_vec(), deg),
                    };
                    if let Ok(mut bs) = bs {
                        // `MakeCurve.cxx:73`: the basis is copied before it is
                        // cut, so the copy keeps `B->IsPeriodic()` and
                        // `Geom_BSplineCurve::Segment` runs its periodic branch
                        // (`Geom_BSplineCurve.cxx:769-779`: `SetOrigin` +
                        // `SetNotPeriodic`). The port's constructors do not
                        // carry the flag, so it is restored on the copy.
                        bs.set_periodic_flag(basis.is_periodic());
                        // `theTolerance` defaults to `Precision::PConfusion()`
                        // (`Geom_BSplineCurve.hxx:322-324`). OCCT lets a
                        // failure escape; the port keeps the previous
                        // behaviour (the trimmed curve's own remapped knots,
                        // written by the arm below) instead of dropping the
                        // edge geometry.
                        if bs
                            .segment(bf, bl, occt_core::precision::PCONFUSION)
                            .is_ok()
                        {
                            if let Ok(id) = write_bspline_curve(&mut self.w, &bs) {
                                return Some(id);
                            }
                        }
                    }
                } else if let Some(poles) = basis.bezier_poles() {
                    // `MakeCurve.cxx:77-82`.
                    let mut bez = match basis.bezier_weights() {
                        Some(w) if w.len() == poles.len() => {
                            GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                        }
                        _ => GeomBezierCurve::new(poles.to_vec()),
                    };
                    if let Ok(ref mut bez) = bez {
                        bez.segment(bf, bl);
                        if let Some(bs) = curve_to_bspline(bez) {
                            if let Ok(id) = write_bspline_curve(&mut self.w, &bs) {
                                return Some(id);
                            }
                        }
                    }
                } else {
                    return self.emit_curve_entity(basis.as_ref());
                }
            }
        }
        // `MakeCurve.cxx:94-99`: `Geom_BoundedCurve` → `GeomToStep_MakeBoundedCurve`
        // (`GeomToStep_MakeBoundedCurve.cxx:37-80`): a B-spline goes to
        // `B_SPLINE_CURVE_WITH_KNOTS` (+`_AND_RATIONAL_...` when rational) after
        // the periodic arm (`cxx:44-51`) has opened it, and a Bezier is first
        // converted with `GeomConvert::CurveToBSplineCurve` and written the same
        // way.
        if c.bspline_poles().is_some() {
            if let Some(bs) = bounded_bspline_of_curve(c) {
                if let Ok(id) = write_bspline_curve(&mut self.w, &bs) {
                    return Some(id);
                }
            }
        }
        if c.bezier_poles().is_some() {
            if let Some(bs) = curve_to_bspline(c) {
                if let Ok(id) = write_bspline_curve(&mut self.w, &bs) {
                    return Some(id);
                }
            }
        }
        // `GeomToStep_MakeCurve.cxx:100-103`: an unrecognised curve (not
        // `Geom_Line`, `Geom_Conic`, `Geom_TrimmedCurve` or `Geom_BoundedCurve`)
        // leaves `done = false` and `theCurve` null. The caller
        // (`TopoDSToStep_MakeStepEdge.cxx:260-261,345`) then builds the
        // `EDGE_CURVE` with that null handle, i.e. the geometry attribute is
        // simply unset — see `emit_edge`, which writes `$` for `None`. The
        // previous body emitted a spline fit or a tangent line instead, so the
        // file never showed the deviation (task T-71).
        None
    }

    pub(crate) fn emit_wire(&mut self, w: &Wire) -> usize {
        // `TopoDSToStep_MakeStepWire.cxx`: explore the wire FORWARD, then each
        // edge's occurrence orientation is `(anEdge.Orientation() == FORWARD)`.
        let forward = Wire(w.0.clone().oriented(Orientation::Forward));
        let edges = edges_of_wire(&forward);
        let mut refs = Vec::with_capacity(edges.len());
        for e in &edges {
            let edge_id = self.emit_edge(e);
            // `RWStepShape_RWOrientedEdge.cxx:78-84` writes edgeStart/edgeEnd as `*`.
            let occ = if e.0.orientation().is_forward() {
                ".T."
            } else {
                ".F."
            };
            refs.push(self.w.emit(format!("ORIENTED_EDGE('',*,*,#{edge_id},{occ})")));
        }
        let id = self.w.emit(format!("EDGE_LOOP('',({}))", join_refs(&refs)));
        self.shape_item_ids.insert(shape_map_key(&w.0), id);
        id
    }

    pub(crate) fn emit_face(&mut self, f: &Face) -> usize {
        let trace = std::env::var_os("DOGS_WRITE").is_some();
        let t_face = std::time::Instant::now();
        let t_surf = std::time::Instant::now();
        let surf_ref = self.emit_surface(f);
        let d_surf = t_surf.elapsed().as_secs_f64();
        // `MakeStepFace.cxx:109-111`: work on the FORWARD face for wire explore.
        let forward_face = Face(f.0.clone().oriented(Orientation::Forward));
        self.current_face = Some(forward_face.clone());
        let wires = wires_of_face(&forward_face);
        let mut bounds = Vec::with_capacity(wires.len());
        // `TopoDSToStep_MakeStepFace.cxx:297-327`: each wire of the FORWARD face
        // becomes a plain `StepShape_FaceBound`. OCCT's writer never builds a
        // `StepShape_FaceOuterBound` (the only `new StepShape_FaceOuterBound`
        // in the OCCT sources is the reader's `NewEntity`,
        // `RWStepAP214_GeneralModule.cxx:5756`); a DRAWEXE 8.0.0
        // `testwritestep` of `data/HoledPlate.step` confirms 38 `FACE_BOUND`
        // and 0 `FACE_OUTER_BOUND`.
        // Wires come from the FORWARD face, so `w.Orientation()` is the stored
        // relative orientation. cxx:319-325:
        //   face FORWARD  -> (wire == FORWARD)
        //   face REVERSED -> (wire == REVERSED)
        // i.e. `wire_fwd == face_forward` (no extra REVERSED negation).
        let face_forward = f.0.orientation().is_forward();
        for w in &wires {
            let loop_ref = self.emit_wire(w);
            let bound_forward = w.0.orientation().is_forward() == face_forward;
            let b = if bound_forward { ".T." } else { ".F." };
            bounds.push(self.w.emit(format!("FACE_BOUND('',#{loop_ref},{b})")));
        }
        // ISO 10303-42 `advanced_face(name, bounds, face_geometry, same_sense)`:
        // the surface is the third argument. OCCT's reader
        // (`RWStepShape_RWAdvancedFace`) and `StepToTopoDS_TranslateFace` expect
        // this order; an OCCT-written cylinder reads back only with it.
        // `TopoDSToStep_MakeStepFace.cxx:479`:
        // `Fpms->Init(aName, aBounds, Spms, aFace.Orientation() == TopAbs_FORWARD)`
        // -- the face's relative orientation in the shell, not a constant.
        // `MakeStepFace.cxx:329-460`: fill associated_geometry on surface/seam.
        let mut d_pc = 0.0f64;
        if self.pcurve_mode != 0 {
            let t_pc = std::time::Instant::now();
            self.attach_pcurves(&forward_face, surf_ref);
            d_pc = t_pc.elapsed().as_secs_f64();
        }
        let same_sense = if face_forward { ".T." } else { ".F." };
        let af = self
            .w
            .emit(format!("ADVANCED_FACE('',({}),#{surf_ref},{same_sense})", join_refs(&bounds)));
        self.shape_item_ids.insert(shape_map_key(&f.0), af);
        self.current_face = None;
        if trace {
            let total = t_face.elapsed().as_secs_f64();
            if total > 0.1 {
                eprintln!(
                    "DOGS_WRITE emit_face surf={:.3}s pcurves={:.3}s total={:.3}s",
                    d_surf, d_pc, total
                );
            }
        }
        af
    }

/// `MakeStepFace.cxx:329-460` — emit PCURVE and rewrite SURFACE_CURVE slots.
fn attach_pcurves(&mut self, forward_face: &Face, surface_id: usize) {
        let trace = std::env::var_os("DOGS_WRITE").is_some();
        let mut t_curve = 0.0f64;
        let mut t_prep = 0.0f64;
        let mut t_deg = 0.0f64;
        let mut t_emit2d = 0.0f64;
        let mut n_edges = 0usize;
        for sh in explorer_shapes(&forward_face.0, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(sh) else {
                continue;
            };
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
            let key = Arc::as_ptr(&edge.0.tshape) as usize;
            let Some(&sc_id) = self.surf_curve_ids.get(&key) else {
                continue;
            };
            let t0 = std::time::Instant::now();
            let got = curve_on_surface_oriented(&edge, forward_face, false);
            t_curve += t0.elapsed().as_secs_f64();
            let Some((c2d, cf, cl)) = got else {
                continue;
            };
            let Some(surf) = GeometryRegistry::global().face_surface(&forward_face.0) else {
                continue;
            };
            // `MakeStepFace.cxx:370-408`: trim/convert then `RadianToDegree`.
            // WriteCtx emits mm + radian (`SI_UNIT`); LengthFactor=1, FactorRD=1.
            let factors = StepDataFactors::default();
            let t1 = std::time::Instant::now();
            let c2d = prepare_pcurve_for_step(c2d, surf.as_ref(), cf, cl);
            t_prep += t1.elapsed().as_secs_f64();
            let t2 = std::time::Instant::now();
            let c2d = radian_to_degree(c2d.as_ref(), surf.as_ref(), &factors);
            t_deg += t2.elapsed().as_secs_f64();
            let t3 = std::time::Instant::now();
            let Some(c2d_id) = self.emit_curve2d(c2d.as_ref()) else {
                t_emit2d += t3.elapsed().as_secs_f64();
                continue;
            };
            t_emit2d += t3.elapsed().as_secs_f64();
            n_edges += 1;
            let pc_id = self.emit_pcurve(surface_id, c2d_id);
            let Some(state) = self.surf_curve_state.get_mut(&sc_id) else {
                continue;
            };
            let n = state.assoc.len();
            if n == 0 {
                state.assoc.push(pc_id);
                if state.is_seam {
                    // `cxx:451-454`: seed both slots with the first pcurve.
                    state.assoc.push(pc_id);
                }
            } else if n == 1 {
                state.assoc.push(pc_id);
            } else if state.is_seam {
                // Second distinct pcurve on the seam (`cxx:455-458`).
                state.assoc[1] = pc_id;
            }
            let curve3d = state.curve3d;
            let is_seam = state.is_seam;
            let assoc = state.assoc.clone();
            self.rewrite_surf_curve(sc_id, curve3d, is_seam, &assoc);
        }
        if trace {
            let total = t_curve + t_prep + t_deg + t_emit2d;
            if total > 0.1 {
                eprintln!(
                    "DOGS_WRITE pcurves edges={} curve={:.3}s prep={:.3}s deg={:.3}s emit2d={:.3}s total={:.3}s",
                    n_edges, t_curve, t_prep, t_deg, t_emit2d, total
                );
            }
        }
    }

    fn rewrite_surf_curve(
        &mut self,
        sc_id: usize,
        curve3d: usize,
        is_seam: bool,
        assoc: &[usize],
    ) {
        let ty = if is_seam {
            "SEAM_CURVE"
        } else {
            "SURFACE_CURVE"
        };
        let mut slots: Vec<String> = assoc.iter().map(|p| format!("#{p}")).collect();
        while slots.len() < 2 {
            slots.push("$".into());
        }
        self.w.rewrite(
            sc_id,
            format!(
                "{ty}('',#{curve3d},({}),.PCURVE_S1.)",
                slots.join(",")
            ),
        );
    }

    /// 2d curve OwnParams (`GeomToStep_MakeCurve` Curve2d overload).
    fn emit_curve2d(&mut self, c: &dyn occt_geom2d::curve::Curve2d) -> Option<usize> {
        let factors = StepDataFactors::default();
        let mk = MakeCurve2d::from_curve2d(c, &factors);
        let item = mk.value()?;
        Some(self.emit_step_geom_item(item.as_ref()))
    }

    /// Flatten a `StepGeomItem` tree into `StepWriter` (refs first, then body).
    fn emit_step_geom_item(&mut self, item: &StepGeomItem) -> usize {
        let mut shared = Vec::with_capacity(item.refs.len());
        for r in &item.refs {
            shared.push(self.emit_step_geom_item(r.as_ref()));
        }
        let ty = item.type_name.as_str();
        if ty == "COMPLEX_INSTANCE" {
            let body = remap_args_to_ids(&item.args, &shared);
            return self.w.emit(body);
        }
        if !item.args.is_empty() {
            let body = remap_args_to_ids(&item.args, &shared);
            return self.w.emit(format!("{ty}({body})"));
        }
        let mut parts: Vec<String> = vec!["''".into()];
        match ty {
            "CARTESIAN_POINT" | "DIRECTION" => {
                let coords = item
                    .reals
                    .iter()
                    .map(|r| step_real(*r))
                    .collect::<Vec<_>>()
                    .join(",");
                parts.push(format!("({coords})"));
            }
            _ => {
                for &id in &shared {
                    parts.push(format!("#{id}"));
                }
                for &r in &item.reals {
                    parts.push(step_real(r));
                }
            }
        }
        self.w.emit(format!("{ty}({})", parts.join(",")))
    }

    /// `PCURVE` + `DEFINITIONAL_REPRESENTATION` (`MakeStepFace.cxx:420-447`).
    fn emit_pcurve(&mut self, surface_id: usize, curve2d_id: usize) -> usize {
        let ctx = self.w.emit(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(2) \
             PARAMETRIC_REPRESENTATION_CONTEXT() \
             REPRESENTATION_CONTEXT('2D SPACE',''))"
                .into(),
        );
        let dri = self
            .w
            .emit(format!("DEFINITIONAL_REPRESENTATION('',(#{curve2d_id}),#{ctx})"));
        self.w
            .emit(format!("PCURVE('',#{surface_id},#{dri})"))
    }

    pub(crate) fn emit_surface(&mut self, f: &Face) -> usize {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            return self.emit_plane_fallback();
        };
        // `MakeStepFace.cxx:176-184`: peel RectangularTrimmedSurface to basis
        // before MakeSurface — STEP faces never carry RECTANGULAR_TRIMMED_SURFACE.
        let surf = match surf.rectangular_trimmed_basis() {
            Some(b) => b,
            None => surf,
        };
        // `MakeStepFace.cxx:194-267`: degenerate torus (major < minor) ->
        // SurfaceOfRevolution (shared with TopoDSToStep_MakeStepFace).
        let surf = crate::step::topo_to_step::degenerate_torus_to_revolution(f, surf);
        // `GeomToStep_MakeSurface.cxx:44-48` transfers a `Geom_BoundedSurface`
        // (`Geom_BSplineSurface` / `Geom_BezierSurface`) by dynamic type
        // **before** the elementary, swept and offset arms, and
        // `GeomToStep_MakeBoundedSurface.cxx:39-80` writes the surface's own
        // poles and knots. The geometric classifier below cannot identify those
        // classes, so it must not see them first.
        self.emit_surface_geom(surf.as_ref())
            .unwrap_or_else(|| self.emit_plane_fallback())
    }

    /// `GeomToStep_MakeSurface` OwnParams for a surface handle (no face peel).
    fn emit_surface_geom(&mut self, surf: &dyn occt_geom::Surface) -> Option<usize> {
        // `MakeBoundedSurface.cxx:83-88`: exact RTS before BSpline/Bezier.
        if surf.rectangular_trimmed_basis().is_some() {
            return self.emit_rectangular_trimmed(surf);
        }
        // Exact B-spline / Bezier (same as ActorWrite / `MakeSurface::from_surface`).
        if let Some(bs) = bounded_bspline_surface(surf) {
            return write_bspline_surface(&mut self.w, &bs).ok();
        }
        // Elementary via `gp_*`, then swept / offset.
        if let Some(pln) = surf.gp_pln() {
            let ax = self.emit_ax3(&pln.position());
            return Some(self.w.emit(format!("PLANE('',#{ax})")));
        }
        if let Some(cyl) = surf.gp_cylinder() {
            let ax = self.emit_ax3(&cyl.position());
            return Some(self.w.emit(format!(
                "CYLINDRICAL_SURFACE('',#{ax},{})",
                step_real(cyl.radius())
            )));
        }
        if let Some(cone) = surf.gp_cone() {
            let ax = self.emit_ax3(&cone.position());
            return Some(self.w.emit(format!(
                "CONICAL_SURFACE('',#{ax},{},{})",
                step_real(cone.radius()),
                step_real(cone.semi_angle())
            )));
        }
        if let Some(sph) = surf.gp_sphere() {
            let ax = self.emit_ax3(sph.position());
            return Some(self.w.emit(format!(
                "SPHERICAL_SURFACE('',#{ax},{})",
                step_real(sph.radius())
            )));
        }
        if let Some(tor) = surf.gp_torus() {
            let ax = self.emit_ax3(tor.position());
            return Some(self.w.emit(format!(
                "TOROIDAL_SURFACE('',#{ax},{},{})",
                step_real(tor.major_radius()),
                step_real(tor.minor_radius())
            )));
        }
        self.emit_swept_or_offset_surface(surf)
    }

    /// `GeomToStep_MakeRectangularTrimmedSurface` (`cxx:36-99`).
    fn emit_rectangular_trimmed(&mut self, s: &dyn occt_geom::Surface) -> Option<usize> {
        let basis = s.rectangular_trimmed_basis()?;
        let (u1, u2, v1, v2, _ut, _vt) = s.rectangular_trimmed_spec()?;
        let basis_id = self.emit_surface_geom(basis.as_ref())?;
        // WriteCtx SI mm + radian cascade: LengthFactor=1 (`StepDataFactors::default`).
        let factors = StepDataFactors::default();
        let (u_fact, v_fact) =
            rectangular_trimmed_uv_scale(basis.as_ref(), length_scale(&factors));
        Some(self.w.emit(format!(
            "RECTANGULAR_TRIMMED_SURFACE('',#{basis_id},{},{},{},{},.T.,.T.)",
            step_real(u1 * u_fact),
            step_real(u2 * u_fact),
            step_real(v1 * v_fact),
            step_real(v2 * v_fact),
        )))
    }

    /// `SURFACE_OF_REVOLUTION` / `SURFACE_OF_LINEAR_EXTRUSION` / `OFFSET_SURFACE`
    /// (`GeomToStep_MakeSurface` swept arms).
    pub(crate) fn emit_swept_or_offset_surface(
        &mut self,
        surf: &dyn occt_geom::Surface,
    ) -> Option<usize> {
        if surf.is_surface_of_revolution() {
            if let (Some(basis), Some(axis)) =
                (surf.revolution_basis_curve(), surf.revolution_axis())
            {
                let curve_id = self.emit_curve_entity(basis.as_ref())?;
                let ax1 = self.emit_ax1(&axis);
                return Some(self.w.emit(format!(
                    "SURFACE_OF_REVOLUTION('',#{curve_id},#{ax1})"
                )));
            }
        }
        if surf.is_surface_of_linear_extrusion() {
            if let (Some(basis), Some(dir)) =
                (surf.extrusion_basis_curve(), surf.extrusion_direction())
            {
                // GeomToStep_MakeSurfaceOfLinearExtrusion.cxx:41-49: MakeVector.
                let curve_id = self.emit_curve_entity(basis.as_ref())?;
                let vid = self.w.add_vector(&dir, 1.0);
                return Some(self.w.emit(format!(
                    "SURFACE_OF_LINEAR_EXTRUSION('',#{curve_id},#{vid})"
                )));
            }
        }
        if let (Some(basis), Some(dist)) =
            (surf.offset_basis_surface(), surf.offset_distance())
        {
            // `MakeSurface.cxx:61-74`: recurse MakeSurface on the basis (RTS stays).
            let basis_id = self.emit_surface_geom(basis.as_ref())?;
            // Init selfIntersect = LFalse (`RWStepGeom_RWOffsetSurface.cxx:65-83`).
            return Some(self.w.emit(format!(
                "OFFSET_SURFACE('',#{basis_id},{},.F.)",
                step_real(dist)
            )));
        }
        None
    }

    /// `AXIS1_PLACEMENT` (`GeomToStep_MakeAxis1Placement`).
    pub(crate) fn emit_ax1(&mut self, ax1: &occt_core::gp::GpAx1) -> usize {
        let loc = self.w.add_cartesian_point(&ax1.location());
        let dir = self.w.add_direction(ax1.direction());
        self.w.emit(format!("AXIS1_PLACEMENT('',#{loc},#{dir})"))
    }

    pub(crate) fn emit_ax2(&mut self, ax2: &GpAx2) -> usize {
        self.w
            .add_axis2_placement_3d(&ax2.location(), &ax2.direction(), &ax2.x_direction())
    }

    /// `GeomToStep_MakeAxis2Placement3d` from `gp_Ax3` (`MakeSurface` elementary).
    pub(crate) fn emit_ax3(&mut self, ax3: &GpAx3) -> usize {
        self.w
            .add_axis2_placement_3d(&ax3.location(), &ax3.direction(), ax3.x_direction())
    }

    pub(crate) fn emit_plane_fallback(&mut self) -> usize {
        let ax = self.w.add_axis2_placement_3d(&GpPnt::zero(), &dir_z(), &dir_x());
        self.w.emit(format!("PLANE('',#{ax})"))
    }

    pub(crate) fn emit_shell(&mut self, sh: &Shell) -> usize {
        let faces = children_of_type(&sh.0, ShapeType::Face);
        let n = faces.len();
        let mut refs = Vec::with_capacity(n);
        let trace = std::env::var("DOGS_WRITE").is_ok();
        for (i, f) in faces.iter().enumerate() {
            if trace && (i % 50 == 0 || i + 1 == n) {
                eprintln!("DOGS_WRITE emit_shell face {}/{}", i + 1, n);
            }
            refs.push(self.emit_face(&Face(f.clone())));
        }
        let id = self.w.emit(format!("CLOSED_SHELL('',({}))", join_refs(&refs)));
        self.shape_item_ids.insert(shape_map_key(&sh.0), id);
        id
    }

    pub(crate) fn emit_solid(&mut self, s: &Solid) -> usize {
        // `make_for_mode` ManifoldSolidBrep (`topo_to_step/mod.rs:66-87`): one
        // shell → MANIFOLD_SOLID_BREP; several → BREP_WITH_VOIDS like
        // `TopoDSToStep_MakeBrepWithVoids.cxx`.
        let shells = children_of_type(&s.0, ShapeType::Shell);
        if shells.is_empty() {
            let empty = self.w.emit("CLOSED_SHELL('',())".into());
            let id = self.w.emit(format!("MANIFOLD_SOLID_BREP('',#{empty})"));
            self.shape_item_ids.insert(shape_map_key(&s.0), id);
            return id;
        }
        if shells.len() == 1 {
            let outer = self.emit_shell(&Shell(shells[0].clone()));
            let id = self.w.emit(format!("MANIFOLD_SOLID_BREP('',#{outer})"));
            self.shape_item_ids.insert(shape_map_key(&s.0), id);
            return id;
        }
        let trace = std::env::var("DOGS_WRITE").is_ok();
        if trace {
            eprintln!(
                "DOGS_WRITE emit_solid shells={} calling outer_shell",
                shells.len()
            );
        }
        // Probe: `DOGS_WRITE_OUTER=first` skips `BRepClass3d::OuterShell` and
        // uses the first solid child (CreateSolids adds the outer root first).
        // Default remains cxx OuterShell (`MakeBrepWithVoids.cxx:82-84`).
        let out = if std::env::var("DOGS_WRITE_OUTER")
            .map(|v| {
                let v = v.to_ascii_lowercase();
                v == "first" || v == "1" || v == "child0"
            })
            .unwrap_or(false)
        {
            if trace {
                eprintln!("DOGS_WRITE emit_solid outer=shells[0] (DOGS_WRITE_OUTER)");
            }
            shells[0].clone()
        } else {
            outer_shell(&s.0).unwrap_or_else(|| shells[0].clone())
        };
        if trace {
            eprintln!("DOGS_WRITE emit_solid outer_shell done");
        }
        let mut outer_id = None;
        let mut void_ids = Vec::new();
        for (si, sh) in shells.iter().enumerate() {
            let is_outer = is_same(&out, sh);
            let mut shell = Shell(sh.clone());
            // `cxx:106-110`: reverse voids before building the closed shell.
            if !is_outer {
                shell.0.reverse();
            }
            if trace {
                eprintln!(
                    "DOGS_WRITE emit_solid shell {}/{} outer={}",
                    si + 1,
                    shells.len(),
                    is_outer
                );
            }
            let closed = self.emit_shell(&shell);
            if is_outer {
                outer_id = Some(closed);
            } else {
                // `cxx:197-203`: ORIENTED_CLOSED_SHELL(..., .F.).
                void_ids.push(
                    self.w
                        .emit(format!("ORIENTED_CLOSED_SHELL('',*,#{closed},.F.)")),
                );
            }
        }
        let outer = outer_id.unwrap_or_else(|| self.emit_shell(&Shell(shells[0].clone())));
        let id = self.w.emit(format!(
            "BREP_WITH_VOIDS('',#{outer},({}))",
            join_refs(&void_ids)
        ));
        self.shape_item_ids.insert(shape_map_key(&s.0), id);
        id
    }

    /// Emit the shape (or, for a compound, each child) and return the entity
    /// ids to place in the representation's item list.
    pub(crate) fn emit_top(&mut self, shape: &TopoShape) -> Vec<usize> {
        match shape.shape_type() {
            // `TopoDS_Iterator` defaults (`cumOri`/`cumLoc`): a REVERSED
            // compound must Compose onto children the same way ActorWrite's
            // `explorer_shapes` / `children_of_type` path does; raw TShape
            // children leave same_sense unflipped (Offset AF actor/ctx split).
            ShapeType::Compound => {
                let mut out = Vec::new();
                for k in cumulated_children(shape) {
                    out.extend(self.emit_top(&k));
                }
                out
            }
            // `ActorWrite.cxx:1080-1093`: CompSolid is non-manifold; GroupMode==0
            // appends each `TopExp_Explorer(..., SOLID)` into RepItemSeq (cumOri).
            // Each solid becomes its own MANIFOLD_SOLID_BREP in the shape rep.
            ShapeType::CompSolid => explorer_shapes(shape, ShapeType::Solid)
                .into_iter()
                .filter_map(|s| Solid::wrap(s))
                .map(|s| self.emit_solid(&s))
                .collect(),
            ShapeType::Solid => vec![self.emit_solid(&Solid(shape.clone()))],
            ShapeType::Shell => vec![self.emit_shell(&Shell(shape.clone()))],
            ShapeType::Face => vec![self.emit_face(&Face(shape.clone()))],
            ShapeType::Wire => vec![self.emit_wire(&Wire(shape.clone()))],
            ShapeType::Edge => vec![self.emit_edge(&Edge(shape.clone()))],
            ShapeType::Vertex => vec![self.emit_vertex(&Vertex(shape.clone()))],
            _ => Vec::new(),
        }
    }

    /// ActorWrite / `TransferShape` default `AXIS2_PLACEMENT_3D` at origin.
    pub(crate) fn emit_default_axis(&mut self) -> usize {
        self.w
            .add_axis2_placement_3d(&GpPnt::zero(), &dir_z(), &dir_x())
    }

    /// ShapeRepresentation items = `[default_axis] + geom` (`ActorWrite` item_seq).
    pub(crate) fn emit_advanced_brep_shape_rep(
        &mut self,
        name: &str,
        geom_items: &[usize],
    ) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let mut rep_items = Vec::with_capacity(geom_items.len() + 1);
        rep_items.push(axis);
        rep_items.extend_from_slice(geom_items);
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('{n}',({}),#{})",
            join_refs(&rep_items),
            ctx
        ))
    }

    /// Face/Shell path matching `TopoDSToStep_MakeShellBasedSurfaceModel` +
    /// ActorWrite `ShellBasedSurfaceModel` → `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`.
    pub(crate) fn emit_manifold_surface_shape_rep(
        &mut self,
        name: &str,
        geom_items: &[usize],
    ) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let mut rep_items = Vec::with_capacity(geom_items.len() + 1);
        rep_items.push(axis);
        rep_items.extend_from_slice(geom_items);
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('{n}',({}),#{})",
            join_refs(&rep_items),
            ctx
        ))
    }

    /// Assembly-level `SHAPE_REPRESENTATION` with default axis only
    /// (`STEPConstruct_Assembly` parent SR end when the root has no B-rep).
    pub(crate) fn emit_assembly_shape_rep(&mut self, name: &str) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "SHAPE_REPRESENTATION('{n}',(#{axis}),#{})",
            ctx
        ))
    }

    /// Axis2 from `gp_Trsf` (`GeomToStep_MakeAxis2Placement3d::from_trsf`).
    pub(crate) fn emit_axis_from_trsf(&mut self, t: &occt_core::gp::GpTrsf) -> usize {
        let mut a = GpAx2::standard();
        a.transform(t);
        self.emit_ax2(&a)
    }

    /// `GeomToStep_MakeCartesianTransformationOperator` (`cxx:24-49`) into WriteCtx ids.
    pub(crate) fn emit_cartesian_trsf_operator(
        &mut self,
        the_trsf: &occt_core::gp::GpTrsf,
    ) -> usize {
        let mut an_inv = the_trsf.clone();
        let _ = an_inv.invert();
        let a_scale = an_inv.scale_factor();
        let an_inv_mat = an_inv.h_vectorial_part();
        let a_mat = the_trsf.h_vectorial_part();
        // `aTranslation = anInvTrsf.TranslationPart().Multiplied(aMat); Reverse`
        let mut a_translation = a_mat.multiplied(&an_inv.translation_part());
        a_translation = occt_core::gp::GpXyz::new(
            -a_translation.x(),
            -a_translation.y(),
            -a_translation.z(),
        );
        let d1 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(1).x()),
            step_real(an_inv_mat.row(1).y()),
            step_real(an_inv_mat.row(1).z())
        ));
        let d2 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(2).x()),
            step_real(an_inv_mat.row(2).y()),
            step_real(an_inv_mat.row(2).z())
        ));
        let d3 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(3).x()),
            step_real(an_inv_mat.row(3).y()),
            step_real(an_inv_mat.row(3).z())
        ));
        let loc = self.w.add_cartesian_point(&GpPnt::new(
            a_translation.x(),
            a_translation.y(),
            a_translation.z(),
        ));
        self.w.emit(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{d1},#{d2},#{d3},#{loc},{})",
            step_real(a_scale)
        ))
    }

    /// `STEPConstruct_Assembly::MakeRelationship` (`cxx:85-143`) placement link.
    ///
    /// Emits NAUO + PDS(NAUO) + (IDT axis-pair | CTO) + complex SRRWT + CDSR.
    /// `Rep1` = child SR, `Rep2` = parent SR. `placement` mirrors
    /// `TransferSubShape` (`cxx:1980-2015`): scale≈1 or `!write_scaling_trsf`
    /// → IDT(Ax0, AxLoc); else → CTO.
    pub(crate) fn emit_assembly_placement_link(
        &mut self,
        nauo_name: Option<&str>,
        relating_pd: usize,
        related_pd: usize,
        parent_rep: usize,
        child_rep: usize,
        placement: Option<&occt_core::gp::GpTrsf>,
    ) -> usize {
        self.emit_assembly_placement_link_ids(nauo_name, relating_pd, related_pd, parent_rep, child_rep, placement).1
    }

    pub(crate) fn emit_assembly_placement_link_ids(
        &mut self,
        nauo_name: Option<&str>,
        relating_pd: usize,
        related_pd: usize,
        parent_rep: usize,
        child_rep: usize,
        placement: Option<&occt_core::gp::GpTrsf>,
    ) -> (usize, usize) {
        // `STEPConstruct_Assembly.cxx:96-100`:
        //   static int id = 0;
        //   ocid   = new TCollection_HAsciiString(++id);
        //   ocname = new TCollection_HAsciiString("");
        //   ocdesc = new TCollection_HAsciiString("");
        //   NAUO->Init(ocid, ocname, true, ocdesc, PDING, PDED, false, refdes);
        // The id is a running counter, not the occurrence or product name, and
        // the name/description default to empty. `STEPCAFControl_Writer::
        // WriteNames` is the only place that replaces the name, with the label
        // name of the component (`STEPCAFControl_Writer.cxx:1731`
        // `aNAUO->SetName(aHName)`), so `nauo_name` carries exactly that.
        self.nauo_id += 1;
        let ocid = self.nauo_id;
        let ocname = nauo_name.map(esc_str).unwrap_or_default();
        let nauo = self.w.emit(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{ocid}','{ocname}','',#{relating_pd},#{related_pd},$)"
        ));
        // `cxx:104-110`: the PDS carrying the NAUO is named
        //   pdsname = "Placement", pdsdesc = "Placement of an item"
        //   PDS->Init(pdsname, true, pdsdesc, CD)
        let pds = self
            .w
            .emit(format!("PRODUCT_DEFINITION_SHAPE('Placement','Placement of an item',#{nauo})"));
        let ax0 = self.emit_default_axis();
        let transform = match placement {
            Some(t)
                if (t.scale_factor() - 1.0).abs() >= 1.0e-7 && self.write_scaling_trsf =>
            {
                self.emit_cartesian_trsf_operator(t)
            }
            Some(t) => {
                let ax_loc = self.emit_axis_from_trsf(t);
                self.w
                    .emit(format!("ITEM_DEFINED_TRANSFORMATION('','',#{ax0},#{ax_loc})"))
            }
            None => self
                .w
                .emit(format!("ITEM_DEFINED_TRANSFORMATION('','',#{ax0},#{ax0})")),
        };
        let srr_body = crate::step::construct::format_srrwt_complex(
            child_rep as i32,
            parent_rep as i32,
            transform as i32,
        );
        let srr = self.w.emit(srr_body);
        let cdsr = self.w.emit(format!("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{srr},#{pds})"));
        (nauo, cdsr)
    }

    /// `STEPConstruct_Part::MakeSDR` product / PDF / PD chain (AP214 shared contexts).
    ///
    /// Returns `(product, product_definition)`.
    pub(crate) fn emit_part_product_chain(&mut self, name: &str) -> (usize, usize) {
        let n = esc_str(name);
        let product = self
            .w
            .emit(format!("PRODUCT('{n}','{n}','',(#{}))", self.prod_ctx));
        let formation = self
            .w
            .emit(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let def = self.w.emit(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{})",
            self.def_ctx
        ));
        (product, def)
    }

    /// PDS + SDR binding a product definition to a shape representation.
    pub(crate) fn emit_part_sdr(&mut self, def: usize, rep: usize) -> usize {
        let pds = self.w.emit(format!("PRODUCT_DEFINITION_SHAPE('','',#{def})"));
        self.w
            .emit(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"))
    }

    /// `STEPConstruct_Part.cxx:151-173` PRPC for AP214 default schema.
    pub(crate) fn emit_prpc(&mut self, product: usize) -> usize {
        self.w.emit(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part',.F.,$,(#{product}))"
        ))
    }

    /// `STEPConstruct_ContextTool::AddAPD` AP214 (schema 4) — once per model.
    /// `STEPConstruct_ContextTool.cxx:127-132` sets, in EXPRESS attribute order,
    /// `status = "international standard"` then
    /// `application_interpreted_model_schema_name = "automotive_design"`, with
    /// year 2000; `StepBasic_ApplicationProtocolDefinition` writes `status`
    /// first (`application_context_element` subtypes precede the derived
    /// schema-name attribute), so the two labels must not be swapped here.
    pub(crate) fn emit_apd(&mut self) {
        if self.apd_emitted {
            return;
        }
        self.w.emit(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{})",
            self.app_ctx
        ));
        self.apd_emitted = true;
    }

    /// Full `MakeSDR` for one named shape: ShapeRep + product chain + SDR + PRPC + APD.
    ///
    /// Face/Shell follow ActorWrite `ShellBasedSurfaceModel` (OPEN_SHELL /
    /// CLOSED_SHELL → SHELL_BASED_SURFACE_MODEL → MANIFOLD_SURFACE_SHAPE_REPRESENTATION).
    /// Putting a bare `ADVANCED_FACE` into `ADVANCED_BREP_SHAPE_REPRESENTATION`
    /// is rejected by viewers that expect a solid B-rep item there.
    pub(crate) fn write_shape_named(&mut self, name: &str, shape: &TopoShape) -> Option<usize> {
        self.set_write_tolerance_from(shape);
        let items = self.emit_top(shape);
        if items.is_empty() {
            return None;
        }
        let rep = match shape.shape_type() {
            ShapeType::Face => {
                let open = self
                    .w
                    .emit(format!("OPEN_SHELL('',({}))", join_refs(&items)));
                let sbsm = self
                    .w
                    .emit(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
                self.emit_manifold_surface_shape_rep(name, &[sbsm])
            }
            ShapeType::Shell => {
                let sbsm = self.w.emit(format!(
                    "SHELL_BASED_SURFACE_MODEL('',({}))",
                    join_refs(&items)
                ));
                self.emit_manifold_surface_shape_rep(name, &[sbsm])
            }
            _ => self.emit_advanced_brep_shape_rep(name, &items),
        };
        let (product, def) = self.emit_part_product_chain(name);
        self.emit_part_sdr(def, rep);
        self.emit_prpc(product);
        self.emit_apd();
        Some(rep)
    }
}

/// Remap `#N` placeholders in MakeCurve2d `args` to emitted writer ids.
fn remap_args_to_ids(args: &[String], shared: &[usize]) -> String {
    let mut si = 0usize;
    let mut out = Vec::with_capacity(args.len());
    for arg in args {
        let bytes = arg.as_bytes();
        let mut i = 0;
        let mut s = String::with_capacity(arg.len());
        while i < bytes.len() {
            if bytes[i] == b'#' {
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                if i > start {
                    if let Some(&n) = shared.get(si) {
                        s.push('#');
                        s.push_str(&n.to_string());
                        si += 1;
                    } else {
                        s.push('#');
                        s.push_str(&arg[start..i]);
                    }
                } else {
                    s.push('#');
                }
            } else {
                s.push(bytes[i] as char);
                i += 1;
            }
        }
        out.push(s);
    }
    out.join(",")
}

/// `MakeStepEdge.cxx:119-146`: seam when the edge occurs ≥2 times on the face.
fn edge_is_seam_on_face(edge: &Edge, face: &Face) -> bool {
    let mut count = 0usize;
    for e in explorer_shapes(&face.0, ShapeType::Edge) {
        if is_same(&edge.0, &e) {
            count += 1;
        }
    }
    count >= 2
}
