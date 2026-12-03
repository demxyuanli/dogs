use super::*;

impl WriteCtx {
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
    pub(super) fn emit_curve_from_pcurve(&mut self, e: &Edge) -> Option<usize> {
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

    pub(super) fn rewrite_surf_curve(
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
    pub(super) fn emit_curve2d(&mut self, c: &dyn occt_geom2d::curve::Curve2d) -> Option<usize> {
        let factors = StepDataFactors::default();
        let mk = MakeCurve2d::from_curve2d(c, &factors);
        let item = mk.value()?;
        Some(self.emit_step_geom_item(item.as_ref()))
    }

    /// Flatten a `StepGeomItem` tree into `StepWriter` (refs first, then body).
    pub(super) fn emit_step_geom_item(&mut self, item: &StepGeomItem) -> usize {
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
    pub(super) fn emit_pcurve(&mut self, surface_id: usize, curve2d_id: usize) -> usize {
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
}
