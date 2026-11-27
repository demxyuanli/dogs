use super::*;

impl GeometryRegistry {
    /// The shared registry. Shapes and geometry live for the whole process,
    /// matching OCCT's reference-counted Handle model.
    pub fn global() -> &'static GeometryRegistry {
        static REGISTRY: OnceLock<GeometryRegistry> = OnceLock::new();
        REGISTRY.get_or_init(|| GeometryRegistry {
            ids: RwLock::new(HashMap::new()),
            face_surfaces: RwLock::new(HashMap::new()),
            surface_by_ptr: RwLock::new(HashMap::new()),
        })
    }

    // ---- vertices ----

    pub fn set_vertex(&self, s: &TopoShape, geom: VertexGeom) {
        let k = key(s);
        self.ids.write().unwrap().insert(k, shape_id(s));
        // T-25 batch 3: the vertex geometry lives on the shape itself now.
        let mut ts = s.tshape.write().unwrap();
        let c = ts.vertex_core_mut();
        c.point = geom.point;
        c.tolerance = geom.tolerance;
        drop(ts);
    }

    pub fn vertex_geom(&self, s: &TopoShape) -> Option<VertexGeom> {
        // T-25 batch 3: read off the vertex's own `TShape`; the side table is
        // only a fallback for shapes registered before this batch.
        // T-25 end phase: the vertex geometry comes off its own `TShape`.
        let c = s.tshape.read().unwrap().vertex_core().cloned()?;
        Some(VertexGeom {
            point: c.point,
            tolerance: c.tolerance,
        })
    }

    /// The vertex point, or the origin when unregistered (placeholder fallback).
    pub fn vertex_point(&self, s: &TopoShape) -> GpPnt {
        self.vertex_geom(s)
            .map(|g| g.point)
            .unwrap_or_else(GpPnt::zero)
    }

    pub fn vertex_tolerance(&self, s: &TopoShape) -> f64 {
        // A shape always carries a `BRep_TVertex`, whose tolerance starts at
        // `RealEpsilon()` (`BRep_TVertex.cxx:27`).
        self.vertex_geom(s)
            .map(|g| g.tolerance)
            .unwrap_or(occt_core::precision::REAL_EPSILON)
    }

    // ---- edges ----

    pub fn set_edge(&self, s: &TopoShape, geom: EdgeGeom) {
        let k = key(s);
        self.ids.write().unwrap().insert(k, shape_id(s));
        // T-25: drain the carrier onto the edge's own `TShape`. A geom that
        // carries no pcurve must NOT clear the slot (clearing is the explicit
        // `remove_pcurves_on_surface`, `ShapeBuild_Edge::RemovePCurve`).
        //
        // One guard covers both slots: they belong to the same `BRep_TEdge`.
        let mut ts = s.tshape.write().unwrap();
        if crate::debug_flags::value("PCSET_BT").is_some() {
            if let Some(p) = ts.edge_pcurves() {
                let old: Vec<usize> = p.curves.keys().copied().collect();
                if !old.is_empty() {
                    let new: Vec<usize> = geom.pcurves.keys().copied().collect();
                    if new.is_empty() || new.len() < old.len() {
                        let text = format!("{}", std::backtrace::Backtrace::force_capture());
                        let mut names: Vec<String> = Vec::new();
                        for line in text.lines() {
                            let line = line.trim();
                            if let Some(pos) = line.find("occt_topo") {
                                let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                                if names.last().map(|l| l != name).unwrap_or(true) {
                                    names.push(name.to_string());
                                }
                                if names.len() >= 8 {
                                    break;
                                }
                            }
                        }
                        eprintln!(
                            "PCEDGE edge={:p} id={} old={old:?} new={new:?} {}",
                            Arc::as_ptr(&s.tshape),
                            ts.id,
                            names.join(" <- ")
                        );
                    }
                }
            }
        }
        if !(geom.pcurves.is_empty() && geom.pcurve_ranges.is_empty()) {
            for (_, &(f, l)) in geom.pcurve_ranges.iter() {
                tag_edge_pcurve_range_shift("set_edge", s, f, l);
            }
            let mut locations = OrderedSlots::default();
            let mut continuities = OrderedSlots::default();
            let mut surfaces = OrderedSlots::default();
            let by_ptr = self.surface_by_ptr.read().unwrap();
            for (face_key, cs) in geom.pcurves.iter() {
                locations.insert(*face_key, TopLocLocation::identity());
                // Closed-surface slots start at GeomAbs_C0
                // (`BRep_CurveOnClosedSurface.cxx:290-291`).
                if cs.len() >= 2 {
                    continuities.insert(*face_key, 0);
                }
                if let Some(surf) = by_ptr.get(face_key) {
                    surfaces.insert(*face_key, surf.clone());
                }
            }
            drop(by_ptr);
            ts.edge_pcurves = Some(EdgePcurves {
                curves: geom.pcurves.clone(),
                surfaces,
                ranges: geom.pcurve_ranges.clone(),
                locations,
                continuities,
            });
        }
        let c = ts.edge_core_mut();
        c.curve = Some(geom.curve.clone());
        c.curve3d_null = geom.curve3d_null;
        c.first = geom.first;
        c.last = geom.last;
        c.tolerance = geom.tolerance;
        c.same_parameter = geom.same_parameter;
        c.same_range = geom.same_range;
        c.degenerated = geom.degenerated;
    }

    /// `BRep_Builder::Range(E, First, Last)`: set the edge's parameter range.
    /// `BRepPrim_OneAxis` relies on it for the degenerate pole edges
    /// (`SetParameters(ETOP/EBOTTOM, …, 0., myAngle)`,
    /// `BRepPrim_OneAxis.cxx:407`, `:418`): the 3D curve is absent but the range
    /// still spans the full period so the edge's pcurve is a full u-isoline.
    pub fn set_edge_range(&self, s: &TopoShape, first: f64, last: f64) {
        if crate::debug_flags::value("PCSET_BT").is_some()
            && first > 0.0
            && first < 1.0e-9
            && last > 0.5
            && last < 1.0
        {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 8 {
                        break;
                    }
                }
            }
            eprintln!(
                "EDGERANGE3D edge={:p} id={} [{first:.17e},{last:.17e}] {}",
                Arc::as_ptr(&s.tshape),
                s.tshape.read().unwrap().id,
                names.join(" <- ")
            );
        }
        let mut ts = s.tshape.write().unwrap();
        let c = ts.edge_core_mut();
        c.first = first;
        c.last = last;
    }
    /// `BRep_Builder::Range(E, First, Last, Only3d=false)`
    /// (`BRep_Builder.cxx:1091-1117`): the range is written to *every*
    /// `BRep_GCurve` representation, i.e. the 3D curve and all pcurves. The
    /// `Only3d = true` variant is [`GeometryRegistry::set_edge_range`].
    pub fn set_ranges_all(&self, s: &TopoShape, first: f64, last: f64) {
        if crate::debug_flags::value("PCSET_BT").is_some()
            && first > 0.0
            && first < 1.0e-9
            && last > 0.5
            && last < 1.0
        {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 8 {
                        break;
                    }
                }
            }
            eprintln!(
                "EDGERANGEALL edge={:p} id={} [{first:.17e},{last:.17e}] {}",
                Arc::as_ptr(&s.tshape),
                s.tshape.read().unwrap().id,
                names.join(" <- ")
            );
        }
        crate::tgeometry::tag_edge_pcurve_range_shift("set_ranges_all", s, first, last);
        {
            let mut ts = s.tshape.write().unwrap();
            let c = ts.edge_core_mut();
            c.first = first;
            c.last = last;
            // Both the 3D range and every pcurve range of this edge.
            if let Some(pc) = ts.edge_pcurves.as_mut() {
                pc.ranges.for_each_mut(|_, r| *r = (first, last));
            }
        }
    }

    /// `BRep_Builder::UpdateEdge(E, C, Tol)` (`BRep_Builder.lxx:38` ->
    /// `UpdateEdge(E, C, TopLoc_Location(), Tol)`).
    pub fn set_edge_curve3d(&self, s: &TopoShape, curve: Arc<dyn Curve>, tol: f64) {
        self.set_edge_curve3d_at(s, curve, TopLocLocation::identity(), tol);
    }

    /// `BRep_Builder::UpdateEdge(E, C, L, Tol)` (`BRep_Builder.cxx:635-651`):
    /// stores `L.Predivided(E.Location())` on the `BRep_Curve3D` representation
    /// (`cxx:645-647`) and raises the edge tolerance (`cxx:649`).
    pub fn set_edge_curve3d_at(
        &self,
        s: &TopoShape,
        curve: Arc<dyn Curve>,
        location: TopLocLocation,
        tol: f64,
    ) {
        let relative = location.predivided(s.location());
        let mut ts = s.tshape.write().unwrap();
        let c = ts.edge_core_mut();
        c.curve = Some(curve);
        c.curve3d_location = relative;
        // `BRep_Builder::UpdateCurves(curves, C, L)` stores the curve in the
        // existing `BRep_Curve3D` representation (`BRep_Builder.cxx:80-86`), so
        // the representation is no longer the null one.
        c.curve3d_null = false;
        if tol > c.tolerance {
            c.tolerance = tol;
        }
    }

    /// `BRep_Builder::UpdateCurves(curves, C, L)` with a *null* curve: the
    /// `BRep_Curve3D` representation stays in the list holding a null curve
    /// (`BRep_Builder.cxx:86-92`), which is what
    /// `BRep_Builder::Degenerated(E, true)` installs (`cxx:1073-1085`) and what
    /// `ShapeBuild_Edge::MakeEdge(edge, C2d, S, L, p1, p2)`
    /// (`ShapeBuild_Edge.cxx:851-870`) leaves behind for a pcurve-only edge.
    /// `BRep_Tool::Curve` then answers null (`BRep_Tool.cxx:182-190`).
    pub fn set_curve3d_null(&self, s: &TopoShape, v: bool) {
        let mut ts = s.tshape.write().unwrap();
        ts.edge_core_mut().curve3d_null = v;
    }

    /// `ShapeBuild_Edge::RemoveCurve3d` (`ShapeBuild_Edge.cxx:704-710`):
    /// `B.UpdateEdge(edge, nullCurve, 0.)` clears the curve of the existing
    /// `BRep_Curve3D` representation and leaves its range in place
    /// (`BRep_Builder::UpdateCurves`, `BRep_Builder.cxx:58-102`).
    pub fn remove_edge_curve3d(&self, s: &TopoShape) {
        let mut ts = s.tshape.write().unwrap();
        let c = ts.edge_core_mut();
        c.curve = None;
        c.curve3d_null = true;
    }

    /// `BRep_TEdge::UpdateTolerance(Tol)` (`BRep_TEdge.lxx:33-37`): raise only.
    pub fn raise_edge_tolerance(&self, s: &TopoShape, tol: f64) {
        let mut ts = s.tshape.write().unwrap();
        let c = ts.edge_core_mut();
        if tol > c.tolerance {
            c.tolerance = tol;
        }
    }

    /// Number of `BRep_CurveRepresentation` entries that are a
    /// `BRep_CurveOnSurface` (`howMuchPCurves`, `ShapeFix_Wire.cxx:2262-2281`).
    /// A seam edge's `BRep_CurveOnClosedSurface` is one entry.
    pub fn pcurve_rep_count(&self, s: &TopoShape) -> usize {
        let ts = s.tshape.read().unwrap();
        ts.edge_pcurves().map(|g| g.curves.len()).unwrap_or(0)
    }

    pub fn edge_geom(&self, s: &TopoShape) -> Option<EdgeGeom> {
        // T-25 end phase: everything comes off the edge's own `TShape`; the
        // side table no longer stores edge geometry.
        let ts = s.tshape.read().unwrap();
        let c = ts.edge_core()?;
        Some(EdgeGeom {
            // An `EdgeGeom` always carries a 3D curve; an edge registered
            // without one is not representable and is reported as absent.
            // On a pcurve-only edge the curve is the `Adaptor3d_CurveOnSurface`
            // `BRepAdaptor_Curve(E, F)` builds, and `curve3d_null` carries the
            // `BRep_Tool::Curve` answer (`tshape.rs` `EdgeGeomCore`).
            curve: c.curve.clone()?,
            curve3d_null: c.curve3d_null,
            first: c.first,
            last: c.last,
            tolerance: c.tolerance,
            same_parameter: c.same_parameter,
            same_range: c.same_range,
            degenerated: c.degenerated,
            pcurves: ts
                .edge_pcurves()
                .map(|p| p.curves.clone())
                .unwrap_or_default(),
            pcurve_ranges: ts
                .edge_pcurves()
                .map(|p| p.ranges.clone())
                .unwrap_or_default(),
        })
    }

    /// The underlying curve handle (clone of the Arc).
    ///
    /// `BRep_Tool::Curve(E, First, Last)` without location (`cxx:239-253`).
    /// Callers that need absolute `L = E.Location() * GC->Location()` use
    /// [`Self::edge_curve_with_location`].
    pub fn edge_curve(&self, s: &TopoShape) -> Option<Arc<dyn Curve>> {
        self.edge_curve_with_location(s).map(|(c, _)| c)
    }

    /// `BRep_Tool::Curve(E, L, First, Last)` (`BRep_Tool.cxx:206-230`): the
    /// curve stored in the `BRep_Curve3D` representation and absolute
    /// `L = E.Location() * GC->Location()` (`cxx:221`). Null on a
    /// pcurve-only edge (`curve3d_null`).
    pub fn edge_curve_with_location(
        &self,
        s: &TopoShape,
    ) -> Option<(Arc<dyn Curve>, TopLocLocation)> {
        let ts = s.tshape.read().unwrap();
        let c = ts.edge_core()?;
        if c.curve3d_null {
            return None;
        }
        let curve = c.curve.clone()?;
        let loc = s.location().multiplied(&c.curve3d_location);
        Some((curve, loc))
    }

    /// Relative `BRep_Curve3D::Location()` on the edge.
    pub fn edge_curve3d_location(&self, s: &TopoShape) -> TopLocLocation {
        let ts = s.tshape.read().unwrap();
        ts.edge_core()
            .map(|c| c.curve3d_location.clone())
            .unwrap_or_else(TopLocLocation::identity)
    }

    pub fn edge_parameters(&self, s: &TopoShape) -> (f64, f64) {
        // `BRep_Tool::Range` (`BRep_Tool.cxx:969-997`) walks representations:
        // a non-null `Curve3D` wins, otherwise the first `CurveOnSurface`.
        // The port keeps an explicit `Range` on the edge core for edges that
        // have no 3D curve yet (`BRepPrim_OneAxis` poles,
        // `ShapeFix_ComposeShell::SplitByLine`). That core range stays in
        // force while it is finite. A pcurve-only edge read from
        // `BRepTools_ShapeSet` never receives it (the file stores the range
        // on the curve-on-surface, `BRepTools_ShapeSet.cxx:1068`); the core
        // stays `(-inf, inf)` and the COS range is the one `Range` returns.
        let ts = s.tshape.read().expect("poisoned TShape lock");
        let (has_curve3d, first, last) = match ts.edge_core() {
            Some(c) => (
                c.curve.is_some() && !c.curve3d_null,
                c.first,
                c.last,
            ),
            None => return (f64::NEG_INFINITY, f64::INFINITY),
        };
        if has_curve3d || (first.is_finite() && last.is_finite()) {
            return (first, last);
        }
        if let Some(pc) = ts.edge_pcurves() {
            if let Some((_, &(pf, pl))) = pc.ranges.iter().next() {
                if pf.is_finite() && pl.is_finite() {
                    return (pf, pl);
                }
            }
        }
        (first, last)
    }

    pub fn edge_tolerance(&self, s: &TopoShape) -> f64 {
        // `BRep_Tool::Tolerance(edge)` -> `BRep_TEdge::Tolerance()`, initial
        // value `RealEpsilon()` (`BRep_TEdge.cxx:33`).
        s.tshape
            .read()
            .unwrap()
            .edge_core()
            .map(|c| c.tolerance)
            .unwrap_or(occt_core::precision::REAL_EPSILON)
    }

    pub fn same_parameter(&self, s: &TopoShape) -> bool {
        let ts = s.tshape.read().unwrap();
        ts.edge_core().map(|c| c.same_parameter).unwrap_or(false)
    }

    /// `BRep_Tool::SameRange(E)`: the flag, not the ranges themselves.
    pub fn same_range(&self, s: &TopoShape) -> bool {
        let ts = s.tshape.read().unwrap();
        ts.edge_core().map(|c| c.same_range).unwrap_or(false)
    }

    pub fn is_degenerated_edge(&self, s: &TopoShape) -> bool {
        let ts = s.tshape.read().unwrap();
        ts.edge_core().map(|c| c.degenerated).unwrap_or(false)
    }

    /// `BRep_TVertex::UpdateTolerance(T)` (`BRep_TVertex.cxx:29-35`): raise
    /// only. Reached from `BRep_Builder::UpdateVertex(V, Par, E, Tol)`
    /// (`BRep_Builder.cxx:1220-1311`).
    pub fn raise_vertex_tolerance(&self, s: &TopoShape, tol: f64) {
        let mut ts = s.tshape.write().unwrap();
        let v = ts.vertex_core_mut();
        if tol > v.tolerance {
            v.tolerance = tol;
        }
    }

    /// `BRep_TVertex::Tolerance(const Standard_Real)` (`BRep_TVertex.hxx:64`):
    /// a direct write, not the raising `UpdateTolerance`. `BRepFill_Sweep`'s
    /// `Filling` uses it to pin the last vertex of an extended seam edge to
    /// `Precision::Confusion()` (`BRepFill_Sweep.cxx:1203`).
    pub fn set_vertex_tolerance(&self, s: &TopoShape, tol: f64) {
        let mut ts = s.tshape.write().unwrap();
        let core = ts.vertex_core_mut();
        core.tolerance = tol;
    }

    /// `BRep_Builder::UpdateVertex(V, Par, E, Tol)` (`BRep_Builder.cxx:1220-1311`)
    /// and its single-parameter write
    /// `BRep_Builder::UpdateVertex(V, Par, E)` (`BRep_Builder.hxx:392-394` ->
    /// `BRep_TVertex::UpdateParameter(V, E, Par)`): bind vertex `v` to
    /// parameter `par` on edge `s`.
    ///
    /// The port keeps the `(vertex, parameter)` pairs on the edge's
    /// `BRep_TEdge` core (`EdgeGeomCore::vertex_params`), which is where
    /// [`crate::brep_tool::BRepTool::parameter_of_vertex`] reads them back
    /// from, so a write here is visible to `BRep_Tool::Parameter(V, E)`.
    pub fn set_vertex_parameter_on_edge(&self, s: &TopoShape, v: &TopoShape, par: f64) {
        let key = key(v);
        let mut ts = s.tshape.write().unwrap();
        let core = ts.edge_core_mut();
        if let Some(slot) = core.vertex_params.iter_mut().find(|(k, _)| *k == key) {
            slot.1 = par;
        } else {
            core.vertex_params.push((key, par));
        }
    }

    /// `BRep_Builder::Degenerated(E, D)` (`BRep_Builder.cxx:1073-1087`): set
    /// the degenerated flag, and when `D` is true drop the 3D curve
    /// (`UpdateCurves(TE->ChangeCurves(), occ::handle<Geom_Curve>(), ...)`,
    /// `cxx:1082-1084`). `UpdateCurves` nulls an existing `BRep_Curve3D`
    /// representation in place and, when the edge has none, appends one holding
    /// the null handle with the range of the last `BRep_GCurve` (`cxx:60-92`);
    /// either way the representation stays present and `BRep_Tool::Curve`
    /// answers null. That presence is load-bearing for
    /// `BRepCheck_Edge::Minimum` (`BRepCheck_Edge.cxx:100-147`): `exist` is set
    /// by the representation, so the null curve raises no `No3DCurve`, and
    /// `myCref` stays null, so a degenerated edge raises no
    /// `InvalidDegeneratedFlag`. `EdgeGeom::curve` is a non-nullable
    /// `Arc<dyn Curve>`, so the null state is carried by
    /// `EdgeGeomCore::curve3d_null`, the flag `edge_curve` already answers
    /// `BRep_Tool::Curve` with; the stored curve keeps whatever a caller that
    /// needs `BRepAdaptor_Curve(edge, face)` would rebuild from the pcurve.
    ///
    /// `D = false` only clears the flag: OCCT restores no curve either.
    pub fn set_degenerated(&self, s: &TopoShape, v: bool) {
        let mut ts = s.tshape.write().unwrap();
        let c = ts.edge_core_mut();
        c.degenerated = v;
        if v {
            c.curve3d_null = true;
        }
    }
}
