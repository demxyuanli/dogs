//! `StepToTopoDS_TranslateEdge`: `EDGE_CURVE` / `ORIENTED_EDGE` resolution and the edge curve sense.
use super::*;

impl<'a> Resolver<'a> {
    /// `StepToTopoDS_TranslateEdge::Init` core for an `EDGE_CURVE` entity id
    /// (`cxx:219-367` bound/degen + NMTool arms + MakeFromCurve3D / Bind).
    ///
    /// OrientedEdge `OE->Orientation()` reverse on NMTool reuse
    /// (`cxx:241-244`, `:259-262`) is applied by [`Self::resolve_oriented_edge`].
    pub(in crate::step) fn resolve_edge(
        &self,
        id: usize,
        rec: &'a Record,
    ) -> Result<TopoShape, String> {
        // `cxx:237-249`: reuse already-bound EC from NMTool.
        {
            let nm = self.nm_tool.borrow();
            if nm.is_active() {
                if let Some(existing) = nm.find(id) {
                    return Ok(existing);
                }
            }
        }
        // `cxx:252-269`: I-DEAS name reuse + RegisterNMEdge.
        // OCCT gates on `IsIDEASCase` only (no `IsActive` here).
        let ec_name = parse_str(&rec.args[0]);
        {
            let mut nm = self.nm_tool.borrow_mut();
            if nm.is_ideas_case() && !ec_name.is_empty() {
                if let Some(existing) = nm.find_name(&ec_name) {
                    nm.register_nm_edge(&existing);
                    return Ok(existing);
                }
            }
        }

        let start_ref = parse_ref(&rec.args[1]).ok_or("EDGE_CURVE: bad start ref")?;
        let end_ref = parse_ref(&rec.args[2]).ok_or("EDGE_CURVE: bad end ref")?;
        // `cxx:275-280`: null EdgeGeometry -> AddFail + TranslateEdgeOther
        // (done=false / non-mapped). Do not invent geometry; callers
        // (`TranslateEdgeLoop` equal-vertex skip, `TranslateFace` continue)
        // recover so FixPeriodicDegenerated / FixMissingSeam can rebuild.
        let curve_ref = match parse_ref(&rec.args[3]) {
            Some(r) => r,
            None => {
                self.warn("FAIL: Geom Curve in EdgeCurve is equal to 0".into());
                return Err("EDGE_CURVE: Geom Curve in EdgeCurve is equal to 0".into());
            }
        };
        // `StepToTopoDS_TranslateEdge.cxx:290-322`: `same_sense` picks which
        // VERTEX is the edge's geometric first / last. `.T.` keeps
        // `edge_start -> edge_end`; `.F.` swaps them, so the projected range
        // and the vertex children both follow the curve's own direction.
        let same_sense = parse_logical(rec.args.get(4).map(String::as_str), true);
        let (first_ref, last_ref) = if same_sense {
            (start_ref, end_ref)
        } else {
            (end_ref, start_ref)
        };
        let phase = phase_on();
        let t_vert = phase.then(std::time::Instant::now);
        let v1 = self.resolve_shape(first_ref)?;
        let v2_shape = self.resolve_shape(last_ref)?;
        if !v1.is_vertex() || !v2_shape.is_vertex() {
            return Err("EDGE_CURVE: endpoints are not vertices".into());
        }
        let mut v1 = Vertex(v1);
        let mut v2 = Vertex(v2_shape);
        // `cxx:311` / `:321`: V1 FORWARD, V2 REVERSED (or same TShape when closed).
        if last_ref == first_ref || occt_topo::topo_tools::is_same(&v1.0, &v2.0) {
            v2 = Vertex(v1.0.oriented(Orientation::Reversed));
        } else {
            v1.0.set_orientation(Orientation::Forward);
            v2.0.set_orientation(Orientation::Reversed);
        }
        add(PhaseKind::EdgeVert, t_vert);
        if std::env::var_os("ZZ_EBIND").is_some() {
            let q1 = GeometryRegistry::global().vertex_point(&v1.0);
            let q2 = GeometryRegistry::global().vertex_point(&v2.0);
            eprintln!(
                "EBIND ec={} first={} last={} ts1={} ts2={} p1={:.12},{:.12},{:.12} p2={:.12},{:.12},{:.12}",
                id,
                first_ref,
                last_ref,
                Arc::as_ptr(&v1.0.tshape) as usize,
                Arc::as_ptr(&v2.0.tshape) as usize,
                q1.x(),
                q1.y(),
                q1.z(),
                q2.x(),
                q2.y(),
                q2.z()
            );
        }

        // `cxx:333-353`: Pcurve-only / SurfaceCurve unwrap / bare 3D curve.
        let t_curve = phase.then(std::time::Instant::now);
        let curve_rec = self.record(curve_ref)?;
        let e = match curve_rec.type_name.as_str() {
            "PCURVE" => {
                // `cxx:333-338`: empty edge + the two vertices; no 3D curve.
                let mut e = Edge::new();
                self.b.add_edge_vertices(&mut e, &v1, &v2);
                e
            }
            other => {
                // SURFACE_CURVE / SEAM_CURVE / INTERSECTION_CURVE unwrap to
                // Curve3d inside `resolve_curve` (`cxx:340-347`); bare 3D is
                // `cxx:349-352`.
                if other == "SURFACE_CURVE"
                    || other == "SEAM_CURVE"
                    || other == "INTERSECTION_CURVE"
                {
                    // Cache associated_geometry for the face-level pcurve pass
                    // (same as resolve_curve's SURFACE_CURVE arm).
                    let _ = self.resolve_curve(curve_ref)?;
                }
                let curve = self.resolve_curve(curve_ref)?;
                add(PhaseKind::EdgeCurve, t_curve);
                // `MakeFromCurve3D` (`TranslateEdge.cxx:433-441`): the projection
                // points are the two endpoint vertices; when the two translated
                // vertices are the same `TopoDS_Shape` (`V1.IsSame(V2)`),
                // `GetCartesianPoints` re-reads them from the EDGE_CURVE's own
                // `edge_start` / `edge_end` vertex geometry (STEP order, i.e.
                // **not** the `same_sense`-swapped order).
                let mut p1 = GeometryRegistry::global().vertex_point(&v1.0);
                let mut p2 = GeometryRegistry::global().vertex_point(&v2.0);
                if occt_topo::topo_tools::is_same(&v1.0, &v2.0) {
                    let raw1 = self.resolve_shape(start_ref)?;
                    let raw2 = self.resolve_shape(end_ref)?;
                    p1 = GeometryRegistry::global().vertex_point(&raw1);
                    p2 = GeometryRegistry::global().vertex_point(&raw2);
                }
                let t_proj = phase.then(std::time::Instant::now);
                let (curve, first, last) = edge_from_curve3d(curve, &p1, &p2);
                // `MakeFromCurve3D` (`TranslateEdge.cxx:452-455`): distance at
                // projected params after `UpdateParam3d` (and any displaced-Line
                // shift).
                let temp1 = curve.d0(first).distance(&GeometryRegistry::global().vertex_point(&v1.0));
                let temp2 = curve.d0(last).distance(&GeometryRegistry::global().vertex_point(&v2.0));
                // `MakeFromCurve3D` (`TranslateEdge.cxx:478-479`): grow vertex
                // tolerance to cover Project residual.
                let t1 = occt_topo::brep_tool::BRepTool::vertex_tolerance(&v1).max(1.000001 * temp1);
                let t2 = occt_topo::brep_tool::BRepTool::vertex_tolerance(&v2).max(1.000001 * temp2);
                v1.set_tolerance(t1);
                v2.set_tolerance(t2);
                add(PhaseKind::EdgeProj, t_proj);

                // `TP->AddFail` / `TP->AddWarning` (`TranslateEdge.cxx:68-117`).
                let mut fail = |msg: String| self.warn(format!("FAIL:{msg}"));
                let mut warn = |msg: String| self.warn(msg);
                let mut bind_vend = |vend: usize, shape: &TopoShape| {
                    self.vertex_bind.borrow_mut().insert(vend, shape.clone());
                };
                let t_make = phase.then(std::time::Instant::now);
                let made = make_from_curve3d_make_edge(
                    &self.b,
                    curve,
                    &v1,
                    &mut v2,
                    first,
                    last,
                    last_ref,
                    &mut bind_vend,
                    &mut fail,
                    &mut warn,
                );
                add(PhaseKind::EdgeMake, t_make);
                match made {
                    MakeFromCurve3dEdge::Edge(e) => e,
                    MakeFromCurve3dEdge::NullSkipped => {
                        return Err("EDGE_CURVE: NULL EDGE, SKIPPED".into());
                    }
                }
            }
        };

        // Remember the edge's curve entity for the face-level pcurve association
        // (a SURFACE_CURVE's pcurve is matched to the face's surface by ref).
        self.edge_curve_ref
            .borrow_mut()
            .insert(Arc::as_ptr(&e.0.tshape) as usize, curve_ref);
        // `cxx:359-368`: `aTool.Bind(EC, E)` is `shape_cache` in `resolve_shape`;
        // NMTool RI / I-DEAS name binds when active.
        {
            let mut nm = self.nm_tool.borrow_mut();
            if nm.is_active() {
                nm.bind(id, &e.0);
                if nm.is_ideas_case() && !ec_name.is_empty() {
                    nm.bind_name(ec_name, &e.0);
                }
            }
        }
        Ok(e.0)
    }

    pub(in crate::step) fn resolve_oriented_edge(&self, rec: &'a Record) -> Result<TopoShape, String> {
        let edge_ref = parse_ref(&rec.args[3]).ok_or("ORIENTED_EDGE: bad edge ref")?;
        let mut s = self.resolve_shape(edge_ref)?;
        // `StepToTopoDS_TranslateEdgeLoop.cxx:546-556`: the occurrence
        // orientation is the ORIENTED_EDGE boolean combined with the
        // EDGE_CURVE's `same_sense`:
        //   FORWARD  when (Orientation && SameSense) || (!Orientation && !SameSense)
        //   REVERSED otherwise.
        // The edge's stored forward direction already follows `same_sense`
        // (`resolve_edge`), so this is the XNOR of the two booleans. Without it
        // an `EDGE_CURVE(...,.F.)` occurrence comes back backwards.
        let ori = parse_logical(rec.args.get(4).map(String::as_str), true);
        let ec_same_sense = self.edge_curve_same_sense(edge_ref);
        s.set_orientation(if ori == ec_same_sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        Ok(s)
    }

    /// `same_sense` of the `EDGE_CURVE` an ORIENTED_EDGE references.
    /// `StepToTopoDS_TranslateEdgeLoop.cxx:306-308` follows a nested
    /// ORIENTED_EDGE down to its EDGE_CURVE (bug #29979). A chain that does not
    /// end at an EDGE_CURVE defaults to `.T.`.
    pub(super) fn edge_curve_same_sense(&self, mut id: usize) -> bool {
        for _ in 0..8 {
            let Ok(rec) = self.record(id) else {
                return true;
            };
            match rec.type_name.as_str() {
                "EDGE_CURVE" => {
                    return parse_logical(rec.args.get(4).map(String::as_str), true);
                }
                "ORIENTED_EDGE" => match parse_ref(&rec.args[3]) {
                    Some(next) => id = next,
                    None => return true,
                },
                _ => return true,
            }
        }
        true
    }
}
