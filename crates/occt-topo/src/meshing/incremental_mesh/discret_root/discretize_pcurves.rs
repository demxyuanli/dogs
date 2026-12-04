//! `IncrementalMesh::discretize_pcurves` — pcurve discretization for a model.

use super::*;
use occt_core::bspl::curve_cache::CurveCache;
use occt_core::gp::GpPnt2d;
use occt_core::precision::PCONFUSION;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;

/// `Geom2dAdaptor_Curve::EvalD0` BSpline arm (`Geom2dAdaptor_Curve.cxx:753-772`).
struct AdaptorCurve2dD0<'a> {
    curve: &'a dyn Curve2d,
    first: f64,
    last: f64,
    cache: Option<CurveCache>,
    poles: Option<Vec<GpPnt2d>>,
}

fn resolve_bspline2d(curve: &dyn Curve2d) -> Option<&Geom2dBSplineCurve> {
    curve
        .bspline2d()
        .or_else(|| curve.trimmed_basis().and_then(|b| b.bspline2d()))
}

impl<'a> AdaptorCurve2dD0<'a> {
    fn new(curve: &'a dyn Curve2d, first: f64, last: f64) -> Self {
        let (cache, poles) = if curve.is_bspline2d() {
            let flat = curve.bspline_knots2d().unwrap_or(&[]);
            let deg = curve.bspline_degree().unwrap_or(0) as i32;
            if !flat.is_empty() && deg >= 0 {
                let poles = curve.poles2d();
                let cache = Some(CurveCache::new_2d(
                    deg,
                    curve.is_periodic(),
                    flat,
                    curve.bspline_weights2d(),
                ));
                (cache, poles)
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };
        Self {
            curve,
            first,
            last,
            cache,
            poles,
        }
    }

    /// `Geom2dAdaptor_Curve::IsBoundary` (`cxx:668-701`) then
    /// `Geom2d_BSplineCurve::LocalD0` (`cxx:753-755` EvalD0 arm).
    fn boundary_local_d0(&self, u: f64) -> Option<GpPnt2d> {
        let bs = resolve_bspline2d(self.curve)?;
        if u != self.first && u != self.last {
            return None;
        }
        // `PosTol = Precision::PConfusion() / 2` (`Geom2dAdaptor_Curve.cxx:69`).
        let pos_tol = PCONFUSION / 2.0;
        let (mut span_start, mut span_finish) = if u == self.first {
            bs.locate_u(self.first, pos_tol)
        } else {
            bs.locate_u(self.last, pos_tol)
        };
        if u == self.first {
            if span_start < 1 {
                span_start = 1;
            }
            if span_start >= span_finish {
                span_finish = span_start + 1;
            }
        } else {
            let nb = bs.nb_knots() as i32;
            if span_finish > nb {
                span_finish = nb;
            }
            if span_start >= span_finish {
                span_start = span_finish - 1;
            }
        }
        Some(bs.local_d0(u, span_start, span_finish))
    }

    fn d0(&mut self, u: f64) -> GpPnt2d {
        // `Geom2dAdaptor_Curve::EvalD0` BSpline arm (`cxx:746-765`):
        // IsBoundary -> LocalD0; else CurveCache (rebuild when invalid).
        if let Some(p) = self.boundary_local_d0(u) {
            return p;
        }
        let Some(cache) = self.cache.as_mut() else {
            return self.curve.d0(u);
        };
        let Some(poles) = self.poles.as_ref() else {
            return self.curve.d0(u);
        };
        let flat = self.curve.bspline_knots2d().unwrap_or(&[]);
        let weights = self.curve.bspline_weights2d();
        if !cache.is_cache_valid(u) {
            cache.build_cache_2d(u, flat, poles, weights);
        }
        cache.d0_2d(u)
    }
}

impl IncrementalMesh {
    /// Discretize every edge's 3D curve once (the shared 3D polyline, OCCT
    /// `BRepMesh_EdgeDiscret::Tessellate3d`) and mirror its parameters into each
    /// pcurve (`Tessellate2d`), so the 2D and 3D boundary points stay aligned and
    /// adjacent faces meet exactly on a shared edge.
    pub(crate) fn discretize_pcurves(
        &self,
        model: &mut MeshModel,
        min_size: f64,
    ) -> Result<(), String> {
        // Collect the pcurve jobs first (an immutable pass), then populate
        // (a mutable pass) so `model` is never borrowed twice at once.
        let mut jobs: Vec<(usize, usize, Edge, Face, usize, f64, f64)> = Vec::new();
        for i in 0..model.edges_nb() {
            let edge = model.edge(i)?;
            // The pcurve is a property of the (edge, face) pair in the edge's
            // *natural* curve direction, independent of how a wire orients it;
            // the wire orientation is applied later when the boundary UV is
            // collected. The 3D parameter range is computed on the Forward edge
            // (`a -> b`), but each pcurve carries its own wire orientation — a
            // seam edge has a Forward and a Reversed pcurve on the same face,
            // and `make_pcurve_full` selects the matching side from it.
            let fwd_edge = Edge(edge.edge().0.oriented(Orientation::Forward));
            let (a, b) = BRepTool::edge_parameters(&fwd_edge);
            if !(a.is_finite() && b.is_finite() && b - a >= 1e-15) {
                continue;
            }
            for p in 0..edge.pcurves_nb() {
                let face_index = edge.pcurve(p)?.face();
                let topo_face = model.face(face_index)?.face().clone();
                // Wire-occurrence location (not MeshEdge's first-seen edge): a
                // prism side reuses one profile TShape for bottom and top.
                let oriented_edge = edge.pcurve(p)?.occurrence().clone();
                jobs.push((i, p, oriented_edge, topo_face, face_index, a, b));
            }
        }

        // Tessellate each edge's 3D curve once (cached), then reuse its parameter
        // sequence for every pcurve of that edge.
        let mut edge_params: HashMap<usize, Vec<f64>> = HashMap::new();
        for (edge_index, pcurve_index, topo_edge, topo_face, pc_face, a, b) in jobs {
            let params = match edge_params.get(&edge_index) {
                Some(p) => p.clone(),
                None => {
                    // `BRepMesh_EdgeDiscret::process` computes the edge's
                    // deflection (`BRepMesh_Deflection::ComputeDeflection`) before
                    // tessellating its 3D curve. `EdgeAmplifier` already lowered
                    // the stored deflection (`BRepMesh_ModelHealer.cxx:56-57`);
                    // do not overwrite it.
                    if !model.edge(edge_index)?.is_status(MeshStatus::REMESH) {
                        ModelPreProcessor::compute_edge_deflection(
                            model,
                            edge_index,
                            &self.parameters,
                        )?;
                    }
                    // `BRepMesh_EdgeDiscret::process` (`cxx:113-126`):
                    // CheckAndUpdateFlags on every pcurve before tessellation.
                    let n_pc_flags = model.edge(edge_index)?.pcurves_nb();
                    for p in 0..n_pc_flags {
                        let face_index = model.edge(edge_index)?.pcurve(p)?.face();
                        let topo_face = model.face(face_index)?.face().clone();
                        ShapeTool::check_and_update_flags(
                            model.edge_mut(edge_index)?,
                            &topo_face,
                        );
                    }
                    // `BRepAdaptor_Curve::Initialize` (`BRepAdaptor_Curve.cxx:87-106`):
                    // a null 3D curve loads `Adaptor3d_CurveOnSurface` from the
                    // first pcurve. Degenerated edges (cone apex) are stored
                    // that way by `BRepTools_ShapeSet`.
                    let curve = if let Some(c) = model.edge(edge_index)?.curve() {
                        // `BRepAdaptor_Curve` carries `myTrsf` = the `L` of
                        // `BRep_Tool::Curve(E, L)` (`BRepAdaptor_Curve.cxx:87-106`),
                        // i.e. `E.Location() * myCurve->Location()`, and
                        // `Tessellate3d` replaces the ends with `BRep_Tool::Pnt`
                        // (world). The interior samples must therefore be in the
                        // same frame: a shape that reuses its generating curve
                        // under a translation location (`BRepSweep_Translation`
                        // `myCopy == false`) keeps the curve local and places it
                        // with the instance, so sampling `geom.curve` directly
                        // would put the interiors back at the origin.
                        let composed = crate::tgeometry::GeometryRegistry::global()
                            .edge_curve_with_location(&model.edge(edge_index)?.edge().0)
                            .map(|(_, l)| l)
                            .unwrap_or_else(occt_core::toploc::TopLocLocation::identity);
                        if composed.is_identity() {
                            c
                        } else {
                            std::sync::Arc::from(c.transformed(&composed.transformation()))
                        }
                    } else {
                        let (face_index, oriented) = {
                            let edge = model.edge(edge_index)?;
                            let pc = edge.pcurve(0)?;
                            (pc.face(), pc.occurrence().clone())
                        };
                        let topo_face = model.face(face_index)?.face().clone();
                        let c2 = crate::pcurve_full::make_pcurve_full(&oriented, &topo_face)
                            .map_err(|e| {
                                format!(
                                    "IncrementalMesh::discretize_pcurves: edge {edge_index} has no 3D curve ({e})"
                                )
                            })?;
                        let surface = BRepTool::face_surface_world(&topo_face).ok_or_else(|| {
                            format!(
                                "IncrementalMesh::discretize_pcurves: edge {edge_index} has no 3D curve"
                            )
                        })?;
                        let (pf, pl) =
                            crate::boptools_2d::curve_on_surface_range(&oriented, &topo_face)
                                .map(|(_, f, l)| (f, l))
                                .unwrap_or((a, b));
                        std::sync::Arc::new(CurveOnSurface::new(c2, surface, pf, pl))
                            as std::sync::Arc<dyn occt_geom::Curve>
                    };
                    let (mut def, ang, degenerated, is_free, same_param, same_range, ori) = {
                        let e = model.edge(edge_index)?;
                        // `BRepMesh_CurveTessellator::init`: both linear and angular
                        // deflections are halved (`BRepMesh_CurveTessellator.cxx:73-74`).
                        (
                            (0.5 * e.deflection()).max(1e-9),
                            0.5 * e.angular_deflection(),
                            e.is_degenerated(),
                            e.is_free(),
                            e.same_param(),
                            e.same_range(),
                            e.edge().0.orientation(),
                        )
                    };
                    // INTERNAL edges take an extra half on the linear term (`cxx:75-77`).
                    if ori == Orientation::Internal {
                        def = (0.5 * def).max(1e-9);
                    }
                    // `CreateEdgeTessellator` (`BRepMesh_EdgeDiscret.cxx:57-63`):
                    // !SameParam uses `BRepAdaptor_Curve(edge, face)`.
                    let mut cos_value: Option<(
                        std::sync::Arc<dyn occt_geom2d::curve::Curve2d>,
                        std::sync::Arc<dyn occt_geom::Surface>,
                    )> = None;
                    let (tess_curve, tess_first, tess_last) = if !is_free && !same_param {
                        let (face_index, oriented) = {
                            let pc = model.edge(edge_index)?.pcurve(0)?;
                            (pc.face(), pc.occurrence().clone())
                        };
                        let topo_face = model.face(face_index)?.face().clone();
                        match (
                            crate::pcurve_full::make_pcurve_full(&oriented, &topo_face),
                            BRepTool::face_surface_world(&topo_face),
                        ) {
                            (Ok(c2), Some(s)) => {
                                // `BRepAdaptor_Curve(E,F)` loads the pcurve on
                                // the COS representation range (`BRep_GCurve`
                                // First/Last after CheckPCurves clamp).
                                let (pf, pl) = crate::boptools_2d::curve_on_surface_range(
                                    &oriented,
                                    &topo_face,
                                )
                                .map(|(_, f, l)| (f, l))
                                .unwrap_or((a, b));
                                cos_value = Some((c2.clone(), s.clone()));
                                (
                                    std::sync::Arc::new(CurveOnSurface::new(c2, s, pf, pl))
                                        as std::sync::Arc<dyn occt_geom::Curve>,
                                    pf,
                                    pl,
                                )
                            }
                            _ => (curve.clone(), a, b),
                        }
                    } else {
                        (curve.clone(), a, b)
                    };
                    let min_pts = tessellator_min_points(tess_curve.as_ref());
                    let tess_edge = model.edge(edge_index)?.edge().clone();
                    let probe_kind = crate::debug_flags::value("EDEFPROBE").map(|spec| {
                        let d1a = tess_curve.d1(tess_first);
                        let d2a = tess_curve.d2(tess_first);
                        let d2b = tess_curve.d2(tess_last);
                        (
                            spec.trim().to_string(),
                            tess_curve.is_line(),
                            tess_curve.circle_radius(),
                            tess_curve
                                .bspline_poles()
                                .or_else(|| tess_curve.bezier_poles())
                                .map(|p| p.len())
                                .unwrap_or(0),
                            [
                                d1a.1.magnitude(),
                                d2a.1.magnitude(),
                                d2a.2.magnitude(),
                                d2b.1.magnitude(),
                                d2b.2.magnitude(),
                            ],
                            tess_curve.period(),
                            [
                                tess_curve.trim_basis().is_some() as u32,
                                tess_curve.offset_curve().is_some() as u32,
                                tess_curve.bezier_poles().map(|p| p.len()).unwrap_or(0) as u32,
                                tess_curve.nurbs_degree().unwrap_or(0) as u32,
                                tess_curve.bspline_knots().map(|k| k.len()).unwrap_or(0) as u32,
                                tess_curve.continuity() as u32,
                                tess_curve.parameter_intervals(6).len() as u32,
                                tess_curve.is_geom_trimmed() as u32,
                                tess_curve.untrimmed_basis().is_some() as u32,
                                tess_curve.is_periodic() as u32,
                                tess_curve.nb_intervals(6) as u32,
                            ],
                            [
                                tess_curve.first_parameter(),
                                tess_curve.last_parameter(),
                                tess_curve.d2(0.5 * (tess_first + tess_last)).2.magnitude(),
                            ],
                            tess_curve.untrimmed_basis().map(|(b, f, l)| {
                                [
                                    f,
                                    l,
                                    b.period(),
                                    b.bspline_poles().map(|p| p.len()).unwrap_or(0) as f64,
                                    b.nurbs_degree().unwrap_or(0) as f64,
                                    b.d2(f).2.magnitude(),
                                    b.continuity() as f64,
                                ]
                            }),
                            {
                                let mut row = Vec::new();
                                for k in 0..3 {
                                    let u = tess_first + (tess_last - tess_first) * (k as f64 / 3.0);
                                    let (p, d1) = tess_curve.d1(u);
                                    let d2 = tess_curve.d2(u).2;
                                    row.push([p.x(), p.y(), p.z(), d1.x(), d1.y(), d1.z(), d2.x(), d2.y(), d2.z()]);
                                }
                                row
                            },
                        )
                    });
                    let mut tess = CurveTessellator::from_range_angular_min(
                        tess_curve,
                        tess_first,
                        tess_last,
                        def,
                        ang,
                        min_pts,
                        min_size,
                    );
                    tess.add_internal_vertices(&tess_edge);
                    let mut tess_params = tess.params().to_vec();
                    // `EDEFPROBE`: the tessellator inputs and the resulting step
                    // statistics, so a per-edge diff against the OCCT probe's
                    // `--uv` (`defl= ang= type= n3d=`) can name the deviating
                    // input instead of guessing from the point list.
                    if let Some((spec, is_line, radius, poles, dmags, period, kinds, own, basis, evals)) =
                        probe_kind.as_ref()
                    {
                        if spec == &edge_index.to_string() || spec == "*" {
                            let mut pc_faces: Vec<usize> = Vec::new();
                            if let Ok(em) = model.edge(edge_index) {
                                for p in 0..em.pcurves_nb() {
                                    if let Ok(pc) = em.pcurve(p) {
                                        pc_faces.push(pc.face());
                                    }
                                }
                            }
                            for (k, row) in evals.iter().enumerate() {
                                eprintln!("EDEFEVAL edge={edge_index} k={k} p={:?} d1={:?} d2={:?}", &row[0..3], &row[3..6], &row[6..9]);
                            }
                            let steps: Vec<f64> = tess_params
                                .windows(2)
                                .map(|w| w[1] - w[0])
                                .collect();
                            let step_min = steps.iter().copied().fold(f64::INFINITY, f64::min);
                            let step_max = steps.iter().copied().fold(0.0f64, f64::max);
                            eprintln!(
                                "EDEFPROBE edge={edge_index} pcf={pc_faces:?} defl={def:.17e} ang={ang:.17e} min_pts={min_pts} min_size={min_size:.17e} same_param={same_param} same_range={same_range} free={is_free} cos={} range=[{tess_first:.17e},{tess_last:.17e}] line={is_line} radius={radius:?} poles={poles} period={period:.17e} d=[{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}] kinds={kinds:?} own=[{:.17e},{:.17e},{:.6e}] basis={basis:?} n={} step=[{step_min:.17e},{step_max:.17e}] first_steps={:?}",
                                cos_value.is_some(),
                                own[0],
                                own[1],
                                own[2],
                                dmags[0],
                                dmags[1],
                                dmags[2],
                                dmags[3],
                                dmags[4],
                                tess_params.len(),
                                &steps[..steps.len().min(4)]
                            );
                        }
                    }
                    // `splitByDeflection2d` (`BRepMesh_CurveTessellator.cxx:157-188`).
                    if !is_free && same_param && same_range && tess_params.len() > 1 {
                        let mut pcs = Vec::new();
                        let n_pc = model.edge(edge_index)?.pcurves_nb();
                        for p in 0..n_pc {
                            let (face_index, oriented) = {
                                let pc = model.edge(edge_index)?.pcurve(p)?;
                                (pc.face(), pc.occurrence().clone())
                            };
                            let topo_face = model.face(face_index)?.face().clone();
                            if let (Ok(c2), Some(s)) = (
                                crate::pcurve_full::make_pcurve_full(&oriented, &topo_face),
                                BRepTool::face_surface_world(&topo_face),
                            ) {
                                pcs.push((c2, s));
                            }
                        }
                        split_by_deflection2d(
                            curve.as_ref(),
                            &mut tess_params,
                            &pcs,
                            def,
                            min_size,
                        );
                    }
                    // Store the shared 3D polyline. OCCT `Tessellate3d(theUpdateEnds=true)`
                    // replaces the two end points with the exact vertex points
                    // (`BRep_Tool::Pnt`) of the edge in its natural (Forward)
                    // curve direction — not the pcurve's wire orientation.
                    // Degenerated edges skip interior tessellator points
                    // (`BRepMesh_EdgeDiscret.cxx:250-270`).
                    let natural = Edge(model.edge(edge_index)?.edge().0.oriented(Orientation::Forward));
                    let (first_vertex, last_vertex) =
                        crate::topo_tools::edge_vertices(&natural);
                    let first_pnt = first_vertex.as_ref().map(|v| BRepTool::vertex_point_world(v));
                    let last_pnt = last_vertex.as_ref().map(|v| BRepTool::vertex_point_world(v));
                    let edge_tol = BRepTool::edge_tolerance(&model.edge(edge_index)?.edge());
                    let em = model.edge_mut(edge_index)?;
                    em.discretization_mut().clear(false);
                    let n = tess_params.len();
                    let keep: Vec<usize> = if degenerated && n >= 2 {
                        vec![0, n - 1]
                    } else {
                        let mut idxs: Vec<usize> = (0..n).collect();
                        // `Tessellate3d` (`cxx:256-259`): drop interiors that
                        // `CurveTessellator::Value` rejects.
                        if let Some((c2, s)) = cos_value.as_ref() {
                            idxs.retain(|&k| {
                                if k == 0 || k + 1 == n {
                                    return true;
                                }
                                let t = tess_params[k];
                                let p = curve.d0(t);
                                curve_tessellator_value_ok(
                                    c2.as_ref(),
                                    s.as_ref(),
                                    t,
                                    &p,
                                    edge_tol,
                                )
                            });
                        }
                        idxs
                    };
                    let mut params = Vec::with_capacity(keep.len());
                    for &k in &keep {
                        let t = tess_params[k];
                        let p = if k == 0 {
                            first_pnt.unwrap_or_else(|| curve.d0(t))
                        } else if k == n - 1 {
                            last_pnt.unwrap_or_else(|| curve.d0(t))
                        } else {
                            curve.d0(t)
                        };
                        em.discretization_mut().add_point(p, t);
                        params.push(t);
                    }
                    edge_params.insert(edge_index, params.clone());
                    params
                }
            };

            let pc = crate::pcurve_full::make_pcurve_full(&topo_edge, &topo_face)
                .map_err(|e| format!("IncrementalMesh::discretize_pcurves: {e}"))?;
            // `BRepMesh_EdgeDiscret::Tessellate2d` + `EdgeParameterProvider`: the
            // pcurve parameter is found by projecting the edge's 3D polyline point
            // onto the surface and then onto the pcurve (a non-SameParameter STEP
            // edge's 3D curve may lie off the surface). The 3D polyline was stored
            // above, so read it back for the projection.
            let surface = BRepTool::face_surface_world(&topo_face).ok_or_else(|| {
                "IncrementalMesh::discretize_pcurves: face has no surface".to_string()
            })?;
            let same_param = model.edge(edge_index)?.same_param();
            let (discretization, pcurve) =
                model.edge_discretization_and_pcurve_mut(edge_index, pcurve_index)?;
            let pts3d = discretization.points();
            pcurve.clear(false);
            let _pcurve_face = pcurve.face();
            // The pcurve's parameter range over this edge. A bounded curve is its
            // own `[first, last]`; an unbounded line's range is the arc length
            // between the edge's vertices projected onto the surface then the
            // pcurve (`BRep_Builder::UpdateEdge`).
            // `BRepAdaptor_Curve(E,F).First/Last` is COS range (`hxx:77-84`).
            // After RemovePCurves, `BRep_Tool.cxx:367-372` CurveOnPlane sets
            // First/Last to the 3D `f,l`, not `Geom2dCircle` `[0, 2pi]`.
            let (pf, pl) = if let Some((_, f, l)) =
                crate::boptools_2d::curve_on_surface_range(&topo_edge, &topo_face)
            {
                if f.is_finite() && l.is_finite() {
                    (f, l)
                } else if a.is_finite() && b.is_finite() && b > a {
                    (a, b)
                } else if pc.first_parameter().is_finite() && pc.last_parameter().is_finite() {
                    (pc.first_parameter(), pc.last_parameter())
                } else {
                    (a, b)
                }
            } else if a.is_finite() && b.is_finite() && b > a {
                // Bounded 3D curve (circle / B-spline / trimmed line) whose pcurve
                // is unbounded (a 2D line): the pcurve is parameterized over the
                // edge's own range (`SameParameter`), so use `[a, b]` directly.
                // Projecting the vertices collapses for a *closed* edge whose two
                // vertices coincide (a torus minor seam's inner point), which would
                // shrink the pcurve parameter range to a single value.
                (a, b)
            } else if pc.first_parameter().is_finite() && pc.last_parameter().is_finite() {
                (pc.first_parameter(), pc.last_parameter())
            } else {
                let proj = |v: Option<crate::shape::Vertex>| -> Option<f64> {
                    let p = BRepTool::vertex_point_world(&v?);
                    let pr =
                        occt_geom::geom_api::project_point_on_surface(surface.as_ref(), &p, 1e-7)?;
                    Some(crate::pcurve_full::project_uv_on_curve2d(
                        pc.as_ref(),
                        GpPnt2d::new(pr.u, pr.v),
                    ))
                };
                let (v1, v2) = crate::topo_tools::edge_vertices(&topo_edge);
                match (proj(v1), proj(v2)) {
                    (Some(u1), Some(u2)) => (u1.min(u2), u1.max(u2)),
                    _ => (a, b),
                }
            };
            // TEMP PC2D: the port's own pcurve definition for this edge, in the
            // same shape as the OCCT probe's `OCCTPC2D` line.
            if crate::debug_flags::pc2d() {
                let mid = 0.5 * (pf + pl);
                let a0 = pc.d0(pf);
                let am = pc.d0(mid);
                let a1 = pc.d0(pl);
                eprintln!(
                    "PC2D e={edge_index} pc={pcurve_index} type={} f={:.17e} l={:.17e} pf=({:.17e},{:.17e}) pm=({:.17e},{:.17e}) pl=({:.17e},{:.17e})",
                    std::any::type_name_of_val(pc.as_ref()),
                    pf,
                    pl,
                    a0.x(),
                    a0.y(),
                    am.x(),
                    am.y(),
                    a1.x(),
                    a1.y()
                );
            }
            // TEMP T-191 PCDEF: the port's own 2-D curve definition, in the same
            // format as the OCCT probe's `--pcdef` dump, so the two can be diffed
            // pole by pole.
            if crate::debug_flags::pc_def() {
                eprintln!(
                    "PCDEF f={pc_face} e={edge_index} pc={pcurve_index} edge={:p} type={} pf={:.17e} pl={:.17e}",
                    std::sync::Arc::as_ptr(&topo_edge.0.tshape),
                    std::any::type_name_of_val(pc.as_ref()),
                    pc.first_parameter(),
                    pc.last_parameter()
                );
                let trimmed = pc.trimmed_basis().is_some();
                let offs = pc.offset_basis().is_some();
                let knots2d = pc.bspline_knots2d().map(|k| k.len());
                let dist = pc.bspline_distinct_knots_mults().map(|(k, m)| (k.len(), m));
                let copy_bs = pc.bspline_copy2d().is_some();
                eprintln!(
                    "PCDEF  kind trimmed={trimmed} offset={offs} deg={:?} knots2d={knots2d:?} dist={dist:?} copybs={copy_bs}",
                    pc.bspline_degree()
                );
                {
                    let f = pc.first_parameter();
                    let l = pc.last_parameter();
                    let mut s = String::new();
                    for k in 0..=4 {
                        let u = f + (l - f) * (k as f64) / 4.0;
                        let p = pc.d0(u);
                        s.push_str(&format!(" [{k}]{:.17e},{:.17e}", p.x(), p.y()));
                    }
                    eprintln!("PCDEF  val{s}");
                }
                if let Some(b) = pc.bspline_copy2d() {
                    eprintln!(
                        "PCDEF  degree={} npoles={} nknots={} periodic={} rational={} flatlen={}",
                        b.degree,
                        b.xs.len(),
                        b.flat_knots().len(),
                        b.periodic as i32,
                        b.weights.is_some() as i32,
                        b.flat_knots().len()
                    );
                    for i in 0..b.xs.len() {
                        eprintln!(
                            "PCDEF  pole[{}]={:.17e},{:.17e}",
                            i + 1,
                            b.xs[i],
                            b.ys[i]
                        );
                    }
                    if let Some((knots, mults)) = pc.bspline_distinct_knots_mults() {
                        for i in 0..knots.len() {
                            eprintln!(
                                "PCDEF  knot[{}]={:.17e} m={}",
                                i + 1,
                                knots[i],
                                mults[i]
                            );
                        }
                    }
                    let mut flat = String::new();
                    for k in b.flat_knots() {
                        flat.push_str(&format!("{k:.17e},"));
                    }
                    eprintln!("PCDEF  flat={flat}");
                }
            }
            // TEMP EINFO: edge/pcurve provenance for the determinism hunt.
            if let Some(spec) = crate::debug_flags::value("EINFO") {
                let wanted: Vec<usize> = spec
                    .split(',')
                    .filter_map(|s| s.trim().parse::<usize>().ok())
                    .collect();
                let all = spec.trim().eq_ignore_ascii_case("ALL")
                    || spec
                        .split(',')
                        .any(|s| s.trim().eq_ignore_ascii_case("ALL"));
                if all || wanted.contains(&edge_index) {
                    let reg = crate::tgeometry::GeometryRegistry::global();
                    let face_key = crate::tgeometry::GeometryRegistry::shape_key(&topo_face.0);
                    let (ea, eb) = reg.edge_parameters(&topo_edge.0);
                    let c3 = reg.edge_curve(&topo_edge.0);
                    let c3kind = match c3.as_ref() {
                        None => "none",
                        Some(c) if c.is_line() => "line",
                        Some(c) if c.gp_circ().is_some() => "circle",
                        Some(c) if c.nurbs_degree().is_some() => "bspline",
                        Some(_) => "other",
                    };
                    let (c3f, c3l) = c3
                        .as_ref()
                        .map(|c| (c.first_parameter(), c.last_parameter()))
                        .unwrap_or((f64::NAN, f64::NAN));
                    let nstored = reg.edge_pcurves(&topo_edge.0, face_key).len();
                    let crange = reg.pcurve_range(&topo_edge.0, face_key);
                    let pckind = if pc.is_geom2d_line() {
                        "line2d"
                    } else if pc.is_bspline2d() {
                        "bspline2d"
                    } else {
                        "other2d"
                    };
                    let p3_tip = pts3d.first().copied();
                    let tip_xyz = p3_tip
                        .map(|p| format!("({:.17e},{:.17e},{:.17e})", p.x(), p.y(), p.z()))
                        .unwrap_or_else(|| "none".into());
                    let pc_at_pcf = pc.d0(pc.first_parameter());
                    let pc_at_ea = pc.d0(ea);
                    let mut ad = AdaptorCurve2dD0::new(pc.as_ref(), pf, pl);
                    let ad_at_ea = ad.d0(ea);
                    let occ_t = 4.1109500656779501_f64;
                    let mut ad_occ = AdaptorCurve2dD0::new(pc.as_ref(), occ_t, pl);
                    let ad_at_occ = ad_occ.d0(occ_t);
                    let pc_at_occ = pc.d0(occ_t);
                    eprintln!(
                        "EINFO f={pc_face} e={edge_index} pc={pcurve_index} same={same_param} ea={ea:.17e} eb={eb:.17e} c3f={c3f:.17e} c3l={c3l:.17e} pf={pf:.17e} pl={pl:.17e} pcf={:.17e} pcl={:.17e} nstored={nstored} crange={crange:?} c3={c3kind} pc2={pckind} deg={:?} skind={:?} uper={} vper={} urange={:?} vrange={:?} nparam={} t0={:.17e} t1={:.17e} p3={tip_xyz} pcatpcf=({:.17e},{:.17e}) pcatea=({:.17e},{:.17e}) adea=({:.17e},{:.17e}) adocc=({:.17e},{:.17e}) pcocc=({:.17e},{:.17e})",
                        pc.first_parameter(),
                        pc.last_parameter(),
                        pc.bspline_degree(),
                        crate::pcurve_full::classify_surface_kind(surface.as_ref()),
                        surface.is_u_periodic(),
                        surface.is_v_periodic(),
                        surface.u_range(),
                        surface.v_range(),
                        params.len(),
                        params.first().copied().unwrap_or(f64::NAN),
                        params.last().copied().unwrap_or(f64::NAN),
                        pc_at_pcf.x(),
                        pc_at_pcf.y(),
                        pc_at_ea.x(),
                        pc_at_ea.y(),
                        ad_at_ea.x(),
                        ad_at_ea.y(),
                        ad_at_occ.x(),
                        ad_at_occ.y(),
                        pc_at_occ.x(),
                        pc_at_occ.y(),
                    );
                }
            }
            let mut provider = if same_param {
                EdgeParameterProvider::new(pf, pl)
            } else {
                let old_first = params.first().copied().unwrap_or(a);
                let old_last = params.last().copied().unwrap_or(b);
                EdgeParameterProvider::with_stored(pf, pl, old_first, old_last)
            };
            let cos = CurveOnSurface::new(pc.clone(), surface.clone(), pf, pl);
            let mut pc_d0 = AdaptorCurve2dD0::new(pc.as_ref(), pf, pl);
            for (&t, p3d) in params.iter().zip(pts3d.iter()) {
                // `BRepMesh_EdgeParameterProvider::Parameter` (`hxx:109-139`)
                // + `Tessellate2d` (`BRepMesh_EdgeDiscret.cxx:312-317`).
                let u = provider.parameter_of(t, p3d, &cos);
                pcurve.add_point(pc_d0.d0(u), t);
            }
            // TEMP PCW: full precision pcurve point dump, to be lined up with
            // the OCCT probe's `OCCTEPC w= e= pcId= k= u= v= t=` entries.
            if crate::debug_flags::pcw() {
                let n_pc = pcurve.parameters_nb();
                for k in 0..n_pc {
                    let p = pcurve.point(k)?;
                    let t = pcurve.parameter(k)?;
                    eprintln!(
                        "PCW f={pc_face} e={edge_index} pc={pcurve_index} k={k} u={:.17e} v={:.17e} t={:.17e}",
                        p.x(),                        p.y(),
                        t
                    );
                }
            }
        }
        if let Some(spec) = crate::debug_flags::value("EPROBE") {
            let parts: Vec<f64> =
                spec.split(',').filter_map(|s| s.trim().parse().ok()).collect();
            if parts.len() == 4 {
                for i in 0..model.edges_nb() {
                    let e = model.edge(i)?;
                    let pts = e.discretization().points();
                    let hit = pts.iter().any(|p| {
                        (p.x() - parts[0]).abs() <= parts[3]
                            && (p.y() - parts[1]).abs() <= parts[3]
                            && (p.z() - parts[2]).abs() <= parts[3]
                    });
                    if hit {
                        eprintln!(
                            "EPROBE edge={} np3d={} defl={:e} pcurves={} same_param={} free={}",
                            i,
                            pts.len(),
                            e.deflection(),
                            e.pcurves_nb(),
                            e.same_param(),
                            e.is_free()
                        );
                        for p in 0..e.pcurves_nb() {
                            let pc = e.pcurve(p)?;
                            eprintln!(
                                "EPROBE   pc={} face={} ori={:?} n={} interior={}",
                                p,
                                pc.face(),
                                pc.orientation(),
                                pc.parameters_nb(),
                                pc.is_internal()
                            );
                            eprint!("EPROBE   uv=");
                            for (i, uv) in pc.points().iter().enumerate() {
                                if i > 0 {
                                    eprint!(";");
                                }
                                eprint!("{:.17e},{:.17e}", uv.x(), uv.y());
                            }
                            eprintln!();
                            eprint!("EPROBE   tt=");
                            for (i, t) in pc.parameters().iter().enumerate() {
                                if i > 0 {
                                    eprint!(";");
                                }
                                eprint!("{:.17e}", t);
                            }
                            eprintln!();
                        }
                        eprintln!("EPROBE   pts={:?}", &pts[..pts.len().min(40)]);
                    }
                }
            }
        }
        Ok(())
    }

}
