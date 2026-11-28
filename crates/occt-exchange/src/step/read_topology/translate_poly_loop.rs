//! `StepToTopoDS_TranslatePolyLoop` (`StepToTopoDS_TranslatePolyLoop.cxx`).
use super::*;
use occt_core::precision::CONFUSION;
use occt_topo::brep_builder_update_vertex::update_vertex_on_edge;
use occt_topo::shhealing::ShapeAnalysisSurface;

use crate::step::step_to_topo_ds::PointPair;

impl<'a> Resolver<'a> {
    /// `StepToTopoDS_TranslatePolyLoop::Init` (`cxx:66-203`).
    ///
    /// Called from `TranslateFace` with the face being built (`cxx:669-677`).
    /// `geom_surf` / `topo_face` supply `ValueOfUV` and `UpdateEdge` context.
    pub(in crate::step) fn resolve_poly_loop(
        &self,
        pl_id: usize,
        rec: &'a Record,
        geom_surf: &Arc<dyn Surface>,
        topo_face: &Face,
    ) -> Result<TopoShape, String> {
        // `cxx:72` / `:197-201`: already bound → Find as Wire.
        if let Some(s) = self.shape_cache.borrow().get(&pl_id) {
            return Ok(s.clone());
        }

        // `cxx:89-93`: FacetedBRep expects a plane; non-planar still continues
        // after AddFail.
        if geom_surf.gp_pln().is_none() {
            self.warn(format!(
                "POLY_LOOP #{pl_id}: Surface not planar in a FacetedBRep !"
            ));
        }

        let mut stsu = ShapeAnalysisSurface::new(geom_surf.clone());
        let polygon = parse_ref_list(rec.args.get(1).map(String::as_str).unwrap_or("()"));
        if polygon.is_empty() {
            return Err(format!("POLY_LOOP #{pl_id}: empty polygon"));
        }
        // `cxx:96-105`: copy polygon and close with first point.
        let mut poly = polygon.clone();
        poly.push(polygon[0]);
        let nb = poly.len();

        let p1_id = poly[0];
        let gp1 = self.resolve_point(p1_id)?;
        let mut v1 = {
            let mut tool = self.poly_tool.borrow_mut();
            if tool.is_vertex_bound(p1_id) {
                tool.find_vertex(p1_id)
                    .ok_or_else(|| format!("POLY_LOOP: missing bound vertex #{p1_id}"))?
            } else {
                let v = self.b.make_vertex(gp1, CONFUSION);
                tool.bind_vertex(p1_id, &v);
                v
            }
        };

        let mut edges: Vec<Edge> = Vec::new();
        let mut gp1 = gp1;
        let mut p1_id = p1_id;

        // `cxx:118-190`.
        for i in 1..nb {
            let p2_id = poly[i];
            // `cxx:121-124`: skip coincident consecutive STEP points.
            if p1_id == p2_id {
                continue;
            }
            let pp = PointPair::new(p1_id, p2_id);
            let gp2 = self.resolve_point(p2_id)?;
            let isbound = self.poly_tool.borrow().is_edge_bound(pp);
            let mut e;
            let v2;
            if !isbound {
                v2 = {
                    let mut tool = self.poly_tool.borrow_mut();
                    if tool.is_vertex_bound(p2_id) {
                        tool.find_vertex(p2_id)
                            .ok_or_else(|| format!("POLY_LOOP: missing bound vertex #{p2_id}"))?
                    } else {
                        let v = self.b.make_vertex(gp2, CONFUSION);
                        tool.bind_vertex(p2_id, &v);
                        v
                    }
                };
                let vec = GpVec::from_pnts(&gp1, &gp2);
                let dir = GpDir::from_vec(&vec).map_err(|e| {
                    format!("POLY_LOOP #{pl_id}: zero-length segment #{p1_id}-#{p2_id}: {e}")
                })?;
                let line = Arc::new(GeomLine::from_pnt_dir(gp1, dir));
                e = self.b.make_edge(line, 0.0, vec.magnitude());
                // `cxx:143-146`: V1 FORWARD, V2 REVERSED.
                let mut vf = v1.clone();
                vf.0.set_orientation(Orientation::Forward);
                let mut vr = v2.clone();
                vr.0.set_orientation(Orientation::Reversed);
                self.b.add(&mut e.0, &vf.0);
                self.b.add(&mut e.0, &vr.0);
                let magn = vec.magnitude();
                // `cxx:148-149`: UpdateVertex(V1, 0, E, 0) / (V2, Magn, E, 0).
                let _ = update_vertex_on_edge(&v1.0, 0.0, &e.0, 0.0);
                let _ = update_vertex_on_edge(&v2.0, magn, &e.0, 0.0);
            } else {
                let bound = self
                    .poly_tool
                    .borrow()
                    .find_edge(pp)
                    .ok_or_else(|| format!("POLY_LOOP: missing bound edge for pair"))?;
                e = bound;
                // `cxx:158-161`: first face FORWARD → reverse shared edge.
                if topo_face.0.orientation() == Orientation::Forward {
                    e.0.reverse();
                }
                v2 = self
                    .poly_tool
                    .borrow()
                    .find_vertex(p2_id)
                    .ok_or_else(|| format!("POLY_LOOP: FindVertex #{p2_id}"))?;
            }

            // `cxx:164-175`: pcurve from ValueOfUV.
            let v2p1 = stsu.value_of_uv(&gp1, self.precision());
            let v2p2 = stsu.value_of_uv(&gp2, self.precision());
            let l2d: Arc<dyn Curve2d> = if e.0.orientation() == Orientation::Forward {
                let v2d = GpVec2d::new(v2p2.x() - v2p1.x(), v2p2.y() - v2p1.y());
                let d2d = GpDir2d::from_vec2d(&v2d).map_err(|err| {
                    format!("POLY_LOOP #{pl_id}: null 2d direction: {err}")
                })?;
                Arc::new(Geom2dLine::from_pnt_dir(v2p1, d2d))
            } else {
                let v2d = GpVec2d::new(v2p1.x() - v2p2.x(), v2p1.y() - v2p2.y());
                let d2d = GpDir2d::from_vec2d(&v2d).map_err(|err| {
                    format!("POLY_LOOP #{pl_id}: null 2d direction: {err}")
                })?;
                Arc::new(Geom2dLine::from_pnt_dir(v2p2, d2d))
            };
            // `cxx:176`: UpdateEdge(E, L2d, TopoFace, 0.).
            GeometryRegistry::global().update_edge_pcurve_on_surface(
                &e.0,
                geom_surf,
                Some(l2d),
                0.0,
            );

            // `cxx:177-182`: bind with face orientation when newly created.
            let mut eb = e.clone();
            eb.0.set_orientation(topo_face.0.orientation());
            if !isbound {
                self.poly_tool.borrow_mut().bind_edge(pp, &eb);
            }
            // `cxx:183-186`: `if (!E.IsNull()) B.Add(W, E)`.
            if !e.0.is_null() {
                edges.push(e);
            }

            p1_id = p2_id;
            gp1 = gp2;
            v1 = v2;
        }

        let wire = self.b.make_wire(&edges).0;
        // `cxx:191`: W.Closed(BRep_Tool::IsClosed(W)).
        wire.set_closed(BRepTool::is_closed(&wire));
        // `cxx:192-195`: Bind + Done.
        self.shape_cache.borrow_mut().insert(pl_id, wire.clone());
        Ok(wire)
    }
}
