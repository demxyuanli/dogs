//! Top-level `StepToTopoDS_TranslateTool::Bind` dispatch over the STEP entity type, plus `StepToTopoDS_TranslateVertex`.
use super::*;

impl<'a> Resolver<'a> {
    pub(in crate::step) fn resolve_shape(&self, id: usize) -> Result<TopoShape, String> {
        // `TranslateEdge.cxx:219-233`: a bound non-degenerated EDGE_CURVE is
        // reused; a degenerated one warns and falls through so each face gets
        // its own transfer (`cxx:222-224`).
        if let Some(s) = self.shape_cache.borrow().get(&id).cloned() {
            let rec = self.record(id)?;
            if rec.type_name == "EDGE_CURVE" {
                let edge = Edge(s.clone());
                if BRepTool::is_degenerated(&edge)
                    || GeometryRegistry::global().is_degenerated_edge(&s)
                {
                    self.warn(
                        "Degenerated Edge in several faces : transferred for each face".into(),
                    );
                    // Fall through to rebuild (do not return the cached edge).
                } else {
                    return Ok(s);
                }
            } else {
                return Ok(s);
            }
        }
        let rec = self.record(id)?;
        // `StepToTopoDS_TranslateTool::Bind` — a `VERTEX_POINT` another record was
        // bound onto (`StepToTopoDS_TranslateEdgeLoop.cxx:384-396`, `:466-477`)
        // resolves to that vertex instead of a fresh one.
        if rec.type_name == "VERTEX_POINT" {
            if let Some(v) = self.vertex_bind.borrow().get(&id) {
                return Ok(v.clone());
            }
        }
        if !self.resolving.borrow_mut().insert(id) {
            return Err(format!("cyclic entity reference #{id}"));
        }
        let shape = match rec.type_name.as_str() {
            "VERTEX_POINT" => self.resolve_vertex(id, rec),
            "EDGE_CURVE" => self.resolve_edge(id, rec),
            "ORIENTED_EDGE" => self.resolve_oriented_edge(rec),
            "EDGE_LOOP" => self.resolve_loop(rec),
            "VERTEX_LOOP" => self.resolve_vertex_loop(rec),
            // `POLY_LOOP` needs face/surface context from `TranslateFace`
            // (`StepToTopoDS_TranslateFace.cxx:666-687`); standalone resolve is
            // rejected so callers go through `resolve_face`.
            "POLY_LOOP" => Err(format!(
                "POLY_LOOP #{id}: requires face context (TranslateFace)"
            )),
            "FACE_OUTER_BOUND" => self.resolve_outer_bound(rec),
            "FACE_BOUND" => self.resolve_outer_bound(rec),
            "ADVANCED_FACE" => self.resolve_face(rec),
            "CLOSED_SHELL" => self.resolve_shell(rec),
            "OPEN_SHELL" => self.resolve_shell(rec),
            "MANIFOLD_SOLID_BREP" => self.resolve_solid(rec),
            "SHELL_BASED_SURFACE_MODEL" => self.resolve_shell_based_surface_model(rec),
            "BREP_WITH_VOIDS" => self.resolve_brep_with_voids(rec),
            "MAPPED_ITEM" => self.resolve_mapped_item(rec),
            other => {
                self.warn(format!("unsupported topological entity {other} (#{id})"));
                Err(format!("unsupported entity {other} (#{id})"))
            }
        };
        self.resolving.borrow_mut().remove(&id);
        match shape {
            Ok(s) => {
                self.shape_cache.borrow_mut().insert(id, s.clone());
                Ok(s)
            }
            Err(e) => Err(e),
        }
    }

    /// `StepToTopoDS_TranslateVertex::Init` (`cxx:59-129`).
    pub(in crate::step) fn resolve_vertex(
        &self,
        id: usize,
        rec: &'a Record,
    ) -> Result<TopoShape, String> {
        if rec.args.len() < 2 {
            return Err("VERTEX_POINT: bad args".into());
        }
        // `cxx:73-80`: NMTool RI bind.
        {
            let nm = self.nm_tool.borrow();
            if nm.is_active() {
                if let Some(v) = nm.find(id) {
                    return Ok(v);
                }
            }
        }
        // `cxx:83-92`: I-DEAS name bind.
        let v_name = parse_str(&rec.args[0]);
        {
            let nm = self.nm_tool.borrow();
            if nm.is_active() && nm.is_ideas_case() && !v_name.is_empty() {
                if let Some(v) = nm.find_name(&v_name) {
                    return Ok(v);
                }
            }
        }
        let pid = parse_ref(&rec.args[1]).ok_or("VERTEX_POINT: bad point ref")?;
        let p = self.resolve_point(pid)?;
        // `cxx:108`: `MakeVertex(V, P2->Pnt(), Precision::Confusion())`.
        let v = self.b.make_vertex(p, occt_core::precision::CONFUSION).0;
        // `cxx:112-118`: register in NMTool when active.
        {
            let mut nm = self.nm_tool.borrow_mut();
            if nm.is_active() {
                nm.bind(id, &v);
                if nm.is_ideas_case() && !v_name.is_empty() {
                    nm.bind_name(v_name, &v);
                }
            }
        }
        Ok(v)
    }

}
