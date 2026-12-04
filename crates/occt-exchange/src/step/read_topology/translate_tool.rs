//! Top-level `StepToTopoDS_TranslateTool::Bind` dispatch over the STEP entity type, plus `StepToTopoDS_TranslateVertex`.
use super::*;

thread_local! {
    /// Diagnostic only (`ZZ_STEP_VP`): the entity id of the transfer root that is
    /// currently being resolved. `None` outside a root transfer. Used to print one
    /// `ZZVP` line per `VERTEX_POINT` create / bind-reuse with the root that
    /// reached it, so the per-root vertex census can be diffed against OCCT.
    static DIAG_ROOT: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
    /// Diagnostic only: the `EDGE_LOOP` entity id currently being resolved, so
    /// the `ZZVP` / `VBIND` traces can be ordered per loop.
    static DIAG_LOOP: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// Set the [`DIAG_LOOP`] for the duration of one `EDGE_LOOP` resolution.
pub(in crate::step) fn set_diag_loop(id: Option<usize>) -> Option<usize> {
    DIAG_LOOP.with(|l| l.replace(id))
}

/// The `EDGE_LOOP` currently being resolved, if the diagnostic is on.
pub(in crate::step) fn diag_loop() -> Option<usize> {
    DIAG_LOOP.with(|l| l.get())
}

/// True when the `ZZ_STEP_VP` diagnostic switch is on.
pub(in crate::step) fn diag_vertex_roots() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("ZZ_STEP_VP").is_some())
}

/// The transfer root recorded by [`diag_vertex_roots`], if any.
fn diag_root() -> Option<usize> {
    DIAG_ROOT.with(|r| r.get())
}

/// Set the [`diag_root`] for the duration of a root transfer.
pub(in crate::step) fn set_diag_root(id: Option<usize>) -> Option<usize> {
    DIAG_ROOT.with(|r| r.replace(id))
}

impl<'a> Resolver<'a> {
    pub(in crate::step) fn resolve_shape(&self, id: usize) -> Result<TopoShape, String> {
        let rec = self.record(id)?;
        // `StepToTopoDS_Tool::Bind` (`StepToTopoDS_Tool.cxx:56-62`) overwrites
        // the map entry, and `TranslateVertex::Init` (`cxx:70`, `:120-125`)
        // reads the *current* binding, so a `VERTEX_POINT` another record was
        // bound onto (`TranslateEdgeLoop.cxx:384-396`, `:466-477`) resolves to
        // that vertex even after it was already translated. The earlier
        // `TopoDS_Vertex` stays in the edges built before the rebind, which is
        // how OCCT ends up with two coincident vertices for one `VERTEX_POINT`.
        // `aTool.Bind` is one map: the latest bind wins, so this lookup has to
        // precede the `shape_cache` hit below.
        let is_vertex = rec.type_name == "VERTEX_POINT";
        if is_vertex {
            if let Some(v) = self.vertex_bind.borrow().get(&id) {
                if diag_vertex_roots() {
                    let p = BRepTool::vertex_point_world(&Vertex(v.clone()));
                    eprintln!(
                        "ZZVP reuse #{id} root={:?} loop={:?} p={:.12},{:.12},{:.12}",
                        diag_root(),
                        diag_loop(),
                        p.x(),
                        p.y(),
                        p.z()
                    );
                }
                return Ok(v.clone());
            }
        }
        if !is_vertex {
            if let Some(s) = self.shape_cache.borrow().get(&id).cloned() {
                // `TranslateEdge.cxx:219-233`: a bound non-degenerated EDGE_CURVE is
                // reused; a degenerated one warns and falls through so each face gets
                // its own transfer (`cxx:222-224`).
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
        }
        // `StepToTopoDS_Builder::Init` (`StepToTopoDS_Builder.cxx:128`, `:186`,
        // `:280`, `:325`) and `STEPControl_ActorRead::TransferEntity` for a bare
        // `FACE_SURFACE` (`cxx:2111-2120`) build a fresh `StepToTopoDS_Tool` -
        // and therefore a fresh entity map - for every transferred root.
        // `TranslateVertex::Init` (`StepToTopoDS_TranslateVertex.cxx:70`)
        // consults that map only, so one `VERTEX_POINT` referenced by two roots
        // is translated twice and yields two coincident vertices. Nested
        // resolutions reuse the root's map, so the scope opens only when no
        // other resolution is running.
        let is_root_transfer = self.resolving.borrow().is_empty()
            && matches!(
                rec.type_name.as_str(),
                "MANIFOLD_SOLID_BREP"
                    | "BREP_WITH_VOIDS"
                    | "SHELL_BASED_SURFACE_MODEL"
                    | "CLOSED_SHELL"
                    | "OPEN_SHELL"
                    | "ORIENTED_CLOSED_SHELL"
                    | "ADVANCED_FACE"
            );
        if !self.resolving.borrow_mut().insert(id) {
            return Err(format!("cyclic entity reference #{id}"));
        }
        let root_scope = if is_root_transfer {
            Some(self.vertex_bind.replace(HashMap::new()))
        } else {
            None
        };
        let diag_saved_root = if is_root_transfer && diag_vertex_roots() {
            Some(set_diag_root(Some(id)))
        } else {
            None
        };
        let shape = match rec.type_name.as_str() {
            "VERTEX_POINT" => self.resolve_vertex(id, rec),
            "EDGE_CURVE" => self.resolve_edge(id, rec),
            "ORIENTED_EDGE" => self.resolve_oriented_edge(rec),
            "EDGE_LOOP" => self.resolve_loop(id, rec),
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
        if let Some(saved) = root_scope {
            *self.vertex_bind.borrow_mut() = saved;
        }
        if let Some(saved) = diag_saved_root {
            set_diag_root(saved);
        }
        self.resolving.borrow_mut().remove(&id);
        match shape {
            Ok(s) => {
                self.bind_shape(id, s.clone());
                Ok(s)
            }
            Err(e) => Err(e),
        }
    }

    /// `StepToTopoDS_TranslateTool::Bind` (`StepToTopoDS_TranslateTool.cxx:
    /// 81-92`): the entity is bound once and keeps that position in the
    /// binder map, so a re-bind of an already bound key does not append. The
    /// append-only [`Resolver::shape_cache_order`] log is what makes the
    /// `nbTPitems+1 .. NbMapped()` range of `MergeShapeTransferInfo`
    /// (`XSAlgo_ShapeProcessor.cxx:141`) addressable.
    pub(in crate::step) fn bind_shape(&self, id: usize, shape: TopoShape) {
        if self.shape_cache.borrow().contains_key(&id) {
            self.shape_cache.borrow_mut().insert(id, shape);
            return;
        }
        self.shape_cache.borrow_mut().insert(id, shape);
        self.shape_cache_order.borrow_mut().push(id);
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
        if diag_vertex_roots() {
            eprintln!(
                "ZZVP new #{id} root={:?} loop={:?} p={:.12},{:.12},{:.12}",
                diag_root(),
                diag_loop(),
                p.x(),
                p.y(),
                p.z()
            );
        }
        // `cxx:109`: `aTool.Bind(aVertex, V)` - the tool map the loop rebinds
        // (`TranslateEdgeLoop.cxx:384-396`, `:466-477`) and `Init` (`cxx:70`)
        // read back; it is scoped per transfer root in `resolve_shape`.
        self.vertex_bind.borrow_mut().insert(id, v.clone());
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
