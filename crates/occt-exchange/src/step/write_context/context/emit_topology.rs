use super::*;

impl WriteCtx {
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

    /// The entity a colour style attaches to.
    ///
    /// `STEPCAFControl_Writer::MakeSTEPStyles` styles `FindEntities(
    /// theStyles.FinderProcess(), theShape, ...)`'s items (`cxx:1360-1392`),
    /// i.e. the transferred B-rep item of the shape (`MANIFOLD_SOLID_BREP`,
    /// `ADVANCED_FACE`, ...), never the shape representation — a style whose
    /// `ItemAP242` is a `ShapeRepresentation` is a *root* style
    /// (`STEPConstruct_Styles::LoadStyles` `cxx:508-529`), and a file carrying
    /// root styles only makes `LoadStyles` return false (`cxx:554`), dropping
    /// every colour on re-import.
    ///
    /// `rep` (the shape representation) is the fallback for a shape that
    /// produced no item at all: that is the root-style case OCCT writes when
    /// the representation has no geometry.
    pub(crate) fn style_target_items(&self, shape: &TopoShape, rep: usize) -> Vec<usize> {
        let mut out = style_items_for(&self.shape_item_ids, shape);
        if out.is_empty() {
            out.push(rep);
        }
        out
    }

    /// `XSAlgo_ShapeProcessor::MergeTransferInfo(FP)` (`XSAlgo_ShapeProcessor.cxx:218-299`)
    /// for the item table: rebind each *original* sub-shape key to the
    /// `RepresentationItem` emitted for its healed replacement.
    ///
    /// `STEPConstruct::FindEntity(FP, Shape)` (`STEPConstruct.cxx:12-25`) looks
    /// a document sub-shape up through its finder-process mapper; the
    /// `MergeShapeTransferInfo` pass binds that mapper to the binder of the
    /// healed shape, so a style authored on the pre-heal sub-shape still finds
    /// the entity. Without it every style on a sub-shape the pre-heal pass
    /// copied (face/edge/vertex) resolves to nothing.
    ///
    /// Mirrors the same three outcomes: the replacement's own binder
    /// (`cxx:230-233`), the single surviving child when the original was split
    /// into several shapes (`cxx:247-279`, only reachable for
    /// `anOriginalShape.ShapeType() > aResultShape.ShapeType()`), and nothing
    /// when neither exists.
    pub(crate) fn merge_shape_process_map(
        &mut self,
        map: &occt_topo::shape_process::ShapeProcessMap,
    ) {
        if map.is_empty() {
            return;
        }
        for (original, replacement) in map.pairs() {
            let item = self
                .shape_item_ids
                .get(&shape_map_key(replacement))
                .copied()
                .or_else(|| {
                    if (original.shape_type() as u8) <= (replacement.shape_type() as u8) {
                        return None;
                    }
                    let children = occt_topo::topo_tools::children_keep_orientation(replacement);
                    if children.len() != 1 {
                        return None;
                    }
                    self.shape_item_ids
                        .get(&shape_map_key(&children[0]))
                        .copied()
                });
            if let Some(item) = item {
                self.shape_item_ids.insert(shape_map_key(original), item);
            }
        }
    }
}

/// Items a style authored on `shape` may reference, resolved through a
/// transferred-shape -> `RepresentationItem` table.
///
/// `STEPConstruct::FindEntities(FP, Shape, ...)` (`STEPConstruct.cxx:12-25`)
/// answers with the items bound to the shape. A shape that was transferred
/// itself has one; a `Compound` has none of its own, and
/// `STEPCAFControl_Writer::MakeSTEPStyles` (`cxx:1350-1460`) recurses into the
/// children, so a label colour ends up on each child's B-rep item
/// (`MANIFOLD_SOLID_BREP`, `ADVANCED_FACE`, ...). A style whose `ItemAP242` is a
/// `ShapeRepresentation` is a *root* style instead, and a file carrying root
/// styles only makes `STEPConstruct_Styles::LoadStyles` return false
/// (`cxx:554`), dropping every colour on re-import.
///
/// Empty when nothing was transferred for the shape; the caller decides what
/// to fall back to.
pub(crate) fn style_items_for(
    item_ids: &HashMap<ShapeMapKey, usize>,
    shape: &TopoShape,
) -> Vec<usize> {
    let mut out = Vec::new();
    collect_style_items(item_ids, shape, &mut out);
    out
}

fn collect_style_items(
    item_ids: &HashMap<ShapeMapKey, usize>,
    shape: &TopoShape,
    out: &mut Vec<usize>,
) {
    if let Some(&item) = item_ids.get(&shape_map_key(shape)) {
        out.push(item);
        return;
    }
    match shape.shape_type() {
        ShapeType::Compound => {
            for k in cumulated_children(shape) {
                collect_style_items(item_ids, &k, out);
            }
        }
        ShapeType::CompSolid => {
            for s in explorer_shapes(shape, ShapeType::Solid) {
                collect_style_items(item_ids, &s, out);
            }
        }
        _ => {}
    }
}
