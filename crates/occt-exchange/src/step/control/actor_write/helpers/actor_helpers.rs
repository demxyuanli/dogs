use super::*;

/// `hasGeometry` (`ActorWrite.cxx:163-214`).
pub fn has_geometry(shape: &TopoShape) -> bool {
    match shape.shape_type() {
        ShapeType::Vertex => true,
        ShapeType::Edge => {
            let Some(edge) = Edge::wrap(shape.clone()) else {
                return false;
            };
            if BRepTool::edge_curve(&edge).is_some() {
                return true;
            }
            if BRepTool::edge_polygon3d(&edge).is_some() {
                return true;
            }
            // Residual: CurveOnSurface / Regularity / PolygonOnTriangulation
            // without a 3d curve (ActorWrite.cxx:179-181).
            false
        }
        ShapeType::Face => {
            let Some(face) = Face::wrap(shape.clone()) else {
                return false;
            };
            BRepTool::face_surface(&face).is_some()
        }
        _ => {
            for sub in children_keep_orientation(shape) {
                if !has_geometry(&sub) {
                    return false;
                }
            }
            true
        }
    }
}

/// `IsManifoldShape` (`ActorWrite.cxx:222-275`).
pub fn is_manifold_shape(shape: &TopoShape) -> bool {
    let b = TopoBuilder::new();
    let mut direct = Compound::new();
    for child in children_keep_orientation(shape) {
        if child.shape_type() != ShapeType::Compound {
            b.add_compound(&mut direct, &child);
        }
    }
    let map = AncestorMap::map_shapes_and_ancestors(&direct.0, ShapeType::Edge, ShapeType::Face);
    for i in 0..map.length() {
        let edge_sh = map.find_key(i);
        if let Some(edge) = Edge::wrap(edge_sh.clone()) {
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
        }
        if map.ancestors(i).len() > 2 {
            return false;
        }
    }
    true
}

/// `UsedTolerance` (`ActorWrite.cxx:664-691`).
pub fn used_tolerance(params: &StepWriteParams, mytoler: f64, shape: &TopoShape) -> f64 {
    let mut tol = mytoler;
    let tolmod = params.write_precision_mode;
    if tol <= 0.0 && tolmod == 2 {
        tol = params.write_precision_val;
    }
    if tol <= 0.0 {
        let mut stu = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
        tol = stu.tolerance(shape, tolmod, ShapeType::Shape);
        if std::env::var_os("ZZ_TOL_TRACE").is_some() {
            let mut lo = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
            let mut hi = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
            eprintln!(
                "ZZTOL mode={tolmod} avg={:.17e} min={:.17e} max={:.17e}",
                tol,
                lo.tolerance(shape, -1, ShapeType::Shape),
                hi.tolerance(shape, 1, ShapeType::Shape)
            );
            use occt_topo::abs::ShapeType as ST;
            use occt_topo::brep_tool::BRepTool as BT;
            for (name, ty) in [
                ("face", ST::Face),
                ("edge", ST::Edge),
                ("vertex", ST::Vertex),
            ] {
                let mut hist: std::collections::BTreeMap<u64, (usize, f64)> =
                    std::collections::BTreeMap::new();
                let mut n = 0usize;
                let mut push = |t: f64| {
                    let e = hist.entry(t.to_bits()).or_insert((0, t));
                    e.0 += 1;
                    n += 1;
                };
                match ty {
                    ST::Face => {
                        for f in occt_topo::topo_tools::faces_of(shape) {
                            push(BT::face_tolerance(&f));
                        }
                    }
                    ST::Edge => {
                        for e in occt_topo::topo_tools::edges_of(shape) {
                            push(BT::edge_tolerance(&e));
                        }
                    }
                    _ => {
                        for v in occt_topo::topo_tools::vertices_of(shape) {
                            push(BT::vertex_tolerance(&v));
                        }
                    }
                }
                eprintln!("ZZTOL {name} n={n}");
                for (_, (cnt, t)) in hist {
                    eprintln!("ZZTOL   {name} tol={t:.17e} x{cnt}");
                }
            }
        }
        // `ActorWrite.cxx:683`: round to 1-2-5 (`Interface_MSG::Intervalled`).
        tol = Msg::intervalled(tol * 1.5, 3, false);
    }
    if tol == 0.0 {
        tol = 1.0e-7;
    }
    tol
}

/// `getNMSSRForGroup` (`ActorWrite.cxx:292-331`).
pub fn get_nmssr_for_group(
    shape_group: Option<&[TopoShape]>,
    fp: &FinderProcess,
) -> (Arc<StepGeomItem>, bool) {
    if let Some(group) = shape_group {
        for sh in group {
            if let Some(binder) = result_from_shape(fp, sh) {
                if let Some(item) = typed_geom_item(&binder) {
                    if item.type_name.contains("NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION") {
                        return (Arc::new(item), false);
                    }
                }
            }
        }
    }
    (
        Arc::new(StepGeomItem::new(
            "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        )),
        true,
    )
}

/// `mergeInfoForNM` (`ActorWrite.cxx:337-370`).
///
/// Remaps FACE binders from ShapeProcess_ShapeContext::Map originals onto
/// healed result shapes when a context is supplied.
pub fn merge_info_for_nm(fp: &FinderProcess, info: Option<&dyn std::any::Any>) {
    let Some(info) = info else {
        return;
    };
    let Some(ctx) = info.downcast_ref::<occt_topo::shape_process::ShapeProcessShapeContext>() else {
        return;
    };
    for (orig, res) in ctx.map().pairs() {
        if orig.shape_type() != ShapeType::Face {
            continue;
        }
        let Some(orig_binder) = result_from_shape(fp, orig) else {
            continue;
        };
        let res_mapper = shape_mapper(res.clone());
        fp.bind(res_mapper, orig_binder);
    }
}

/// `separateShapeToSoloVertex` (`ActorWrite.cxx:374-404`).
pub fn separate_shape_to_solo_vertex(shape: &TopoShape, vertices: &mut Vec<TopoShape>) -> bool {
    match shape.shape_type() {
        ShapeType::Compound => {
            for sub in children_keep_orientation(shape) {
                if !separate_shape_to_solo_vertex(&sub, vertices) {
                    return false;
                }
            }
            true
        }
        ShapeType::Vertex => {
            vertices.push(shape.clone());
            true
        }
        _ => {
            vertices.clear();
            false
        }
    }
}

/// `transferVertex` (`ActorWrite.cxx:746-776`).
pub fn transfer_vertex(
    fp: &FinderProcess,
    gss: &mut Vec<StepGeomItem>,
    shape: &TopoShape,
    factors: &StepDataFactors,
) -> bool {
    use occt_topo::shape::Vertex;
    let Some(v) = Vertex::wrap(shape.clone()) else {
        return false;
    };
    let mut tool = crate::step::topo_to_step::Tool::new(false, 1);
    let mut mk = crate::step::topo_to_step::MakeStepVertex::new();
    mk.init(&v, &mut tool, fp, factors, 0);
    if let Some(item) = mk.value() {
        gss.push((*item).clone());
        true
    } else {
        false
    }
}
