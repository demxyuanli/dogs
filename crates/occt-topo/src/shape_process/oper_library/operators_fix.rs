use super::prelude::*;
/// `splitcontinuity` (`cxx:472-517`).
pub(crate) fn splitcontinuity(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let a_tol = ctx.real_val("Tolerance3d", 1.0e-7);
    let a_tol2d = ctx.real_val("Tolerance2d", 1.0e-9);
    let a_crv_cont = ctx.continuity_val("CurveContinuity", GeomAbsShape::C1);
    let a_srf_cont = ctx.continuity_val("SurfaceContinuity", GeomAbsShape::C1);
    let a_crv2d_cont = ctx.continuity_val("Curve2dContinuity", GeomAbsShape::C1);
    let mut tool = ShapeDivideContinuity::new();
    tool.init(&result);
    tool.set_boundary_criterion(a_crv_cont);
    tool.set_surface_criterion(a_srf_cont);
    tool.set_pcurve_criterion(a_crv2d_cont);
    tool.set_tolerance(a_tol);
    tool.set_tolerance2d(a_tol2d);
    if let Some(max_tol) = ctx.get_real("MaxTolerance") {
        tool.set_max_tolerance(max_tol);
    }
    if !tool.perform() && tool.status(SHAPEEXTEND_FAIL) {
        return false;
    }
    let mut reshape = tool.context().clone();
    ctx.record_modification_reshape(&mut reshape);
    if let Some(r) = tool.result() {
        ctx.set_result(r.clone());
    }
    true
}

/// `splitclosedfaces` (`cxx:521-580`).
pub(crate) fn splitclosedfaces(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut tool = ShapeDivideClosed::new(&result);
    if let Some(close_tol) = ctx.get_real("CloseTolerance") {
        tool.set_precision(close_tol);
    }
    if let Some(max_tol) = ctx.get_real("MaxTolerance") {
        tool.set_max_tolerance(max_tol);
    }
    let num = ctx.integer_val("NbSplitPoints", 1);
    let has_seg = ctx.get_boolean("SegmentSurfaceMode").unwrap_or(true);
    tool.set_nb_split_points(num);
    tool.set_surface_segment_mode(has_seg);
    if !tool.perform() && tool.status(SHAPEEXTEND_FAIL) {
        return false;
    }
    let mut reshape = tool.context().clone();
    ctx.record_modification_reshape(&mut reshape);
    if let Some(r) = tool.result() {
        ctx.set_result(r.clone());
    }
    true
}

/// `fixfacesize` (`cxx:584-621`).
pub(crate) fn fixfacesize(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut reshape = SharedReShape::new();
    let mut fsc = ShapeFixFixSmallFace::new();
    // Context is owned inside FixSmallFace; apply through perform + compare.
    fsc.init(&result);
    if let Some(tol) = ctx.get_real("Tolerance") {
        fsc.set_precision(tol);
    }
    fsc.perform();
    let newsh = fsc.shape();
    if !is_same(&newsh, &result) {
        let _ = reshape.apply(&result);
        ctx.record_modification_reshape(&mut reshape);
        ctx.set_result(newsh);
    }
    true
}

/// `fixwgaps` (`cxx:625-655`).
pub(crate) fn fixwgaps(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let a_tol3d = ctx.real_val("Tolerance3d", CONFUSION);
    let mut reshape = SharedReShape::new();
    let mut sfwf = ShapeFixWireframe::new();
    sfwf.load(&result);
    sfwf.set_precision(a_tol3d);
    if sfwf.fix_wire_gaps() {
        if let Some(out) = sfwf.shape() {
            if !is_same(out, &result) {
                ctx.record_modification_reshape(&mut reshape);
                ctx.set_result(out.clone());
            }
        }
    }
    true
}

/// `dropsmallsolids` (`cxx:659-712`).
pub(crate) fn dropsmallsolids(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut fss = ShapeFixFixSmallSolid::new();
    if let Some(mode) = ctx.get_integer("FixMode") {
        fss.set_fix_mode(mode);
    }
    if let Some(th) = ctx.get_real("VolumeThreshold") {
        fss.set_volume_threshold(th);
    }
    if let Some(th) = ctx.get_real("WidthFactorThreshold") {
        fss.set_width_factor_threshold(th);
    }
    let a_merge = ctx.get_boolean("MergeSolids").unwrap_or(false);
    let mut reshape = SharedReShape::new();
    let a_result = if a_merge {
        fss.merge(&result, &mut reshape)
    } else {
        fss.remove(&result, &mut reshape)
    };
    if !is_same(&a_result, &result) {
        ctx.record_modification_reshape(&mut reshape);
        ctx.set_result(a_result);
    }
    true
}

/// `mergesmalledges` / DropSmallEdges (`cxx:744-768`).
pub(crate) fn mergesmalledges(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let a_tol3d = ctx.real_val("Tolerance3d", CONFUSION);
    let mut reshape = SharedReShape::new();
    let mut sfwf = ShapeFixWireframe::new();
    sfwf.load(&result);
    sfwf.set_precision(a_tol3d);
    if sfwf.fix_small_edges() {
        ctx.record_modification_reshape(&mut reshape);
    }
    true
}

/// `fixshape` (`cxx:772-898`).
pub(crate) fn fixshape(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut params = ShapeFixParameters::default();
    params.tolerance_3d = ctx.real_val("Tolerance3d", CONFUSION);
    params.min_tolerance_3d = ctx.real_val("MinTolerance3d", CONFUSION);
    params.max_tolerance_3d = ctx.real_val("MaxTolerance3d", CONFUSION);
    params.fix_free_shell_mode = ctx.integer_val("FixFreeShellMode", -1);
    params.fix_free_face_mode = ctx.integer_val("FixFreeFaceMode", -1);
    params.fix_free_wire_mode = ctx.integer_val("FixFreeWireMode", -1);
    params.fix_same_parameter_mode = ctx.integer_val("FixSameParameterMode", -1);
    params.fix_solid_mode = ctx.integer_val("FixSolidMode", -1);
    params.fix_vertex_position_mode = ctx.integer_val("FixVertexPositionMode", 0);
    params.fix_vertex_tolerance_mode = ctx.integer_val("FixVertexToleranceMode", -1);
    params.fix_shell_mode = ctx.integer_val("FixShellMode", -1);
    params.fix_shell_orientation_mode = ctx.integer_val("FixShellOrientationMode", -1);
    params.create_open_solid_mode = if ctx.boolean_val("CreateOpenSolidMode", true) {
        1
    } else {
        0
    };
    params.fix_face_mode = ctx.integer_val("FixFaceMode", -1);
    params.fix_face_orientation_mode = ctx.integer_val("FixFaceOrientationMode", -1);
    params.fix_wire_mode = ctx.integer_val("FixWireMode", -1);
    params.fix_orientation_mode = ctx.integer_val("FixOrientationMode", -1);
    params.fix_add_natural_bound_mode = ctx.integer_val("FixAddNaturalBoundMode", -1);
    params.fix_missing_seam_mode = ctx.integer_val("FixMissingSeamMode", -1);
    params.fix_small_area_wire_mode = ctx.integer_val("FixSmallAreaWireMode", -1);
    params.remove_small_area_face_mode = ctx.integer_val("RemoveSmallAreaFaceMode", -1);
    params.fix_intersecting_wires_mode = ctx.integer_val("FixIntersectingWiresMode", -1);
    params.fix_loop_wires_mode = ctx.integer_val("FixLoopWiresMode", -1);
    params.fix_split_face_mode = ctx.integer_val("FixSplitFaceMode", -1);
    params.modify_topology_mode = if ctx.boolean_val("ModifyTopologyMode", false) {
        1
    } else {
        0
    };
    params.modify_geometry_mode = if ctx.boolean_val("ModifyGeometryMode", true) {
        1
    } else {
        0
    };
    params.closed_wire_mode = if ctx.boolean_val("ClosedWireMode", true) {
        1
    } else {
        0
    };
    params.preference_pcurve_mode = if ctx.boolean_val("PreferencePCurveMode", true) {
        1
    } else {
        0
    };
    params.fix_reorder_mode = ctx.integer_val("FixReorderMode", -1);
    params.fix_small_mode = ctx.integer_val("FixSmallMode", -1);
    params.fix_connected_mode = ctx.integer_val("FixConnectedMode", -1);
    params.fix_edge_curves_mode = ctx.integer_val("FixEdgeCurvesMode", -1);
    params.fix_degenerated_mode = ctx.integer_val("FixDegeneratedMode", -1);
    params.fix_lacking_mode = ctx.integer_val("FixLackingMode", -1);
    params.fix_self_intersection_mode = ctx.integer_val("FixSelfIntersectionMode", -1);
    params.remove_loop_mode = ctx.integer_val("RemoveLoopMode", -1);
    params.fix_reversed_2d_mode = ctx.integer_val("FixReversed2dMode", -1);
    params.fix_remove_pcurve_mode = ctx.integer_val("FixRemovePCurveMode", -1);
    params.fix_remove_curve_3d_mode = ctx.integer_val("FixRemoveCurve3dMode", -1);
    params.fix_add_pcurve_mode = ctx.integer_val("FixAddPCurveMode", -1);
    params.fix_add_curve_3d_mode = ctx.integer_val("FixAddCurve3dMode", -1);
    params.fix_shifted_mode = ctx.integer_val("FixShiftedMode", -1);
    params.fix_seam_mode = ctx.integer_val("FixSeamMode", -1);
    params.fix_edge_same_parameter_mode = ctx.integer_val("FixEdgeSameParameterMode", -1);
    params.fix_notched_edges_mode = ctx.integer_val("FixNotchedEdgesMode", -1);
    params.fix_tail_mode = ctx.integer_val("FixTailMode", 0);
    // `OperLibrary.cxx:860-861`: RealVal degrees / width — keep as f64 through
    // WireFixModes; ShapeFixParameters still stores truncated FixMode-ish ints.
    let max_tail_angle_deg = ctx.real_val("MaxTailAngle", 0.0);
    let max_tail_width = ctx.real_val("MaxTailWidth", -1.0);
    params.max_tail_angle = max_tail_angle_deg as i32;
    params.max_tail_width = max_tail_width as i32;
    params.fix_self_intersecting_edge_mode = ctx.integer_val("FixSelfIntersectingEdgeMode", -1);
    params.fix_intersecting_edges_mode = ctx.integer_val("FixIntersectingEdgesMode", -1);
    params.fix_non_adjacent_intersecting_edges_mode =
        ctx.integer_val("FixNonAdjacentIntersectingEdgesMode", -1);

    let fix_tail_mode = params.fix_tail_mode;
    // TailMode==1 two-pass (`cxx:868-884`): first pass FixTailMode=0, then =1.
    if fix_tail_mode == 1 {
        let mut pass0 = params.clone();
        pass0.fix_tail_mode = 0;
        let mut sfs = ShapeFixShape::with_parameters(&result, &pass0);
        sfs.fix_shell_tool()
            .set_non_manifold_flag(ctx.is_non_manifold());
        sfs.set_precision(params.tolerance_3d);
        sfs.set_min_tolerance(params.min_tolerance_3d);
        sfs.set_max_tolerance(params.max_tolerance_3d);
        sfs.wire_modes_mut()
            .set_max_tail_angle_deg(max_tail_angle_deg);
        sfs.wire_modes_mut().max_tail_width = max_tail_width;
        let _ = sfs.perform();
        let mid = sfs.shape().clone();
        if !is_same(&mid, &result) {
            ctx.set_result(mid);
        }
    }

    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut sfs = ShapeFixShape::with_parameters(&result, &params);
    // `cxx:822-824`: FixFaceMode / SetNonManifoldFlag / FixOrientationMode.
    sfs.fix_shell_tool()
        .set_non_manifold_flag(ctx.is_non_manifold());
    sfs.set_precision(params.tolerance_3d);
    sfs.set_min_tolerance(params.min_tolerance_3d);
    sfs.set_max_tolerance(params.max_tolerance_3d);
    sfs.wire_modes_mut()
        .set_max_tail_angle_deg(max_tail_angle_deg);
    sfs.wire_modes_mut().max_tail_width = max_tail_width;
    let _ = sfs.perform();
    let out = sfs.shape().clone();
    if !is_same(&out, &result) {
        ctx.set_result(out);
    }
    true
}

/// `spltclosededges` (`cxx:904-934`).
pub(crate) fn spltclosededges(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let nb_splits = ctx.integer_val("NbSplitPoints", 1);
    let mut tool = ShapeDivideClosedEdges::new(&result);
    tool.set_nb_split_points(nb_splits);
    if !tool.perform() && tool.status(SHAPEEXTEND_FAIL) {
        return false;
    }
    let mut reshape = tool.context().clone();
    ctx.record_modification_reshape(&mut reshape);
    if let Some(r) = tool.result() {
        ctx.set_result(r.clone());
    }
    true
}

/// `splitcommonvertex` (`cxx:942-974`).
pub(crate) fn splitcommonvertex(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mut reshape = SharedReShape::new();
    let mut scv = ShapeFixSplitCommonVertex::new();
    scv.set_context(reshape.clone());
    scv.init(&result);
    scv.perform();
    let newsh = scv.shape();
    if !is_same(&newsh, &result) {
        ctx.record_modification_reshape(&mut reshape);
        ctx.set_result(newsh);
    }
    true
}
