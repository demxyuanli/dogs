use super::prelude::*;
/// `directfaces` (`cxx:114-138`).
pub(crate) fn directfaces(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let dm = ShapeCustomDirectModification::new();
    let adapter = super::adapters::DirectFacesAdapter(dm);
    let mut map = HashMap::new();
    let res = super::apply_modifier::apply_modifier(&result, ctx, &adapter, &mut map, true);
    let pairs: Vec<_> = map
        .into_iter()
        .map(|(k, v)| {
            // Recover a key shape stand-in: bind by walking when possible.
            let _ = k;
            (result.clone(), v)
        })
        .collect();
    let _ = pairs;
    ctx.set_result(res);
    true
}

/// `sameparam` (`cxx:142-171`).
pub(crate) fn sameparam(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let force = ctx.boolean_val("Force", false);
    let tol = ctx.real_val("Tolerance3d", CONFUSION);
    let _ = shape_fix_same_parameter(&result, force, tol);
    // WARNING: not FULL update of context yet (`cxx:166-169`).
    true
}

/// `settol` (`cxx:175-201`).
pub(crate) fn settol(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    if ctx.integer_val("Mode", 0) > 0 {
        if let Some(val) = ctx.get_real("Value") {
            let rat = ctx.real_val("Ratio", 1.0);
            if rat >= 1.0 {
                let sfst = ShapeFixShapeTolerance;
                let _ = sfst.limit_tolerance(&result, val / rat, val * rat, ShapeType::Shape);
            }
        }
    }
    // `BRepLib::UpdateTolerances` / `EncodeRegularity` — UNPORTED here
    // (`cxx:194-199`); callers that need regularity use the dedicated ports.
    let _ = result;
    true
}

/// `splitangle` (`cxx:207-237`).
pub(crate) fn splitangle(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let angle = ctx.real_val("Angle", 2.0 * std::f64::consts::PI);
    let mut sda = ShapeDivideAngle::with_shape(angle, &result);
    sda.set_max_tolerance(ctx.real_val("MaxTolerance", 1.0));
    if !sda.perform() && sda.status(SHAPEEXTEND_FAIL) {
        return false;
    }
    let mut reshape = sda.context().clone();
    ctx.record_modification_reshape(&mut reshape);
    if let Some(r) = sda.result() {
        ctx.set_result(r.clone());
    }
    true
}

/// `bsplinerestriction` (`cxx:241-313`).
pub(crate) fn bsplinerestriction(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mode_surf = ctx.boolean_val("SurfaceMode", true);
    let mode_c3d = ctx.boolean_val("Curve3dMode", true);
    let mode_c2d = ctx.boolean_val("Curve2dMode", true);
    let a_tol3d = ctx.real_val("Tolerance3d", 0.01);
    let a_tol2d = ctx.real_val("Tolerance2d", 1e-6);
    let a_cont3d = ctx.continuity_val("Continuity3d", GeomAbsShape::C1);
    let a_cont2d = ctx.continuity_val("Continuity2d", GeomAbsShape::C2);
    let a_max_deg = ctx.integer_val("RequiredDegree", 9);
    let a_max_seg = ctx.integer_val("RequiredNbSegments", 10000);
    let mode_deg = ctx.boolean_val("PreferDegree", true);
    let rational = ctx.boolean_val("RationalToPolynomial", false);

    let mut params = ShapeCustomRestrictionParameters::new();
    if let Some(v) = ctx.get_integer("MaxDegree") {
        params.g_max_degree = v;
    }
    if let Some(v) = ctx.get_integer("MaxNbSegments") {
        params.g_max_seg = v;
    }
    if let Some(v) = ctx.get_boolean("OffsetSurfaceMode") {
        params.conv_offset_surf = v;
    }
    if let Some(v) = ctx.get_boolean("OffsetCurve3dMode") {
        params.conv_offset_curv3d = v;
    }
    if let Some(v) = ctx.get_boolean("OffsetCurve2dMode") {
        params.conv_offset_curv2d = v;
    }
    if let Some(v) = ctx.get_boolean("LinearExtrusionMode") {
        params.conv_extr_surf = v;
    }
    if let Some(v) = ctx.get_boolean("RevolutionMode") {
        params.conv_revol_surf = v;
    }
    if let Some(v) = ctx.get_boolean("SegmentSurfaceMode") {
        params.segment_surface_mode = v;
    }
    if let Some(v) = ctx.get_boolean("ConvCurve3dMode") {
        params.conv_curve3d = v;
    }
    if let Some(v) = ctx.get_boolean("ConvCurve2dMode") {
        params.conv_curve2d = v;
    }
    if let Some(v) = ctx.get_boolean("BezierMode") {
        params.conv_bezier_surf = v;
    }
    if let Some(v) = ctx.get_boolean("PlaneMode") {
        params.conv_plane = v;
    }
    if let Some(v) = ctx.get_boolean("ConicalSurfMode") {
        params.conv_conical_surf = v;
    }
    if let Some(v) = ctx.get_boolean("CylindricalSurfMode") {
        params.conv_cylindrical_surf = v;
    }
    if let Some(v) = ctx.get_boolean("ToroidalSurfMode") {
        params.conv_toroidal_surf = v;
    }
    if let Some(v) = ctx.get_boolean("SphericalSurfMode") {
        params.conv_spherical_surf = v;
    }

    let mut ld = ShapeCustomBSplineRestriction::new();
    ld.approx_surface_flag = mode_surf;
    ld.approx_curve3d_flag = mode_c3d;
    ld.approx_curve2d_flag = mode_c2d;
    ld.tol3d = a_tol3d;
    ld.tol2d = a_tol2d;
    ld.continuity3d = a_cont3d;
    ld.continuity2d = a_cont2d;
    ld.max_degree = a_max_deg;
    ld.nb_max_seg = a_max_seg;
    ld.priority_degree = mode_deg;
    ld.rational = rational;
    ld.params = params;

    let adapter = super::adapters::BSplineRestrictionAdapter(std::sync::Mutex::new(ld));
    let mut map = HashMap::new();
    let res = super::apply_modifier::apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

/// `torevol` (`cxx:317-336`).
pub(crate) fn torevol(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let cr = ShapeCustomConvertToRevolution::new();
    let adapter = super::adapters::ConvertToRevolutionAdapter(cr);
    let mut map = HashMap::new();
    let res = super::apply_modifier::apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

/// `swepttoelem` (`cxx:340-359`).
pub(crate) fn swepttoelem(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let se = ShapeCustomSweptToElementary::new();
    let adapter = super::adapters::SweptToElementaryAdapter(se);
    let mut map = HashMap::new();
    let res = super::apply_modifier::apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

/// `shapetobezier` (`cxx:363-436`).
pub(crate) fn shapetobezier(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let mode_c3d = ctx.boolean_val("Curve3dMode", false);
    let mode_c2d = ctx.boolean_val("Curve2dMode", false);
    let mode_surf = ctx.boolean_val("SurfaceMode", false);
    let mode_line3d = ctx.boolean_val("Line3dMode", true);
    let mode_circle3d = ctx.boolean_val("Circle3dMode", true);
    let mode_conic3d = ctx.boolean_val("Conic3dMode", true);
    let segment_mode = ctx.boolean_val("SegmentSurfaceMode", true);
    let plane_mode = ctx.boolean_val("PlaneMode", true);
    let revolution_mode = ctx.boolean_val("RevolutionMode", true);
    let extrusion_mode = ctx.boolean_val("ExtrusionMode", true);
    let bspline_mode = ctx.boolean_val("BSplineMode", true);

    let mut scb = ShapeConvertToBezier::new();
    scb.init(&result);
    scb.set_surface_segment_mode(segment_mode);
    scb.set_convert_surface_mode(mode_surf);
    scb.set_convert_curve2d_mode(mode_c2d);
    scb.set_convert_curve3d_mode(mode_c3d);
    if mode_c3d {
        scb.set_line_mode(mode_line3d);
        scb.set_circle_mode(mode_circle3d);
        scb.set_conic_mode(mode_conic3d);
    }
    if mode_surf {
        scb.set_plane_mode(plane_mode);
        scb.set_revolution_mode(revolution_mode);
        scb.set_extrusion_mode(extrusion_mode);
        scb.set_bspline_mode(bspline_mode);
    }
    if let Some(max_tol) = ctx.get_real("MaxTolerance") {
        scb.set_max_tolerance(max_tol);
    }
    if let Some(min_tol) = ctx.get_real("MinCurveLength") {
        scb.set_min_tolerance(min_tol);
    }
    if let Some(edge_mode) = ctx.get_boolean("EdgeMode") {
        scb.set_edge_mode(if edge_mode { 1 } else { 0 });
    }
    if !scb.perform() && scb.status(SHAPEEXTEND_FAIL) {
        return false;
    }
    let mut reshape = scb.context().clone();
    ctx.record_modification_reshape(&mut reshape);
    if let Some(r) = scb.result() {
        ctx.set_result(r.clone());
    }
    true
}

/// `converttobspline` (`cxx:440-468`).
pub(crate) fn converttobspline(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = super::apply_modifier::require_result(ctx) else {
        return false;
    };
    let extr = ctx.boolean_val("LinearExtrusionMode", true);
    let revol = ctx.boolean_val("RevolutionMode", true);
    let offset = ctx.boolean_val("OffsetMode", true);
    let mut cbspl = ShapeCustomConvertToBSpline::new();
    cbspl.set_extrusion_mode(extr);
    cbspl.set_revolution_mode(revol);
    cbspl.set_offset_mode(offset);
    let adapter = super::adapters::ConvertToBSplineAdapter(cbspl);
    let mut map = HashMap::new();
    let res = super::apply_modifier::apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}
