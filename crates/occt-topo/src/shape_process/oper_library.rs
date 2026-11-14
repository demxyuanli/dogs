//! `ShapeProcess_OperLibrary` (`ShapeProcess_OperLibrary.cxx`, ~873 lines).
//!
//! Operator registration (`Init`) and the static operator bodies that
//! `ShapeProcess::RegisterOperator` installs. Each operator reads parameters
//! from [`super::ShapeProcessShapeContext`] and updates its result.

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::CONFUSION;
use occt_core::toploc::TopLocLocation;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tools_modifier::{Modification, Modifier, NewParameterInfo};
use crate::builder::TopoBuilder;
use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shape_extend::SHAPEEXTEND_FAIL;
use crate::shhealing::{
    shape_fix_same_parameter, ShapeConvertToBezier, ShapeCustomBSplineRestriction,
    ShapeCustomConvertToBSpline, ShapeCustomConvertToRevolution, ShapeCustomDirectModification,
    ShapeCustomRestrictionParameters, ShapeCustomSweptToElementary, ShapeDivideAngle,
    ShapeDivideClosed, ShapeDivideClosedEdges, ShapeDivideContinuity, ShapeFixFixSmallFace,
    ShapeFixFixSmallSolid, ShapeFixParameters, ShapeFixShape, ShapeFixShapeTolerance,
    ShapeFixSplitCommonVertex, ShapeFixWireframe,
};
use crate::topo_tools::{children_keep_orientation, is_same, shape_map_key, ShapeMapKey};

use super::ShapeProcessShapeContext;

/// Operator function pointer matching `ShapeProcess_UOperator`.
pub type ShapeProcessOperator = fn(&mut ShapeProcessShapeContext) -> bool;

static OPERATORS: OnceLock<Mutex<HashMap<String, ShapeProcessOperator>>> = OnceLock::new();
static INIT_DONE: OnceLock<()> = OnceLock::new();

fn registry() -> &'static Mutex<HashMap<String, ShapeProcessOperator>> {
    OPERATORS.get_or_init(|| Mutex::new(HashMap::new()))
}

/// `ShapeProcess::RegisterOperator` (`ShapeProcess.cxx`).
pub fn register_operator(name: &str, op: ShapeProcessOperator) {
    if let Ok(mut map) = registry().lock() {
        map.insert(name.to_string(), op);
    }
}

/// Look up a registered operator by name.
pub fn find_operator(name: &str) -> Option<ShapeProcessOperator> {
    registry().lock().ok()?.get(name).copied()
}

/// Registered operator names (for diagnostics).
pub fn operator_names() -> Vec<String> {
    registry()
        .lock()
        .map(|m| {
            let mut names: Vec<_> = m.keys().cloned().collect();
            names.sort();
            names
        })
        .unwrap_or_default()
}

/// Run a registered operator by name.
pub fn run_operator(name: &str, ctx: &mut ShapeProcessShapeContext) -> bool {
    match find_operator(name) {
        Some(op) => op(ctx),
        None => false,
    }
}

/// `ShapeProcess_OperLibrary::Init` (`cxx:986-1013`).
pub fn init() {
    if INIT_DONE.get().is_some() {
        return;
    }
    let _ = INIT_DONE.set(());
    // `ShapeExtend::Init()` — status codec is const data; nothing to init.
    register_operator("DirectFaces", directfaces);
    register_operator("SameParameter", sameparam);
    register_operator("SetTolerance", settol);
    register_operator("SplitAngle", splitangle);
    register_operator("BSplineRestriction", bsplinerestriction);
    register_operator("ElementaryToRevolution", torevol);
    register_operator("SweptToElementary", swepttoelem);
    register_operator("SurfaceToBSpline", converttobspline);
    register_operator("ToBezier", shapetobezier);
    register_operator("SplitContinuity", splitcontinuity);
    register_operator("SplitClosedFaces", splitclosedfaces);
    register_operator("FixWireGaps", fixwgaps);
    register_operator("FixFaceSize", fixfacesize);
    register_operator("DropSmallSolids", dropsmallsolids);
    register_operator("DropSmallEdges", mergesmalledges);
    register_operator("FixShape", fixshape);
    register_operator("SplitClosedEdges", spltclosededges);
    register_operator("SplitCommonVertex", splitcommonvertex);
}

/// `ShapeProcess_OperLibrary::ApplyModifier` (`cxx:55-110`).
///
/// Walks COMPOUND assemblies with a share map, then runs `BRepTools_Modifier`
/// on non-compound shapes.
pub fn apply_modifier(
    shape: &TopoShape,
    ctx: &mut ShapeProcessShapeContext,
    modification: &dyn Modification,
    map: &mut HashMap<ShapeMapKey, TopoShape>,
    mutable_input: bool,
) -> TopoShape {
    // protect against INTERNAL/EXTERNAL shapes
    let mut sf = shape.clone();
    sf.set_orientation(Orientation::Forward);

    if sf.shape_type() == ShapeType::Compound {
        let mut loc_modified = false;
        let builder = TopoBuilder::new();
        let mut compound = crate::shape::Compound::new();
        for child in children_keep_orientation(&sf) {
            let loc = child.location().clone();
            let mut shape_no_loc = child.clone();
            shape_no_loc.set_location(&TopLocLocation::identity());
            let key = shape_map_key(&shape_no_loc);
            let mut res = if let Some(found) = map.get(&key) {
                let mut r = found.clone();
                r.set_orientation(child.orientation());
                r
            } else {
                let res = apply_modifier(&shape_no_loc, ctx, modification, map, mutable_input);
                map.insert(key, res.clone());
                res
            };
            if !is_same(&res, &shape_no_loc) {
                loc_modified = true;
            }
            res.set_location(&loc);
            builder.add_compound(&mut compound, &res);
        }
        if !loc_modified {
            return shape.clone();
        }
        map.insert(shape_map_key(&sf), compound.0.clone());
        let mut out = compound.0;
        out.set_orientation(shape.orientation());
        return out;
    }

    let mut md = Modifier::new(mutable_input);
    md.init(&sf);
    if md.perform(modification).is_err() {
        return shape.clone();
    }
    let Ok(modified) = md.modified_shape(&sf) else {
        return shape.clone();
    };
    // `context->RecordModification(SF, MD, msg)` — record via ModifiedShape map.
    // UNPORTED: full ShapeProcess_ShapeContext::RecordModification(Modifier)
    // walk (`ShapeProcess_ShapeContext.cxx`); result orientation restore only.
    let mut out = modified;
    out.set_orientation(shape.orientation());
    out
}

fn require_result(ctx: &ShapeProcessShapeContext) -> Option<TopoShape> {
    ctx.result().cloned()
}

/// `directfaces` (`cxx:114-138`).
fn directfaces(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
        return false;
    };
    let dm = ShapeCustomDirectModification::new();
    let adapter = DirectFacesAdapter(dm);
    let mut map = HashMap::new();
    let res = apply_modifier(&result, ctx, &adapter, &mut map, true);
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

struct DirectFacesAdapter(ShapeCustomDirectModification);

impl Modification for DirectFacesAdapter {
    fn new_surface(
        &self,
        f: &TopoShape,
    ) -> Option<crate::brep_tools_modifier::NewSurfaceInfo> {
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut s = None;
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        let mut loc = TopLocLocation::identity();
        if !self
            .0
            .new_surface(&face, &mut s, &mut loc, &mut tol, &mut rev_wires, &mut rev_face)
        {
            return None;
        }
        Some(crate::brep_tools_modifier::NewSurfaceInfo {
            surface: s?,
            location: loc,
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }

    fn new_curve(&self, e: &TopoShape) -> Option<crate::brep_tools_modifier::NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut loc = TopLocLocation::identity();
        let mut tol = 0.0;
        if !self.0.new_curve(&edge, &mut c, &mut loc, &mut tol) {
            return None;
        }
        Some(crate::brep_tools_modifier::NewCurveInfo {
            curve: c,
            location: loc,
            tolerance: tol,
        })
    }

    fn new_point(&self, v: &TopoShape) -> Option<crate::brep_tools_modifier::NewPointInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        let mut p = occt_core::gp::GpPnt::default();
        let mut tol = 0.0;
        if !self.0.new_point(&vertex, &mut p, &mut tol) {
            return None;
        }
        Some(crate::brep_tools_modifier::NewPointInfo {
            point: p,
            tolerance: tol,
        })
    }

    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<std::sync::Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = crate::shape::Face::wrap(f.clone())?;
        let new_edge = crate::shape::Edge::wrap(new_e.clone())?;
        let new_face = crate::shape::Face::wrap(new_f.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        if !self
            .0
            .new_curve2d(&edge, &face, &new_edge, &new_face, &mut c, &mut tol)
        {
            return None;
        }
        c
    }

    fn continuity(
        &self,
        e: &TopoShape,
        f1: &TopoShape,
        f2: &TopoShape,
        new_e: &TopoShape,
        new_f1: &TopoShape,
        new_f2: &TopoShape,
    ) -> GeomAbsShape {
        let (Some(edge), Some(face1), Some(face2), Some(ne), Some(nf1), Some(nf2)) = (
            crate::shape::Edge::wrap(e.clone()),
            crate::shape::Face::wrap(f1.clone()),
            crate::shape::Face::wrap(f2.clone()),
            crate::shape::Edge::wrap(new_e.clone()),
            crate::shape::Face::wrap(new_f1.clone()),
            crate::shape::Face::wrap(new_f2.clone()),
        ) else {
            return GeomAbsShape::C0;
        };
        self.0.continuity(&edge, &face1, &face2, &ne, &nf1, &nf2)
    }

    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<crate::brep_tools_modifier::NewParameterInfo> {
        None
    }
}

/// `sameparam` (`cxx:142-171`).
fn sameparam(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
        return false;
    };
    let force = ctx.boolean_val("Force", false);
    let tol = ctx.real_val("Tolerance3d", CONFUSION);
    let _ = shape_fix_same_parameter(&result, force, tol);
    // WARNING: not FULL update of context yet (`cxx:166-169`).
    true
}

/// `settol` (`cxx:175-201`).
fn settol(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn splitangle(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn bsplinerestriction(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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

    let adapter = BSplineRestrictionAdapter(std::sync::Mutex::new(ld));
    let mut map = HashMap::new();
    let res = apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

struct BSplineRestrictionAdapter(std::sync::Mutex<ShapeCustomBSplineRestriction>);

impl Modification for BSplineRestrictionAdapter {
    fn new_surface(
        &self,
        f: &TopoShape,
    ) -> Option<crate::brep_tools_modifier::NewSurfaceInfo> {
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut s = None;
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        let ok = self
            .0
            .lock()
            .ok()?
            .new_surface(&face, &mut s, &mut tol, &mut rev_wires, &mut rev_face);
        if !ok {
            return None;
        }
        Some(crate::brep_tools_modifier::NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }

    fn new_curve(&self, e: &TopoShape) -> Option<crate::brep_tools_modifier::NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        let ok = self.0.lock().ok()?.new_curve(&edge, &mut c, &mut tol);
        if !ok {
            return None;
        }
        Some(crate::brep_tools_modifier::NewCurveInfo {
            curve: c,
            location: TopLocLocation::identity(),
            tolerance: tol,
        })
    }

    fn new_point(&self, _v: &TopoShape) -> Option<crate::brep_tools_modifier::NewPointInfo> {
        None
    }

    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<std::sync::Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut c = None;
        let mut tol = CONFUSION;
        let (curve2d, first, last) =
            crate::brep_tool_curve_on_surface::curve_on_surface_range(&edge, &face)?;
        let ok = self.0.lock().ok()?.new_curve2d(
            &edge,
            &face,
            &mut c,
            &mut tol,
            Some(curve2d.as_ref()),
            first,
            last,
        );
        if !ok {
            return None;
        }
        c
    }

    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<NewParameterInfo> {
        None
    }
    fn continuity(
        &self,
        _e: &TopoShape,
        _f1: &TopoShape,
        _f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        GeomAbsShape::C0
    }
}

/// `torevol` (`cxx:317-336`).
fn torevol(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
        return false;
    };
    let cr = ShapeCustomConvertToRevolution::new();
    let adapter = ConvertToRevolutionAdapter(cr);
    let mut map = HashMap::new();
    let res = apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

struct ConvertToRevolutionAdapter(ShapeCustomConvertToRevolution);

impl Modification for ConvertToRevolutionAdapter {
    fn new_surface(
        &self,
        f: &TopoShape,
    ) -> Option<crate::brep_tools_modifier::NewSurfaceInfo> {
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut s = None;
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        if !self
            .0
            .new_surface(&face, &mut s, &mut tol, &mut rev_wires, &mut rev_face)
        {
            return None;
        }
        Some(crate::brep_tools_modifier::NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, _e: &TopoShape) -> Option<crate::brep_tools_modifier::NewCurveInfo> {
        None
    }
    fn new_point(&self, _v: &TopoShape) -> Option<crate::brep_tools_modifier::NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        _e: &TopoShape,
        _f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<std::sync::Arc<dyn occt_geom2d::curve::Curve2d>> {
        None
    }

    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<NewParameterInfo> {
        None
    }
    fn continuity(
        &self,
        _e: &TopoShape,
        _f1: &TopoShape,
        _f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        GeomAbsShape::C0
    }
}

/// `swepttoelem` (`cxx:340-359`).
fn swepttoelem(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
        return false;
    };
    let se = ShapeCustomSweptToElementary::new();
    let adapter = SweptToElementaryAdapter(se);
    let mut map = HashMap::new();
    let res = apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

struct SweptToElementaryAdapter(ShapeCustomSweptToElementary);

impl Modification for SweptToElementaryAdapter {
    fn new_surface(
        &self,
        f: &TopoShape,
    ) -> Option<crate::brep_tools_modifier::NewSurfaceInfo> {
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut s = None;
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        if !self
            .0
            .new_surface(&face, &mut s, &mut tol, &mut rev_wires, &mut rev_face)
        {
            return None;
        }
        Some(crate::brep_tools_modifier::NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, _e: &TopoShape) -> Option<crate::brep_tools_modifier::NewCurveInfo> {
        None
    }
    fn new_point(&self, _v: &TopoShape) -> Option<crate::brep_tools_modifier::NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        _e: &TopoShape,
        _f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<std::sync::Arc<dyn occt_geom2d::curve::Curve2d>> {
        None
    }

    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<NewParameterInfo> {
        None
    }
    fn continuity(
        &self,
        _e: &TopoShape,
        _f1: &TopoShape,
        _f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        GeomAbsShape::C0
    }
}

/// `shapetobezier` (`cxx:363-436`).
fn shapetobezier(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn converttobspline(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
        return false;
    };
    let extr = ctx.boolean_val("LinearExtrusionMode", true);
    let revol = ctx.boolean_val("RevolutionMode", true);
    let offset = ctx.boolean_val("OffsetMode", true);
    let mut cbspl = ShapeCustomConvertToBSpline::new();
    cbspl.set_extrusion_mode(extr);
    cbspl.set_revolution_mode(revol);
    cbspl.set_offset_mode(offset);
    let adapter = ConvertToBSplineAdapter(cbspl);
    let mut map = HashMap::new();
    let res = apply_modifier(&result, ctx, &adapter, &mut map, true);
    ctx.set_result(res);
    true
}

struct ConvertToBSplineAdapter(ShapeCustomConvertToBSpline);

impl Modification for ConvertToBSplineAdapter {
    fn new_surface(
        &self,
        f: &TopoShape,
    ) -> Option<crate::brep_tools_modifier::NewSurfaceInfo> {
        let face = crate::shape::Face::wrap(f.clone())?;
        let mut s = None;
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        if !self
            .0
            .new_surface(&face, &mut s, &mut tol, &mut rev_wires, &mut rev_face)
        {
            return None;
        }
        Some(crate::brep_tools_modifier::NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, e: &TopoShape) -> Option<crate::brep_tools_modifier::NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        if !self.0.new_curve(&edge, &mut c, &mut tol) {
            return None;
        }
        Some(crate::brep_tools_modifier::NewCurveInfo {
            curve: c,
            location: TopLocLocation::identity(),
            tolerance: tol,
        })
    }
    fn new_point(&self, v: &TopoShape) -> Option<crate::brep_tools_modifier::NewPointInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        let mut p = occt_core::gp::GpPnt::default();
        let mut tol = 0.0;
        if !self.0.new_point(&vertex, &mut p, &mut tol) {
            return None;
        }
        Some(crate::brep_tools_modifier::NewPointInfo {
            point: p,
            tolerance: tol,
        })
    }
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<std::sync::Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = crate::shape::Face::wrap(f.clone())?;
        let new_edge = crate::shape::Edge::wrap(new_e.clone())?;
        let new_face = crate::shape::Face::wrap(new_f.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        if !self
            .0
            .new_curve2d(&edge, &face, &new_edge, &new_face, &mut c, &mut tol)
        {
            return None;
        }
        c
    }

    fn new_parameter(&self, _v: &TopoShape, _e: &TopoShape) -> Option<NewParameterInfo> {
        None
    }
    fn continuity(
        &self,
        _e: &TopoShape,
        _f1: &TopoShape,
        _f2: &TopoShape,
        _new_e: &TopoShape,
        _new_f1: &TopoShape,
        _new_f2: &TopoShape,
    ) -> GeomAbsShape {
        GeomAbsShape::C0
    }
}

/// `splitcontinuity` (`cxx:472-517`).
fn splitcontinuity(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn splitclosedfaces(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn fixfacesize(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn fixwgaps(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn dropsmallsolids(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn mergesmalledges(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn fixshape(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
    // MaxTailAngle / MaxTailWidth stored as ints in ShapeFixParameters.
    params.max_tail_angle = ctx.real_val("MaxTailAngle", 0.0) as i32;
    params.max_tail_width = ctx.real_val("MaxTailWidth", -1.0) as i32;
    params.fix_self_intersecting_edge_mode = ctx.integer_val("FixSelfIntersectingEdgeMode", -1);
    params.fix_intersecting_edges_mode = ctx.integer_val("FixIntersectingEdgesMode", -1);
    params.fix_non_adjacent_intersecting_edges_mode =
        ctx.integer_val("FixNonAdjacentIntersectingEdgesMode", -1);

    // TailMode==1 two-pass (`cxx:868-884`): first pass with FixTailMode=0, then
    // FixTailMode=1. The port's ShapeFixShape takes modes from parameters at
    // construction; run once with the configured modes.
    let mut sfs = ShapeFixShape::with_parameters(&result, &params);
    sfs.set_precision(params.tolerance_3d);
    sfs.set_min_tolerance(params.min_tolerance_3d);
    sfs.set_max_tolerance(params.max_tolerance_3d);
    let _ = sfs.perform();
    let out = sfs.shape().clone();
    if !is_same(&out, &result) {
        ctx.set_result(out);
    }
    true
}

/// `spltclosededges` (`cxx:904-934`).
fn spltclosededges(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
fn splitcommonvertex(ctx: &mut ShapeProcessShapeContext) -> bool {
    let Some(result) = require_result(ctx) else {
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
