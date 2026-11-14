//! `ShapeCustom` facade (`ShapeCustom.cxx`, ~254 lines).
//!
//! Free functions that wrap `BRepTools_Modifier` + the ShapeCustom_*
//! modification classes. Does not edit `ShapeCustom_DirectModification`
//! (Batch17 Part A).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::gp::{GpPnt, GpTrsf};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::toploc::TopLocLocation;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tools_modifier::{
    Modification, Modifier, NewCurveInfo, NewParameterInfo, NewPointInfo, NewSurfaceInfo,
};
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Face, TopoShape};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::{children_keep_orientation, is_same, shape_map_key, ShapeMapKey};

use super::{
    ShapeCustomBSplineRestriction, ShapeCustomConvertToBSpline, ShapeCustomConvertToRevolution,
    ShapeCustomDirectModification, ShapeCustomRestrictionParameters, ShapeCustomSweptToElementary,
};

/// `ShapeCustom::ApplyModifier` (`cxx:103-199`).
pub fn apply_modifier(
    shape: &TopoShape,
    modification: &dyn Modification,
    context: &mut HashMap<ShapeMapKey, TopoShape>,
    mut reshape: Option<&mut SharedReShape>,
) -> TopoShape {
    let mut sf = shape.clone();
    sf.set_orientation(Orientation::Forward);

    if sf.shape_type() == ShapeType::Compound {
        let mut loc_modified = false;
        let builder = TopoBuilder::new();
        let mut c = Compound::new();
        // Clear location on the compound walk key (`cxx:122`).
        sf.set_location(&TopLocLocation::identity());
        for child in children_keep_orientation(&sf) {
            let mut a_shape_no_loc = child.clone();
            a_shape_no_loc.set_location(&TopLocLocation::identity());
            let key = shape_map_key(&a_shape_no_loc);
            let mut res = if let Some(found) = context.get(&key) {
                let mut r = found.clone();
                r.set_orientation(child.orientation());
                r.set_location(child.location());
                r
            } else {
                apply_modifier(&child, modification, context, reshape.as_deref_mut())
            };
            loc_modified |= !is_same(&res, &child);
            builder.add_compound(&mut c, &res);
            let _ = &mut res;
        }
        if !loc_modified {
            return shape.clone();
        }
        sf.set_orientation(shape.orientation());
        let mut out = c.0;
        out.set_orientation(shape.orientation());
        context.insert(shape_map_key(&sf), out.clone());
        out.set_location(shape.location());
        if let Some(rs) = reshape {
            rs.replace(shape, &out);
        }
        return out;
    }

    let mut md = Modifier::new(false);
    md.init(&sf);
    if md.perform(modification).is_err() || !md.is_done() {
        return shape.clone();
    }
    let Ok(mut a_result) = md.modified_shape(&sf) else {
        return shape.clone();
    };
    a_result.set_orientation(shape.orientation());
    if !is_same(&sf, &a_result) {
        let mut key_s = shape.located(&TopLocLocation::identity());
        let mut key_r = a_result.located(&TopLocLocation::identity());
        context.insert(shape_map_key(&key_s), key_r.clone());
        let _ = (&mut key_s, &mut key_r);
    }
    if let Some(rs) = reshape {
        update_shape_build(&sf, &md, rs);
    }
    a_result
}

/// `UpdateHistoryShape` (`cxx:45-68`).
fn update_history_shape(
    the_shape: &TopoShape,
    the_modifier: &Modifier,
    the_reshape: &mut SharedReShape,
) -> bool {
    let a_result = match the_modifier.modified_shape(the_shape) {
        Ok(s) => s,
        Err(_) => return false,
    };
    if !a_result.is_null() && !is_same(the_shape, &a_result) {
        the_reshape.replace(the_shape, &a_result);
        return true;
    }
    false
}

/// `UpdateHistory` (`cxx:74-86`).
fn update_history(
    the_shape: &TopoShape,
    the_modifier: &Modifier,
    the_reshape: &mut SharedReShape,
) {
    for a_current in children_keep_orientation(the_shape) {
        if update_history_shape(&a_current, the_modifier, the_reshape) {
            update_history(&a_current, the_modifier, the_reshape);
        }
    }
}

/// `UpdateShapeBuild` (`cxx:92-98`).
fn update_shape_build(
    the_shape: &TopoShape,
    the_modifier: &Modifier,
    the_reshape: &mut SharedReShape,
) {
    update_history_shape(the_shape, the_modifier, the_reshape);
    update_history(the_shape, the_modifier, the_reshape);
}

/// `ShapeCustom::DirectFaces` (`cxx:203-210`).
pub fn direct_faces(shape: &TopoShape) -> TopoShape {
    let dm = ShapeCustomDirectModification::new();
    let adapter = DirectFacesMod(dm);
    let mut context = HashMap::new();
    apply_modifier(shape, &adapter, &mut context, None)
}

/// `ShapeCustom::ScaleShape` (`cxx:214-223`).
///
/// UNPORTED: `ShapeCustom_TrsfModification` class body — returns `S` unchanged
/// until that modification is ported (`ShapeCustom_TrsfModification.cxx`).
pub fn scale_shape(shape: &TopoShape, scale: f64) -> TopoShape {
    let mut t = GpTrsf::identity();
    let _ = t.set_scale(&GpPnt::new(0.0, 0.0, 0.0), scale);
    // ShapeCustom_TrsfModification.cxx — UNPORTED.
    let _ = t;
    shape.clone()
}

/// `ShapeCustom::BSplineRestriction` (`cxx:227-255`).
pub fn bspline_restriction(
    shape: &TopoShape,
    tol3d: f64,
    tol2d: f64,
    max_degree: i32,
    max_nb_segment: i32,
    continuity3d: GeomAbsShape,
    continuity2d: GeomAbsShape,
    degree: bool,
    rational: bool,
    params: ShapeCustomRestrictionParameters,
) -> TopoShape {
    let mut bsr = ShapeCustomBSplineRestriction::new();
    bsr.tol3d = tol3d;
    bsr.tol2d = tol2d;
    bsr.max_degree = max_degree;
    bsr.nb_max_seg = max_nb_segment;
    bsr.continuity3d = continuity3d;
    bsr.continuity2d = continuity2d;
    bsr.priority_degree = degree;
    bsr.rational = rational;
    bsr.params = params;
    let adapter = BSplineRestrictionMod(std::sync::Mutex::new(bsr));
    let mut context = HashMap::new();
    apply_modifier(shape, &adapter, &mut context, None)
}

/// `ShapeCustom::ConvertToRevolution` (`cxx:259-266`).
pub fn convert_to_revolution(shape: &TopoShape) -> TopoShape {
    let cr = ShapeCustomConvertToRevolution::new();
    let adapter = ConvertToRevolutionMod(cr);
    let mut context = HashMap::new();
    apply_modifier(shape, &adapter, &mut context, None)
}

/// `ShapeCustom::SweptToElementary` (`cxx:270-277`).
pub fn swept_to_elementary(shape: &TopoShape) -> TopoShape {
    let se = ShapeCustomSweptToElementary::new();
    let adapter = SweptToElementaryMod(se);
    let mut context = HashMap::new();
    apply_modifier(shape, &adapter, &mut context, None)
}

/// `ShapeCustom::ConvertToBSpline` (`cxx:281-296`).
pub fn convert_to_bspline(
    shape: &TopoShape,
    extr_mode: bool,
    revol_mode: bool,
    offset_mode: bool,
    plane_mode: bool,
) -> TopoShape {
    let mut bs = ShapeCustomConvertToBSpline::new();
    bs.set_extrusion_mode(extr_mode);
    bs.set_revolution_mode(revol_mode);
    bs.set_offset_mode(offset_mode);
    bs.set_plane_mode(plane_mode);
    let adapter = ConvertToBSplineMod(bs);
    let mut context = HashMap::new();
    apply_modifier(shape, &adapter, &mut context, None)
}

// ---- Modification adapters (do not edit DirectModification Part A) ----

struct DirectFacesMod(ShapeCustomDirectModification);

impl Modification for DirectFacesMod {
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
        let mut s = None;
        let mut loc = TopLocLocation::identity();
        let mut tol = 0.0;
        let mut rev_wires = false;
        let mut rev_face = false;
        if !self
            .0
            .new_surface(&face, &mut s, &mut loc, &mut tol, &mut rev_wires, &mut rev_face)
        {
            return None;
        }
        Some(NewSurfaceInfo {
            surface: s?,
            location: loc,
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut loc = TopLocLocation::identity();
        let mut tol = 0.0;
        if !self.0.new_curve(&edge, &mut c, &mut loc, &mut tol) {
            return None;
        }
        Some(NewCurveInfo {
            curve: c,
            location: loc,
            tolerance: tol,
        })
    }
    fn new_point(&self, _v: &TopoShape) -> Option<NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let new_edge = crate::shape::Edge::wrap(new_e.clone())?;
        let new_face = Face::wrap(new_f.clone())?;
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

struct BSplineRestrictionMod(std::sync::Mutex<ShapeCustomBSplineRestriction>);

impl Modification for BSplineRestrictionMod {
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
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
        Some(NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        let ok = self.0.lock().ok()?.new_curve(&edge, &mut c, &mut tol);
        if !ok {
            return None;
        }
        Some(NewCurveInfo {
            curve: c,
            location: TopLocLocation::identity(),
            tolerance: tol,
        })
    }
    fn new_point(&self, _v: &TopoShape) -> Option<NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let mut c = None;
        let mut tol = 0.0;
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

struct ConvertToRevolutionMod(ShapeCustomConvertToRevolution);

impl Modification for ConvertToRevolutionMod {
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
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
        Some(NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, _e: &TopoShape) -> Option<NewCurveInfo> {
        None
    }
    fn new_point(&self, _v: &TopoShape) -> Option<NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        _e: &TopoShape,
        _f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<Arc<dyn occt_geom2d::curve::Curve2d>> {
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

struct SweptToElementaryMod(ShapeCustomSweptToElementary);

impl Modification for SweptToElementaryMod {
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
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
        Some(NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, _e: &TopoShape) -> Option<NewCurveInfo> {
        None
    }
    fn new_point(&self, _v: &TopoShape) -> Option<NewPointInfo> {
        None
    }
    fn new_curve2d(
        &self,
        _e: &TopoShape,
        _f: &TopoShape,
        _new_e: &TopoShape,
        _new_f: &TopoShape,
    ) -> Option<Arc<dyn occt_geom2d::curve::Curve2d>> {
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

struct ConvertToBSplineMod(ShapeCustomConvertToBSpline);

impl Modification for ConvertToBSplineMod {
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let face = Face::wrap(f.clone())?;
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
        Some(NewSurfaceInfo {
            surface: s?,
            location: TopLocLocation::identity(),
            tolerance: tol,
            rev_wires,
            rev_face,
        })
    }
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let mut c = None;
        let mut tol = 0.0;
        if !self.0.new_curve(&edge, &mut c, &mut tol) {
            return None;
        }
        Some(NewCurveInfo {
            curve: c,
            location: TopLocLocation::identity(),
            tolerance: tol,
        })
    }
    fn new_point(&self, v: &TopoShape) -> Option<NewPointInfo> {
        let vertex = crate::shape::Vertex::wrap(v.clone())?;
        let mut p = GpPnt::default();
        let mut tol = 0.0;
        if !self.0.new_point(&vertex, &mut p, &mut tol) {
            return None;
        }
        Some(NewPointInfo {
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
    ) -> Option<Arc<dyn occt_geom2d::curve::Curve2d>> {
        let edge = crate::shape::Edge::wrap(e.clone())?;
        let face = Face::wrap(f.clone())?;
        let new_edge = crate::shape::Edge::wrap(new_e.clone())?;
        let new_face = Face::wrap(new_f.clone())?;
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
