use super::prelude::*;
pub(crate) struct DirectFacesAdapter(pub(crate) ShapeCustomDirectModification);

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

pub(crate) struct BSplineRestrictionAdapter(pub(crate) std::sync::Mutex<ShapeCustomBSplineRestriction>);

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

pub(crate) struct ConvertToRevolutionAdapter(pub(crate) ShapeCustomConvertToRevolution);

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

pub(crate) struct SweptToElementaryAdapter(pub(crate) ShapeCustomSweptToElementary);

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

pub(crate) struct ConvertToBSplineAdapter(pub(crate) ShapeCustomConvertToBSpline);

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
