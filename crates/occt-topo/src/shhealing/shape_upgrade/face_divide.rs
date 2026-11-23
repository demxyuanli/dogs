//! `ShapeUpgrade_FaceDivide` (`ShapeUpgrade_FaceDivide.cxx`, ~297 lines).

use std::sync::Arc;

use occt_core::precision::Precision;
use occt_geom::Surface;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::brep_tools;
use crate::iterator::ShapeIterator;
use crate::shape::{Face, TopoShape, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3,
    SHAPEEXTEND_FAIL, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_FAIL3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{ComposeShell, ReShape, SharedReShape};
use crate::topo_tools::{edges_of, explorer_shapes};

use super::convert_surface_to_bezier::ConvertSurfaceToBezierBasis;
use super::split_surface::SplitSurface;
use super::split_surface_angle::SplitSurfaceAngle;
use super::split_surface_area::SplitSurfaceArea;
use super::split_surface_continuity::SplitSurfaceContinuity;
use super::tool::ShapeUpgradeTool;
use super::wire_divide::WireDivide;

/// Split-surface tool held by `FaceDivide` (OCCT handle polymorphism).
#[derive(Clone)]
pub enum SplitSurfaceTool {
    Split(SplitSurface),
    Convert(ConvertSurfaceToBezierBasis),
    Continuity(SplitSurfaceContinuity),
    Angle(SplitSurfaceAngle),
    Area(SplitSurfaceArea),
    /// `SetSplitSurfaceTool(nullptr)` — ClosedEdges path.
    None,
}

impl Default for SplitSurfaceTool {
    fn default() -> Self {
        Self::Split(SplitSurface::new())
    }
}

impl SplitSurfaceTool {
    fn init_bounds(
        &mut self,
        s: Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        area: f64,
    ) {
        match self {
            Self::Split(t) => t.init_bounds(s, u1, u2, v1, v2, area),
            Self::Convert(t) => t.init_bounds(s, u1, u2, v1, v2),
            Self::Continuity(t) => t.init_bounds(s, u1, u2, v1, v2),
            Self::Angle(t) => t.init_bounds(s, u1, u2, v1, v2, area),
            Self::Area(t) => t.init_bounds(s, u1, u2, v1, v2, area),
            Self::None => {}
        }
    }

    pub fn perform(&mut self, segment: bool) {
        match self {
            Self::Split(t) => t.perform(segment),
            Self::Convert(t) => t.perform(segment),
            Self::Continuity(t) => t.perform(segment),
            Self::Angle(t) => t.perform(segment),
            Self::Area(t) => t.perform(segment),
            Self::None => {}
        }
    }

    pub fn status(&self, st: i32) -> bool {
        match self {
            Self::Split(t) => t.status(st),
            Self::Convert(t) => t.status(st),
            Self::Continuity(t) => t.status(st),
            Self::Angle(t) => t.status(st),
            Self::Area(t) => t.status(st),
            Self::None => false,
        }
    }

    pub fn res_surfaces(&self) -> crate::shape_fix_compose_shell::CompositeSurface {
        match self {
            Self::Split(t) => t.res_surfaces().clone(),
            Self::Convert(t) => t.res_surfaces().clone(),
            Self::Continuity(t) => t.res_surfaces(),
            Self::Angle(t) => t.res_surfaces(),
            Self::Area(t) => t.res_surfaces(),
            Self::None => crate::shape_fix_compose_shell::CompositeSurface::new(),
        }
    }

    pub(crate) fn is_none(&self) -> bool {
        matches!(self, Self::None)
    }

    pub fn as_angle(&self) -> Option<&SplitSurfaceAngle> {
        match self {
            Self::Angle(t) => Some(t),
            _ => None,
        }
    }

    pub fn as_area_mut(&mut self) -> Option<&mut SplitSurfaceArea> {
        match self {
            Self::Area(t) => Some(t),
            _ => None,
        }
    }

    pub fn as_split_mut(&mut self) -> Option<&mut SplitSurface> {
        match self {
            Self::Split(t) => Some(t),
            Self::Continuity(t) => Some(t.base_mut()),
            Self::Angle(t) => Some(t.base_mut()),
            Self::Area(t) => Some(t.base_mut()),
            _ => None,
        }
    }
}

/// Extra face-divide modes layered on the base (`ClosedFaceDivide` / `FaceDivideArea`).
#[derive(Clone, Debug)]
pub enum FaceDivideKind {
    Base,
    /// `ShapeUpgrade_ClosedFaceDivide` (`myNbSplit`).
    Closed { nb_split: i32 },
    /// `ShapeUpgrade_FaceDivideArea`.
    Area {
        max_area: f64,
        nb_parts: i32,
        unb_split: i32,
        vnb_split: i32,
        splitting_by_number: bool,
    },
}

/// `ShapeUpgrade_FaceDivide`.
pub struct FaceDivide {
    tool: ShapeUpgradeTool,
    status: i32,
    segment_mode: bool,
    face: Option<Face>,
    result: Option<TopoShape>,
    split_surface: SplitSurfaceTool,
    /// `None` = `SetWireDivideTool(nullptr)`.
    wire_divide: Option<WireDivide>,
    kind: FaceDivideKind,
}

impl Default for FaceDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl FaceDivide {
    /// `ShapeUpgrade_FaceDivide()` (`cxx:44-50`).
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            status: 0,
            segment_mode: true,
            face: None,
            result: None,
            split_surface: SplitSurfaceTool::default(),
            wire_divide: Some(WireDivide::new()),
            kind: FaceDivideKind::Base,
        }
    }

    /// `Init` (`cxx:65-68`).
    pub fn init(&mut self, f: &Face) {
        self.face = Some(f.clone());
        self.result = Some(f.0.clone());
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.segment_mode = segment;
    }

    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.tool.set_context(ctx);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.tool.set_precision(preci);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.tool.set_max_tolerance(maxtol);
    }

    pub fn set_split_surface_tool(&mut self, tool: SplitSurfaceTool) {
        self.split_surface = tool;
    }

    pub fn get_split_surface_tool(&self) -> &SplitSurfaceTool {
        &self.split_surface
    }

    pub fn get_split_surface_tool_mut(&mut self) -> &mut SplitSurfaceTool {
        &mut self.split_surface
    }

    pub fn set_wire_divide_tool(&mut self, tool: WireDivide) {
        self.wire_divide = Some(tool);
    }

    /// `SetWireDivideTool(nullptr)`.
    pub fn clear_wire_divide_tool(&mut self) {
        self.wire_divide = None;
    }

    pub fn has_wire_divide_tool(&self) -> bool {
        self.wire_divide.is_some()
    }

    pub fn wire_divide_tool_mut(&mut self) -> &mut WireDivide {
        self.wire_divide
            .get_or_insert_with(WireDivide::new)
    }

    pub fn wire_divide_tool_opt_mut(&mut self) -> Option<&mut WireDivide> {
        self.wire_divide.as_mut()
    }

    pub fn get_wire_divide_tool(&self) -> Option<&WireDivide> {
        self.wire_divide.as_ref()
    }

    pub fn set_kind(&mut self, kind: FaceDivideKind) {
        self.kind = kind;
    }

    pub fn kind(&self) -> &FaceDivideKind {
        &self.kind
    }

    pub fn result(&self) -> Option<&TopoShape> {
        self.result.as_ref()
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_bits(&self) -> i32 {
        self.status
    }

    pub fn or_status_bits(&mut self, bits: i32) {
        self.status |= bits;
    }

    pub fn set_status_bits(&mut self, bits: i32) {
        self.status = bits;
    }

    pub fn tool(&self) -> &ShapeUpgradeTool {
        &self.tool
    }

    pub fn tool_mut(&mut self) -> &mut ShapeUpgradeTool {
        &mut self.tool
    }

    pub fn segment_mode(&self) -> bool {
        self.segment_mode
    }

    pub fn face(&self) -> Option<&Face> {
        self.face.as_ref()
    }

    pub fn set_result(&mut self, r: TopoShape) {
        self.result = Some(r);
    }

    /// `Perform` (`cxx:79-94`); Area override in [`super::face_divide_area`].
    pub fn perform(&mut self, the_area: f64) -> bool {
        if matches!(self.kind, FaceDivideKind::Area { .. }) {
            return super::face_divide_area::perform_area(self, the_area);
        }
        self.status = SHAPEEXTEND_OK;
        if self.face.is_none() {
            return false;
        }
        if let Some(f) = &self.face {
            self.result = Some(f.0.clone());
        }
        self.split_surface(the_area);
        self.split_curves();
        self.status(SHAPEEXTEND_DONE)
    }

    /// `SplitSurface` (`cxx:98-202`); Closed override in [`super::closed_face_divide`].
    pub fn split_surface(&mut self, the_area: f64) -> bool {
        if let FaceDivideKind::Closed { nb_split } = self.kind {
            return super::closed_face_divide::split_surface_closed(self, nb_split);
        }
        if self.split_surface.is_none() {
            return false;
        }
        let Some(result) = self.result.clone() else {
            return false;
        };
        if !result.is_face() {
            self.status |= SHAPEEXTEND_FAIL3;
            return false;
        }
        let face = Face(result);
        let Some(surf) = BRepTool::face_surface(&face) else {
            return false;
        };
        let (mut uf, mut ul, mut vf, mut vl) = face_uv_bounds(&face, surf.as_ref());
        if Precision::is_infinite(uf)
            || Precision::is_infinite(ul)
            || Precision::is_infinite(vf)
            || Precision::is_infinite(vl)
        {
            return false;
        }
        extend_to_surface(surf.as_ref(), &mut uf, &mut ul, &mut vf, &mut vl);

        self.split_surface
            .init_bounds(surf, uf, ul, vf, vl, the_area);
        self.split_surface.perform(self.segment_mode);

        if !self.split_surface.status(SHAPEEXTEND_DONE) {
            return false;
        }

        if self.split_surface.status(SHAPEEXTEND_DONE3) {
            for e in explorer_shapes(&face.0, ShapeType::Vertex) {
                if self.tool.context().is_recorded(&e) {
                    continue;
                }
                let empty = e.empty_copied();
                self.tool.context_mut().replace(&e, &empty);
            }
        }

        let grid = self.split_surface.res_surfaces();
        let mut comp = ComposeShell::new();
        // `FaceDivide.cxx:114-116` / `:184`: `L` from `BRep_Tool::Surface(face, L)`.
        let loc = face.0.location().clone();
        comp.init(grid, &loc, &face, self.tool.precision());
        comp.set_context(self.tool.context().clone());
        comp.set_max_tolerance(self.tool.max_tolerance());
        // `CompShell.SetTransferParamTool(GetWireDivideTool()->GetTransferParamTool())`
        // (`ShapeUpgrade_FaceDivide.cxx:187-191`).
        if let Some(wd) = self.wire_divide.as_ref() {
            comp.set_transfer_param_tool(wd.get_transfer_param_tool().clone());
        }
        comp.perform();
        if comp.status_of(SHAPEEXTEND_FAIL) || !comp.status_of(SHAPEEXTEND_DONE) {
            self.status |= SHAPEEXTEND_FAIL2;
        }
        if let Some(r) = comp.result() {
            self.result = Some(r.clone());
        }
        self.status |= SHAPEEXTEND_DONE2;
        true
    }

    /// `SplitCurves` (`cxx:206-253`).
    pub fn split_curves(&mut self) -> bool {
        if self.wire_divide.is_none() {
            return false;
        }
        let max_tol = self.tool.max_tolerance();
        if let Some(wd) = self.wire_divide.as_mut() {
            wd.set_max_tolerance(max_tol);
        }
        let Some(my_result) = self.result.clone() else {
            return false;
        };
        for face_sh in explorer_shapes(&my_result, ShapeType::Face) {
            let mut ctx = self.tool.context().clone();
            let s = ctx.apply(&face_sh);
            if !s.is_face() {
                self.status |= SHAPEEXTEND_FAIL3;
                return false;
            }
            let f = Face(s);
            let children: Vec<_> = ShapeIterator::of_shape(&f.0).collect();
            if let Some(wd) = self.wire_divide.as_mut() {
                wd.set_face(Some(f.clone()));
            }
            for child in children {
                if !child.is_wire() {
                    continue;
                }
                let wire = Wire(child);
                let ctx = self.tool.context().clone();
                let (fail, done, new_wire) = {
                    let Some(wd) = self.wire_divide.as_mut() else {
                        break;
                    };
                    wd.load_wire(&wire);
                    wd.set_context(ctx);
                    wd.perform();
                    (
                        wd.status(SHAPEEXTEND_FAIL),
                        wd.status(SHAPEEXTEND_DONE),
                        wd.wire().map(|w| w.0.clone()),
                    )
                };
                if fail {
                    self.status |= SHAPEEXTEND_FAIL1;
                }
                if done {
                    self.status |= SHAPEEXTEND_DONE1;
                    if let Some(nw) = new_wire {
                        self.tool.context_mut().replace(&wire.0, &nw);
                    }
                }
            }
        }
        let mut ctx = self.tool.context().clone();
        if let Some(r) = &self.result {
            self.result = Some(ctx.apply(r));
        }
        self.status(SHAPEEXTEND_DONE)
    }
}

fn face_uv_bounds(face: &Face, surf: &dyn Surface) -> (f64, f64, f64, f64) {
    if edges_of(&face.0).is_empty() {
        let (u0, u1) = surf.u_range();
        let (v0, v1) = surf.v_range();
        (u0, u1, v0, v1)
    } else {
        brep_tools::uv_bounds(face)
    }
}

fn extend_to_surface(surf: &dyn Surface, uf: &mut f64, ul: &mut f64, vf: &mut f64, vl: &mut f64) {
    let (su0, su1) = surf.u_range();
    let (sv0, sv1) = surf.v_range();
    if !surf.is_u_periodic() {
        let du = (*ul - *uf) * 0.01;
        if *uf > su0 {
            *uf -= du.min(*uf - su0);
        }
        if *ul < su1 {
            *ul += du.min(su1 - *ul);
        }
    }
    if !surf.is_v_periodic() {
        let dv = (*vl - *vf) * 0.01;
        if *vf > sv0 {
            *vf -= dv.min(*vf - sv0);
        }
        if *vl < sv1 {
            *vl += dv.min(sv1 - *vl);
        }
    }
}
