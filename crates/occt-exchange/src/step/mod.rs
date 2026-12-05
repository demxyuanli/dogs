//! Phase 4 module: step — STEP (ISO 10303-21) physical-file exchange.
//!
//! Ports `STEPControl_Writer` / `STEPControl_Reader` for the BRep port.
//! Writes and reads the classic EXPRESS entity set for B-rep solids:
//! `CARTESIAN_POINT`, `DIRECTION`, `VECTOR`, `AXIS2_PLACEMENT_3D`,
//! `LINE`, `CIRCLE`, `ELLIPSE`, `HYPERBOLA`, `PARABOLA`, `POLYLINE`,
//! `B_SPLINE_CURVE`, `B_SPLINE_CURVE_WITH_KNOTS`, `TRIMMED_CURVE`,
//! `OFFSET_CURVE_3D`, `PLANE`, `CYLINDRICAL_SURFACE`, `CONICAL_SURFACE`,
//! `SPHERICAL_SURFACE`, `TOROIDAL_SURFACE`, `B_SPLINE_SURFACE`,
//! `B_SPLINE_SURFACE_WITH_KNOTS`, `VERTEX_POINT`, `EDGE_CURVE`,
//! `ORIENTED_EDGE`, `EDGE_LOOP`, `FACE_OUTER_BOUND`, `FACE_BOUND`,
//! `ADVANCED_FACE`, `CLOSED_SHELL`, `MANIFOLD_SOLID_BREP`, plus the
//! product/representation scaffolding (`PRODUCT`, `PRODUCT_DEFINITION`,
//! `PRODUCT_DEFINITION_SHAPE`, `SHAPE_REPRESENTATION`,
//! `PRODUCT_DEFINITION_SHAPE_REPRESENTATION`,
//! `ADVANCED_BREP_SHAPE_REPRESENTATION`, `NEXT_ASSEMBLY_USAGE_OCCURRENCE`)
//! and the presentation/attribute layer (`COLOUR_RGB`,
//! `SURFACE_STYLE_FILL_AREA`, `SURFACE_STYLE_USAGE`, `STYLED_ITEM`,
//! `SI_UNIT`, `DIMENSIONAL_EXPONENTS`).
//!
//! Curves and surfaces cannot be downcast from `Arc<dyn Curve>` /
//! `Arc<dyn Surface>`, so each family is identified through the geometry's own
//! type queries (`gp_line` / `gp_circ` / `gp_ellipse` / ... /
//! `osculating_bspline`), mirroring `GeomAdaptor`'s `GetType()` tag at a
//! slightly higher cost. No branch classifies by sampling: the old
//! `classify_curve` family (`|d²|` samples plus a `0.02` threshold, audit A3)
//! is gone.
//!
//! Non-analytic geometry is written as B-splines: a genuine
//! `GeomBSplineCurve` / `GeomBSplineSurface` (or a `Geom_BezierSurface` over
//! the same chain, `GeomToStep_MakeBoundedSurface.cxx:41-80`) is emitted
//! exactly through [`write_bspline_curve`] / [`write_bspline_surface`] with its
//! own poles and knots, so the shape-level writers
//! ([`write_step_with_splines`], [`write_step_with_options`]) round-trip
//! arbitrary geometry. There is no sampling fallback on either side: the
//! surface side writes the surface's own B-spline data (or the plane
//! placeholder), and a curve that escapes every arm leaves its `EDGE_CURVE`
//! geometry unset (`$`), exactly as `GeomToStep_MakeCurve.cxx:100-103` leaves
//! `done = false`.
//!
//! The top-level writers mirror `STEPControl_Writer`'s API surface:
//! [`write_step`] / [`write_shape_step`] for plain output,
//! [`write_step_with_splines`] for B-spline coverage, and the attribute
//! variants [`write_step_with_name`], [`write_step_with_color`],
//! [`write_step_with_units`] and [`write_step_assembly`] for the STEP
//! product/presentation layer. Each has a file-writing counterpart and a
//! symmetric reader.
mod prelude {

pub(crate) use std::cell::RefCell;
pub(crate) use std::collections::{HashMap, HashSet};
pub(crate) use std::f64::consts::PI;
pub(crate) use std::sync::Arc;

pub(crate) use occt_core::gp::{
    GpAx1, GpAx2, GpAx22d, GpAx2d, GpAx3, GpCirc, GpCirc2d, GpCone, GpCylinder, GpDir, GpDir2d,
    GpElips, GpElips2d, GpHypr, GpLin, GpParab, GpPln, GpPnt, GpPnt2d, GpSphere, GpTorus, GpVec,
    GpVec2d, GpXyz,
};
pub(crate) use occt_geom::{
    bspline_surface::GeomBSplineSurface, Curve, GeomBSplineCurve, GeomBezierCurve, GeomCircle,
    GeomCone, GeomCylinder, GeomEllipse, GeomHyperbola, GeomLine, GeomOffsetCurve,
    GeomOffsetSurface, GeomParabola, GeomPlane, GeomRectangularTrimmedSurface, GeomSphere,
    GeomSurfaceOfLinearExtrusion, GeomSurfaceOfRevolution, GeomTorus, GeomTrimmedCurve,
    GeomTrimmedCurveBasis, Surface,
};
pub(crate) use occt_geom2d::curve::Curve2d;
pub(crate) use occt_geom2d::{
    bspline_curve::Geom2dBSplineCurve, circle::Geom2dCircle, ellipse::Geom2dEllipse,
    line::Geom2dLine, trimmed::Geom2dTrimmedCurve,
};

pub(crate) use occt_topo::abs::{Orientation, ShapeType};
pub(crate) use occt_topo::brep_surface::{classify_surface, face_plane, sphere_center, SurfaceKind};
pub(crate) use occt_topo::brep_tool::BRepTool;
pub(crate) use occt_topo::builder::TopoBuilder;
pub(crate) use crate::model::BRepModel;
pub(crate) use occt_topo::shape::{Edge, Face, Shell, Solid, TopoShape, Vertex, Wire};
pub(crate) use occt_topo::tgeometry::GeometryRegistry;
pub(crate) use occt_topo::topo_tools::{edges_of_wire, edge_vertices, wires_of_face};

}


mod format;
mod write_context;
mod transfer;
mod clean_text;
mod iso8859_tables;
mod read_topology;
mod read_geometry;
mod read_assembly;
mod read_colors;
mod construct_styles;
pub mod construct;
mod rendering_properties;
pub(crate) use write_context::write_preheal;
pub(crate) use write_context::write_preheal_with_map;
pub(crate) use write_context::style_items_for;
pub mod control;
pub mod geom_to_step;
pub mod interface_load;
pub mod step_geom;
pub mod step_model;
pub mod step_to_geom;
pub mod step_to_topo_ds;
pub mod topo_to_step;
pub use interface_load::load_step_interface_model;
pub(crate) use read_geometry::data_section;
pub mod edit;
pub mod dim_tol;
pub mod ap242;
pub mod repr_aspect;
pub mod rw_dim_tol;
pub mod caf_attr_scan;
pub use format::*;
pub use write_context::*;
pub(crate) use write_context::write_step_assembly_with_occurrence_ids;
pub(crate) use write_context::write_step_assembly_with_occurrence_ids_and_items;
pub use transfer::*;
pub use read_geometry::*;
use construct_styles::*;
pub use rendering_properties::*;
pub use control::{
    ActorRead as StepActorRead, ActorWrite as StepActorWrite, StepController, StepDataFactors,
    StepGeomItem, StepModelHandle, StepModelType as StepControlModelType, StepWriteParams,
    Writer as StepControlWriter,
};
pub use edit::{
    new_model as step_edit_new_model, new_select_placed_item, new_select_sdr, new_select_shape_repr,
    protocol as step_edit_protocol, sign_type as step_edit_sign_type, EditContext, EditSdr,
};
pub use dim_tol::GdtEntityIndex;
pub use rw_dim_tol::{
    is_write_supported, write_all_from_index, write_datum, write_entity_from_index,
    write_geometric_tolerance_auto, write_gisu, write_shape_aspect,
};
pub use caf_attr_scan::AttrScan;
pub use construct::{
    absolute_extern_path, scale_measure_value, Ap203Context, Ap203Defaults, Ap203Roles, ApdFields,
    Assembly, AssemblyLinkDraft, AssemblyTransform, CharacterizedTarget, ConstructTool, ContextTool,
    ExternRefSlot, ExternRefs, ExternWriteRoot, Part, PartDraft, StyleDraft, StylesWrite,
    UnitContext, ValidationDraft, ValidationProp, ValidationPropKind, ValidationProps,
    reverse_refs, derived_unit_elements,
};

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
