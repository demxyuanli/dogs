//! `TopoDSToStep` package (`TKDESTEP/TopoDSToStep`).
//!
//! Makers used by `STEPControl_ActorWrite::TransferShape` for real geometry
//! emission (ManifoldSolidBrep / SBSM / GeometricCurveSet / MakeStep*).

mod add_result;
mod builder;
mod errors;
mod faceted_tool;
mod make_brep_with_voids;
mod make_faceted_brep;
mod make_faceted_brep_and_brep_with_voids;
mod make_geometric_curve_set;
mod make_manifold_solid_brep;
mod make_shell_based_surface_model;
mod make_step_edge;
mod make_step_face;
mod make_step_vertex;
mod make_step_wire;
mod make_tessellated_item;
mod root;
mod tool;
mod wireframe_builder;

pub use add_result::{add_result, add_tool_map};
pub use builder::Builder;
pub use errors::*;
pub use faceted_tool::FacetedTool;
pub use make_brep_with_voids::MakeBrepWithVoids;
pub use make_faceted_brep::MakeFacetedBrep;
pub use make_faceted_brep_and_brep_with_voids::MakeFacetedBrepAndBrepWithVoids;
pub use make_geometric_curve_set::MakeGeometricCurveSet;
pub use make_manifold_solid_brep::MakeManifoldSolidBrep;
pub use make_shell_based_surface_model::MakeShellBasedSurfaceModel;
pub use make_step_edge::MakeStepEdge;
pub use make_step_face::MakeStepFace;
pub(crate) use make_step_face::degenerate_torus_to_revolution;
pub use make_step_vertex::MakeStepVertex;
pub use make_step_wire::MakeStepWire;
pub use make_tessellated_item::MakeTessellatedItem;
pub use root::TopoDsToStepRoot;
pub use tool::Tool;
pub use wireframe_builder::WireframeBuilder;

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

use occt_core::message::ProgressRange;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::step_model_type::StepModelType;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

/// Dispatch TopoDSToStep makers for ActorWrite (`ActorWrite.cxx:1175-1410`).
///
/// `the_progress` is the `aPS1.Next()` the `.cxx` hands to every maker
/// (`ActorWrite.cxx:1194-1198`, `:1213`, `:1245`, `:1280`, `:1330`, `:1370`,
/// `:1400`): `TopoDSToStep_Builder StepB(..., theProgress)` in each maker then
/// splits it over the sub-shapes it writes.
pub fn make_for_mode(
    trmode: StepModelType,
    a_shape: &TopoShape,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    write_surface_curve_mode: i32,
    write_nonmanifold: i32,
    write_tessellated: i32,
    write_schema: i32,
    the_progress: &ProgressRange,
) -> (Option<Arc<StepGeomItem>>, Option<Arc<StepGeomItem>>) {
    match trmode {
        StepModelType::ManifoldSolidBrep => match a_shape.shape_type() {
            ShapeType::Solid => {
                let shells = occt_topo::topo_tools::shapes_of(a_shape, ShapeType::Shell);
                if shells.len() > 1 {
                    let mk = MakeBrepWithVoids::from_solid(
                        a_shape,
                        fp,
                        factors,
                        write_surface_curve_mode,
                        write_tessellated,
                        the_progress,
                    );
                    (mk.value(), mk.tessellated_value())
                } else {
                    let mk = MakeManifoldSolidBrep::from_solid(
                        a_shape,
                        fp,
                        factors,
                        write_surface_curve_mode,
                        write_tessellated,
                        the_progress,
                    );
                    (mk.value(), mk.tessellated_value())
                }
            }
            ShapeType::Shell => {
                let mk = MakeManifoldSolidBrep::from_shell(
                    a_shape,
                    fp,
                    factors,
                    write_surface_curve_mode,
                    write_tessellated,
                    the_progress,
                );
                (mk.value(), mk.tessellated_value())
            }
            _ => (None, None),
        },
        StepModelType::BrepWithVoids => {
            if a_shape.shape_type() == ShapeType::Solid {
                let mk = MakeBrepWithVoids::from_solid(
                    a_shape,
                    fp,
                    factors,
                    write_surface_curve_mode,
                    write_tessellated,
                    the_progress,
                );
                (mk.value(), mk.tessellated_value())
            } else {
                (None, None)
            }
        }
        StepModelType::FacetedBrep => {
            if FacetedTool::check_topo_ds_shape(a_shape) != FacetedToolError::FacetedDone {
                return (None, None);
            }
            if a_shape.shape_type() == ShapeType::Solid {
                let mk = MakeFacetedBrep::from_solid(
                    a_shape,
                    fp,
                    factors,
                    write_surface_curve_mode,
                    write_tessellated,
                    the_progress,
                );
                (mk.value(), mk.tessellated_value())
            } else {
                (None, None)
            }
        }
        StepModelType::FacetedBrepAndBrepWithVoids => {
            if a_shape.shape_type() == ShapeType::Solid {
                let mk = MakeFacetedBrepAndBrepWithVoids::from_solid(
                    a_shape,
                    fp,
                    factors,
                    write_surface_curve_mode,
                    the_progress,
                );
                (mk.value(), mk.tessellated_value())
            } else {
                (None, None)
            }
        }
        StepModelType::ShellBasedSurfaceModel => {
            let mk = MakeShellBasedSurfaceModel::from_shape(
                a_shape,
                fp,
                factors,
                write_surface_curve_mode,
                write_tessellated,
                write_schema,
                the_progress,
            );
            (mk.value(), mk.tessellated_value())
        }
        StepModelType::GeometricCurveSet => {
            let mk = MakeGeometricCurveSet::from_shape(
                a_shape,
                fp,
                factors,
                write_surface_curve_mode,
                write_nonmanifold,
            );
            (mk.value(), None)
        }
        _ => (None, None),
    }
}
