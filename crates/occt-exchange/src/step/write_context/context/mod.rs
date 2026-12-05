//! `WriteCtx`: the STEP entity writer plus the identity maps that keep shared
//! vertices / edges / curves emitted exactly once.
//!
//! Split by concern; every method stays an inherent `impl WriteCtx` so the
//! writer surface is unchanged:
//!
//! * `emit_topology.rs` - VERTEX_POINT / EDGE_CURVE / ORIENTED_EDGE /
//!                        FACE_SURFACE / CLOSED_SHELL / MANIFOLD_SOLID_BREP.
//! * `emit_curves.rs`   - 3d curve and 2d conic/B-spline entities.
//! * `emit_pcurves.rs`  - `MakeStepFace` PCURVE fill + SURFACE_CURVE rewrite.
//! * `emit_surfaces.rs` - surface entities and the AXIS2_PLACEMENT builders.
//! * `emit_reps.rs`     - shape representations and CARTESIAN_TRANSFORMATION_OPERATOR.
//! * `emit_products.rs` - product / SDR / NAUO chains and `AddAPD`.
//! * `helpers.rs`       - free helpers shared by the emitters.

use super::super::prelude::*;
use super::super::*;

use super::bspline_convert::{bounded_bspline_of_curve, bounded_bspline_surface, curve_to_bspline};
use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::{
    write_unit_length_mm, StepDataFactors, StepWriteParams,
};
use crate::step::geom_to_step::{
    length_scale, prepare_pcurve_for_step, radian_to_degree, rectangular_trimmed_uv_scale,
    MakeCurve2d,
};
use occt_topo::boptools_2d::curve_on_surface_oriented;
use occt_topo::brep_class3d::outer_shell;
use occt_topo::iterator::cumulated_children;
use occt_topo::topo_tools::{explorer_shapes, is_same, shape_map_key, ShapeMapKey};

use super::surface_params::children_of_type;


mod emit_curves;
mod emit_pcurves;
mod emit_products;
mod emit_reps;
mod emit_styles;
mod emit_surfaces;
mod emit_topology;
mod helpers;

pub(crate) use emit_topology::style_items_for;

use helpers::*;

/// Length unit entity for `WriteUnit` (`UnitContext.cxx:81-151`).
fn emit_length_unit(w: &mut StepWriter, write_unit: i32) -> usize {
    match write_unit {
        6 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.))".into()),
        7 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.METRE.))".into()),
        9 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MICRO.,.METRE.))".into()),
        10 => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.))".into()),
        1 | 4 | 5 | 8 | 11 => {
            let (name, scale) = match write_unit {
                1 => ("INCH", 25.4),
                4 => ("FOOT", 304.8),
                5 => ("MILE", 1_609_344.0),
                8 => ("MIL", 0.0254),
                _ => ("MICROINCH", 0.0000254),
            };
            let si_base =
                w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into());
            let dim = w.emit("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)".into());
            let measure = w.emit(format!(
                "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({scale}),#{si_base})"
            ));
            w.emit(format!(
                "(CONVERSION_BASED_UNIT('{name}',#{dim},#{measure}) LENGTH_UNIT() NAMED_UNIT(#{dim}))"
            ))
        }
        // 2 = MM (default)
        _ => w.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into()),
    }
}

/// Internal writer state: the entity writer plus identity maps so shared
/// vertices/edges/curves are emitted exactly once.
pub(crate) struct WriteCtx {
    pub(crate) w: StepWriter,
    pub(crate) vertex_ids: HashMap<usize, usize>,
    pub(crate) edge_ids: HashMap<usize, usize>,
    pub(crate) curve_ids: HashMap<usize, usize>,
    /// Emitted topological item for XCAF subshape presentation styles.
    pub(crate) shape_item_ids: HashMap<ShapeMapKey, usize>,
    /// Edge TShape key -> `SURFACE_CURVE` / `SEAM_CURVE` entity id (pcurve wrap).
    pub(crate) surf_curve_ids: HashMap<usize, usize>,
    /// `SURFACE_CURVE` id -> 3d curve id + seam flag + filled PCURVE slots.
    pub(crate) surf_curve_state: HashMap<usize, SurfCurveState>,
    /// `APPLICATION_CONTEXT` id (`STEPConstruct_ContextTool::AddAPD`).
    pub(crate) app_ctx: usize,
    /// 3D `GEOMETRIC_REPRESENTATION_CONTEXT` id, emitted lazily once the
    /// written shape's tolerance is known (`ActorWrite.cxx:1110` / `:1882`).
    pub(crate) geom_ctx: Option<usize>,
    /// Length / angle / solid-angle unit entity ids for the 3D context.
    pub(crate) len_unit: usize,
    pub(crate) ang_unit: usize,
    pub(crate) sol_unit: usize,
    /// `UsedTolerance(aStepModel, mytoler, theShape)` (`ActorWrite.cxx:664-691`).
    pub(crate) write_tol: Option<f64>,
    /// Internal write parameters (unit + precision mode for `UsedTolerance`).
    pub(crate) params: StepWriteParams,
    pub(crate) prod_ctx: usize,
    pub(crate) def_ctx: usize,
    /// `AddAPD` is once per model (`ContextTool.cxx`); gate duplicate emits.
    pub(crate) apd_emitted: bool,
    /// When true, non-analytic curves/surfaces are written as B-splines
    /// (sampled + fitted) instead of the tangent-line / plane fallbacks.
    pub(crate) splines: bool,
    /// `write.step.scaling.trsf` / `TransferSubShape` (`ActorWrite.cxx`): when
    /// false, scaled placements stay on the IDT axis-pair arm.
    pub(crate) write_scaling_trsf: bool,
    /// `write.surfacecurve.mode` / `TopoDSToStep_Tool::PCurveMode` (default On=1).
    pub(crate) pcurve_mode: i32,
    /// Face being written (`MakeStepFace` sets CurrentFace before wires/edges).
    pub(crate) current_face: Option<Face>,
    /// `STEPConstruct_Assembly::MakeRelationship` NAUO id counter
    /// (`STEPConstruct_Assembly.cxx:96-97`: `static int id = 0; ...
    /// new TCollection_HAsciiString(++id)`).
    ///
    /// OCCT keeps this in a function-local `static`, so the numbering runs on
    /// across every assembly written by one process. The stated requirement in
    /// that code ("TR10: writing unique names for NAUOs") is uniqueness inside
    /// the file, and each file has its own entity space, so the port scopes the
    /// counter to the writer: a second write in the same process does not
    /// inherit ids, which keeps the output reproducible.
    pub(crate) nauo_id: usize,
}

/// Mutable `SURFACE_CURVE` / `SEAM_CURVE` OwnParams filled by `MakeStepFace`.
pub(crate) struct SurfCurveState {
    pub(crate) curve3d: usize,
    pub(crate) is_seam: bool,
    pub(crate) assoc: Vec<usize>,
}

impl WriteCtx {
    /// Scaffolding mirrors `STEPControl_ActorWrite` / `STEPConstruct_Part` /
    /// `ContextTool::AddAPD` (AP214): application string, product contexts,
    /// and a unit-bearing geom representation context complex.
    pub(crate) fn new() -> Self {
        let params = StepWriteParams::from_statics();
        Self::with_params(&params)
    }

    /// `STEPConstruct_UnitContext::Init` scaffolding (`cxx:61-191`).
    pub(crate) fn with_params(params: &StepWriteParams) -> Self {
        let mut w = StepWriter::new();
        // `STEPConstruct_ContextTool.cxx` AP214 application name (schema 4).
        let app_ctx = w.emit(
            "APPLICATION_CONTEXT('core data for automotive mechanical design processes')".into(),
        );
        let prod_ctx = w.emit(format!("PRODUCT_CONTEXT('',#{app_ctx},'mechanical')"));
        // `STEPConstruct_Part.cxx`: PDC frame_of_reference is the PRODUCT_CONTEXT.
        let def_ctx = w.emit(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{prod_ctx},'design')"
        ));
        let len_unit = emit_length_unit(&mut w, params.write_unit);
        let ang_unit = w.emit(
            "(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))".into(),
        );
        let sol_unit = w.emit(
            "(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())".into(),
        );
        Self {
            w,
            vertex_ids: HashMap::new(),
            edge_ids: HashMap::new(),
            curve_ids: HashMap::new(),
            shape_item_ids: HashMap::new(),
            surf_curve_ids: HashMap::new(),
            surf_curve_state: HashMap::new(),
            app_ctx,
            geom_ctx: None,
            len_unit,
            ang_unit,
            sol_unit,
            write_tol: None,
            params: params.clone(),
            prod_ctx,
            def_ctx,
            apd_emitted: false,
            splines: false,
            write_scaling_trsf: params.write_scaling_trsf,
            pcurve_mode: 1,
            current_face: None,
            nauo_id: 0,
        }
    }

    /// `UsedTolerance(aStepModel, mytoler, theShape)` (`ActorWrite.cxx:664-691`)
    /// for the shape about to be written. The first call latches the value that
    /// the single shared 3D context carries.
    pub(crate) fn set_write_tolerance_from(&mut self, shape: &TopoShape) {
        if self.write_tol.is_none() {
            self.write_tol = Some(crate::step::control::actor_write::helpers::used_tolerance(
                &self.params,
                0.0,
                shape,
            ));
        }
    }

    /// `STEPConstruct_UnitContext::Init(Tol, aStepModel, theLocalFactors)`
    /// (`cxx:61-191`): the 3D context complex with its
    /// `UNCERTAINTY_MEASURE_WITH_UNIT` (`cxx:170-188`). Emitted on first use so
    /// the uncertainty carries the written shape's tolerance instead of a
    /// fixed default.
    pub(crate) fn ensure_geom_ctx(&mut self) -> usize {
        if let Some(id) = self.geom_ctx {
            return id;
        }
        let tol = self.write_tol.unwrap_or(1.0e-7);
        let lf = write_unit_length_mm(self.params.write_unit);
        let unc_val = tol / if lf > 0.0 { lf } else { 1.0 };
        let unc = self.w.emit(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({unc_val}),#{},\
             'distance_accuracy_value','confusion accuracy')",
            self.len_unit
        ));
        // `data/Cylinder.step:135-143`.
        let id = self.w.emit(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
             GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc})) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{},#{},#{})) \
             REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))",
            self.len_unit, self.ang_unit, self.sol_unit
        ));
        self.geom_ctx = Some(id);
        id
    }

    pub(crate) fn finish(self) -> String {
        self.w.finish()
    }
}
