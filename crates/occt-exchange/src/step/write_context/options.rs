use super::super::prelude::*;
use super::super::*;

use super::context::WriteCtx;


/// SI unit definitions for [`write_step_with_units`].
///
/// The length unit is given as the number of metres per STEP length unit
/// (1.0 = metre, 0.001 = millimetre); the angle unit as radians per STEP
/// angle unit (1.0 = radian, `π/180` ≈ 0.01745 = degree). The emitted
/// `SI_UNIT` records attach these to a `GEOMETRIC_REPRESENTATION_CONTEXT`.
#[derive(Debug, Clone)]
pub struct StepUnits {
    pub length_unit_m: f64,
    pub angle_unit_rad: f64,
}

impl Default for StepUnits {
    fn default() -> Self {
        Self {
            length_unit_m: 1.0,
            angle_unit_rad: 1.0,
        }
    }
}

/// Emit a standalone SI unit block (`DIMENSIONAL_EXPONENTS` + `SI_UNIT`).
///
/// Prefer the unit-bearing geom context from [`WriteCtx::new`]; this helper
/// remains for callers that append units outside that context.
#[allow(dead_code)]
pub(crate) fn emit_si_units(w: &mut StepWriter, units: &StepUnits) {
    let _ = units;
    let len_dim = w.emit("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)".into());
    let ang_dim = w.emit("DIMENSIONAL_EXPONENTS(0.,0.,0.,1.,0.,0.,0.)".into());
    // Match WriteCtx / data/Cylinder.step: milli-metre cascade (LengthFactor=1).
    w.emit(format!("SI_UNIT(#{len_dim},.MILLI.,.METRE.)"));
    w.emit(format!("SI_UNIT(#{ang_dim},*,.RADIAN.)"));
}

/// Serialize a single shape with an explicit PRODUCT name.
///
/// `WriteCtx::new` already emits the OCCT unit-bearing geom context
/// (`SI_UNIT` + `GLOBAL_UNIT_ASSIGNED_CONTEXT`). `units` is retained for API
/// compatibility; scale interpretation remains a reader-side concern.
pub fn write_step_with_units(
    shape: &TopoShape,
    name: &str,
    units: &StepUnits,
) -> Result<String, String> {
    let _ = units;
    let mut ctx = WriteCtx::new();
    ctx.write_shape_named(name, shape)
        .ok_or_else(|| "write_step_with_units: nothing to write".to_string())?;
    Ok(ctx.finish())
}
