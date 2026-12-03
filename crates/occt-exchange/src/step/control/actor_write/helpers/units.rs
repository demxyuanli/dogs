use super::*;

/// `STEPConstruct_UnitContext::Init` geom context
/// (`STEPConstruct_UnitContext.cxx:61-191`; `data/Cylinder.step:135-143`):
/// length + plane-angle + solid-angle units, `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`,
/// and `WriteUnit`-selected length unit.
pub fn make_geom_rep_context_with_units(params: &StepWriteParams, tol: f64) -> Arc<StepGeomItem> {
    let len_unit = make_length_unit_item(params.write_unit);
    // The SI unit partials carry no `NAMED_UNIT` dimensions argument: OCCT
    // builds them as `StepBasic_SiUnitAndPlaneAngleUnit` /
    // `StepBasic_SiUnitAndSolidAngleUnit` and calls
    // `Init(false, StepBasic_spMilli, sunRadian|sunSteradian)`
    // (`STEPConstruct_UnitContext.cxx:152-167`), which leaves the inherited
    // `StepBasic_NamedUnit::Dimensions` null, and the writer prints it as `*`
    // (`( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )`). Attaching a
    // `DIMENSIONAL_EXPONENTS` to the ref list here emits an entity per unit that
    // nothing references: Honda rt-step wrote 177 of them against OCCT's none.
    let mut ang_unit = StepGeomItem::new("COMPLEX_INSTANCE");
    ang_unit.args = vec!["(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))".into()];
    let ang_unit = Arc::new(ang_unit);

    let mut sol_unit = StepGeomItem::new("COMPLEX_INSTANCE");
    sol_unit.args =
        vec!["(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())".into()];
    let sol_unit = Arc::new(sol_unit);

    // `cxx:184`: Tol3d / LengthFactor — LengthFactor ≈ write_length_unit when
    // cascade is mm (local=1).
    let lf = if params.write_length_unit > 0.0 {
        params.write_length_unit
    } else {
        1.0
    };
    let unc_val = tol / lf;
    let mut unc = StepGeomItem::new("UNCERTAINTY_MEASURE_WITH_UNIT");
    unc.refs = vec![len_unit.clone()];
    unc.args = vec![
        format!("LENGTH_MEASURE({unc_val})"),
        "#1".into(),
        "'distance_accuracy_value'".into(),
        "'confusion accuracy'".into(),
    ];
    let unc = Arc::new(unc);

    // `#N` placeholders are substituted *sequentially* from `refs` by
    // `remap_draft_args`, not by number: the token order here must equal
    // `ctx.refs`. The uncertainty token comes first in the body
    // (`STEPConstruct_UnitContext.cxx:170-188`), so it is also first in refs;
    // otherwise `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` ends up pointing at the
    // length unit and the units list swallows the uncertainty, which makes the
    // reader fall back to `read.precision.val` (1e-3) for `preci`.
    let body = "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
                GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#1)) \
                GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#4)) \
                REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))"
        .to_string();
    let mut ctx = StepGeomItem::new("COMPLEX_INSTANCE");
    ctx.refs = vec![unc, len_unit, ang_unit, sol_unit];
    ctx.args = vec![body];
    Arc::new(ctx)
}

/// Length unit OwnParams for `WriteUnit` (`UnitContext.cxx:81-151`).
///
/// SI arm: `StepBasic_SiUnitAndLengthUnit::Init(true, siPref, sunMetre)`
/// (`STEPConstruct_UnitContext.cxx:123-126`) leaves `NamedUnit::Dimensions`
/// null, so the record is `(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))`
/// with no `DIMENSIONAL_EXPONENTS` reference. Conversion arm (INCH / FOOT / MILE
/// / MIL / MICROINCH): `StepBasic_ConversionBasedUnitAndLengthUnit::Init`
/// (`cxx:138-145`) *does* take `theDimExp`, giving the reference form
/// `(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(#1))` — the same
/// layout the reader hands back for a degree angle,
/// `(CONVERSION_BASED_UNIT('DEGREE',#20)NAMED_UNIT(#19)PLANE_ANGLE_UNIT())`.
fn make_length_unit_item(write_unit: i32) -> Arc<StepGeomItem> {
    match write_unit_si_prefix(write_unit) {
        Some(si) => {
            let mut len_unit = StepGeomItem::new("COMPLEX_INSTANCE");
            len_unit.args = vec![format!("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({si}))")];
            Arc::new(len_unit)
        }
        None => {
            let (name, scale) = write_unit_conversion(write_unit);
            let len_dim = Arc::new(
                StepGeomItem::new("DIMENSIONAL_EXPONENTS")
                    .with_args(vec!["1.,0.,0.,0.,0.,0.,0.".into()]),
            );
            let mut si_base = StepGeomItem::new("COMPLEX_INSTANCE");
            si_base.args =
                vec!["(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into()];
            let si_base = Arc::new(si_base);
            let mut measure = StepGeomItem::new("LENGTH_MEASURE_WITH_UNIT");
            measure.refs = vec![si_base];
            measure.args = vec![format!("LENGTH_MEASURE({scale})"), "#1".into()];
            let measure = Arc::new(measure);
            let mut len_unit = StepGeomItem::new("COMPLEX_INSTANCE");
            len_unit.refs = vec![len_dim, measure];
            // `#N` tokens expand sequentially from `refs`, so `#1` is the
            // dimensional exponent the inherited `NAMED_UNIT` carries and `#2`
            // the conversion factor.
            len_unit.args = vec![format!(
                "(CONVERSION_BASED_UNIT('{name}',#2) LENGTH_UNIT() NAMED_UNIT(#1))"
            )];
            Arc::new(len_unit)
        }
    }
}

/// SI length body suffix (prefix + `.METRE.`), or `None` for conversion units.
fn write_unit_si_prefix(write_unit: i32) -> Option<&'static str> {
    match write_unit {
        6 => Some("$,.METRE."),
        7 => Some(".KILO.,.METRE."),
        9 => Some(".MICRO.,.METRE."),
        10 => Some(".CENTI.,.METRE."),
        // 2 = MM default; unknown → MM
        1 | 4 | 5 | 8 | 11 => None,
        _ => Some(".MILLI.,.METRE."),
    }
}

fn write_unit_conversion(write_unit: i32) -> (&'static str, f64) {
    match write_unit {
        1 => ("INCH", 25.4),
        4 => ("FOOT", 304.8),
        5 => ("MILE", 1_609_344.0),
        8 => ("MIL", 0.0254),
        11 => ("MICROINCH", 0.0000254),
        _ => ("INCH", 25.4),
    }
}
