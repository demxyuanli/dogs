//! `ComputeSRRWT` (`STEPConstruct_Styles` / `STEPControl_ActorRead`).

use super::super::prelude::*;
use super::*;

/// `STEPControl_ActorRead::ComputeSRRWT` (`STEPControl_ActorRead.cxx:2495-2546`).
///
/// Only `SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` carries a
/// transformation: either a `CARTESIAN_TRANSFORMATION_OPERATOR_3D`
/// (`StepToGeom::MakeTransformation3d`, `cxx:2522`) or an
/// `ITEM_DEFINED_TRANSFORMATION` whose two `AXIS2_PLACEMENT_3D` items go through
/// `ComputeTransformation` (`cxx:2545`, axis-pair arm at `cxx:2484-2489`).
/// Both return "no transformation" when the result is the identity
/// (`cxx:2527`, `cxx:2489`).
///
/// ActorRead's `ComputeSRRWT` runs `PrepareUnits(Rep2)` / restore
/// (`cxx:2517-2526`, `:2440-2482`). This Resolver helper mirrors that switch
/// when `rep2` is known.
pub(in crate::step) fn compute_srrwt(
    resolver: &Resolver,
    records: &HashMap<usize, Record>,
    srr_id: usize,
) -> Option<occt_core::gp::GpTrsf> {
    let rec = records.get(&srr_id)?;
    if rec.type_name != "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" {
        return None;
    }
    // SRRWT attrs: name, description, rep_1, rep_2, transformation_operator.
    let rep2 = parse_ref(rec.args.get(3)?);
    let op_ref = parse_ref(rec.args.get(4)?)?;
    compute_srrwt_from_op_with_rep(resolver, records, op_ref, rep2)
}

/// The `ComputeSRRWT` body above, starting from the operator entity: the same
/// operator reaches it through a `CDSR`'s complex relationship
/// (`read_assembly::nauo_target`), where the `SRRWT` record itself does not
/// exist as a standalone entity.
pub(in crate::step) fn compute_srrwt_from_op(
    resolver: &Resolver,
    records: &HashMap<usize, Record>,
    op_ref: usize,
) -> Option<occt_core::gp::GpTrsf> {
    compute_srrwt_from_op_with_rep(resolver, records, op_ref, None)
}

/// Like [`compute_srrwt_from_op`] with optional `PrepareUnits(Rep2)`.
pub(in crate::step) fn compute_srrwt_from_op_with_rep(
    resolver: &Resolver,
    records: &HashMap<usize, Record>,
    op_ref: usize,
    rep2: Option<usize>,
) -> Option<occt_core::gp::GpTrsf> {
    if let Some(r2) = rep2 {
        resolver.prepare_units_for_rep(r2);
    }
    let op = records.get(&op_ref)?;
    let out = match op.type_name.as_str() {
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D" => {
            let t = resolver.make_transformation3d(op_ref).ok()?;
            (t.form() != occt_core::gp::TrsfForm::Identity).then_some(t)
        }
        "ITEM_DEFINED_TRANSFORMATION" => {
            let ax1 = self_axis(resolver, op.args.get(2))?;
            let ax2 = self_axis(resolver, op.args.get(3))?;
            let t = resolver.compute_axis_transform(&ax1, &ax2);
            (t.form() != occt_core::gp::TrsfForm::Identity).then_some(t)
        }
        _ => None,
    };
    if rep2.is_some() {
        resolver.clear_units_override();
    }
    out
}

fn self_axis(resolver: &Resolver, arg: Option<&String>) -> Option<GpAx2> {
    resolver.resolve_axis2(parse_ref(arg?)?).ok()
}
