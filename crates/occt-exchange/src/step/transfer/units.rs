use super::super::prelude::*;
use super::super::*;


// ---------------------------------------------------------------------------
// Read precision: `STEPControl_ActorRead::myPrecision`
// ---------------------------------------------------------------------------

/// `Interface_StaticStandards.cxx:33-37`: `read.precision.mode` is initialised
/// `'e' ""` then `SetIVal(..., 0)`, so the default mode is 0.
pub(in crate::step) const READ_PRECISION_MODE: i32 = 0;
/// `Interface_StaticStandards.cxx:39`: `read.precision.val 'r' "1.e-03"`.
pub(in crate::step) const READ_PRECISION_VAL: f64 = 1.0e-3;
/// `StepData_Factors.cxx:24` `myCascadeUnit(1.)` - "length unit for current
/// transfer process (mm by default)".
const CASCADE_UNIT: f64 = 1.0;

/// `STEPConstruct_UnitContext::ConvertSiPrefix` (`STEPConstruct_UnitContext.cxx:210-250`).
/// An unknown prefix falls through to `1.` (`cxx:246-249`).
fn convert_si_prefix(prefix: &str) -> f64 {
    match prefix.trim().trim_matches('.').to_ascii_uppercase().as_str() {
        "EXA" => 1.0e18,
        "PETA" => 1.0e15,
        "TERA" => 1.0e12,
        "GIGA" => 1.0e9,
        "MEGA" => 1.0e6,
        "KILO" => 1.0e3,
        "HECTO" => 1.0e2,
        "DECA" => 1.0e1,
        "DECI" => 1.0e-1,
        "CENTI" => 1.0e-2,
        "MILLI" => 1.0e-3,
        "MICRO" => 1.0e-6,
        "NANO" => 1.0e-9,
        "PICO" => 1.0e-12,
        "FEMTO" => 1.0e-15,
        "ATTO" => 1.0e-18,
        _ => 1.0,
    }
}

/// `STEPConstruct_UnitContext::ComputeFactors` (`cxx:306-450`) for a unit whose
/// complex body is a `ConversionBasedUnitAndLengthUnit` or a
/// `SiUnitAndLengthUnit`: `lengthFactor = parameter * 1000. / aCascadeUnit`
/// (`cxx:424-428`, the `METER` build option is not defined, so the scaled
/// branch is the live one). Returns `None` when the members are not a length
/// unit.
///
/// `cxx:322-381` (conversion based, e.g. INCH): `theFactor = theSIPFactor *
/// theMVAL`, the conversion measure times the SI prefix of the unit it converts
/// to (`INCH` -> `LENGTH_MEASURE(25.4)` on `.MILLI.METRE.` -> `25.4`).
/// `cxx:384-417` (SI): `theFactor = theSIPFactor * theSIUNF` (the SI name
/// factor is `1.`). `cxx:344-348` / `cxx:370`: a missing conversion factor or a
/// non-SI target yields no parameter (`ComputeFactors` returns `-1` / `3` and
/// the pre-set default stays in place).
fn length_unit_factor(
    members: &[(String, Vec<String>)],
    records: &HashMap<usize, Record>,
) -> Option<f64> {
    if !members.iter().any(|(t, _)| t == "LENGTH_UNIT") {
        return None;
    }
    let parameter =
        if let Some((_, args)) = members.iter().find(|(t, _)| t == "CONVERSION_BASED_UNIT") {
            let conv = args.get(1).and_then(|a| parse_ref(a))?;
            let conv = records.get(&conv)?;
            let value = conv.args.first().and_then(|a| measure_value(a))?;
            let target = conv.args.get(1).and_then(|a| parse_ref(a))?;
            si_unit_member_scale(&records.get(&target)?.members)? * value
        } else {
            si_unit_member_scale(members)?
        };
    Some(parameter * 1000.0 / CASCADE_UNIT)
}

/// `STEPConstruct_UnitContext::ComputeFactors` (`cxx:384-417`) for the
/// `SI_UNIT(prefix, name)` member of a unit's complex body: `theFactor =
/// theSIPFactor * theSIUNF` (`cxx:405`). `SiUnitNameFactor` (`cxx:254-268`)
/// assigns `theSIUNFactor = 1.` before its switch, so `theSIUNF` is `1.` for
/// every name; an unrecognised name only sets `status = 11` at `cxx:397-400`
/// (`cxx:361-365` for the conversion-based arm) and computation continues, so
/// the prefix factor is returned for any name. `None` when the unit has no
/// `SI_UNIT` member at all, which is the `return 3` branch of `cxx:368-371`.
fn si_unit_member_scale(members: &[(String, Vec<String>)]) -> Option<f64> {
    let (_, args) = members.iter().find(|(t, _)| t == "SI_UNIT")?;
    let prefix = args.first().map(String::as_str).unwrap_or("$");
    Some(if prefix.trim() == "$" {
        1.0
    } else {
        convert_si_prefix(prefix)
    })
}

/// `STEPConstruct_UnitContext::ComputeFactors` (`cxx:306-450`) for a unit whose
/// complex body is a `ConversionBasedUnitAndPlaneAngleUnit` or a
/// `SiUnitAndPlaneAngleUnit` (`cxx:439-444`): the returned parameter is the
/// `planeAngleFactor`. `None` when the unit is not a plane angle unit.
///
/// `cxx:322-381` (conversion based): `theFactor = theSIPFactor * theMVAL`, the
/// conversion measure times the SI prefix of the unit it converts to
/// (`DEGREE` -> `PLANE_ANGLE_MEASURE(0.01745329252)` on `.RADIAN.`).
/// `cxx:344-348` / `cxx:370`: a missing conversion factor or a non-SI target
/// yields no parameter (`ComputeFactors` returns `-1` / `3` and the pre-set
/// default stays in place).
fn plane_angle_unit_factor(
    members: &[(String, Vec<String>)],
    records: &HashMap<usize, Record>,
) -> Option<f64> {
    if !members.iter().any(|(t, _)| t == "PLANE_ANGLE_UNIT") {
        return None;
    }
    if let Some((_, args)) = members.iter().find(|(t, _)| t == "CONVERSION_BASED_UNIT") {
        let conv = args.get(1).and_then(|a| parse_ref(a))?;
        let conv = records.get(&conv)?;
        let value = conv.args.first().and_then(|a| measure_value(a))?;
        let target = conv.args.get(1).and_then(|a| parse_ref(a))?;
        return Some(si_unit_member_scale(&records.get(&target)?.members)? * value);
    }
    si_unit_member_scale(members)
}

/// `STEPControl_ActorRead::PrepareUnits` -> `STEPConstruct_UnitContext::
/// ComputeFactors(theGUAC, ...)` (`STEPControl_ActorRead.cxx:2312-2355`): the
/// plane angle factor of the `GLOBAL_UNIT_ASSIGNED_CONTEXT`. It is the value
/// `StepData_Factors::PlaneAngleFactor()` hands to
/// `StepToGeom::MakeConicalSurface` (`StepToGeom.cxx:1316`) and the value
/// `FactorDegreeRadian()` hands to `GeomConvert_Units::DegreeToRadian`
/// (`StepToTopoDS_TranslateEdge.cxx:579`).
///
/// `ComputeFactors` pre-sets `planeAngleFactor = PI/180.` (`cxx:281`) and leaves
/// it when the context lists no plane angle unit, so a context that parses but
/// has no angle unit keeps `PI/180.`. A context whose unit list does not resolve
/// is the "Bad RepresentationContext, default unit taken" branch
/// (`STEPControl_ActorRead.cxx:2300-2305`), where `ResetUnits` (`cxx:2400`)
/// leaves every factor at `1.`. The port resolves one flat record map instead of
/// per-representation factors, so the first unit context in the file is used.
pub(in crate::step) fn context_plane_angle_factor(records: &HashMap<usize, Record>) -> f64 {
    let mut usable_context = false;
    let mut ids: Vec<usize> = records.keys().copied().collect();
    ids.sort_unstable();
    for id in ids {
        let Some(rec) = records.get(&id) else {
            continue;
        };
        let Some((_, units)) = rec
            .members
            .iter()
            .find(|(t, _)| t == "GLOBAL_UNIT_ASSIGNED_CONTEXT")
        else {
            continue;
        };
        for unit_id in units.iter().flat_map(|a| parse_ref_list(a)) {
            let Some(unit) = records.get(&unit_id) else {
                continue;
            };
            usable_context = true;
            if let Some(f) = plane_angle_unit_factor(&unit.members, records) {
                return f;
            }
        }
    }
    if usable_context {
        PI / 180.0
    } else {
        1.0
    }
}

/// `STEPConstruct_UnitContext::ComputeFactors(theGUAC, ...)` (`cxx:272-302`):
/// the length factor comes from the length unit listed by the representation's
/// `GLOBAL_UNIT_ASSIGNED_CONTEXT`. `lengthFactor` is pre-set to `1.` (`cxx:280`).
pub(in crate::step) fn context_length_factor(records: &HashMap<usize, Record>) -> f64 {
    // Deterministic entity-id order (HashMap::values is unordered).
    let mut ids: Vec<usize> = records.keys().copied().collect();
    ids.sort_unstable();
    for id in ids {
        let Some(rec) = records.get(&id) else {
            continue;
        };
        let Some((_, units)) = rec
            .members
            .iter()
            .find(|(t, _)| t == "GLOBAL_UNIT_ASSIGNED_CONTEXT")
        else {
            continue;
        };
        for unit_id in units.iter().flat_map(|a| parse_ref_list(a)) {
            if let Some(unit) = records.get(&unit_id) {
                if let Some(f) = length_unit_factor(&unit.members, records) {
                    return f;
                }
            }
        }
    }
    1.0
}

/// `LENGTH_MEASURE(2.E-005)` -> `2.E-005`.
fn measure_value(arg: &str) -> Option<f64> {
    let open = arg.find('(')?;
    let close = arg.rfind(')')?;
    arg[open + 1..close].trim().parse().ok()
}

/// `STEPControl_ActorRead::myPrecision` (`STEPControl_ActorRead.cxx:2370-2384`),
/// the value `StepToTopoDS_TranslateEdgeLoop::Precision()` returns (`cxx:236`)
/// and that `ShapeFix_EdgeProjAux::Compute` (`cxx:844`) and
/// `XSAlgo_ShapeProcessor::CheckPCurve` (`cxx:875` -> `cxx:175`) receive.
///
///   if (ReadPrecisionMode == 1)        myPrecision = ReadPrecisionVal;
///   else if (myUnit.HasUncertainty())  myPrecision = Uncertainty() * LengthFactor();
///   else                               myPrecision = ReadPrecisionVal;
///
/// `myUnit` is the local `STEPConstruct_UnitContext` filled by
/// `STEPControl_ActorRead::PrepareUnits` (`cxx:2312-2384`): `ComputeFactors`
/// (`cxx:2347`) sets the length factor and `ComputeTolerance` (`cxx:2363`) the
/// uncertainty for the *representation's* `ContextOfItems` only. A file can
/// carry several `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` values (T0M has both
/// `0.01` on the ADVANCED_BREP context and `1.E-6` on another); taking the
/// global minimum would under-state `ShapeFix` precision and push
/// `FixLacking` into `doAddDegen` for gaps OCCT absorbs with `doIncrease`.
pub(in crate::step) fn step_precision(records: &HashMap<usize, Record>) -> f64 {
    if READ_PRECISION_MODE == 1 {
        return READ_PRECISION_VAL;
    }
    // The value that reaches `Precision()` is the one `PrepareUnits` latched for
    // the representation the transfer starts from (`cxx:1014`). On an assembly
    // that is the root product's representation - the compound whose items are
    // the component axis placements - not the part representations it places:
    // OCCT reads `motoc` (root context `5.E-07`, part contexts `1.E-07` /
    // `2.E-06`) with `5.E-07` on every face of the compound, so a part's own
    // uncertainty never becomes the transfer precision.
    let mut roots = root_rep_ids(records);
    roots.sort_unstable();
    for rep_id in roots {
        if let Some(p) = rep_uncertainty(records, rep_id) {
            return p;
        }
    }
    // A file without a product layer still has its representations as roots.
    // Entity order is the order `Interface_Graph` hands them to `TransferRoots`.
    let mut rep_ids = representation_ids(records);
    rep_ids.sort_unstable();
    for rep_id in rep_ids {
        if let Some(p) = rep_uncertainty(records, rep_id) {
            return p;
        }
    }
    // Fallback: no shape-rep context with a length uncertainty — same as the
    // ActorRead warning arm (`cxx:2379-2383`).
    READ_PRECISION_VAL
}

/// `SHAPE_REPRESENTATION` / `ADVANCED_BREP_SHAPE_REPRESENTATION` entity ids.
fn representation_ids(records: &HashMap<usize, Record>) -> Vec<usize> {
    records
        .iter()
        .filter(|(_, r)| {
            let t = r.type_name.as_str();
            t == "SHAPE_REPRESENTATION" || t == "ADVANCED_BREP_SHAPE_REPRESENTATION"
        })
        .map(|(id, _)| *id)
        .collect()
}

/// `myPrecision` for one representation, or `None` when its `ContextOfItems`
/// carries no length uncertainty (`cxx:2371-2384`).
fn rep_uncertainty(records: &HashMap<usize, Record>, rep_id: usize) -> Option<f64> {
    let rec = records.get(&rep_id)?;
    // `StepRepr_Representation::ContextOfItems` — third attribute.
    let ctx_id = rec.args.get(2).and_then(|a| parse_ref(a))?;
    let mut my_unit = crate::step::construct::UnitContext::default();
    let cascade = CASCADE_UNIT;
    let _ = my_unit.compute_factors_context(records, ctx_id, cascade);
    let _ = my_unit.compute_tolerance(records, ctx_id);
    if my_unit.has_uncertainty() {
        Some(my_unit.uncertainty() * my_unit.length_factor())
    } else {
        None
    }
}

/// The representations of the products `NbRootsForTransfer` hands back: the
/// `PRODUCT_DEFINITION`s no `NEXT_ASSEMBLY_USAGE_OCCURRENCE` relates
/// (`STEPControl_Reader.cxx:327-458`), reached through
/// `PRODUCT_DEFINITION_SHAPE` -> `SHAPE_DEFINITION_REPRESENTATION`
/// (`STEPControl_ActorRead.cxx:555-589`).
fn root_rep_ids(records: &HashMap<usize, Record>) -> Vec<usize> {
    use std::collections::HashSet;
    // `related_product_definition` of every NAUO: the occurrence's component.
    let mut related: HashSet<usize> = HashSet::new();
    for rec in records.values() {
        if rec.type_name == "NEXT_ASSEMBLY_USAGE_OCCURRENCE" {
            if let Some(pd) = rec.args.get(4).and_then(|a| parse_ref(a)) {
                related.insert(pd);
            }
        }
    }
    // `PRODUCT_DEFINITION_SHAPE.definition` -> the products it characterizes.
    let mut pd_by_pds: HashMap<usize, usize> = HashMap::new();
    for (id, rec) in records {
        if rec.type_name == "PRODUCT_DEFINITION_SHAPE" {
            if let Some(pd) = rec.args.get(2).and_then(|a| parse_ref(a)) {
                pd_by_pds.insert(*id, pd);
            }
        }
    }
    let mut roots = Vec::new();
    for rec in records.values() {
        if rec.type_name != "SHAPE_DEFINITION_REPRESENTATION" {
            continue;
        }
        let (Some(pds), Some(rep)) = (
            rec.args.first().and_then(|a| parse_ref(a)),
            rec.args.get(1).and_then(|a| parse_ref(a)),
        ) else {
            continue;
        };
        match pd_by_pds.get(&pds) {
            Some(pd) if related.contains(pd) => {}
            Some(_) => roots.push(rep),
            None => {}
        }
    }
    roots
}
