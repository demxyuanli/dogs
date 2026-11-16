//! `STEPConstruct_UnitContext` (`STEPConstruct_UnitContext.cxx`).
//!
//! Length / plane-angle factors for GDT measure conversion
//! (`STEPCAFControl_Reader` setDim / setGeom / datum-target / modifiers).

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;

/// Cascade length unit for `ComputeFactors` (`cxx:424-428`); millimetres.
const CASCADE_UNIT: f64 = 1.0;

/// `STEPConstruct_UnitContext` state after `ComputeFactors` / `ComputeTolerance`.
#[derive(Debug, Clone)]
pub struct UnitContext {
    length_factor: f64,
    plane_angle_factor: f64,
    solid_angle_factor: f64,
    /// `areaFactor` (`cxx:51`, `cxx:460-461`).
    area_factor: f64,
    /// `volumeFactor` (`cxx:52`, `cxx:472-473`).
    volume_factor: f64,
    has_length: bool,
    has_plane_angle: bool,
    /// `solidAngleDone` (`cxx:445-450`).
    has_solid_angle: bool,
    /// `areaDone` (`cxx:460`).
    has_area: bool,
    /// `volumeDone` (`cxx:472`).
    has_volume: bool,
    /// `hasUncertainty` (`cxx:54`, `ComputeTolerance`).
    has_uncertainty: bool,
    /// `theUncertainty` (`cxx:56` RealLast until lowered by ComputeTolerance).
    uncertainty: f64,
    status: i32,
}

impl Default for UnitContext {
    fn default() -> Self {
        Self {
            // `cxx:280-281` pre-sets before walking units.
            length_factor: 1.0,
            plane_angle_factor: PI / 180.0,
            solid_angle_factor: 1.0,
            // `cxx:51-52` ctor defaults.
            area_factor: 0.0,
            volume_factor: 0.0,
            has_length: false,
            has_plane_angle: false,
            has_solid_angle: false,
            has_area: false,
            has_volume: false,
            has_uncertainty: false,
            uncertainty: f64::MAX,
            status: 0,
        }
    }
}

impl UnitContext {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn length_factor(&self) -> f64 {
        self.length_factor
    }

    pub fn plane_angle_factor(&self) -> f64 {
        self.plane_angle_factor
    }

    pub fn solid_angle_factor(&self) -> f64 {
        self.solid_angle_factor
    }

    pub fn has_length(&self) -> bool {
        self.has_length
    }

    pub fn has_plane_angle(&self) -> bool {
        self.has_plane_angle
    }

    pub fn has_solid_angle(&self) -> bool {
        self.has_solid_angle
    }

    /// `AreaFactor` (`cxx:641-644`).
    pub fn area_factor(&self) -> f64 {
        self.area_factor
    }

    /// `VolumeFactor` (`cxx:646-649`).
    pub fn volume_factor(&self) -> f64 {
        self.volume_factor
    }

    /// `AreaDone` (`cxx:651-654`).
    pub fn has_area(&self) -> bool {
        self.has_area
    }

    /// `VolumeDone` (`cxx:656-659`).
    pub fn has_volume(&self) -> bool {
        self.has_volume
    }

    pub fn has_uncertainty(&self) -> bool {
        self.has_uncertainty
    }

    pub fn uncertainty(&self) -> f64 {
        self.uncertainty
    }

    pub fn status(&self) -> i32 {
        self.status
    }

    /// `StatusMessage` (`cxx:601-640`).
    pub fn status_message(status: i32) -> &'static str {
        match status {
            0 => "",
            1 => "No GlobalUnitAssignedContext, default taken",
            2 => "No LengthMeasureWithUnit, default taken",
            3 => "No SiUnit for LengthMeasure undefined, default taken",
            4 => "No PlaneAngleMeasureWithUnit, default taken",
            5 => "No SiUnit for PlaneAngleMeasure undefined, default taken",
            6 => "No SolidAngleMeasureWithUnit, default taken",
            7 => "No SiUnit for SolidAngleMeasure undefined, default taken",
            11 => "SiUnitName not recognized",
            40 => "No GlobalUncertaintyAssignedContext",
            _ => "UnitContext status",
        }
    }

    /// `ConvertSiPrefix` (`cxx:210-250`).
    pub fn convert_si_prefix(prefix: &str) -> f64 {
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

    /// `ComputeFactors(NamedUnit, localFactors)` (`cxx:306-474`).
    ///
    /// `local_length` is `StepData_Factors::CascadeUnit()`
    /// (typically 1.0 when CascadeUnit is mm).
    pub fn compute_factors_named_unit(
        &mut self,
        records: &HashMap<usize, Record>,
        named_unit_id: usize,
        local_length: f64,
    ) -> i32 {
        let Some(unit) = records.get(&named_unit_id) else {
            self.status = 1;
            return self.status;
        };
        let cascade = if local_length > 0.0 {
            local_length
        } else {
            CASCADE_UNIT
        };
        if let Some(f) = length_unit_factor(&unit.members, records, cascade) {
            self.length_factor = f;
            self.has_length = true;
            self.status = 0;
            return 0;
        }
        if let Some(f) = plane_angle_unit_factor(&unit.members, records) {
            self.plane_angle_factor = f;
            self.has_plane_angle = true;
            self.status = 0;
            return 0;
        }
        // SolidAngleUnit (`cxx:445-450`).
        if let Some(f) = solid_angle_unit_factor(&unit.members, records) {
            self.solid_angle_factor = f;
            self.has_solid_angle = true;
            self.status = 0;
            return 0;
        }
        // AreaUnit (`cxx:451-462`): af = parameter * 1000 / cascade; areaFactor = af^2.
        if let Some(f) = area_unit_factor(&unit.members, records, cascade) {
            self.area_factor = f;
            self.has_area = true;
            self.status = 0;
            return 0;
        }
        // VolumeUnit (`cxx:463-474`): af = parameter * 1000 / cascade; volumeFactor = af^3.
        if let Some(f) = volume_unit_factor(&unit.members, records, cascade) {
            self.volume_factor = f;
            self.has_volume = true;
            self.status = 0;
            return 0;
        }
        // Unrecognized named unit (`cxx` return 3 path).
        self.status = 3;
        self.status
    }

    /// `ComputeFactors` over a GLOBAL_UNIT_ASSIGNED_CONTEXT entity
    /// (`cxx:272-302`).
    pub fn compute_factors_context(
        &mut self,
        records: &HashMap<usize, Record>,
        context_id: usize,
        local_length: f64,
    ) -> i32 {
        let Some(rec) = records.get(&context_id) else {
            self.status = 1;
            return self.status;
        };
        let units = context_unit_ids(rec);
        if units.is_empty() {
            self.status = 1;
            return self.status;
        }
        let mut any = false;
        for uid in units {
            let mut tmp = UnitContext::default();
            if tmp.compute_factors_named_unit(records, uid, local_length) == 0 {
                any = true;
                if tmp.has_length {
                    self.length_factor = tmp.length_factor;
                    self.has_length = true;
                }
                if tmp.has_plane_angle {
                    self.plane_angle_factor = tmp.plane_angle_factor;
                    self.has_plane_angle = true;
                }
                if tmp.has_solid_angle {
                    self.solid_angle_factor = tmp.solid_angle_factor;
                    self.has_solid_angle = true;
                }
                if tmp.has_area {
                    self.area_factor = tmp.area_factor;
                    self.has_area = true;
                }
                if tmp.has_volume {
                    self.volume_factor = tmp.volume_factor;
                    self.has_volume = true;
                }
            }
        }
        self.status = if any { 0 } else { 1 };
        self.status
    }

    /// `ComputeTolerance` (`STEPConstruct_UnitContext.cxx:480-541`).
    ///
    /// Walks `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` uncertainty measures and
    /// keeps the minimum length-unit uncertainty (caller multiplies by
    /// `LengthFactor`).
    pub fn compute_tolerance(
        &mut self,
        records: &HashMap<usize, Record>,
        context_id: usize,
    ) -> i32 {
        self.has_uncertainty = false;
        let Some(rec) = records.get(&context_id) else {
            self.status = 40;
            return 40;
        };
        let uncertainties = context_uncertainty_ids(rec);
        if uncertainties.is_empty() && !context_has_uncertainty_member(rec) {
            self.status = 40;
            return 40;
        }
        for uid in uncertainties {
            let Some(umwu) = records.get(&uid) else {
                continue;
            };
            let Some(value) = uncertainty_value(umwu) else {
                continue;
            };
            let Some(unit_id) = uncertainty_unit_ref(umwu) else {
                continue;
            };
            let Some(unit) = records.get(&unit_id) else {
                continue;
            };
            // `cxx:506-536`: SiUnitAndLengthUnit or ConversionBasedUnitAndLengthUnit.
            if !unit
                .members
                .iter()
                .any(|(t, _)| type_upper(t) == "LENGTH_UNIT")
                && type_upper(&unit.type_name) != "LENGTH_UNIT"
            {
                continue;
            }
            if self.uncertainty > value {
                self.uncertainty = value;
            }
            self.has_uncertainty = true;
        }
        self.status = 0;
        0
    }

    /// Factor for a MEASURE_WITH_UNIT / ReprItemAndMeasureWithUnit entity
    /// (`STEPCAFControl_Reader.cxx:4571-4585` pattern).
    pub fn factor_for_measure(
        records: &HashMap<usize, Record>,
        measure_id: usize,
        local_length: f64,
        prefer_angle: bool,
    ) -> f64 {
        let Some(rec) = records.get(&measure_id) else {
            return 1.0;
        };
        let unit_id = measure_unit_ref(rec);
        let Some(uid) = unit_id else {
            return 1.0;
        };
        let mut ctx = UnitContext::default();
        if ctx.compute_factors_named_unit(records, uid, local_length) != 0 {
            // Unit may be a complex SI / conversion entity referenced directly.
            if let Some(unit) = records.get(&uid) {
                let cascade = if local_length > 0.0 {
                    local_length
                } else {
                    CASCADE_UNIT
                };
                if prefer_angle {
                    if let Some(f) = plane_angle_unit_factor(&unit.members, records) {
                        return f;
                    }
                }
                if let Some(f) = length_unit_factor(&unit.members, records, cascade) {
                    return f;
                }
                if let Some(f) = plane_angle_unit_factor(&unit.members, records) {
                    return f;
                }
            }
            return 1.0;
        }
        if prefer_angle && ctx.has_plane_angle {
            ctx.plane_angle_factor
        } else if ctx.has_length {
            ctx.length_factor
        } else if ctx.has_plane_angle {
            ctx.plane_angle_factor
        } else {
            1.0
        }
    }
}

fn context_unit_ids(rec: &Record) -> Vec<usize> {
    for (ty, args) in &rec.members {
        if type_upper(ty) == "GLOBAL_UNIT_ASSIGNED_CONTEXT" {
            return crate::step::dim_tol::parse_util::ref_or_list(args.first().map(String::as_str));
        }
    }
    if type_upper(&rec.type_name).contains("GLOBAL_UNIT") {
        return crate::step::dim_tol::parse_util::ref_or_list(rec.args.first().map(String::as_str));
    }
    Vec::new()
}

fn context_has_guac_member(rec: &Record) -> bool {
    rec.members
        .iter()
        .any(|(t, _)| type_upper(t) == "GLOBAL_UNIT_ASSIGNED_CONTEXT")
        || type_upper(&rec.type_name).contains("GLOBAL_UNIT_ASSIGNED_CONTEXT")
}

fn context_has_uncertainty_member(rec: &Record) -> bool {
    rec.members
        .iter()
        .any(|(t, _)| type_upper(t) == "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
        || type_upper(&rec.type_name).contains("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT")
}

fn context_uncertainty_ids(rec: &Record) -> Vec<usize> {
    for (ty, args) in &rec.members {
        if type_upper(ty) == "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT" {
            return crate::step::dim_tol::parse_util::ref_or_list(args.first().map(String::as_str));
        }
    }
    if type_upper(&rec.type_name).contains("GLOBAL_UNCERTAINTY") {
        return crate::step::dim_tol::parse_util::ref_or_list(rec.args.first().map(String::as_str));
    }
    Vec::new()
}

fn uncertainty_value(rec: &Record) -> Option<f64> {
    if let Some(v) = rec.args.first().and_then(|a| measure_value(a)) {
        return Some(v);
    }
    for (ty, args) in &rec.members {
        if type_upper(ty).contains("MEASURE_WITH_UNIT") || type_upper(ty).contains("UNCERTAINTY") {
            if let Some(v) = args.first().and_then(|a| measure_value(a)) {
                return Some(v);
            }
        }
    }
    None
}

fn uncertainty_unit_ref(rec: &Record) -> Option<usize> {
    if let Some(u) = opt_ref(rec.args.get(1).map(String::as_str)) {
        return Some(u);
    }
    for (ty, args) in &rec.members {
        if type_upper(ty).contains("MEASURE_WITH_UNIT") || type_upper(ty).contains("UNCERTAINTY") {
            return opt_ref(args.get(1).map(String::as_str));
        }
    }
    None
}

/// True when the representation context carries a GUAC member (`cxx:2316-2338`).
pub fn context_has_guac(rec: &Record) -> bool {
    context_has_guac_member(rec)
}

/// True when the representation context carries uncertainty (`cxx:2331-2338`).
pub fn context_has_uncertainty(rec: &Record) -> bool {
    context_has_uncertainty_member(rec)
}

fn measure_unit_ref(rec: &Record) -> Option<usize> {
    // Simple MEASURE_WITH_UNIT (value, unit).
    if type_upper(&rec.type_name).contains("MEASURE_WITH_UNIT") {
        return opt_ref(rec.args.get(1).map(String::as_str))
            .or_else(|| opt_ref(rec.args.last().map(String::as_str)));
    }
    for (ty, args) in &rec.members {
        let u = type_upper(ty);
        if u.contains("MEASURE_WITH_UNIT") {
            return opt_ref(args.get(1).map(String::as_str))
                .or_else(|| opt_ref(args.last().map(String::as_str)));
        }
    }
    // Follow shared refs looking for a unit.
    None
}

fn si_unit_member_scale(members: &[(String, Vec<String>)]) -> Option<f64> {
    let (_, args) = members.iter().find(|(t, _)| type_upper(t) == "SI_UNIT")?;
    let prefix = args.first().map(String::as_str).unwrap_or("$");
    Some(if prefix.trim() == "$" {
        1.0
    } else {
        UnitContext::convert_si_prefix(prefix)
    })
}

fn measure_value(arg: &str) -> Option<f64> {
    let open = arg.find('(')?;
    let close = arg.rfind(')')?;
    arg[open + 1..close].trim().parse().ok()
}

fn length_unit_factor(
    members: &[(String, Vec<String>)],
    records: &HashMap<usize, Record>,
    cascade: f64,
) -> Option<f64> {
    if !members
        .iter()
        .any(|(t, _)| type_upper(t) == "LENGTH_UNIT")
    {
        return None;
    }
    let parameter =
        if let Some((_, args)) = members
            .iter()
            .find(|(t, _)| type_upper(t) == "CONVERSION_BASED_UNIT")
        {
            let conv = args.get(1).and_then(|a| parse_hash_ref(a))?;
            let conv = records.get(&conv)?;
            let value = conv.args.first().and_then(|a| measure_value(a))?;
            let target = conv.args.get(1).and_then(|a| parse_hash_ref(a))?;
            si_unit_member_scale(&records.get(&target)?.members)? * value
        } else {
            si_unit_member_scale(members)?
        };
    Some(parameter * 1000.0 / cascade)
}

fn plane_angle_unit_factor(
    members: &[(String, Vec<String>)],
    records: &HashMap<usize, Record>,
) -> Option<f64> {
    if !members
        .iter()
        .any(|(t, _)| type_upper(t) == "PLANE_ANGLE_UNIT")
    {
        return None;
    }
    if let Some((_, args)) = members
        .iter()
        .find(|(t, _)| type_upper(t) == "CONVERSION_BASED_UNIT")
    {
        let conv = args.get(1).and_then(|a| parse_hash_ref(a))?;
        let conv = records.get(&conv)?;
        let value = conv.args.first().and_then(|a| measure_value(a))?;
        let target = conv.args.get(1).and_then(|a| parse_hash_ref(a))?;
        return Some(si_unit_member_scale(&records.get(&target)?.members)? * value);
    }
    si_unit_member_scale(members)
}

    /// `ConversionBasedUnitAndSolidAngleUnit` / `SiUnitAndSolidAngleUnit` (`cxx:445-450`).
    fn solid_angle_unit_factor(
        members: &[(String, Vec<String>)],
        records: &HashMap<usize, Record>,
    ) -> Option<f64> {
        if !members
            .iter()
            .any(|(t, _)| type_upper(t) == "SOLID_ANGLE_UNIT")
        {
            return None;
        }
        if let Some((_, args)) = members
            .iter()
            .find(|(t, _)| type_upper(t) == "CONVERSION_BASED_UNIT")
        {
            let conv = args.get(1).and_then(|a| parse_hash_ref(a))?;
            let conv = records.get(&conv)?;
            let value = conv.args.first().and_then(|a| measure_value(a))?;
            let target = conv.args.get(1).and_then(|a| parse_hash_ref(a))?;
            return Some(si_unit_member_scale(&records.get(&target)?.members)? * value);
        }
        si_unit_member_scale(members)
    }

    /// Linear scale for area/volume named units (`cxx:451-474` `parameter` / `af`).
    fn area_volume_linear_parameter(
        members: &[(String, Vec<String>)],
        records: &HashMap<usize, Record>,
        cascade: f64,
    ) -> Option<f64> {
        let parameter = if let Some((_, args)) = members
            .iter()
            .find(|(t, _)| type_upper(t) == "CONVERSION_BASED_UNIT")
        {
            let conv = args.get(1).and_then(|a| parse_hash_ref(a))?;
            let conv = records.get(&conv)?;
            let value = conv.args.first().and_then(|a| measure_value(a))?;
            let target = conv.args.get(1).and_then(|a| parse_hash_ref(a))?;
            si_unit_member_scale(&records.get(&target)?.members)? * value
        } else {
            si_unit_member_scale(members)?
        };
        // Non-METER build: `af = parameter * 1000. / aCascadeUnit` (`cxx:458-459`, `:470-471`).
        Some(parameter * 1000.0 / cascade)
    }

    /// `ConversionBasedUnitAndAreaUnit` / `SiUnitAndAreaUnit` (`cxx:451-462`).
    fn area_unit_factor(
        members: &[(String, Vec<String>)],
        records: &HashMap<usize, Record>,
        cascade: f64,
    ) -> Option<f64> {
        if !members
            .iter()
            .any(|(t, _)| type_upper(t) == "AREA_UNIT")
        {
            return None;
        }
        let af = area_volume_linear_parameter(members, records, cascade)?;
        Some(af * af)
    }

    /// `ConversionBasedUnitAndVolumeUnit` / `SiUnitAndVolumeUnit` (`cxx:463-474`).
    fn volume_unit_factor(
        members: &[(String, Vec<String>)],
        records: &HashMap<usize, Record>,
        cascade: f64,
    ) -> Option<f64> {
        if !members
            .iter()
            .any(|(t, _)| type_upper(t) == "VOLUME_UNIT")
        {
            return None;
        }
        let af = area_volume_linear_parameter(members, records, cascade)?;
        Some(af * af * af)
    }

fn parse_hash_ref(s: &str) -> Option<usize> {
    let t = s.trim();
    if let Some(rest) = t.strip_prefix('#') {
        return rest.parse().ok();
    }
    None
}

/// Classify a measure entity name as angular (`cxx:4571-4585` angle arm).
pub fn measure_name_is_angle(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n.contains("angle") || n.contains("radian") || n.contains("degree")
}

/// Apply length/angle factor to a raw measure value (`cxx:4571-4585`).
pub fn scale_measure_value(
    records: &HashMap<usize, Record>,
    measure_id: usize,
    raw: f64,
    local_length: f64,
) -> f64 {
    let name = records
        .get(&measure_id)
        .map(|r| {
            if !r.args.is_empty() {
                req_str(r.args.first().map(String::as_str))
            } else {
                for (ty, args) in &r.members {
                    if type_upper(ty).contains("REPRESENTATION_ITEM")
                        || type_upper(ty).contains("MEASURE")
                    {
                        return req_str(args.first().map(String::as_str));
                    }
                }
                String::new()
            }
        })
        .unwrap_or_default();
    let prefer_angle = measure_name_is_angle(&name);
    let factor =
        UnitContext::factor_for_measure(records, measure_id, local_length, prefer_angle);
    if factor > 0.0 {
        raw * factor
    } else {
        raw
    }
}
