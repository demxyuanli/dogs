//! `STEPConstruct_ValidationProps` (`STEPConstruct_ValidationProps.cxx`).
//!
//! Property-definition inventory for area / volume / centroid without a live
//! WorkSession entity graph. `FindTarget` / `AddProp` emit record drafts that
//! mirror the five-entity link structure; FinderProcess shape binders remain
//! caller-supplied ids.

use std::collections::HashMap;

use crate::step::construct::unit_context::UnitContext;
use crate::step::dim_tol::parse_util::{opt_ref, req_str, type_upper};
use crate::step::transfer::Record;

/// Characterized definition target for AddProp (`StepRepr_CharacterizedDefinition`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CharacterizedTarget {
    ProductDefinitionShape(usize),
    ShapeAspect(usize),
}

/// Draft entity produced by AddProp / AddVolume / AddArea / AddCentroid.
#[derive(Debug, Clone)]
pub struct ValidationDraft {
    pub type_name: String,
    pub args: Vec<String>,
}

/// One validation property candidate (`LoadProps` inventory).
#[derive(Debug, Clone, Default)]
pub struct ValidationProp {
    pub prop_def_id: usize,
    pub name: String,
    pub description: Option<String>,
    pub kind: ValidationPropKind,
    /// Raw measure value before unit scale (inventory only).
    pub real_value: Option<f64>,
    /// `MeasureRepresentationItem` entity id for `GetPropReal` scaling.
    pub measure_item: Option<usize>,
    pub point: Option<(f64, f64, f64)>,
    /// Representation context id for centroid length scaling (`GetPropPnt`).
    pub context: Option<usize>,
    pub of_shape: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ValidationPropKind {
    #[default]
    Unknown,
    Volume,
    Area,
    Centroid,
}

/// `STEPConstruct_ValidationProps` table stand-in.
#[derive(Debug, Clone, Default)]
pub struct ValidationProps {
    pub props: Vec<ValidationProp>,
    pub drafts: Vec<ValidationDraft>,
    /// Cached derived unit draft ids for volume / area (`volUnit` / `areaUnit`).
    pub vol_unit: Option<usize>,
    pub area_unit: Option<usize>,
    /// AP203 write schema flag for GEOMETRIC_VALIDATION_PROPERTIES_MIM.
    pub write_schema: i32,
}

impl ValidationProps {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.props.clear();
        self.drafts.clear();
        self.vol_unit = None;
        self.area_unit = None;
    }

    pub fn nb_props(&self) -> usize {
        self.props.len()
    }

    /// `LoadProps` (`cxx` LoadProps walk): scan PROPERTY_DEFINITION /
    /// MEASURE_REPRESENTATION_ITEM chains for area/volume/centroid names.
    pub fn load_props(&mut self, records: &HashMap<usize, Record>) -> bool {
        self.props.clear();
        for (&id, rec) in records {
            let ty = type_upper(&rec.type_name);
            if ty != "PROPERTY_DEFINITION" && !ty.contains("PROPERTY_DEFINITION") {
                // Complex bodies may embed PROPERTY_DEFINITION.
                if !rec
                    .members
                    .iter()
                    .any(|(t, _)| type_upper(t) == "PROPERTY_DEFINITION")
                {
                    continue;
                }
            }
            let name = req_str(rec.args.first().map(String::as_str));
            let desc = rec
                .args
                .get(1)
                .map(|s| req_str(Some(s.as_str())))
                .filter(|s| !s.is_empty());
            let of_shape = opt_ref(rec.args.get(2).map(String::as_str));
            let kind = classify_prop_name(&name);
            if kind == ValidationPropKind::Unknown {
                continue;
            }
            let mut prop = ValidationProp {
                prop_def_id: id,
                name,
                description: desc,
                kind,
                real_value: None,
                measure_item: None,
                point: None,
                context: None,
                of_shape,
            };
            // Follow sharings via records that reference this PD.
            fill_prop_values(records, id, &mut prop);
            self.props.push(prop);
        }
        !self.props.is_empty()
    }

    /// `GetPropReal` (`cxx:687-761`): requires a `MeasureRepresentationItem`.
    /// Inventory literal scrapes without an MRI are not scaled and are not
    /// returned here (OCCT returns false without an MRI).
    pub fn get_prop_real(
        &self,
        records: &HashMap<usize, Record>,
        kind: ValidationPropKind,
        local_length: f64,
    ) -> Option<(f64, bool)> {
        let prop = self.props.iter().find(|p| p.kind == kind)?;
        let item = prop.measure_item?;
        Self::get_prop_real_item(records, item, local_length)
    }

    /// `GetPropReal` (`cxx:687-761`) — scale area/volume measure by unit factors.
    pub fn get_prop_real_item(
        records: &HashMap<usize, Record>,
        item_id: usize,
        local_length: f64,
    ) -> Option<(f64, bool)> {
        let item = records.get(&item_id)?;
        if !type_upper(&item.type_name).contains("MEASURE_REPRESENTATION_ITEM")
            && !item
                .members
                .iter()
                .any(|(t, _)| type_upper(t).contains("MEASURE_REPRESENTATION_ITEM"))
        {
            return None;
        }
        let (raw, measure_name, unit_id) = measure_with_unit_parts(item)?;
        let scale = unit_scale_factor(records, unit_id, local_length);
        let val = raw * scale;
        let name = measure_name.to_ascii_uppercase();
        if name.contains("AREA_MEASURE") {
            Some((val, true))
        } else if name.contains("VOLUME_MEASURE") {
            Some((val, false))
        } else {
            // OCCT returns false for unrecognized measure names (`cxx:752-758`).
            None
        }
    }

    /// Inventory centroid; scales with context length factor when available
    /// (`GetPropPnt` `cxx:765-819`).
    pub fn get_prop_pnt(
        &self,
        records: &HashMap<usize, Record>,
        local_length: f64,
    ) -> Option<(f64, f64, f64)> {
        let prop = self
            .props
            .iter()
            .find(|p| p.kind == ValidationPropKind::Centroid)?;
        let (x, y, z) = prop.point?;
        if let Some(ctx) = prop.context {
            return Self::get_prop_pnt_item(records, x, y, z, Some(ctx), local_length);
        }
        Some((x, y, z))
    }

    /// `GetPropPnt` length scaling via GUAC on the representation context
    /// (`cxx:789-815`).
    pub fn get_prop_pnt_item(
        records: &HashMap<usize, Record>,
        x: f64,
        y: f64,
        z: f64,
        context_id: Option<usize>,
        local_length: f64,
    ) -> Option<(f64, f64, f64)> {
        let mut pos = (x, y, z);
        if let Some(cid) = context_id {
            let mut unit = UnitContext::default();
            if unit.compute_factors_context(records, cid, local_length) == 0 && unit.has_length() {
                let lf = unit.length_factor();
                pos = (pos.0 * lf, pos.1 * lf, pos.2 * lf);
            }
        }
        Some(pos)
    }

    /// `FindTarget` (`cxx:93-369`) — record-graph stand-in.
    ///
    /// `shape_key` is a ProductDefinition / ShapeRepresentation /
    /// GeometricRepresentationItem entity id already bound by the caller
    /// (FinderProcess result). `instance` NAUO arm stays a no-op (commented
    /// out in OCCT).
    pub fn find_target(
        &self,
        records: &HashMap<usize, Record>,
        shape_key: usize,
        instance: bool,
    ) -> Option<(CharacterizedTarget, Option<usize>)> {
        if instance {
            // NAUO / CDSR instance path is commented out in OCCT (`cxx:103-136`).
            return None;
        }
        let Some(rec) = records.get(&shape_key) else {
            return None;
        };
        let ty = type_upper(&rec.type_name);
        let sharings = reverse_refs(records);

        // Compound / ProductDefinition arm (`cxx:139-156`).
        if ty.contains("PRODUCT_DEFINITION")
            && !ty.contains("PRODUCT_DEFINITION_SHAPE")
            && !ty.contains("PRODUCT_DEFINITION_FORMATION")
            && !ty.contains("PRODUCT_DEFINITION_CONTEXT")
        {
            if let Some(refs) = sharings.get(&shape_key) {
                for &r in refs {
                    if type_upper(
                        &records
                            .get(&r)
                            .map(|x| x.type_name.as_str())
                            .unwrap_or(""),
                    )
                    .contains("PRODUCT_DEFINITION_SHAPE")
                    {
                        return Some((CharacterizedTarget::ProductDefinitionShape(r), None));
                    }
                }
            }
            return None;
        }

        // ShapeRepresentation arm (`cxx:162-222`).
        if ty.contains("SHAPE_REPRESENTATION") {
            let context = opt_ref(rec.args.get(2).map(String::as_str));
            if let Some(pds) = find_pds_from_sr(records, &sharings, shape_key) {
                return Some((CharacterizedTarget::ProductDefinitionShape(pds), context));
            }
            return None;
        }

        // GeometricRepresentationItem arm (`cxx:228-365`).
        if let Some(refs) = sharings.get(&shape_key) {
            for &sr in refs {
                let Some(sr_rec) = records.get(&sr) else {
                    continue;
                };
                if !type_upper(&sr_rec.type_name).contains("SHAPE_REPRESENTATION") {
                    continue;
                }
                let context = opt_ref(sr_rec.args.get(2).map(String::as_str));
                if let Some(pds) = find_pds_from_sr(records, &sharings, sr) {
                    // Prefer existing ShapeAspect of this PDS (`cxx:269-286`).
                    if let Some(aspect) = find_shape_aspect(records, &sharings, pds) {
                        return Some((CharacterizedTarget::ShapeAspect(aspect), context));
                    }
                    // Creating aspect is deferred to AddProp caller via drafts.
                    return Some((CharacterizedTarget::ProductDefinitionShape(pds), context));
                }
            }
        }
        None
    }

    /// `AddProp(target, Context, Prop, Descr)` (`cxx:373-414`).
    pub fn add_prop(
        &mut self,
        target: CharacterizedTarget,
        context: Option<usize>,
        prop_item: usize,
        descr: &str,
    ) -> usize {
        let target_ref = match target {
            CharacterizedTarget::ProductDefinitionShape(id)
            | CharacterizedTarget::ShapeAspect(id) => id,
        };
        let propdef = self.push_draft(
            "PROPERTY_DEFINITION",
            vec![
                "'geometric validation property'".into(),
                format!("'{descr}'"),
                format!("#{target_ref}"),
            ],
        );
        let ctx = context.map(|c| format!("#{c}")).unwrap_or_else(|| "$".into());
        let rep = self.push_draft(
            "REPRESENTATION",
            vec![
                format!("'{descr}'"),
                format!("(#{prop_item})"),
                ctx,
            ],
        );
        let pdr = self.push_draft(
            "PROPERTY_DEFINITION_REPRESENTATION",
            vec![format!("#{propdef}"), format!("#{rep}")],
        );
        if self.write_schema == 3 {
            self.push_draft(
                "APPLICATION_PROTOCOL_DEFINITION",
                vec![
                    "'GEOMETRIC_VALIDATION_PROPERTIES_MIM'".into(),
                    "'international standard'".into(),
                    "0".into(),
                    "$".into(),
                ],
            );
        }
        pdr
    }

    /// `AddProp(Shape, Prop, Descr, instance)` (`cxx:418-430`).
    pub fn add_prop_for_shape(
        &mut self,
        records: &HashMap<usize, Record>,
        shape_key: usize,
        prop_item: usize,
        descr: &str,
        instance: bool,
    ) -> Option<usize> {
        let (target, context) = self.find_target(records, shape_key, instance)?;
        Some(self.add_prop(target, context, prop_item, descr))
    }

    /// `AddVolume` (`cxx:434-465`).
    pub fn add_volume(
        &mut self,
        records: &HashMap<usize, Record>,
        shape_key: usize,
        vol: f64,
    ) -> Option<usize> {
        let unit = self.ensure_vol_unit();
        let mri = self.push_draft(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                "'volume measure'".into(),
                format!("VOLUME_MEASURE({vol})"),
                format!("#{unit}"),
            ],
        );
        self.add_prop_for_shape(records, shape_key, mri, "volume", false)
    }

    /// `AddArea` (`cxx:469-501`).
    pub fn add_area(
        &mut self,
        records: &HashMap<usize, Record>,
        shape_key: usize,
        area: f64,
    ) -> Option<usize> {
        let unit = self.ensure_area_unit();
        let mri = self.push_draft(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                "'surface area measure'".into(),
                format!("AREA_MEASURE({area})"),
                format!("#{unit}"),
            ],
        );
        self.add_prop_for_shape(records, shape_key, mri, "surface area", false)
    }

    /// `AddCentroid` (`cxx:505-514`).
    pub fn add_centroid(
        &mut self,
        records: &HashMap<usize, Record>,
        shape_key: usize,
        pnt: (f64, f64, f64),
        instance: bool,
    ) -> Option<usize> {
        let cp = self.push_draft(
            "CARTESIAN_POINT",
            vec![
                "'centre point'".into(),
                format!("({},{},{})", pnt.0, pnt.1, pnt.2),
            ],
        );
        self.add_prop_for_shape(records, shape_key, cp, "centroid", instance)
    }

    fn ensure_vol_unit(&mut self) -> usize {
        if let Some(u) = self.vol_unit {
            return u;
        }
        let mm = self.push_draft(
            "SI_UNIT_AND_LENGTH_UNIT",
            vec![".T.".into(), ".MILLI.".into(), ".METRE.".into()],
        );
        let due = self.push_draft(
            "DERIVED_UNIT_ELEMENT",
            vec![format!("#{mm}"), "3.".into()],
        );
        let du = self.push_draft("DERIVED_UNIT", vec![format!("(#{due})")]);
        self.vol_unit = Some(du);
        du
    }

    fn ensure_area_unit(&mut self) -> usize {
        if let Some(u) = self.area_unit {
            return u;
        }
        let mm = self.push_draft(
            "SI_UNIT_AND_LENGTH_UNIT",
            vec![".T.".into(), ".MILLI.".into(), ".METRE.".into()],
        );
        let due = self.push_draft(
            "DERIVED_UNIT_ELEMENT",
            vec![format!("#{mm}"), "2.".into()],
        );
        let du = self.push_draft("DERIVED_UNIT", vec![format!("(#{due})")]);
        self.area_unit = Some(du);
        du
    }

    fn push_draft(&mut self, type_name: &str, args: Vec<String>) -> usize {
        self.drafts.push(ValidationDraft {
            type_name: type_name.to_string(),
            args,
        });
        self.drafts.len()
    }
}

/// `Interface_EntityIterator Graph().Sharings()` stand-in: id -> entities
/// referencing it. `ReadValProps` (`STEPCAFControl_Reader.cxx:1850-1935`) walks
/// the graph upward from the property target, so the map is shared with the
/// reader call site.
pub fn reverse_refs(records: &HashMap<usize, Record>) -> HashMap<usize, Vec<usize>> {
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&id, rec) in records {
        let mut refs = crate::step::dim_tol::parse_util::collect_refs_in_args(&rec.args);
        for (_, margs) in &rec.members {
            refs.extend(crate::step::dim_tol::parse_util::collect_refs_in_args(margs));
        }
        for r in refs {
            out.entry(r).or_default().push(id);
        }
    }
    out
}

fn find_pds_from_sr(
    records: &HashMap<usize, Record>,
    sharings: &HashMap<usize, Vec<usize>>,
    sr: usize,
) -> Option<usize> {
    let refs = sharings.get(&sr)?;
    for &r in refs {
        let Some(rec) = records.get(&r) else {
            continue;
        };
        let ty = type_upper(&rec.type_name);
        if ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
            if let Some(def) = opt_ref(rec.args.first().map(String::as_str)) {
                if let Some(drec) = records.get(&def) {
                    if type_upper(&drec.type_name).contains("PRODUCT_DEFINITION_SHAPE") {
                        return Some(def);
                    }
                    // PropertyDefinition -> may wrap PDS / ShapeAspect.
                    if type_upper(&drec.type_name).contains("PROPERTY_DEFINITION") {
                        if let Some(inner) = opt_ref(drec.args.get(2).map(String::as_str)) {
                            if type_upper(
                                &records
                                    .get(&inner)
                                    .map(|x| x.type_name.as_str())
                                    .unwrap_or(""),
                            )
                            .contains("PRODUCT_DEFINITION_SHAPE")
                            {
                                return Some(inner);
                            }
                        }
                    }
                }
            }
        }
    }
    None
}

fn find_shape_aspect(
    records: &HashMap<usize, Record>,
    sharings: &HashMap<usize, Vec<usize>>,
    pds: usize,
) -> Option<usize> {
    let refs = sharings.get(&pds)?;
    for &r in refs {
        if type_upper(
            &records
                .get(&r)
                .map(|x| x.type_name.as_str())
                .unwrap_or(""),
        )
        .contains("SHAPE_ASPECT")
        {
            return Some(r);
        }
    }
    None
}

fn classify_prop_name(name: &str) -> ValidationPropKind {
    let n = name.to_ascii_lowercase();
    if n.contains("volume") {
        ValidationPropKind::Volume
    } else if n.contains("area") || n.contains("surface") {
        ValidationPropKind::Area
    } else if n.contains("centroid") || n.contains("centre of gravity") || n.contains("center of gravity")
    {
        ValidationPropKind::Centroid
    } else {
        ValidationPropKind::Unknown
    }
}

fn fill_prop_values(records: &HashMap<usize, Record>, pd_id: usize, prop: &mut ValidationProp) {
    for (&id, rec) in records {
        let refs = collect_top_refs(rec);
        if !refs.contains(&pd_id) {
            continue;
        }
        let ty = type_upper(&rec.type_name);
        if ty.contains("PROPERTY_DEFINITION_REPRESENTATION")
            || ty.contains("SHAPE_DEFINITION_REPRESENTATION")
        {
            for &repr in &refs {
                if repr == pd_id {
                    continue;
                }
                scrape_repr_items(records, repr, prop);
            }
        }
        if id != pd_id {
            scrape_measure_literal(rec, prop);
        }
    }
}

fn scrape_repr_items(records: &HashMap<usize, Record>, repr: usize, prop: &mut ValidationProp) {
    let Some(rec) = records.get(&repr) else {
        return;
    };
    // Representation context is typically arg[2] (`cxx:789` Context).
    if prop.context.is_none() {
        prop.context = opt_ref(rec.args.get(2).map(String::as_str));
    }
    let items = crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str));
    for item in items {
        if let Some(irec) = records.get(&item) {
            let ity = type_upper(&irec.type_name);
            if ity.contains("MEASURE_REPRESENTATION_ITEM")
                || irec
                    .members
                    .iter()
                    .any(|(t, _)| type_upper(t).contains("MEASURE_REPRESENTATION_ITEM"))
            {
                prop.measure_item = Some(item);
            }
            scrape_measure_literal(irec, prop);
            // Cartesian point for centroid.
            if ity.contains("CARTESIAN_POINT") {
                let coords: Vec<f64> = irec
                    .args
                    .iter()
                    .filter_map(|a| {
                        let t = a.trim();
                        if t.starts_with('(') {
                            None
                        } else {
                            t.parse().ok()
                        }
                    })
                    .collect();
                // CARTESIAN_POINT('name', (x,y,z))
                if let Some(list) = irec.args.get(1) {
                    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
                    let vals: Vec<f64> = inner
                        .split(',')
                        .filter_map(|s| s.trim().parse().ok())
                        .collect();
                    if vals.len() >= 3 {
                        prop.point = Some((vals[0], vals[1], vals[2]));
                    }
                } else if coords.len() >= 3 {
                    prop.point = Some((coords[0], coords[1], coords[2]));
                }
            }
        }
    }
}

/// Parse MRI measure value / name / unit ref for `GetPropReal`.
fn measure_with_unit_parts(item: &Record) -> Option<(f64, String, usize)> {
    // MEASURE_REPRESENTATION_ITEM ( name, MEASURE_WITH_UNIT(...), unit ) or
    // MEASURE_REPRESENTATION_ITEM ( name, VALUE_MEASURE(v), #unit ).
    for a in &item.args {
        if let Some(v) = measure_paren_value(a) {
            let name = measure_paren_name(a).unwrap_or_default();
            let unit = item
                .args
                .iter()
                .rev()
                .find_map(|x| opt_ref(Some(x.as_str())))
                .or_else(|| {
                    item.members
                        .iter()
                        .flat_map(|(_, m)| m.iter())
                        .rev()
                        .find_map(|x| opt_ref(Some(x.as_str())))
                })?;
            return Some((v, name, unit));
        }
    }
    for (_, margs) in &item.members {
        for a in margs {
            if let Some(v) = measure_paren_value(a) {
                let name = measure_paren_name(a).unwrap_or_default();
                let unit = margs
                    .iter()
                    .rev()
                    .find_map(|x| opt_ref(Some(x.as_str())))
                    .or_else(|| {
                        item.args
                            .iter()
                            .rev()
                            .find_map(|x| opt_ref(Some(x.as_str())))
                    })?;
                return Some((v, name, unit));
            }
        }
    }
    None
}

fn measure_paren_name(arg: &str) -> Option<String> {
    let open = arg.find('(')?;
    Some(arg[..open].trim().trim_matches('\'').to_string())
}

/// Unit scale for `GetPropReal` (`cxx:706-740`).
fn unit_scale_factor(
    records: &HashMap<usize, Record>,
    unit_id: usize,
    local_length: f64,
) -> f64 {
    let Some(unit) = records.get(&unit_id) else {
        return 1.0;
    };
    let ty = type_upper(&unit.type_name);
    // DerivedUnit: product of lengthFactor^exponent (`cxx:707-722`).
    if ty.contains("DERIVED_UNIT")
        || unit
            .members
            .iter()
            .any(|(t, _)| type_upper(t).contains("DERIVED_UNIT"))
    {
        let mut scale = 1.0;
        for (nu, exp) in derived_unit_elements(records, unit) {
            let mut ctx = UnitContext::default();
            if ctx.compute_factors_named_unit(records, nu, local_length) == 0 && ctx.has_length() {
                scale *= ctx.length_factor().powf(exp);
            }
        }
        return scale;
    }
    // NamedUnit: AreaFactor / VolumeFactor (`cxx:726-738`).
    let mut ctx = UnitContext::default();
    if ctx.compute_factors_named_unit(records, unit_id, local_length) != 0 {
        return 1.0;
    }
    if ctx.has_area() {
        return ctx.area_factor();
    }
    if ctx.has_volume() {
        return ctx.volume_factor();
    }
    1.0
}

/// `StepBasic_DerivedUnit::Elements` as `(NamedUnit id, Exponent)` pairs
/// (`STEPConstruct_ValidationProps.cxx:706-722`, `:7076-7131`).
pub fn derived_unit_elements(
    records: &HashMap<usize, Record>,
    unit: &Record,
) -> Vec<(usize, f64)> {
    let mut out = Vec::new();
    // DERIVED_UNIT ( (#due1,#due2,...) ) or args listing element refs.
    let mut due_refs: Vec<usize> = Vec::new();
    for a in &unit.args {
        due_refs.extend(crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str())));
    }
    for (_, margs) in &unit.members {
        for a in margs {
            due_refs.extend(crate::step::dim_tol::parse_util::ref_or_list(Some(a.as_str())));
        }
    }
    due_refs.sort_unstable();
    due_refs.dedup();
    for due_id in due_refs {
        let Some(due) = records.get(&due_id) else {
            continue;
        };
        if !type_upper(&due.type_name).contains("DERIVED_UNIT_ELEMENT")
            && !due
                .members
                .iter()
                .any(|(t, _)| type_upper(t).contains("DERIVED_UNIT_ELEMENT"))
        {
            continue;
        }
        let nu = due
            .args
            .iter()
            .find_map(|a| opt_ref(Some(a.as_str())))
            .or_else(|| {
                due.members
                    .iter()
                    .flat_map(|(_, m)| m.iter())
                    .find_map(|a| opt_ref(Some(a.as_str())))
            });
        let exp = due
            .args
            .iter()
            .find_map(|a| a.trim().trim_end_matches('.').parse::<f64>().ok())
            .or_else(|| {
                due.members
                    .iter()
                    .flat_map(|(_, m)| m.iter())
                    .find_map(|a| a.trim().trim_end_matches('.').parse::<f64>().ok())
            })
            .unwrap_or(1.0);
        if let Some(nu) = nu {
            out.push((nu, exp));
        }
    }
    out
}

fn scrape_measure_literal(rec: &Record, prop: &mut ValidationProp) {
    for a in &rec.args {
        if let Ok(v) = a.trim().parse::<f64>() {
            prop.real_value = Some(v);
            return;
        }
        if let Some(v) = measure_paren_value(a) {
            prop.real_value = Some(v);
            return;
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            if let Ok(v) = a.trim().parse::<f64>() {
                prop.real_value = Some(v);
                return;
            }
            if let Some(v) = measure_paren_value(a) {
                prop.real_value = Some(v);
                return;
            }
        }
    }
}

fn measure_paren_value(arg: &str) -> Option<f64> {
    let open = arg.find('(')?;
    let close = arg.rfind(')')?;
    arg[open + 1..close].trim().parse().ok()
}

fn collect_top_refs(rec: &Record) -> Vec<usize> {
    let mut out = crate::step::dim_tol::parse_util::collect_refs_in_args(&rec.args);
    for (_, margs) in &rec.members {
        out.extend(crate::step::dim_tol::parse_util::collect_refs_in_args(margs));
    }
    out.sort_unstable();
    out.dedup();
    out
}
