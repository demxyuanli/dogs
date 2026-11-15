//! Typed DimTol / ShapeAspect / GISU index + Shareds/Sharings graph.

use std::collections::HashMap;

use crate::step::ap242::{DraughtingModelItemAssociation, GeometricItemSpecificUsage};
use crate::step::read_geometry::data_section;
use crate::step::repr_aspect::{ShapeAspect, ShapeAspectRelationship};
use crate::step::transfer::{parse_records, Record};

use super::datum::{
    Datum, DatumFeature, DatumReference, DatumReferenceCompartment, DatumSystem, DatumTarget,
};
use super::entities::DimTolEntity;
use super::geom_tol::GeometricTolerance;
use super::parse_util::collect_refs_in_args;
use super::zone::{ToleranceZone, ToleranceZoneDefinition, ToleranceZoneForm};

/// Unified GDT entity tables + adjacency for STEPCAF Shareds walks.
#[derive(Debug, Clone, Default)]
pub struct GdtEntityIndex {
    pub type_of: HashMap<usize, String>,
    pub shareds: HashMap<usize, Vec<usize>>,
    pub sharings: HashMap<usize, Vec<usize>>,

    /// Discriminated entity map used by GDT Shareds / set_geom / datums.
    pub entities: HashMap<usize, DimTolEntity>,

    pub shape_aspects: HashMap<usize, ShapeAspect>,
    pub shape_aspect_relationships: HashMap<usize, ShapeAspectRelationship>,
    pub gisus: HashMap<usize, GeometricItemSpecificUsage>,
    pub dmias: HashMap<usize, DraughtingModelItemAssociation>,

    pub datums: HashMap<usize, Datum>,
    pub datum_features: HashMap<usize, DatumFeature>,
    pub datum_targets: HashMap<usize, DatumTarget>,
    pub datum_systems: HashMap<usize, DatumSystem>,
    pub datum_ref_compartments: HashMap<usize, DatumReferenceCompartment>,
    pub datum_references: HashMap<usize, DatumReference>,

    pub geometric_tolerances: HashMap<usize, GeometricTolerance>,
    pub tolerance_zones: HashMap<usize, ToleranceZone>,
    pub tolerance_zone_defs: HashMap<usize, ToleranceZoneDefinition>,
    pub tolerance_zone_forms: HashMap<usize, ToleranceZoneForm>,

    pub records: HashMap<usize, Record>,
}

impl GdtEntityIndex {
    pub fn from_content(content: &str) -> Result<Self, String> {
        let data = data_section(content)?;
        let records = parse_records(data)?;
        Ok(Self::from_records(records))
    }

    pub fn from_records(records: HashMap<usize, Record>) -> Self {
        let mut idx = Self {
            records,
            ..Default::default()
        };

        for (&id, rec) in &idx.records {
            let ty = if rec.type_name.is_empty() && !rec.members.is_empty() {
                rec.members
                    .iter()
                    .map(|(t, _)| t.as_str())
                    .collect::<Vec<_>>()
                    .join("_AND_")
            } else {
                rec.type_name.clone()
            };
            idx.type_of.insert(id, ty);

            let mut refs = collect_refs_in_args(&rec.args);
            for (_, margs) in &rec.members {
                refs.extend(collect_refs_in_args(margs));
            }
            refs.sort_unstable();
            refs.dedup();
            idx.shareds.insert(id, refs.clone());
            for r in refs {
                idx.sharings.entry(r).or_default().push(id);
            }
        }

        for list in idx.sharings.values_mut() {
            list.sort_unstable();
            list.dedup();
        }

        let ids: Vec<usize> = idx.records.keys().copied().collect();
        for id in ids {
            let rec = idx.records.get(&id).cloned().unwrap();
            if let Some(sa) = ShapeAspect::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::ShapeAspect(sa.clone()));
                idx.shape_aspects.insert(id, sa);
            }
            if let Some(sar) = ShapeAspectRelationship::from_record(id, &rec) {
                idx.shape_aspect_relationships.insert(id, sar);
            }
            if let Some(gisu) = GeometricItemSpecificUsage::from_record(id, &rec) {
                if gisu.is_dmia() {
                    idx.entities
                        .insert(id, DimTolEntity::Dmia(gisu.clone()));
                    idx.dmias.insert(id, gisu);
                } else {
                    idx.entities
                        .insert(id, DimTolEntity::Gisu(gisu.clone()));
                    idx.gisus.insert(id, gisu);
                }
            }
            if let Some(d) = Datum::from_record(id, &rec) {
                idx.entities.insert(id, DimTolEntity::Datum(d.clone()));
                idx.datums.insert(id, d);
            }
            if let Some(df) = DatumFeature::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::DatumFeature(df.clone()));
                idx.datum_features.insert(id, df);
            }
            if let Some(dt) = DatumTarget::from_record(id, &rec) {
                let ent = if dt.is_placed() {
                    DimTolEntity::PlacedDatumTargetFeature(dt.clone())
                } else {
                    DimTolEntity::DatumTarget(dt.clone())
                };
                idx.entities.insert(id, ent);
                idx.datum_targets.insert(id, dt);
            }
            if let Some(ds) = DatumSystem::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::DatumSystem(ds.clone()));
                idx.datum_systems.insert(id, ds);
            }
            if let Some(drc) = DatumReferenceCompartment::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::DatumReferenceCompartment(drc.clone()));
                idx.datum_ref_compartments.insert(id, drc);
            }
            if let Some(dr) = DatumReference::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::DatumReference(dr.clone()));
                idx.datum_references.insert(id, dr);
            }
            if let Some(gt) = GeometricTolerance::from_record(id, &rec) {
                let u = gt.type_name.to_ascii_uppercase();
                let ent = if !gt.modifiers.is_empty()
                    || u.contains("WITH_MODIFIERS")
                    || u.contains("WTH_MOD")
                {
                    DimTolEntity::GeometricToleranceWithModifiers(gt.clone())
                } else if !gt.datum_system.is_empty()
                    || u.contains("WITH_DATUM_REFERENCE")
                    || u.contains("WTH_DAT_REF")
                {
                    DimTolEntity::GeometricToleranceWithDatumReference(gt.clone())
                } else if u.contains("_TOLERANCE") && u != "GEOMETRIC_TOLERANCE" {
                    if u.contains("ANGULARITY")
                        || u.contains("RUNOUT")
                        || u.contains("COAXIALITY")
                        || u.contains("CONCENTRICITY")
                        || u.contains("PARALLELISM")
                        || u.contains("PERPENDICULARITY")
                        || u.contains("POSITION")
                        || u.contains("SYMMETRY")
                    {
                        DimTolEntity::GeomTolWithDatRefSubtype {
                            type_name: gt.type_name.clone(),
                            tol: gt.clone(),
                        }
                    } else {
                        DimTolEntity::GeomTolSubtype {
                            type_name: gt.type_name.clone(),
                            tol: gt.clone(),
                        }
                    }
                } else {
                    DimTolEntity::GeometricTolerance(gt.clone())
                };
                idx.entities.insert(id, ent);
                idx.geometric_tolerances.insert(id, gt);
            }
            if let Some(tz) = ToleranceZone::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::ToleranceZone(tz.clone()));
                idx.tolerance_zones.insert(id, tz);
            }
            if let Some(tzd) = ToleranceZoneDefinition::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::ToleranceZoneDefinition(tzd.clone()));
                idx.tolerance_zone_defs.insert(id, tzd);
            }
            if let Some(tzf) = ToleranceZoneForm::from_record(id, &rec) {
                idx.entities
                    .insert(id, DimTolEntity::ToleranceZoneForm(tzf.clone()));
                idx.tolerance_zone_forms.insert(id, tzf);
            }
        }
        idx
    }

    pub fn type_name(&self, id: usize) -> Option<&str> {
        self.type_of.get(&id).map(String::as_str)
    }

    pub fn shareds_of(&self, id: usize) -> &[usize] {
        self.shareds.get(&id).map(Vec::as_slice).unwrap_or(&[])
    }

    pub fn sharings_of(&self, id: usize) -> &[usize] {
        self.sharings.get(&id).map(Vec::as_slice).unwrap_or(&[])
    }

    pub fn is_kind(&self, id: usize, type_name: &str) -> bool {
        self.type_name(id)
            .map(|t| t.eq_ignore_ascii_case(type_name))
            .unwrap_or(false)
    }

    pub fn is_kind_of(&self, id: usize, pred: impl Fn(&str) -> bool) -> bool {
        self.type_name(id).map(pred).unwrap_or(false)
    }
}
