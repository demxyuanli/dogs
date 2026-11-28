//! Content-side attribute entity scans for CAF Read* passes
//! (`STEPCAFControl_Reader.cxx` ReadNames / ReadLayers / ...).
//!
//! Builds intermediate tables from STEP text when a live WorkSession /
//! TransientProcess is absent. Label binding that needs TransferBRep binders
//! stays UNPORTED at the call site.

use std::collections::HashMap;

use super::read_geometry::data_section;
use super::transfer::{parse_records, parse_ref, parse_ref_list, parse_str, Record};

/// `PRESENTATION_LAYER_ASSIGNMENT` row (`ReadLayers` `cxx:2038-2093`).
#[derive(Debug, Clone, Default)]
pub struct ScannedLayer {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    pub assigned_items: Vec<usize>,
}

/// Product / NAUO name candidate (`ReadNames` `cxx:1670-1800`).
#[derive(Debug, Clone, Default)]
pub struct ScannedName {
    pub id: usize,
    pub type_name: String,
    pub name: String,
}

/// Material designation / property chain seed (`ReadMaterials` `cxx:5596+`).
#[derive(Debug, Clone, Default)]
pub struct ScannedMaterial {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    /// PRODUCT_DEFINITION reached through PropertyDefinition / PDS, when the
    /// standard material property representation chain is present.
    pub target_definition: Option<usize>,
    pub density: f64,
    pub dens_name: Option<String>,
    pub dens_val_type: Option<String>,
}

/// `SPECIFIED_HIGHER_USAGE_OCCURRENCE` id (`ReadSHUOs` `cxx:2222+`).
#[derive(Debug, Clone, Default)]
pub struct ScannedShuo {
    pub id: usize,
    pub upper_usage: Option<usize>,
    pub next_usage: Option<usize>,
}

/// PropertyDefinition metadata seed (`ReadMetadata` `cxx:6861+`).
#[derive(Debug, Clone, Default)]
pub struct ScannedMeta {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
}

/// Camera / draughting view seed (`ReadViews` `cxx:5900+`).
#[derive(Debug, Clone, Default)]
pub struct ScannedView {
    pub id: usize,
    pub type_name: String,
    pub name: String,
}

/// Aggregated non-GDT attribute scan from STEP exchange text.
#[derive(Debug, Clone, Default)]
pub struct AttrScan {
    pub layers: Vec<ScannedLayer>,
    pub names: Vec<ScannedName>,
    pub materials: Vec<ScannedMaterial>,
    pub shuos: Vec<ScannedShuo>,
    pub metadata: Vec<ScannedMeta>,
    pub views: Vec<ScannedView>,
    pub has_styled_item: bool,
    pub has_colour_rgb: bool,
    pub val_prop_ids: Vec<usize>,
}

impl AttrScan {
    pub fn from_content(content: &str) -> Result<Self, String> {
        let data = data_section(content).unwrap_or(content);
        let records = parse_records(data)?;
        Ok(Self::from_records(&records))
    }

    pub fn from_records(records: &HashMap<usize, Record>) -> Self {
        let mut scan = Self::default();
        for (&id, rec) in records {
            let u = rec.type_name.to_ascii_uppercase();
            if let Some((_, args)) = rec.members.iter().find(|(ty, _)| {
                ty.eq_ignore_ascii_case("SPECIFIED_HIGHER_USAGE_OCCURRENCE")
            }) {
                scan.shuos.push(ScannedShuo {
                    id,
                    upper_usage: args.first().and_then(|arg| parse_ref(arg)),
                    next_usage: args.get(1).and_then(|arg| parse_ref(arg)),
                });
                continue;
            }
            match u.as_str() {
                "PRESENTATION_LAYER_ASSIGNMENT" => {
                    scan.layers.push(ScannedLayer {
                        id,
                        name: req(rec.args.first()),
                        description: opt(rec.args.get(1)),
                        assigned_items: list(rec.args.get(2)),
                    });
                }
                "PRODUCT" => {
                    // PRODUCT(id, name, description, frame_of_reference)
                    let name = req(rec.args.get(1));
                    if !name.is_empty() {
                        scan.names.push(ScannedName {
                            id,
                            type_name: rec.type_name.clone(),
                            name,
                        });
                    }
                }
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE" => {
                    // NAUO(id, name, description, relating, related)
                    let name = first_nonempty(&[
                        opt(rec.args.get(2)),
                        Some(req(rec.args.get(1))),
                        Some(req(rec.args.first())),
                    ]);
                    if !name.is_empty() {
                        scan.names.push(ScannedName {
                            id,
                            type_name: rec.type_name.clone(),
                            name,
                        });
                    }
                }
                "MATERIAL_DESIGNATION" => {
                    scan.materials.push(ScannedMaterial {
                        id,
                        name: req(rec.args.first()),
                        description: opt(rec.args.get(1)),
                        target_definition: None,
                        ..Default::default()
                    });
                }
                "SPECIFIED_HIGHER_USAGE_OCCURRENCE" => {
                    // SHUO inherits NAUO fields then upper_usage, next_usage.
                    scan.shuos.push(ScannedShuo {
                        id,
                        upper_usage: rec.args.get(5).and_then(|s| parse_ref(s)),
                        next_usage: rec.args.get(6).and_then(|s| parse_ref(s)),
                    });
                }
                "PROPERTY_DEFINITION" => {
                    let name = req(rec.args.first());
                    let desc = opt(rec.args.get(1));
                    scan.metadata.push(ScannedMeta {
                        id,
                        name: name.clone(),
                        description: desc.clone(),
                    });
                    let n_up = name.to_ascii_uppercase();
                    if n_up.contains("AREA")
                        || n_up.contains("VOLUME")
                        || n_up.contains("CENTROID")
                        || n_up.contains("MATERIAL")
                    {
                        scan.val_prop_ids.push(id);
                        if n_up.contains("MATERIAL") {
                            scan.materials.push(ScannedMaterial {
                                id,
                                name,
                                description: desc,
                                target_definition: rec.args.get(2)
                                    .and_then(|a| parse_ref(a))
                                    .and_then(|target| product_definition_target(records, target)),
                                ..Default::default()
                            });
                        }
                    }
                }
                "CAMERA_MODEL_D3" | "CAMERA_MODEL_D3_MULTI_CLIPPING" | "DRAUGHTING_MODEL" => {
                    scan.views.push(ScannedView {
                        id,
                        type_name: rec.type_name.clone(),
                        name: req(rec.args.first()),
                    });
                }
                "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM"
                | "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" => {
                    scan.has_styled_item = true;
                }
                "COLOUR_RGB" | "DRAUGHTING_PRE_DEFINED_COLOUR" | "PRE_DEFINED_COLOUR" => {
                    scan.has_colour_rgb = true;
                }
                "MEASURE_REPRESENTATION_ITEM" | "DESCRIPTIVE_REPRESENTATION_ITEM" => {
                    scan.val_prop_ids.push(id);
                }
                _ => {}
            }
        }
        // MATERIAL_DESIGNATION -> REPRESENTATION ->
        // PROPERTY_DEFINITION_REPRESENTATION -> PROPERTY_DEFINITION -> PDS/PD.
        // The scan stores the final PD so the CAF pass can use its STEP label
        // binder after geometry transfer.
        for material in &mut scan.materials {
            let reps: Vec<usize> = records.iter().filter_map(|(&rid, rec)| {
                (rec.type_name.eq_ignore_ascii_case("REPRESENTATION")
                    && list(rec.args.get(1)).contains(&material.id)).then_some(rid)
            }).collect();
            for rep in &reps {
                let Some(rep_rec) = records.get(rep) else { continue };
                for item_id in list(rep_rec.args.get(1)) {
                    let Some(item) = records.get(&item_id) else { continue };
                    if item.type_name.eq_ignore_ascii_case("MEASURE_REPRESENTATION_ITEM")
                        && req(item.args.first()).eq_ignore_ascii_case("density")
                    {
                        if let Some(value) = item.args.get(1).and_then(|raw| parse_measure_value(raw)) {
                            material.density = value;
                            material.dens_name = Some("density".into());
                            material.dens_val_type = Some("DENSITY_MEASURE".into());
                        }
                    }
                }
            }
            if material.target_definition.is_some() {
                continue;
            }
            'reps: for rep in reps {
                for rec in records.values().filter(|r| r.type_name.eq_ignore_ascii_case("PROPERTY_DEFINITION_REPRESENTATION")) {
                    if rec.args.get(1).and_then(|a| parse_ref(a)) != Some(rep) {
                        continue;
                    }
                    let Some(pd_id) = rec.args.first().and_then(|a| parse_ref(a)) else { continue };
                    let Some(pd_rec) = records.get(&pd_id) else { continue };
                    if !pd_rec.type_name.eq_ignore_ascii_case("PROPERTY_DEFINITION") {
                        continue;
                    }
                    material.target_definition = pd_rec.args.get(2)
                        .and_then(|a| parse_ref(a))
                        .and_then(|target| product_definition_target(records, target));
                    if material.target_definition.is_some() {
                        break 'reps;
                    }
                }
            }
        }
        let designation_ids: std::collections::HashSet<usize> = records.iter()
            .filter_map(|(&id, rec)| rec.type_name.eq_ignore_ascii_case("MATERIAL_DESIGNATION").then_some(id))
            .collect();
        let designation_targets: std::collections::HashSet<usize> = scan.materials.iter()
            .filter(|m| designation_ids.contains(&m.id))
            .filter_map(|m| m.target_definition)
            .collect();
        scan.materials.retain(|m| designation_ids.contains(&m.id)
            || !m.target_definition.is_some_and(|target| designation_targets.contains(&target)));
        scan
    }
}

fn product_definition_target(records: &HashMap<usize, Record>, target: usize) -> Option<usize> {
    let rec = records.get(&target)?;
    if rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION_SHAPE") {
        rec.args.get(2).and_then(|a| parse_ref(a))
    } else if rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION") {
        Some(target)
    } else {
        None
    }
}

fn parse_measure_value(raw: &str) -> Option<f64> {
    let open = raw.find('(')?;
    let close = raw.rfind(')')?;
    raw.get(open + 1..close)?.trim().parse().ok()
}

fn req(arg: Option<&String>) -> String {
    arg.map(|s| parse_str(s)).unwrap_or_default()
}

fn opt(arg: Option<&String>) -> Option<String> {
    let s = arg?.trim();
    if s.is_empty() || s == "$" {
        None
    } else {
        Some(parse_str(s))
    }
}

fn list(arg: Option<&String>) -> Vec<usize> {
    let Some(s) = arg.map(|a| a.as_str()) else {
        return Vec::new();
    };
    let t = s.trim();
    if let Some(r) = parse_ref(t) {
        vec![r]
    } else {
        parse_ref_list(t)
    }
}

fn first_nonempty(opts: &[Option<String>]) -> String {
    for o in opts {
        if let Some(s) = o {
            if !s.is_empty() {
                return s.clone();
            }
        }
    }
    String::new()
}
