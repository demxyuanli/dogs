//! ShapeAspect / GISU Shareds helpers for `createGDTObjectInXCAF`
//! (`STEPCAFControl_Reader.cxx:2907-3327`, `:3914-4410`).

use std::collections::HashMap;

use crate::if_select::graph::EntityId;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::step::repr_aspect::{is_dimensional_location_type, is_shape_aspect_type};
use crate::transfer::process::TransientProcess;
use crate::transfer_brep::{shape_result, shape_result_from_binder};
use crate::xcaf_doc::{ShapeTool, XcafDocument};

use super::create::CreateGdtInput;
use super::kind::GdtEntKind;

#[derive(Debug, Clone, Default)]
pub struct ResolvedGdtShapes {
    pub ri_seq_1: Vec<usize>,
    pub ri_seq_2: Vec<usize>,
    pub is_all_around: bool,
    pub is_all_over: bool,
    pub semantic_name: Option<String>,
}

/// `collectShapeAspect` (`cxx:3244-3301`).
pub fn collect_shape_aspect(idx: &GdtEntityIndex, sa_id: usize, out: &mut Vec<usize>) {
    let Some(ty) = idx.type_name(sa_id).map(type_upper) else {
        return;
    };
    if ty.contains("DERIVED_SHAPE_ASPECT") {
        for &sharer in idx.sharings_of(sa_id) {
            if let Some(sar) = idx.shape_aspect_relationships.get(&sharer) {
                if sar.is_deriving() {
                    if let Some(related) = sar.related_shape_aspect {
                        collect_shape_aspect(idx, related, out);
                    }
                    return;
                }
            }
        }
        return;
    }
    if ty == "DATUM_FEATURE" || ty == "DATUM_TARGET" || ty == "PLACED_DATUM_TARGET_FEATURE" {
        out.push(sa_id);
        return;
    }
    let mut is_simple = true;
    for &sharer in idx.sharings_of(sa_id) {
        let Some(sty) = idx.type_name(sharer) else {
            continue;
        };
        if is_dimensional_location_type(sty) {
            continue;
        }
        let Some(sar) = idx.shape_aspect_relationships.get(&sharer) else {
            continue;
        };
        if sar.relating_shape_aspect == Some(sa_id) {
            if let Some(related) = sar.related_shape_aspect {
                if idx.datums.contains_key(&related) {
                    continue;
                }
                collect_shape_aspect(idx, related, out);
                is_simple = false;
            }
        }
    }
    if is_simple {
        out.push(sa_id);
    }
}

/// `FindShapeIndexForDGT` (`cxx:3215-3240`).
pub fn find_shape_index_for_dgt(
    idx: &GdtEntityIndex,
    ent_id: usize,
    tp: Option<&TransientProcess>,
) -> i32 {
    let Some(tp) = tp else {
        return 0;
    };
    let an_index = tp.map_index(ent_id as EntityId);
    if an_index > 0 {
        return an_index;
    }
    for &sharer in idx.sharings_of(ent_id) {
        if idx.is_kind_of(sharer, is_topological_repr_item) {
            let ix = tp.map_index(sharer as EntityId);
            if ix > 0 {
                return ix;
            }
        }
    }
    0
}

fn is_topological_repr_item(ty: &str) -> bool {
    let u = type_upper(ty);
    u.contains("FACE")
        || u.contains("EDGE")
        || u.contains("VERTEX")
        || u.contains("SHELL")
        || u.contains("SOLID")
        || u.contains("WIRE")
        || u.contains("LOOP")
        || u == "MANIFOLD_SOLID_BREP"
        || u.contains("TOPOLOGICAL_REPRESENTATION_ITEM")
}

/// `getShapeLabel` (`cxx:3305-3324`).
pub fn get_shape_label(
    idx: &GdtEntityIndex,
    item_id: usize,
    tp: Option<&TransientProcess>,
    s_tool: &mut ShapeTool,
    doc: &mut XcafDocument,
    entity_labels: &HashMap<usize, usize>,
) -> Option<usize> {
    if let Some(&lab) = entity_labels.get(&item_id) {
        return Some(lab);
    }
    let index = find_shape_index_for_dgt(idx, item_id, tp);
    if index <= 0 {
        return None;
    }
    let tp = tp?;
    let binder = tp.map_item(index);
    let shape = shape_result(tp, item_id as EntityId)
        .or_else(|| shape_result_from_binder(binder.as_deref()))?;
    s_tool.search(doc, &shape, true, true, true)
}

/// Walk Shareds of a GDT entity and collect RI sequences (`cxx:3914-4327`).
pub fn resolve_gdt_shape_aspects(
    idx: &GdtEntityIndex,
    ent_id: usize,
    _kind: GdtEntKind,
) -> ResolvedGdtShapes {
    let mut out = ResolvedGdtShapes::default();
    if let Some(gt) = idx.geometric_tolerances.get(&ent_id) {
        if !gt.name.is_empty() {
            out.semantic_name = Some(gt.name.clone());
        }
    }

    for &shared in idx.shareds_of(ent_id) {
        let mut sas: Vec<usize> = Vec::new();
        let Some(ty) = idx.type_name(shared).map(type_upper) else {
            continue;
        };

        if ty == "PRODUCT_DEFINITION_SHAPE" {
            for &sdr in idx.sharings_of(shared) {
                if idx.is_kind(sdr, "SHAPE_DEFINITION_REPRESENTATION") {
                    out.is_all_over = true;
                    for &absr in idx.shareds_of(sdr) {
                        if idx.is_kind_of(absr, |t| {
                            type_upper(t).contains("ADVANCED_BREP_SHAPE_REPRESENTATION")
                        }) {
                            out.ri_seq_1.push(absr);
                        }
                    }
                }
            }
        } else if ty.contains("DIMENSIONAL_LOCATION")
            || ty.contains("DIMENSIONAL_SIZE")
            || ty == "ANGULAR_LOCATION"
            || ty == "EDGE_SIZE"
        {
            for &sa in idx.shareds_of(shared) {
                if idx.shape_aspects.contains_key(&sa) || idx.is_kind_of(sa, is_shape_aspect_type) {
                    collect_shape_aspect(idx, sa, &mut sas);
                }
            }
        } else if is_shape_aspect_type(&ty) {
            if ty == "ALL_AROUND_SHAPE_ASPECT" {
                out.is_all_around = true;
            }
            collect_shape_aspect(idx, shared, &mut sas);
        }

        if sas.is_empty() {
            continue;
        }

        let mut seq_ri: Vec<usize> = Vec::new();
        for sa in sas {
            let mut gisu_id = None;
            let mut prop_d = None;
            for &sharer in idx.sharings_of(sa) {
                if idx.gisus.contains_key(&sharer) {
                    gisu_id = Some(sharer);
                    break;
                }
                if idx.is_kind(sharer, "PROPERTY_DEFINITION") {
                    prop_d = Some(sharer);
                    break;
                }
            }
            if let Some(pd) = prop_d {
                if let Some(ri) = first_sdr_item(idx, pd) {
                    seq_ri.push(ri);
                }
                continue;
            }
            let Some(gid) = gisu_id else {
                continue;
            };
            if let Some(gisu) = idx.gisus.get(&gid) {
                seq_ri.extend_from_slice(&gisu.identified_item);
            }
        }
        if !seq_ri.is_empty() {
            if out.ri_seq_1.is_empty() {
                out.ri_seq_1 = seq_ri;
            } else {
                out.ri_seq_2 = seq_ri;
            }
        }
    }
    out
}

fn first_sdr_item(idx: &GdtEntityIndex, prop_d: usize) -> Option<usize> {
    for &sdr in idx.sharings_of(prop_d) {
        if !idx.is_kind(sdr, "SHAPE_DEFINITION_REPRESENTATION") {
            continue;
        }
        for &repr in idx.shareds_of(sdr) {
            if idx.is_kind_of(repr, |t| type_upper(t).contains("REPRESENTATION")) {
                if let Some(rec) = idx.records.get(&repr) {
                    let refs = crate::step::dim_tol::parse_util::ref_or_list(
                        rec.args.get(1).map(String::as_str),
                    );
                    if let Some(r) = refs.first() {
                        return Some(*r);
                    }
                }
                if let Some(&first) = idx.shareds_of(repr).first() {
                    return Some(first);
                }
            }
        }
    }
    None
}

pub fn build_create_gdt_input(
    idx: &GdtEntityIndex,
    ent_id: usize,
    kind: GdtEntKind,
    type_name: &str,
    tp: Option<&TransientProcess>,
    s_tool: &mut ShapeTool,
    doc: &mut XcafDocument,
    entity_labels: &HashMap<usize, usize>,
) -> CreateGdtInput {
    let resolved = resolve_gdt_shape_aspects(idx, ent_id, kind);
    let mut labels_1 = Vec::new();
    let mut labels_2 = Vec::new();
    for ri in &resolved.ri_seq_1 {
        if let Some(l) = get_shape_label(idx, *ri, tp, s_tool, doc, entity_labels) {
            labels_1.push(l);
        }
    }
    for ri in &resolved.ri_seq_2 {
        if let Some(l) = get_shape_label(idx, *ri, tp, s_tool, doc, entity_labels) {
            labels_2.push(l);
        }
    }
    CreateGdtInput {
        ent_id,
        kind: Some(kind),
        type_name: type_name.to_string(),
        semantic_name: resolved.semantic_name,
        shape_labels_1: labels_1,
        shape_labels_2: labels_2,
        is_all_around: resolved.is_all_around,
        is_all_over: resolved.is_all_over,
        ri_entities_1: resolved.ri_seq_1,
        ri_entities_2: resolved.ri_seq_2,
    }
}
