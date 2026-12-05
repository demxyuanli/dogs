//! STEP colors onto a `BRepModel`. Source: `STEPCAFControl_Reader`
//! (`ReadColors` `cxx:1485-1547`, `SetStyle` `cxx:1223-1447`, `IsOverriden`
//! `cxx:1456-1480`) plus `XCAFPrs::CollectStyleSettings` (`XCAFPrs.cxx:118-330`).
//!
//! OCCT links a styled item to a *TDF label*; this crate has no document tree,
//! so the `BRepModel`'s shapes play the label roles:
//!
//! * one document shape per transferred representation, i.e. one model shape
//!   per `rep_index` entry (the reader-side result of `STEPCAFControl_Reader::
//!   AddShape(reader.OneShape(), ...)`, `cxx:750`), and
//! * `XCAFDoc_ShapeTool::SearchUsingMap(aS, aL, false, true)` (`cxx:134-195`):
//!   the model shape that *is* `aS` (`myShapeLabels`), else
//!   `FindMainShapeUsingMap` (`cxx:1193-1205`, the `mySubShapes` registry that
//!   `XCADoc_ShapeTool::addShape` fills with every strict sub-shape of a
//!   non-assembly shape, `cxx:565-583`) through `AddSubShape`
//!   (`cxx:1139-1187`), which needs `IsSimpleShape(shapeL) && IsTopLevel(shapeL)`.
//!
//! The two color sinks are [`crate::model::ModelShape`]'s:
//!
//! * `color` — the `XCAFDoc_ColorSurf` of the shape's own label, i.e. the
//!   `XCAFPrs_DocumentNode::Style` the OBJ writer receives as `aDocNode.Style`
//!   (`XCAFPrs_DocumentExplorer::mergedStyle`, `cxx:28-81`); and
//! * `style_settings` — `XCAFPrs_Style` per stylised label,
//!   `XCAFPrs::CollectStyleSettings`' shape-keyed `theSettings` map
//!   (`XCAFPrs.cxx:307-330`): the labels `SetColor` / `SetVisibility` wrote plus
//!   the shape's own label, empty styles and empty compounds dropped.
//!
//! **UNPORTED**, with `SetStyle`'s own numbering:
//!
//! * the SHUO arms — the `anIsComponent` / `findStyledSR` `while` loop
//!   (`cxx:1301-1364`), `SetAssemblyComponentStyle` (`cxx:1250-1258`) and
//!   `CollectStyleSettings`' SHUO block (`XCAFPrs.cxx:221-303`): this crate has
//!   no NAUO/SHUO graph (`StepAssembly` carries the product tree only);
//! * the `XCAFDoc_VisMaterialTool` arms — every `Material()` stays null, both
//!   here and via `ReadMaterials` (`cxx:5596`), as documented by
//!   [`crate::xcaf_prs`];
//! * the `XCAFDoc_LayerTool` layer arms (`XCAFPrs.cxx:128-139`, `:176-216`):
//!   `ModelShape.layer` is a name, not a layer tree with its own colors;
//! * `propagateColorToParts` (`cxx:1037-1077`) after `ReadColors`: it only
//!   propagates a color carried by an *assembly* label, and the port's model
//!   shapes are the composed roots, never assembly labels.

use super::construct_styles::{ConstructStyles, StyleColors};
use super::prelude::*;
use super::*;
use occt_topo::iterator::cumulated_children;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};
use crate::model::ModelShape;
use occt_topo::topo_tools::is_same;
use crate::xcaf_prs::XcafPrsStyle;
use occt_core::quantity::ColorRGBA;

/// `STEPCAFControl_Reader::ReadColors` (`cxx:1485-1547`).
///
/// `rep_index` maps a shape-representation entity (`ADVANCED_BREP_SHAPE_
/// REPRESENTATION` / `SHAPE_REPRESENTATION`, or the bare `MANIFOLD_SOLID_BREP`
/// root of the representation-less fallback) to the model shape the reader
/// built from it; it is the port's `AddShape` label registry.
pub(super) fn read_colors(
    model: &mut BRepModel,
    resolver: &Resolver,
    rep_index: &HashMap<usize, usize>,
) {
    let records = resolver.records;
    let mut styles = ConstructStyles::new(records);
    if !styles.load_styles() {
        // `if (!Styles.LoadStyles()) return false;` (`cxx:1490-1495`).
        return;
    }
    // `XCAFDoc_ShapeTool`'s `myShapeLabels` / `mySubShapes`, built once: every
    // `SearchUsingMap` below is then a hash lookup instead of a sub-shape walk
    // over every model shape.
    let shape_index = ShapeIndex::build(model);
    // `Styles.LoadInvisStyles(aHSeqOfInvisStyle)` (`cxx:1499-1500`).
    let invis = styles.load_invis_styles();
    // `const Interface_Graph& aGraph = Styles.Graph()` (`cxx:1514`).
    let referrers = reference_index(records);

    // "apply root styles earlier, as they can be overridden" (`cxx:1517-1528`).
    for i in 1..=styles.nb_root_styles() {
        let style = styles.root_style(i);
        if !is_overriden(&referrers, records, style, true) {
            set_style(model, resolver, rep_index, &shape_index, &styles, &invis, style);
        }
    }
    // "apply leaf styles, they can override root styles" (`cxx:1530-1541`).
    for i in 1..=styles.nb_styles() {
        let style = styles.style(i);
        if !is_overriden(&referrers, records, style, false) {
            set_style(model, resolver, rep_index, &shape_index, &styles, &invis, style);
        }
    }

    // `CollectStyleSettings` for every node (`XCAFPrs.cxx:118-330`), run after
    // the whole `SetColor` / `SetVisibility` pass left the labels final.
    for ms in &mut model.shapes {
        collect_style_settings(ms);
    }
}

/// `SetStyle` (`STEPCAFControl_Reader.cxx:1223-1447`).
fn set_style(
    model: &mut BRepModel,
    resolver: &Resolver,
    rep_index: &HashMap<usize, usize>,
    shape_index: &ShapeIndex,
    styles: &ConstructStyles<'_>,
    invis: &[usize],
    style_id: usize,
) {
    let Some(rec) = styles.record_opt(style_id) else { return };
    let is_over_riding = is_over_riding_styled_item_type(&rec.type_name);

    // `if (occ::handle<StepVisual_OverRidingStyledItem> anOverridingStyle = ...)`
    // (`cxx:1239-1258`): the over-ridden style is written first, so the
    // over-riding item can overwrite its color slots. ContextDependent then
    // takes `SetAssemblyComponentStyle` and returns (`cxx:1250-1258`).
    if is_over_riding {
        if let Some(over_ridden) = rec.args.get(3).and_then(|a| parse_ref(a)) {
            set_style(model, resolver, rep_index, shape_index, styles, &invis, over_ridden);
        }
        if rec.type_name == "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" {
            set_assembly_component_style(
                model,
                resolver,
                rep_index,
                shape_index,
                styles,
                style_id,
            );
            return;
        }
    }

    // `bool anIsVisible = true; for (int si ...)` (`cxx:1262-1273`).
    let is_visible = !invis.contains(&style_id);
    let trace = std::env::var_os("DOGS_STYLE_TRACE").is_some();
    if trace {
        eprintln!("TR id={style_id} type={:?}", rec.type_name);
    }

    // `if (!theStyles.GetColors(...) && anIsVisible) return;` (`cxx:1276-1283`).
    let colors = styles.colors(style_id);
    if trace {
        eprintln!("TR id={style_id} defined={}", colors.is_defined());
    }
    if !colors.is_defined() && is_visible {
        return;
    }

    // `int anIndex = aTP->MapIndex(anItems.Value(itemIt).Value()); ... aS =
    // TransferBRep::ShapeResult(aBinder);` (`cxx:1293-1300`): the item's
    // *transferred* shape. An item the transfer never bound keeps an index 0,
    // i.e. a null `aS`, and is skipped (`cxx:1368-1372`).
    let Some(item) = rec.args.get(2).and_then(|a| parse_ref(a)) else { return };
    let Some(s) = transferred_shape(model, resolver, rep_index, item) else {
        return;
    };

    // `TDF_Label aL; bool isFound = theSTool->SearchUsingMap(aS, aL, false, true);`
    // (`cxx:1377-1378`).
    let found = shape_index.search(model, &s);

    // `if (!aSurfCol.IsNull() || !aBoundCol.IsNull() || !aCurveCol.IsNull() ||
    // aRenderProps.IsDefined()) { ... }` (`cxx:1379-1437`).
    if colors.is_defined() {
        if let Some(label) = &found {
            // `if (isFound) { theCTool->SetColor(aL, ...); }` (`cxx:1403-1415`).
            let style = style_from_colors(resolver.records, &colors, is_visible);
            add_setting(model, label, style);
        } else {
            // `else { for (TopoDS_Iterator it(aS); it.More(); it.Next()) {
            // if (theSTool->SearchUsingMap(it.Value(), aL1, false, true)) {
            // theCTool->SetColor(aL1, ...); } } }` (`cxx:1417-1437`). The child
            // label keeps the default visibility: only the color is written.
            for child in cumulated_children(&s) {
                let Some(child_label) = shape_index.search(model, &child) else { continue };
                let style = style_from_colors(resolver.records, &colors, true);
                add_setting(model, &child_label, style);
            }
        }
    }

    // `if (!anIsVisible) { if (isFound) theCTool->SetVisibility(aL, false); }`
    // (`cxx:1439-1443`) — the visibility attribute of the found label, applied
    // whether or not the style carried a color.
    if !is_visible {
        if let Some(label) = &found {
            let mut style = XcafPrsStyle::default();
            style.set_visibility(false);
            add_setting(model, label, style);
        }
    }
}

/// `SetAssemblyComponentStyle` (`STEPCAFControl_Reader.cxx:1087-1216`):
/// instance color on the SRR shape located by a style-context SRRWT.
fn set_assembly_component_style(
    model: &mut BRepModel,
    resolver: &Resolver,
    rep_index: &HashMap<usize, usize>,
    shape_index: &ShapeIndex,
    styles: &ConstructStyles<'_>,
    style_id: usize,
) {
    let Some(rec) = styles.record_opt(style_id) else {
        return;
    };
    let colors = styles.colors(style_id);
    if !colors.is_defined() {
        return;
    }

    // ItemAP242 must be a ShapeRepresentation (`cxx:1113-1118`).
    let Some(item) = rec.args.get(2).and_then(|a| parse_ref(a)) else {
        return;
    };
    let Some(item_rec) = resolver.records.get(&item) else {
        return;
    };
    if !is_shape_representation_type(&item_rec.type_name) {
        return;
    }

    // Find an SRR that shares this representation (`cxx:1119-1130`), then the
    // transferred SRR shape (`cxx:1132-1139`). Graph/entity order: lowest id.
    let mut srr_id: Option<usize> = None;
    let mut srr_candidates: Vec<usize> = resolver
        .records
        .iter()
        .filter_map(|(&id, r)| {
            if !(r.type_name == "SHAPE_REPRESENTATION_RELATIONSHIP"
                || r.type_name == "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
            {
                return None;
            }
            let rep1 = r.args.get(2).and_then(|a| parse_ref(a));
            let rep2 = r.args.get(3).and_then(|a| parse_ref(a));
            if rep1 == Some(item) || rep2 == Some(item) {
                Some(id)
            } else {
                None
            }
        })
        .collect();
    srr_candidates.sort_unstable();
    if let Some(&id) = srr_candidates.first() {
        srr_id = Some(id);
    }
    let Some(srr) = srr_id else {
        return;
    };
    let Some(mut shape) = transferred_shape(model, resolver, rep_index, srr)
        .or_else(|| transferred_shape(model, resolver, rep_index, item))
    else {
        return;
    };

    // Style shareds: SRRWT ItemDefinedTransformation location (`cxx:1142-1177`).
    let mut loc = occt_core::gp::GpTrsf::identity();
    let mut refs = crate::step::dim_tol::parse_util::collect_refs_in_args(&rec.args);
    for (_, margs) in &rec.members {
        refs.extend(crate::step::dim_tol::parse_util::collect_refs_in_args(margs));
    }
    for r in refs {
        let Some(rel) = resolver.records.get(&r) else {
            continue;
        };
        if rel.type_name != "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION" {
            continue;
        }
        if let Some(t) = super::read_geometry::compute_srrwt(resolver, resolver.records, r) {
            loc = t;
            break;
        }
    }
    if loc.form() != occt_core::gp::TrsfForm::Identity {
        shape = occt_topo::transform::transformed(&shape, &loc);
    }

    // `SetInstanceColor` (`cxx:1203-1214`): style keyed by the located instance shape.
    let style = style_from_colors(resolver.records, &colors, true);
    if let Some(label) = shape_index.search(model, &shape) {
        add_setting(model, &label, style);
        return;
    }
    // `cxx:1203-1214`: only write when SearchUsingMap finds a label; no
    // invented fallback onto `shapes[0]`.
    for child in cumulated_children(&shape) {
        if let Some(label) = shape_index.search(model, &child) {
            add_setting(
                model,
                &label,
                style_from_colors(resolver.records, &colors, true),
            );
        }
    }
}

/// The label `SearchUsingMap(aS, aL, false, true)` finds: a model shape's own
/// label, or the `AddSubShape` sub-shape label under it.
enum Found {
    Label { index: usize, key_shape: TopoShape },
}

/// `XCAFDoc_ShapeTool`'s two shape maps (`myShapeLabels`, `mySubShapes`),
/// built once per `ReadColors` instead of rescanning every model shape for
/// every styled item.
///
/// [`TopTools_ShapeMapHasher`](occt_topo::topo_tools::shape_map_key) keys like
/// `TopoDS_Shape::IsSame`, so [`shape_map_key`] reproduces the `is_same` scan
/// exactly: `myShapeLabels` keeps the *last* binding (`Bind` overwrites) and
/// `mySubShapes` keeps the last main shape that registers a sub-shape
/// (`FindMainShapeUsingMap` scans the label list in order).
struct ShapeIndex {
    exact: HashMap<ShapeMapKey, usize>,
    sub: HashMap<ShapeMapKey, usize>,
}

impl ShapeIndex {
    /// `myShapeLabels` entries plus `AddSubShape`'s `myMap.Add` recursion
    /// (`XCAFDoc_ShapeMapTool.cxx:89-97`) for every non-assembly model shape.
    fn build(model: &BRepModel) -> Self {
        let mut exact: HashMap<ShapeMapKey, usize> =
            HashMap::with_capacity(model.shapes.len());
        let mut sub: HashMap<ShapeMapKey, usize> = HashMap::new();
        for (i, ms) in model.shapes.iter().enumerate() {
            exact.insert(shape_map_key(&ms.shape), i);
            // `mySubShapes` holds the shape's children and everything below
            // them, never the shape itself, so the walk starts at the children.
            let mut stack: Vec<TopoShape> = cumulated_children(&ms.shape);
            while let Some(node) = stack.pop() {
                sub.insert(shape_map_key(&node), i);
                stack.extend(cumulated_children(&node));
            }
        }
        Self { exact, sub }
    }

    /// `SearchUsingMap` in the two arms this crate's label set can reach
    /// (`cxx:139-143` then `cxx:188-193`).
    fn search(&self, model: &BRepModel, s: &TopoShape) -> Option<Found> {
        let key = shape_map_key(s);
        if let Some(&index) = self.exact.get(&key) {
            return Some(Found::Label {
                index,
                key_shape: model.shapes[index].shape.clone(),
            });
        }
        let &index = self.sub.get(&key)?;
        Some(Found::Label { index, key_shape: s.clone() })
    }
}

/// `XCAFDoc_ShapeTool::SearchUsingMap` (`cxx:134-195`), as the two maps above.
/// The `mySimpleShapes` / `GetUsers` arms (`cxx:145-176`) belong to located
/// shapes and assemblies, which have no counterpart here: a model shape is its
/// own top-level label, never a component reference (`cxx:849-856`), and no
/// model shape is an `XCAFDoc::AssemblyGUID` holder (`cxx:539-546`), because
/// the assembly path (`cxx:929-945`) builds a `StepAssembly`, not a
/// `BRepModel`. `AddSubShape`'s `if (!IsSimpleShape(shapeL) ||
/// !IsTopLevel(shapeL)) return false;` (`cxx:1143-1147`) holds for the same
/// reason.

/// `XCAFPrs_Style` for one label: `fillStyleColors` (`XCAFPrs.cxx:34-52`) plus
/// `SetVisibility` (`cxx:172`, `XCAFPrs.cxx`). `SetStyle` only ever writes
/// `XCAFDoc_ColorSurf` / `XCAFDoc_ColorCurv` (`STEPCAFControl_Reader.cxx:
/// 1405-1414`), and `GetColor(L, type, color)` reads back the attribute of
/// exactly that type (`XCAFDoc_ColorTool.cxx:278-302`), so `Gen` — which
/// `fillStyleColors` would copy into *both* slots — is never set here.
fn style_from_colors(
    records: &HashMap<usize, Record>,
    colors: &StyleColors,
    is_visible: bool,
) -> XcafPrsStyle {
    let mut style = XcafPrsStyle::default();
    style.set_visibility(is_visible);
    // `Quantity_ColorRGBA aFullSCol; if (!aSurfCol.IsNull()) { DecodeColor(...);
    // aFullSCol = Quantity_ColorRGBA(aSCol); } ... if (aRenderProps.IsDefined())
    // aFullSCol = aRenderProps.GetRGBAColor();` (`cxx:1384-1399`): the rendering
    // properties' color replaces the decoded one when both are present.
    let surface = if colors.rendering_props.is_defined() {
        Some(colors.rendering_props.rgba_color())
    } else {
        colors
            .surface_color
            .and_then(|c| decode_color(records, c))
            .map(|c| ColorRGBA { r: c.r, g: c.g, b: c.b, a: 1.0 })
    };
    if let Some(surface) = surface {
        style.set_color_surf(surface);
    }
    // `if (!aBoundCol.IsNull()) theCTool->SetColor(aL, aBCol, XCAFDoc_ColorCurv);`
    // then `if (!aCurveCol.IsNull()) SetColor(aL, aCCol, XCAFDoc_ColorCurv);`
    // (`cxx:1406-1414`) — both write the same attribute, so the curve color
    // wins.
    let curve = colors
        .curve_color
        .and_then(|c| decode_color(records, c))
        .or_else(|| colors.boundary_color.and_then(|c| decode_color(records, c)));
    if let Some(curve) = curve {
        style.set_color_curv(curve);
    }
    style
}

/// `theCTool->SetColor(aL, ...)` / `SetVisibility(aL, false)`: write one label's
/// attribute. `SetColor` replaces the attribute of its own type, so a label
/// accumulates color slots across styled items (`XCAFDoc_ColorTool.cxx:
/// 304-360`); `SetVisibility(false)` only ever sets the `InvisibleGUID`
/// attribute, so visibility merges with `&&`
/// (`XCAFDoc_ColorTool.cxx:442-462`).
fn add_setting(model: &mut BRepModel, label: &Found, style: XcafPrsStyle) {
    let Found::Label { index, key_shape } = label;
    let ms = &mut model.shapes[*index];
    if let Some(slot) = ms.style_settings.iter_mut().find(|(s, _)| is_same(s, key_shape)) {
        if style.is_set_color_surf() {
            slot.1.set_color_surf(style.color_surf_rgba());
        }
        if style.is_set_color_curv() {
            slot.1.set_color_curv(style.color_curv());
        }
        slot.1.set_visibility(slot.1.is_visible() && style.is_visible());
        return;
    }
    ms.style_settings.push((key_shape.clone(), style));
}

/// `XCAFPrs::CollectStyleSettings` (`XCAFPrs.cxx:118-330`) for one node label:
/// the shape-keyed settings map, restricted to the port's label set.
fn collect_style_settings(ms: &mut ModelShape) {
    // `if (aStyle.IsEmpty()) continue;` (`cxx:307-310`) — an invisible style is
    // not empty, a visible style with no color is.
    ms.style_settings.retain(|(_, style)| !style.is_empty());
    // `if (aSubshape.ShapeType() == TopAbs_COMPOUND) { if (aSubshape.NbChildren()
    // == 0) continue; }` (`cxx:312-318`).
    ms.style_settings
        .retain(|(key, _)| !key.is_compound() || !cumulated_children(key).is_empty());
    // `XCAFPrs_DocumentExplorer::mergedStyle` (`cxx:44-57`): the label's
    // `XCAFDoc_ColorSurf` is the node style the OBJ writer reads.
    if let Some((_, style)) = ms
        .style_settings
        .iter()
        .find(|(key, _)| is_same(key, &ms.shape))
    {
        if style.is_set_color_surf() {
            ms.color = Some(style.color_surf());
        }
    }
}

/// The shape the transfer bound to a styled item's target
/// (`aTP->MapIndex` / `TransferBRep::ShapeResult`): a document shape for a
/// shape-representation target, else the resolver's transferred shape.
fn transferred_shape(
    model: &BRepModel,
    resolver: &Resolver,
    rep_index: &HashMap<usize, usize>,
    item: usize,
) -> Option<TopoShape> {
    if let Some(&i) = rep_index.get(&item) {
        return Some(model.shapes[i].shape.clone());
    }
    resolver.shape_cache.borrow().get(&item).cloned()
}

/// `IsOverriden` (`STEPCAFControl_Reader.cxx:1456-1480`).
fn is_overriden(
    referrers: &HashMap<usize, Vec<usize>>,
    records: &HashMap<usize, Record>,
    style: usize,
    is_root: bool,
) -> bool {
    let Some(sharers) = referrers.get(&style) else { return false };
    for &sharer in sharers {
        let Some(rec) = records.get(&sharer) else { continue };
        // `occ::down_cast<StepVisual_OverRidingStyledItem>(aSubs.Value())`
        // (`cxx:1464-1466`): the subtype family, whose only reference to a
        // styled item is `over_ridden_style` (attribute 4,
        // `RWStepVisual_RWOverRidingStyledItem.cxx:78-87`), i.e. exactly the
        // sharings that make `theStyle` an over-ridden style.
        if !is_over_riding_styled_item_type(&rec.type_name) {
            continue;
        }
        if !is_root {
            return true;
        }
        // "for root style returns true only if it is overridden by other root
        // style" (`cxx:1470-1477`): the over-riding item's AP242 target must be
        // a `StepShape_ShapeRepresentation`.
        if rec
            .args
            .get(2)
            .and_then(|a| parse_ref(a))
            .and_then(|t| records.get(&t))
            .map(|t| is_shape_representation_type(&t.type_name))
            .unwrap_or(false)
        {
            return true;
        }
    }
    false
}

/// `StepVisual_OverRidingStyledItem` and its subtype
/// (`StepVisual_ContextDependentOverRidingStyledItem`).
fn is_over_riding_styled_item_type(type_name: &str) -> bool {
    matches!(
        type_name,
        "OVER_RIDING_STYLED_ITEM" | "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM"
    )
}

/// `Interface_Graph` sharings of `OverRidingStyledItem` restricted to the
/// `over_ridden_style` attribute (`RWStepVisual_RWOverRidingStyledItem.cxx:78-87`,
/// attr 4) — not every `#N` mention in the record.
fn reference_index(records: &HashMap<usize, Record>) -> HashMap<usize, Vec<usize>> {
    let mut index: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut ids: Vec<usize> = records.keys().copied().collect();
    ids.sort_unstable();
    for id in ids {
        let Some(rec) = records.get(&id) else { continue };
        if !is_over_riding_styled_item_type(&rec.type_name) {
            // Complex ENTITY may carry OverRidingStyledItem as a member.
            for (ty, margs) in &rec.members {
                if is_over_riding_styled_item_type(ty) {
                    if let Some(target) = margs.get(3).and_then(|a| parse_ref(a)) {
                        let sharers = index.entry(target).or_default();
                        if !sharers.contains(&id) {
                            sharers.push(id);
                        }
                    }
                }
            }
            continue;
        }
        // Simple OVER_RIDING_STYLED_ITEM: attr4 = over_ridden_style.
        if let Some(target) = rec.args.get(3).and_then(|a| parse_ref(a)) {
            let sharers = index.entry(target).or_default();
            if !sharers.contains(&id) {
                sharers.push(id);
            }
        }
    }
    index
}

