use super::prelude::*;

/// `ShapeProcess_OperLibrary::ApplyModifier` (`cxx:55-110`).
///
/// Walks COMPOUND assemblies with a share map, then runs `BRepTools_Modifier`
/// on non-compound shapes.
pub fn apply_modifier(
    shape: &TopoShape,
    ctx: &mut ShapeProcessShapeContext,
    modification: &dyn Modification,
    map: &mut HashMap<ShapeMapKey, TopoShape>,
    mutable_input: bool,
) -> TopoShape {
    // protect against INTERNAL/EXTERNAL shapes
    let mut sf = shape.clone();
    sf.set_orientation(Orientation::Forward);

    if sf.shape_type() == ShapeType::Compound {
        let mut loc_modified = false;
        let builder = TopoBuilder::new();
        let mut compound = crate::shape::Compound::new();
        for child in children_keep_orientation(&sf) {
            let loc = child.location().clone();
            let mut shape_no_loc = child.clone();
            shape_no_loc.set_location(&TopLocLocation::identity());
            let key = shape_map_key(&shape_no_loc);
            let mut res = if let Some(found) = map.get(&key) {
                let mut r = found.clone();
                r.set_orientation(child.orientation());
                r
            } else {
                let res = apply_modifier(&shape_no_loc, ctx, modification, map, mutable_input);
                map.insert(key, res.clone());
                res
            };
            if !is_same(&res, &shape_no_loc) {
                loc_modified = true;
            }
            res.set_location(&loc);
            builder.add_compound(&mut compound, &res);
        }
        if !loc_modified {
            return shape.clone();
        }
        map.insert(shape_map_key(&sf), compound.0.clone());
        let mut out = compound.0;
        out.set_orientation(shape.orientation());
        return out;
    }

    let mut md = Modifier::new(mutable_input);
    md.init(&sf);
    if md.perform(modification).is_err() {
        return shape.clone();
    }
    let Ok(modified) = md.modified_shape(&sf) else {
        return shape.clone();
    };
    // `context->RecordModification(SF, MD, msg)` — record via ModifiedShape map.
    // UNPORTED: full ShapeProcess_ShapeContext::RecordModification(Modifier)
    // walk (`ShapeProcess_ShapeContext.cxx`); result orientation restore only.
    let mut out = modified;
    out.set_orientation(shape.orientation());
    out
}

pub(crate) fn require_result(ctx: &ShapeProcessShapeContext) -> Option<TopoShape> {
    ctx.result().cloned()
}
