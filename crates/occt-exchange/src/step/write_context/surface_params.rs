use super::super::prelude::*;
use super::super::*;

use occt_topo::iterator::cumulated_children;

/// Direct children of `s` whose type is `t`, with `TopoDS_Iterator` defaults
/// (`cumOri`/`cumLoc` true). Raw `TShape` children omit Compose when the parent
/// shell/solid is REVERSED; ActorWrite's `explorer_shapes` path cumulates, so a
/// non-cumulating walk inverted ADVANCED_FACE same_sense vs Actor on Offset
/// (23/3 vs 3/23) after ShapeFix_Shell::FixFaceOrientation.
pub(super) fn children_of_type(s: &TopoShape, t: ShapeType) -> Vec<TopoShape> {
    cumulated_children(s)
        .into_iter()
        .filter(|h| h.shape_type() == t)
        .collect()
}
