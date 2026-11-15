//! `CreateSolids` / `CollectSolids` live in
//! `occt_topo::shhealing::shape_fix_solid`. This module keeps the IGES call
//! site (`CreateOpenSolidMode = 1`, `IGESData.cxx:119`).

use occt_topo::shape::TopoShape;
use occt_topo::shape_fix_compose_shell::SharedReShape;
use occt_topo::shhealing::replace_multi_shell as topo_replace_multi_shell;

/// `ShapeFix_Solid::Perform` multi-shell arm (`cxx:577-640`) with
/// `CreateOpenSolidMode` on.
pub(crate) fn replace_multi_shell(shape: &TopoShape, ctx: &mut SharedReShape) {
    topo_replace_multi_shell(shape, ctx, true);
}
