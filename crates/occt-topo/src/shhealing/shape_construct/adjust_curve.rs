//! `ShapeConstruct_Curve::AdjustCurve` (`ShapeConstruct_Curve.cxx:44-83`).

use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{GpDir, GpLin, GpPnt, GpVec};
use occt_geom::curve::Curve;
use occt_geom::line::GeomLine;

/// `ShapeConstruct_Curve::AdjustCurve(C3D, P1, P2, take1, take2)` (`cxx:44-83`).
///
/// Works on lines and B-splines only. Returns the adjusted curve (cloned) when
/// the type is supported; `None` when AdjustCurve would return `false`.
pub fn adjust_curve(
    curve: &Arc<dyn Curve>,
    p1: &GpPnt,
    p2: &GpPnt,
    take1: bool,
    take2: bool,
) -> Option<Arc<dyn Curve>> {
    if !take1 && !take2 {
        return Some(curve.clone());
    }

    if let Some(bspl) = curve.as_bspline_curve() {
        let mut out = bspl.clone();
        if take1 {
            out.set_pole(0, *p1);
        }
        if take2 {
            let last = out.poles.len().saturating_sub(1);
            out.set_pole(last, *p2);
        }
        return Some(Arc::new(out));
    }

    if let Some(lin) = curve.gp_line() {
        // `cxx:69-79`: rebuild the line through `P1`/`P2`, then shift its
        // location so the original origin projects onto the new axis.
        let dir = GpDir::from_vec(&GpVec::from_pnts(p1, p2)).ok()?;
        let mut alin = GpLin::from_pnt_dir(*p1, dir);
        let the_param = clib::line_parameter(&alin, &lin.location());
        alin.set_location(clib::line_value(&alin, the_param));
        return Some(Arc::new(GeomLine::new(alin)));
    }

    None
}
