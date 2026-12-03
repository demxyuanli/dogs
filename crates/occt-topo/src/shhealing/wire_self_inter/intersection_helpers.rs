use super::*;

/// `ComputeLocalDeviation(edge, pint, pnt, f, l, face)`
/// (`ShapeFix_Wire.cxx:2917-2964`).
///
/// Samples `NSEG = 10` points of the edge's 3D curve on `[f, l]` and returns
/// the maximum distance to the line through `pint` and `pnt`. `RealLast()`
/// (`f64::MAX`) when the edge carries no 3D curve (`cxx:2925-2931`).
pub(super) fn compute_local_deviation(
    edge: &Edge,
    pint: &GpPnt,
    pnt: &GpPnt,
    f_in: f64,
    l_in: f64,
    face: &Face,
) -> f64 {
    // `cxx:2922-2931`: `sae.Curve3d(edge, c3d, a, b, false)` - the world curve
    // `BRep_Tool::Curve(edge, L, a, b)` returns, as in `point_on_edge` above.
    let Some(c3d) = BRepTool::edge_curve_world(edge) else {
        return f64::MAX;
    };
    let (a, b) = BRepTool::edge_parameters(edge);

    // `cxx:2932`: `gp_Lin line(pint, gp_Vec(pint, pnt))`.
    let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(pint, pnt)) else {
        return f64::MAX;
    };
    let line = GpLin::from_pnt_dir(*pint, dir);

    // `cxx:2935-2946`: a pcurve that is a trimmed line remaps the parameters
    // from the pcurve's own range onto the edge's 3D range.
    let mut f = f_in;
    let mut l = l_in;
    if let Some((crv, fp, lp)) = curve_on_surface_oriented(edge, face, false) {
        if crv.trimmed_basis().map(|basis| basis.is_line()).unwrap_or(false) {
            f = a + (f - fp) * (b - a) / (lp - fp);
            l = a + (l - fp) * (b - a) / (lp - fp);
        }
    }

    // `cxx:2948-2962`.
    const NSEG: usize = 10;
    let step = (l - f) / NSEG as f64;
    let mut dev = 0.0f64;
    for i in 1..NSEG {
        let p = c3d.d0(f + i as f64 * step);
        let d = line.distance(&p);
        if dev < d {
            dev = d;
        }
    }
    dev
}

/// `BRep_Builder::UpdateVertex(V, P, Tol)` (`BRep_Builder.cxx:1203-1212`):
/// `BRep_TVertex::Pnt` plus `UpdateTolerance`, which is a max
/// (`BRep_TVertex.hxx`). Locations are identity throughout this port, so the
/// `V.Location().Inverted()` transform of the C++ call is a no-op.
pub(super) fn update_vertex(v: &Vertex, p: GpPnt, tol: f64) {
    v.set_point(p);
    v.set_tolerance(BRepTool::vertex_tolerance(v).max(tol));
}

/// `BRep_Builder::UpdateVertex(V, Tol)` (`BRep_Builder.cxx:1442-1452`).
pub(super) fn update_vertex_tolerance(v: &Vertex, tol: f64) {
    v.set_tolerance(BRepTool::vertex_tolerance(v).max(tol));
}

/// `BRep_Builder::UpdateEdge(E, Tol)` (`BRep_Builder.cxx:999-1007`):
/// `BRep_TEdge::UpdateTolerance` is a max (`BRep_TEdge.hxx:50-52`).
pub(super) fn update_edge_tolerance(e: &Edge, tol: f64) {
    let reg = GeometryRegistry::global();
    reg.set_edge_tolerance(&e.0, BRepTool::edge_tolerance(e).max(tol));
}

/// `ShapeExtend` status bits of `ShapeFix_Wire::FixIntersectingEdges(const int)`
/// (`ShapeFix_Wire.cxx:2966-3269`).
#[derive(Clone, Copy, Default)]
pub struct FixIntersectingEdgesStatus {
    /// `ShapeExtend_FAIL1` (`cxx:2985`): the check reported a failure.
    pub fail1: bool,
    /// `ShapeExtend_FAIL2` (`cxx:3202`): the intersection could not be fixed.
    pub fail2: bool,
    /// `ShapeExtend_DONE1` (`cxx:3175`, `:3186`, `:3195`).
    pub done1: bool,
    /// `ShapeExtend_DONE2` (`cxx:3170`, `:3182`).
    pub done2: bool,
    /// `ShapeExtend_DONE3` (`cxx:3138`, edge 1 removed).
    pub done3: bool,
    /// `ShapeExtend_DONE4` (`cxx:3153`, edge 2 removed).
    pub done4: bool,
    /// `ShapeExtend_DONE6` (`cxx:3117`, edge tolerances increased).
    pub done6: bool,
    /// `ShapeExtend_DONE7` (`cxx:3254`, a cut edge was made same-parameter).
    pub done7: bool,
}

impl FixIntersectingEdgesStatus {
    /// `LastFixStatus(ShapeExtend_DONE)`.
    pub fn is_done(&self) -> bool {
        self.done1
            || self.done2
            || self.done3
            || self.done4
            || self.done6
            || self.done7
    }
}

/// `ZZ_IE` traces the per-candidate action numbers (the port's `ZZIE`), cached
/// once like the reference's `static const bool zzIE`.
pub(super) fn zz_ie() -> bool {
    static FLAG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *FLAG.get_or_init(|| std::env::var_os("ZZ_IE").is_some())
}

/// `ZZ_IE_PT="x,y,z"` restricts the `FixIntersectingEdges` trace to the pair
/// whose shared junction sits on that point.
pub(super) fn zz_ie_target() -> Option<GpPnt> {
    static PT: std::sync::OnceLock<Option<GpPnt>> = std::sync::OnceLock::new();
    PT.get_or_init(|| {
        let s = std::env::var("ZZ_IE_PT").ok()?;
        let v: Vec<f64> = s.split(',').filter_map(|t| t.trim().parse().ok()).collect();
        if v.len() == 3 {
            Some(GpPnt::new(v[0], v[1], v[2]))
        } else {
            None
        }
    })
    .clone()
}
