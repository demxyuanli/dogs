//! `ShapeConstruct_ProjectCurveOnSurface::Perform` (`cxx:707-774` onward) and the iso / analytic p-curve builders and entry points it dispatches to.
//!
//! Split by concern; `surface_projector` re-exports the module, so the surface
//! it exposes is unchanged:
//!
//! * `perform.rs`       - `ShapeConstruct_ProjectCurveOnSurface::Perform` and the
//!                        sample loop behind it.
//! * `bspline_guard.rs` - `isBSplineCurveInvalid` and `PerformByProjLib`.
//! * `axes.rs`          - the analytic surface frames (`plane_axes`,
//!                        `cylinder_axes`, `cone_frame`, `cone_placement`).
//! * `curve_kind.rs`    - `is_line` / `is_circle`.
//! * `pcurve_builders.rs` - `bspline_from_samples`, `line_from_pts`, and the iso
//!                        line / circle pcurve builders.

mod axes;
mod bspline_guard;
mod curve_kind;
mod pcurve_builders;
mod perform;

pub(crate) use axes::*;
use bspline_guard::*;
pub(crate) use curve_kind::*;
pub(crate) use pcurve_builders::*;
pub use perform::*;

use super::*;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

/// `ShapeConstruct_ProjectCurveOnSurface::Perform` (`cxx:707-774`):
/// `projectAnalytic` first (`cxx:731-736`), then `generateCurvePoints`
/// (`cxx:750-752`) into the `approxPCurve` chain (`cxx:760`). `preci` is
/// `myPreci` (`cxx:533` `myProjector->Init(sas, preci)`), which `approxPCurve`
/// forwards to `getLine` (`cxx:1119`). `tol_first` / `tol_last` are `Perform`'s
/// `theTolFirst` / `theTolLast`, the tolerances of the edge's end vertices
/// (`ShapeFix_Edge.cxx:521-531`); a negative value means `Precision::Confusion()`
/// (`cxx:1475-1476`).
///
/// The `myCache` endpoint cache and the B-spline corner cache are PORTED
/// (`pcurve_full/projection_cache.rs`): `getLine` seeds its four probes from them, anchors
/// `fixPeriodicityTroubles` on the cached point (`cxx:957-961`) and refills
/// `myCache` from the pcurve it returns (`cxx:1122-1142`); the fallback path
/// refills it at `cxx:1892-1903`. `cache` is `myCache`, cleared by `SetSurface`
/// (`cxx:676-683`) - the caller keeps one per reprojected edge chain.
///
/// The sample loop (`cxx:1311-1465`) is PORTED: interior samples walk from the
/// previous parameter point with `NextValueOfUV(p2d, p3d, myPreci,
/// Confusion + 1000 * gap)` (`cxx:1432`), the endpoints are re-projected from
/// `myCache` only when `getLine` fixed a period jump (`cxx:1401-1424`), and the
/// next seed is the extrapolation `2 * p2d - thePoints2d(prev)` (`cxx:1455-1463`).
///
/// PARK (unported, reported):
/// - `isBSplineCurveInvalid` / `PerformByProjLib` (`cxx:428`, `cxx:739-748`).
/// - the `isoParam` arms of the sample loop (`cxx:1317-1375`) and the
///   `p1OnIso` / `p2OnIso` endpoint overrides (`cxx:1379-1385`): both require
///   `isAnIsoparametric` (`cxx:1170`, impl `cxx:2461-2796`), an edge that lies
///   on a boundary iso of the surface parameter window and becomes an exact iso
///   pcurve (a straight line in `(u, v)`), with `theParamsOut` reparameterized
///   through `ShapeAnalysis_Curve::Project` / `NextProject`. Four things block
///   it:
///   1. `mySurf->UIso(U1)` / `UIso(U2)` / `VIso(V1)` / `VIso(V2)`
///      (`cxx:2519`, `:2530`, `:2540`, `:2549`). The trait's
///      `u_iso_curve` / `v_iso_curve` return `None` for the whole analytic
///      family (plane, cylinder, cone, sphere, torus), so those four arms would
///      silently never fire; implementing them means editing
///      `crates/occt-geom/src/**`, outside this port's allowed files.
///   2. `ShapeAnalysis_Surface::GetBoxUF/GetBoxUL/GetBoxVF/GetBoxVL`
///      (`cxx:2522`, `:2532`, `:2543`, `:2552`), used as the
///      `aBox->IsOut(thePoints(k))` rejection (`cxx:2619`).
///   3. `ShapeAnalysis_Curve::Project` (`ShapeAnalysis_Curve.cxx:126-202`,
///      `:205-261`, `ProjectAct` `:265-...`, extrema + Newton on a
///      `GeomAdaptor_Curve`) and `NextProject` (`:504-...`, `:561-...`); there
///      is no `ShapeAnalysis_Curve` module in this port.
///   4. `theCIso->D0` / `FirstParameter` / `LastParameter` are used on the
///      returned handle (`cxx:2578-2584`, `:2727`, `:2744`), which is available
///      through [`Curve`], but point 1 means the handle never exists.
///   Note that `theP1OnIso` / `theP2OnIso` can be set by `isAnIsoparametric`
///   even when it returns `isoParam == false` (`cxx:2647-2672`), so this port's
///   endpoints always take the `myCache` / `thePoints2d` arm. Measured on
///   ATU01038: the `getLine` arm above already collapses the iso-edge tolerance
///   band (top edge tolerance now equals OCCT's 0.007844513808 to 1e-13).
/// - `needResolveUJump` / `needResolveVJump` (`cxx:1436-1451`, consumed at
///   `cxx:1504` / `cxx:1596-1598`) are PORTED: latched in the sample loop above
///   and passed to [`resolve_closed_surface_period_jump`]. Their
///   `IsUClosed(myPreci)` / `IsVClosed(myPreci)` gates are the ported
///   [`sa_is_u_closed`] / [`sa_is_v_closed`]
///   (`ShapeAnalysis_Surface.cxx:660-863`, `:865-1077`).
/// - `theC2D = interpolatePCurve(...)` (`cxx:771`) is ported; `approximatePCurve`
///   (`cxx:2220`) has no caller in this version.
/// - `isBSplineCurveInvalid` (`cxx:428-517`) / `PerformByProjLib` (`cxx:779-838`)
///   are ported below; they fire before `getLine` and are what turns a
///   B-spline edge with uneven parameterization into the `ProjLib` result
///   instead of a straight pcurve.
#[derive(Default)]
struct ProjTime {
    analytic: f64,
    analytic_hit: bool,
    invalid: f64,
    projlib: f64,
    projlib_hit: bool,
    prolog: f64,
    getline: f64,
    iso_test: f64,
    sample: f64,
    corr: f64,
    interp: f64,
    n: usize,
}

// Diagnostic only (DOGS_FIX_TIME): aggregate cost of the whole projection arm,
// so `FixAddPCurve`'s budget can be attributed to a stage instead of guessed.
// OCCT's own ordering is `projectAnalytic` (`cxx:731`) -> `isBSplineCurveInvalid`
// / `PerformByProjLib` (`cxx:740-747`) -> `approxPCurve` sample loop
// (`cxx:761`) -> `interpolatePCurve` (`cxx:771`).
static PJ_N: AtomicU64 = AtomicU64::new(0);
static PJ_ANALYTIC_HIT: AtomicU64 = AtomicU64::new(0);
static PJ_PROJLIB_HIT: AtomicU64 = AtomicU64::new(0);
static PJ_SAMPLES: AtomicU64 = AtomicU64::new(0);
static PJ_TOTAL_NS: AtomicU64 = AtomicU64::new(0);
static PJ_ANALYTIC_NS: AtomicU64 = AtomicU64::new(0);
static PJ_INVALID_NS: AtomicU64 = AtomicU64::new(0);
static PJ_PROJLIB_NS: AtomicU64 = AtomicU64::new(0);
static PJ_PROLOG_NS: AtomicU64 = AtomicU64::new(0);
static PJ_GETLINE_NS: AtomicU64 = AtomicU64::new(0);
static PJ_ISO_NS: AtomicU64 = AtomicU64::new(0);
static PJ_LOOP_NS: AtomicU64 = AtomicU64::new(0);
static PJ_CORR_NS: AtomicU64 = AtomicU64::new(0);
static PJ_INTERP_NS: AtomicU64 = AtomicU64::new(0);

fn pj_report(elapsed: f64, acc: &ProjTime) {
    let add = |c: &AtomicU64, v: f64| c.fetch_add((v * 1e9) as u64, AtomicOrdering::Relaxed);
    PJ_N.fetch_add(1, AtomicOrdering::Relaxed);
    if acc.analytic_hit {
        PJ_ANALYTIC_HIT.fetch_add(1, AtomicOrdering::Relaxed);
    }
    if acc.projlib_hit {
        PJ_PROJLIB_HIT.fetch_add(1, AtomicOrdering::Relaxed);
    }
    PJ_SAMPLES.fetch_add(acc.n as u64, AtomicOrdering::Relaxed);
    add(&PJ_TOTAL_NS, elapsed);
    add(&PJ_ANALYTIC_NS, acc.analytic);
    add(&PJ_INVALID_NS, acc.invalid);
    add(&PJ_PROJLIB_NS, acc.projlib);
    add(&PJ_PROLOG_NS, acc.prolog);
    add(&PJ_GETLINE_NS, acc.getline);
    add(&PJ_ISO_NS, acc.iso_test);
    add(&PJ_LOOP_NS, acc.sample);
    add(&PJ_CORR_NS, acc.corr);
    add(&PJ_INTERP_NS, acc.interp);
    let n = PJ_N.load(AtomicOrdering::Relaxed);
    if n % 250 != 0 {
        return;
    }
    let s = |c: &AtomicU64| c.load(AtomicOrdering::Relaxed) as f64 / 1e9;
    eprintln!(
        "DOGS_PROJ n={} samples={} analytic={} projlib={} total={:.2}s analytic_t={:.2}s invalid_t={:.2}s projlib_t={:.2}s prolog={:.2}s getline={:.2}s iso={:.2}s loop={:.2}s corr={:.2}s interp={:.2}s{}",
        n,
        PJ_SAMPLES.load(AtomicOrdering::Relaxed),
        PJ_ANALYTIC_HIT.load(AtomicOrdering::Relaxed),
        PJ_PROJLIB_HIT.load(AtomicOrdering::Relaxed),
        s(&PJ_TOTAL_NS),
        s(&PJ_ANALYTIC_NS),
        s(&PJ_INVALID_NS),
        s(&PJ_PROJLIB_NS),
        s(&PJ_PROLOG_NS),
        s(&PJ_GETLINE_NS),
        s(&PJ_ISO_NS),
        s(&PJ_LOOP_NS),
        s(&PJ_CORR_NS),
        s(&PJ_INTERP_NS),
        crate::pcurve_full::projection_cache::gl_dump(),
    );
}

pub fn project_curve_on_surface(
    s: &dyn Surface,
    curve: &dyn Curve,
    t_vals: &[f64],
) -> Option<Vec<GpPnt2d>> {
    let kind = classify_surface_kind(s);
    if kind != SurfaceKind::Torus {
        return None;
    }
    let proj = Projector::from_surface(s, kind)?;
    Some(proj.project_seq(curve, t_vals))
}
