//! `GeomAdaptor_Surface::EvalD0` / `EvalD1` / `EvalD2`.
//! Source: `GeomAdaptor_Surface.cxx:1026-1401`.
//!
//! The adaptor is not a pass-through to `Geom_Surface::D0/D1/D2` for a
//! B-spline: when the surface carries no `EvalRepresentation`
//! (`GeomAdaptor_Surface.cxx:1062-1073`, `:1186-1204`, `:1361-1391`) it
//! evaluates through `BSplSLib_Cache`, which precomputes the derivative poles at
//! a cache origin and blends a *local* B-spline on the shifted knot window
//! (`BSplSLib_Cache::D0/D1/D2` -> `D0Local/D1Local/D2Local`). The cache and the
//! raw `BSplSLib::D0/D1/D2` agree mathematically and differ in the last ulps.
//!
//! That difference is invisible except on a collapsed pole row, where every
//! point of the row is an exact preimage of the target and the foot the caller
//! keeps is decided by the stored residual. `ShapeAnalysis_Surface` evaluates
//! exclusively through this adaptor: `Value` is `myAdSur->Value`
//! (`ShapeAnalysis_Surface.lxx:40-43`), `SurfaceNewton` calls
//! `SurfAdapt.D2` (`ShapeAnalysis_Surface.cxx:1087`) and `myExtPS` is
//! initialized with `SurfAdapt` (`cxx:1351`). The constructor builds it as
//! `myAdSur = new GeomAdaptor_Surface(mySurf)` with the surface's own bounds and
//! `TolU = TolV = 0.` (`cxx:99-122`, `GeomAdaptor_Surface.hxx:148-159`).
//!
//! NOT PORTED (reported): the `EvalRepresentation` arm. No producer in the
//! read/write pipeline sets it on a `Geom_BSplineSurface` (only
//! `SetEvalRepresentation` callers, which the port does not construct), so the
//! cache arm is the one OCCT takes for every surface this port builds. The
//! Bezier arm (`cxx:1052-1059`, `:1179-1185`, `:1348-1359`) uses
//! `BezierData.Cache` the same way and is likewise not wired here.

use std::cell::RefCell;

use occt_core::bspl::surface_cache::SurfaceCache;
use occt_core::gp::{GpPnt, GpVec};

use crate::bspline_surface::GeomBSplineSurface;
use crate::geom_adaptor_local::{try_local_d1, try_local_d2};
use crate::surface::Surface;

/// `GeomAdaptor_Surface` for the evaluation dispatch only.
pub struct GeomAdaptorSurface<'a> {
    /// `mySurface`.
    surface: &'a dyn Surface,
    /// `myUFirst` / `myULast` / `myVFirst` / `myVLast`.
    first_u: f64,
    last_u: f64,
    first_v: f64,
    last_v: f64,
    /// `myTolU` / `myTolV`: `0.` for the `Load(theSurf)` the
    /// `ShapeAnalysis_Surface` constructor uses, so the side snap only fires on
    /// an exact bound match (`GeomAdaptor_Surface.cxx:1129-1148`).
    tol_u: f64,
    tol_v: f64,
    /// `std::get<BSplineData>` when the surface is a polynomial/rational
    /// B-spline, else `None` (the `default:` / elementary arms).
    bspline: Option<GeomBSplineSurface>,
    /// `BSplineData::Cache`.
    cache: RefCell<Option<SurfaceCache>>,
}

impl<'a> GeomAdaptorSurface<'a> {
    /// `GeomAdaptor_Surface(const Handle(Geom_Surface)&)`
    /// (`GeomAdaptor_Surface.cxx:402-431` through `Load(theSurf)`,
    /// `GeomAdaptor_Surface.hxx:148-159`): the surface's own bounds,
    /// `TolU = TolV = 0`.
    pub fn new(surface: &'a dyn Surface) -> Self {
        let (first_u, last_u) = surface.u_range();
        let (first_v, last_v) = surface.v_range();
        Self {
            surface,
            first_u,
            last_u,
            first_v,
            last_v,
            tol_u: 0.0,
            tol_v: 0.0,
            bspline: surface.osculating_bspline(),
            cache: RefCell::new(None),
        }
    }

    /// `mySurface`.
    pub fn surface(&self) -> &'a dyn Surface {
        self.surface
    }

    /// `RebuildCache` (`GeomAdaptor_Surface.cxx:987-1021`) for the positions
    /// `EvalD0..D2` need: the cache is rebuilt when it is absent or when `(U, V)`
    /// left its span (`IsCacheValid`).
    fn ensure_cache(&self, u: f64, v: f64) {
        let Some(bs) = self.bspline.as_ref() else {
            return;
        };
        let mut slot = self.cache.borrow_mut();
        let rebuild = match slot.as_ref() {
            None => true,
            Some(c) => !c.is_cache_valid(u, v),
        };
        if rebuild {
            let mut cache = SurfaceCache::new(
                bs.deg_u as i32,
                bs.u_periodic,
                bs.knots_u(),
                bs.deg_v as i32,
                bs.v_periodic,
                bs.knots_v(),
                bs.weights.as_deref(),
            );
            cache.build_cache(
                u,
                v,
                bs.knots_u(),
                bs.knots_v(),
                &bs.poles,
                bs.weights.as_deref(),
            );
            *slot = Some(cache);
        }
    }

    /// `GeomAdaptor_Surface::EvalD0` / `Adaptor3d_Surface::Value`
    /// (`GeomAdaptor_Surface.cxx:1026-1076`). The B-spline arm has no side test
    /// (`cxx:1062-1073`).
    pub fn value(&self, u: f64, v: f64) -> GpPnt {
        if self.bspline.is_some() {
            self.ensure_cache(u, v);
            if let Some(c) = self.cache.borrow().as_ref() {
                return c.d0(u, v);
            }
        }
        self.surface.d0(u, v)
    }

    /// `GeomAdaptor_Surface::EvalD1` (`cxx:1122-1204`): `LocalD1` when the
    /// parameter sits on a bound (`(USide != 0 || VSide != 0) && IfUVBound`),
    /// else `Cache->D1`.
    pub fn d1(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec) {
        if let Some(bs) = self.bspline.as_ref() {
            if let Some(r) = try_local_d1(
                bs,
                u,
                v,
                self.first_u,
                self.last_u,
                self.first_v,
                self.last_v,
                self.tol_u,
                self.tol_v,
            ) {
                return r;
            }
            self.ensure_cache(u, v);
            if let Some(c) = self.cache.borrow().as_ref() {
                return c.d1(u, v);
            }
        }
        self.surface.d1(u, v)
    }

    /// `GeomAdaptor_Surface::EvalD2` (`cxx:1266-1391`): `LocalD2` under the same
    /// side condition, else `Cache->D2`.
    pub fn d2(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec) {
        if let Some(bs) = self.bspline.as_ref() {
            if let Some(r) = try_local_d2(
                bs,
                u,
                v,
                self.first_u,
                self.last_u,
                self.first_v,
                self.last_v,
                self.tol_u,
                self.tol_v,
            ) {
                return r;
            }
            self.ensure_cache(u, v);
            if let Some(c) = self.cache.borrow().as_ref() {
                return c.d2(u, v);
            }
        }
        self.surface.d2(u, v)
    }
}
