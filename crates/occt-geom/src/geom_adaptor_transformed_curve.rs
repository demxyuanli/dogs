//! `GeomAdaptor_TransformedCurve` — curve (or curve-on-surface) with a `gp_Trsf`.
//!
//! Source: `ModelingData/TKG3d/GeomAdaptor/GeomAdaptor_TransformedCurve.{hxx,cxx}`.

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpTrsf, GpVec};

use crate::curve::Curve;
use crate::curve_on_surface::CurveOnSurface;

/// `class GeomAdaptor_TransformedCurve : public Adaptor3d_Curve`
/// (`GeomAdaptor_TransformedCurve.hxx:31-210`).
#[derive(Clone)]
pub struct GeomAdaptorTransformedCurve {
    /// `myCurve` geometry (`hxx:207`).
    curve: Option<Arc<dyn Curve>>,
    /// Loaded parameter bounds for the 3D curve path (`GeomAdaptor_Curve::Load`).
    first: f64,
    last: f64,
    /// `myConSurf` (`hxx:208`).
    con_surf: Option<CurveOnSurface>,
    /// `myTrsf` (`hxx:209`).
    trsf: GpTrsf,
}

impl Default for GeomAdaptorTransformedCurve {
    /// `GeomAdaptor_TransformedCurve()` (`cxx:25`).
    fn default() -> Self {
        Self {
            curve: None,
            first: 0.0,
            last: 0.0,
            con_surf: None,
            trsf: GpTrsf::identity(),
        }
    }
}

impl GeomAdaptorTransformedCurve {
    /// `GeomAdaptor_TransformedCurve(theCurve, theTrsf)` (`cxx:29-34`).
    pub fn new(curve: Arc<dyn Curve>, trsf: GpTrsf) -> Self {
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        Self {
            curve: Some(curve),
            first,
            last,
            con_surf: None,
            trsf,
        }
    }

    /// `GeomAdaptor_TransformedCurve(theCurve, theFirst, theLast, theTrsf)`
    /// (`cxx:38-45`).
    pub fn with_range(curve: Arc<dyn Curve>, first: f64, last: f64, trsf: GpTrsf) -> Self {
        Self {
            curve: Some(curve),
            first,
            last,
            con_surf: None,
            trsf,
        }
    }

    /// `Load(theCurve)` (`hxx:59`).
    pub fn load(&mut self, curve: Arc<dyn Curve>) {
        self.first = curve.first_parameter();
        self.last = curve.last_parameter();
        self.curve = Some(curve);
        self.con_surf = None;
    }

    /// `Load(theCurve, theFirst, theLast)` (`hxx:65-68`).
    pub fn load_range(&mut self, curve: Arc<dyn Curve>, first: f64, last: f64) {
        self.curve = Some(curve);
        self.first = first;
        self.last = last;
        self.con_surf = None;
    }

    /// `LoadCurveOnSurface` (`hxx:72-75`).
    pub fn load_curve_on_surface(&mut self, con_surf: CurveOnSurface) {
        self.con_surf = Some(con_surf);
    }

    /// `SetTrsf` (`hxx:79`).
    pub fn set_trsf(&mut self, trsf: GpTrsf) {
        self.trsf = trsf;
    }

    /// `Trsf` (`hxx:82`).
    pub fn trsf(&self) -> &GpTrsf {
        &self.trsf
    }

    /// `Is3DCurve` (`hxx:85`).
    pub fn is_3d_curve(&self) -> bool {
        self.con_surf.is_none()
    }

    /// `IsCurveOnSurface` (`hxx:88`).
    pub fn is_curve_on_surface(&self) -> bool {
        self.con_surf.is_some()
    }

    /// Underlying 3D curve handle when loaded (`hxx:100`).
    pub fn geom_curve(&self) -> Option<&Arc<dyn Curve>> {
        self.curve.as_ref()
    }

    /// `CurveOnSurface` handle when loaded (`hxx:97`).
    pub fn curve_on_surface(&self) -> Option<&CurveOnSurface> {
        self.con_surf.as_ref()
    }

    /// Empty adaptor (no 3D curve and no curve-on-surface).
    pub fn is_empty(&self) -> bool {
        self.curve.is_none() && self.con_surf.is_none()
    }

    /// `FirstParameter` (`hxx:103-106`).
    pub fn first_parameter(&self) -> f64 {
        match &self.con_surf {
            Some(c) => c.first_parameter(),
            None => self.first,
        }
    }

    /// `LastParameter` (`hxx:108-111`).
    pub fn last_parameter(&self) -> f64 {
        match &self.con_surf {
            Some(c) => c.last_parameter(),
            None => self.last,
        }
    }

    /// `EvalD0` (`cxx:237-250`).
    pub fn eval_d0(&self, u: f64) -> GpPnt {
        let mut p = if let Some(c) = &self.con_surf {
            c.d0(u)
        } else if let Some(c) = &self.curve {
            c.d0(u)
        } else {
            GpPnt::zero()
        };
        p.transform(&self.trsf);
        p
    }

    /// `EvalD1` (`cxx:254-268`).
    pub fn eval_d1(&self, u: f64) -> (GpPnt, GpVec) {
        let (mut p, mut d1) = if let Some(c) = &self.con_surf {
            c.d1(u)
        } else if let Some(c) = &self.curve {
            c.d1(u)
        } else {
            (GpPnt::zero(), GpVec::zero())
        };
        p.transform(&self.trsf);
        d1.transform(&self.trsf);
        (p, d1)
    }

    /// `EvalD2` (`cxx:272-287`).
    pub fn eval_d2(&self, u: f64) -> (GpPnt, GpVec, GpVec) {
        let (mut p, mut d1, mut d2) = if let Some(c) = &self.con_surf {
            c.d2(u)
        } else if let Some(c) = &self.curve {
            c.d2(u)
        } else {
            (GpPnt::zero(), GpVec::zero(), GpVec::zero())
        };
        p.transform(&self.trsf);
        d1.transform(&self.trsf);
        d2.transform(&self.trsf);
        (p, d1, d2)
    }

    /// `EvalD3` (`cxx:291-308`): `myConSurf->D3` when a curve-on-surface is
    /// loaded, else the basis `EvalD3`, with the four results transformed
    /// (unconditionally here, unlike the surface adaptor's identity check).
    pub fn eval_d3(&self, u: f64) -> (GpPnt, GpVec, GpVec, GpVec) {
        let (mut p, mut d1, mut d2, mut d3) = if let Some(c) = &self.con_surf {
            c.d3(u)
        } else if let Some(c) = &self.curve {
            c.d3(u)
        } else {
            (GpPnt::zero(), GpVec::zero(), GpVec::zero(), GpVec::zero())
        };
        p.transform(&self.trsf);
        d1.transform(&self.trsf);
        d2.transform(&self.trsf);
        d3.transform(&self.trsf);
        (p, d1, d2, d3)
    }

    /// `EvalDN` (`cxx:311-324`).
    pub fn eval_dn(&self, u: f64, n: i32) -> GpVec {
        let mut v = if let Some(c) = &self.con_surf {
            c.eval_dn(u, n)
        } else if let Some(c) = &self.curve {
            c.eval_dn(u, n)
        } else {
            GpVec::zero()
        };
        v.transform(&self.trsf);
        v
    }
}
