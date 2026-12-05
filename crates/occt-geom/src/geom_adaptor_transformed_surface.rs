//! `GeomAdaptor_TransformedSurface` — surface with a `gp_Trsf` applied on eval.
//!
//! Source: `ModelingData/TKG3d/GeomAdaptor/GeomAdaptor_TransformedSurface.{hxx,cxx}`.
//!
//! Ported: `Load` / `SetTrsf` / `EvalD0`–`EvalD3` / `EvalDN`, UV bounds, and
//! `initTransformedCache` elementary Plane–Torus cache (`cxx:146-199`).

use std::cell::RefCell;
use std::sync::Arc;

use occt_core::gp::{
    GpCone, GpCylinder, GpPln, GpPnt, GpSphere, GpTorus, GpTrsf, GpVec, TrsfForm,
};

use crate::cone::GeomCone;
use crate::cylinder::GeomCylinder;
use crate::plane::GeomPlane;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::surface_kind::{classify_surface_kind, SurfaceKind};
use crate::torus::GeomTorus;

/// `class GeomAdaptor_TransformedSurface : public Adaptor3d_Surface`
/// (`GeomAdaptor_TransformedSurface.hxx:37-261`).
#[derive(Clone)]
pub struct GeomAdaptorTransformedSurface {
    /// Underlying surface (`mySurf` geometry).
    surface: Option<Arc<dyn Surface>>,
    /// `myTrsf` (`hxx:259`).
    trsf: GpTrsf,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
    has_uv_bounds: bool,
    /// `myTransformedAdaptor` (`hxx:260`) — lazy transformed geometry.
    /// `Some(None)` = initialized with null surface (`cxx:148-151`);
    /// `Some(Some(s))` = cached transformed surface; `None` = not built.
    transformed_cache: RefCell<Option<Option<Arc<dyn Surface>>>>,
}

impl Default for GeomAdaptorTransformedSurface {
    /// `GeomAdaptor_TransformedSurface()` (`cxx:34`).
    fn default() -> Self {
        Self {
            surface: None,
            trsf: GpTrsf::identity(),
            u_first: 0.0,
            u_last: 0.0,
            v_first: 0.0,
            v_last: 0.0,
            has_uv_bounds: false,
            transformed_cache: RefCell::new(None),
        }
    }
}

impl GeomAdaptorTransformedSurface {
    /// `GeomAdaptor_TransformedSurface(theSurface, theTrsf)` (`cxx:38-45`).
    pub fn new(surface: Arc<dyn Surface>, trsf: GpTrsf) -> Self {
        let (u_first, u_last) = surface.u_range();
        let (v_first, v_last) = surface.v_range();
        Self {
            surface: Some(surface),
            trsf,
            u_first,
            u_last,
            v_first,
            v_last,
            has_uv_bounds: true,
            transformed_cache: RefCell::new(None),
        }
    }

    /// `Load(theSurface, theTrsf)` (`cxx:81-87`).
    pub fn load(&mut self, surface: Arc<dyn Surface>, trsf: GpTrsf) {
        let (u_first, u_last) = surface.u_range();
        let (v_first, v_last) = surface.v_range();
        self.surface = Some(surface);
        self.trsf = trsf;
        self.u_first = u_first;
        self.u_last = u_last;
        self.v_first = v_first;
        self.v_last = v_last;
        self.has_uv_bounds = true;
        self.invalidate_transformed_cache();
    }

    /// `Load` with UV bounds (`cxx:91-103`).
    pub fn load_uv(
        &mut self,
        surface: Arc<dyn Surface>,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        trsf: GpTrsf,
    ) {
        self.surface = Some(surface);
        self.trsf = trsf;
        self.u_first = u_first;
        self.u_last = u_last;
        self.v_first = v_first;
        self.v_last = v_last;
        self.has_uv_bounds = true;
        self.invalidate_transformed_cache();
    }

    /// `SetTrsf` (`cxx:107-111`).
    pub fn set_trsf(&mut self, trsf: GpTrsf) {
        self.trsf = trsf;
        self.invalidate_transformed_cache();
    }

    /// `Trsf` (`hxx:101`).
    pub fn trsf(&self) -> &GpTrsf {
        &self.trsf
    }

    /// `HasTrsf` (`hxx:98`).
    pub fn has_trsf(&self) -> bool {
        self.trsf.form() != TrsfForm::Identity
    }

    /// `GeomSurfaceOriginal` (`hxx:116`).
    pub fn geom_surface_original(&self) -> Option<&Arc<dyn Surface>> {
        self.surface.as_ref()
    }

    /// `GeomSurfaceTransformed` (`cxx:115-124`).
    pub fn geom_surface_transformed(&self) -> Option<Arc<dyn Surface>> {
        if self.trsf.form() == TrsfForm::Identity {
            return self.surface.clone();
        }
        self.ensure_transformed_cache();
        self.transformed_cache.borrow().clone().flatten()
    }

    pub fn is_empty(&self) -> bool {
        self.surface.is_none()
    }

    pub fn first_u_parameter(&self) -> f64 {
        self.u_first
    }
    pub fn last_u_parameter(&self) -> f64 {
        self.u_last
    }
    pub fn first_v_parameter(&self) -> f64 {
        self.v_first
    }
    pub fn last_v_parameter(&self) -> f64 {
        self.v_last
    }
    pub fn has_uv_bounds(&self) -> bool {
        self.has_uv_bounds
    }

    /// `Plane` (`cxx:320-323`) via transformed cache.
    pub fn plane(&self) -> Option<GpPln> {
        self.geom_surface_transformed()?.gp_pln()
    }

    /// `Cylinder` (`cxx:327-330`).
    pub fn cylinder(&self) -> Option<GpCylinder> {
        self.geom_surface_transformed()?.gp_cylinder()
    }

    /// `Cone` (`cxx:334-337`).
    pub fn cone(&self) -> Option<GpCone> {
        self.geom_surface_transformed()?.gp_cone()
    }

    /// `Sphere` (`cxx:341-344`).
    pub fn sphere(&self) -> Option<GpSphere> {
        self.geom_surface_transformed()?.gp_sphere()
    }

    /// `Torus` (`cxx:348-351`).
    pub fn torus(&self) -> Option<GpTorus> {
        self.geom_surface_transformed()?.gp_torus()
    }

    /// `invalidateTransformedCache` (`cxx:128-131`).
    fn invalidate_transformed_cache(&mut self) {
        *self.transformed_cache.borrow_mut() = None;
    }

    /// `ensureTransformedCache` (`cxx:135-142`).
    fn ensure_transformed_cache(&self) {
        if self.trsf.form() == TrsfForm::Identity || self.transformed_cache.borrow().is_some() {
            return;
        }
        let built = self.init_transformed_cache();
        *self.transformed_cache.borrow_mut() = Some(built);
    }

    /// `initTransformedCache` (`cxx:146-199`).
    fn init_transformed_cache(&self) -> Option<Arc<dyn Surface>> {
        let Some(surf) = &self.surface else {
            // `cxx:148-151`: empty adaptor / null surface.
            return None;
        };

        let is_identity = self.trsf.form() == TrsfForm::Identity;
        let a_trsf = &self.trsf;
        Some(match classify_surface_kind(surf.as_ref()) {
            SurfaceKind::Plane => {
                if is_identity {
                    surf.clone()
                } else {
                    let pln = surf.gp_pln().expect("Plane kind");
                    Arc::new(GeomPlane::new(pln.transformed(a_trsf)))
                }
            }
            SurfaceKind::Cylinder => {
                if is_identity {
                    surf.clone()
                } else {
                    let cyl = surf.gp_cylinder().expect("Cylinder kind");
                    Arc::new(GeomCylinder::new(cyl.transformed(a_trsf)))
                }
            }
            SurfaceKind::Cone => {
                if is_identity {
                    surf.clone()
                } else {
                    let cone = surf.gp_cone().expect("Cone kind");
                    Arc::new(GeomCone::new(cone.transformed(a_trsf)))
                }
            }
            SurfaceKind::Sphere => {
                if is_identity {
                    surf.clone()
                } else {
                    let sph = surf.gp_sphere().expect("Sphere kind");
                    Arc::new(GeomSphere::new(sph.transformed(a_trsf)))
                }
            }
            SurfaceKind::Torus => {
                if is_identity {
                    surf.clone()
                } else {
                    let tor = surf.gp_torus().expect("Torus kind");
                    Arc::new(GeomTorus::new(tor.transformed(a_trsf)))
                }
            }
            SurfaceKind::Other => {
                if is_identity {
                    surf.clone()
                } else {
                    Arc::from(surf.transformed(a_trsf))
                }
            }
        })
    }

    /// `EvalD0` (`cxx:237-244`).
    pub fn eval_d0(&self, u: f64, v: f64) -> GpPnt {
        let Some(s) = &self.surface else {
            return GpPnt::zero();
        };
        let p = s.d0(u, v);
        if self.trsf.form() == TrsfForm::Identity {
            p
        } else {
            p.transformed(&self.trsf)
        }
    }

    /// `EvalD1` (`cxx:248-260`).
    pub fn eval_d1(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec) {
        let Some(s) = &self.surface else {
            return (GpPnt::zero(), GpVec::zero(), GpVec::zero());
        };
        let (mut p, mut d1u, mut d1v) = s.d1(u, v);
        if self.trsf.form() != TrsfForm::Identity {
            p.transform(&self.trsf);
            d1u.transform(&self.trsf);
            d1v.transform(&self.trsf);
        }
        (p, d1u, d1v)
    }

    /// `EvalD2` (`cxx:264-279`): the basis second jet with every vector
    /// transformed by `myTrsf`; identity leaves the basis values untouched.
    pub fn eval_d2(
        &self,
        u: f64,
        v: f64,
    ) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec) {
        let Some(s) = &self.surface else {
            return (
                GpPnt::zero(),
                GpVec::zero(),
                GpVec::zero(),
                GpVec::zero(),
                GpVec::zero(),
                GpVec::zero(),
            );
        };
        let (mut p, mut d1u, mut d1v, mut d2u, mut d2v, mut d2uv) = s.d2(u, v);
        if self.trsf.form() != TrsfForm::Identity {
            p.transform(&self.trsf);
            d1u.transform(&self.trsf);
            d1v.transform(&self.trsf);
            d2u.transform(&self.trsf);
            d2v.transform(&self.trsf);
            d2uv.transform(&self.trsf);
        }
        (p, d1u, d1v, d2u, d2v, d2uv)
    }

    /// `EvalD3` (`cxx:283-303`): `mySurf.EvalD3` with all ten vectors
    /// transformed. `None` is the basis `d3` failure (`Surface::d3` `None`,
    /// i.e. an unported basis `EvalDN`), never a zero jet.
    pub fn eval_d3(&self, u: f64, v: f64) -> Option<crate::surface_d3::SurfD3> {
        let s = self.surface.as_ref()?;
        let mut d3 = s.d3(u, v)?;
        if self.trsf.form() != TrsfForm::Identity {
            d3.point.transform(&self.trsf);
            for vec in [
                &mut d3.d1u,
                &mut d3.d1v,
                &mut d3.d2u,
                &mut d3.d2v,
                &mut d3.d2uv,
                &mut d3.d3u,
                &mut d3.d3v,
                &mut d3.d3_uuv,
                &mut d3.d3_uvv,
            ] {
                vec.transform(&self.trsf);
            }
        }
        Some(d3)
    }

    /// `EvalDN` (`cxx:306-316`): `mySurf.EvalDN(...)` transformed, or the basis
    /// directly when the transformation is the identity. The `Err` arm is the
    /// basis `try_eval_dn` failure (an unported basis `EvalDN`), matching
    /// [`Surface::try_eval_dn`]'s failure channel.
    pub fn eval_dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<GpVec, String> {
        let Some(s) = &self.surface else {
            return Err("GeomAdaptor_TransformedSurface::EvalDN: no surface".into());
        };
        let mut d = s.try_eval_dn(u, v, nu, nv)?;
        if self.trsf.form() != TrsfForm::Identity {
            d.transform(&self.trsf);
        }
        Ok(d)
    }
}
