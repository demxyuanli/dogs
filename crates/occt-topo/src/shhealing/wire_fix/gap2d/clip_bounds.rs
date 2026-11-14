//! Surface-bound clipping for `FixGap2d` intersection parameters.

use occt_core::gp::{GpAx2d, GpDir2d, GpPnt2d};
use occt_core::intres2d::IntRes2dDomain;
use occt_core::precision::{PCONFUSION, Precision};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use occt_geom2d::line::Geom2dLine;

use crate::brep_tool::BRepTool;
use crate::shape::Face;

use super::super::gaps::adjust_on_periodic2d;
#[allow(clippy::too_many_arguments)]
pub(super) fn clip_to_surface_bounds(
    face: &Face,
    inter: &mut Geom2dIntGInter,
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    ipar1: &mut f64,
    ipar2: &mut f64,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast2: f64,
    preci: f64,
    tolint: f64,
) {
    let Some(surf) = BRepTool::face_surface(face) else {
        return;
    };
    let (mut umin, mut umax) = surf.u_range();
    let (mut vmin, mut vmax) = surf.v_range();
    if Precision::is_infinite(umin)
        || Precision::is_infinite(umax)
        || Precision::is_infinite(vmin)
        || Precision::is_infinite(vmax)
    {
        let (fumin, fumax, fvmin, fvmax) = BRepTool::uv_bounds(face);
        if Precision::is_infinite(umin) {
            umin = fumin - preci;
        }
        if Precision::is_infinite(umax) {
            umax = fumax + preci;
        }
        if Precision::is_infinite(vmin) {
            vmin = fvmin - preci;
        }
        if Precision::is_infinite(vmax) {
            vmax = fvmax + preci;
        }
    }

    for j in 1..=2 {
        if j == 1 && *ipar1 >= first1 && *ipar1 <= last1 {
            continue;
        }
        if j == 2 && *ipar2 >= first2 && *ipar2 <= last2 {
            continue;
        }
        let mut ipnt = if j == 1 {
            pc1.d0(*ipar1)
        } else {
            pc2.d0(*ipar2)
        };
        for k in 1..=2 {
            let u = ipnt.x();
            let v = ipnt.y();
            let mut out = true;
            let (p1, p2) = if k == 1 {
                if u < umin {
                    (GpPnt2d::new(umin, vmin), GpPnt2d::new(umin, vmax))
                } else if u > umax {
                    (GpPnt2d::new(umax, vmin), GpPnt2d::new(umax, vmax))
                } else {
                    out = false;
                    (GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.0, 0.0))
                }
            } else if v < vmin {
                (GpPnt2d::new(umin, vmin), GpPnt2d::new(umax, vmin))
            } else if v > vmax {
                (GpPnt2d::new(umin, vmax), GpPnt2d::new(umax, vmax))
            } else {
                out = false;
                (GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.0, 0.0))
            };
            if !out {
                continue;
            }
            let Ok(dir) = GpDir2d::new(p2.x() - p1.x(), p2.y() - p1.y()) else {
                continue;
            };
            let lin = Geom2dLine::new(GpAx2d::new(p1, dir));
            let dlin = IntRes2dDomain::bounded(&p1, 0.0, tolint, &p2, p1.distance(&p2), tolint);
            let (pc, fpar, lpar) = if j == 1 {
                if cfirst1 < *ipar1 {
                    (pc1, cfirst1, *ipar1)
                } else {
                    (pc1, *ipar1, cfirst1)
                }
            } else if clast2 < *ipar2 {
                (pc2, clast2, *ipar2)
            } else {
                (pc2, *ipar2, clast2)
            };
            let domc = IntRes2dDomain::bounded(
                &pc.d0(fpar),
                fpar,
                tolint,
                &pc.d0(lpar),
                lpar,
                tolint,
            );
            inter.perform(&lin, &dlin, pc, &domc, tolint, tolint);
            if inter.is_done() && (inter.nb_points() > 0 || inter.nb_segments() > 0) {
                let mut index = 1usize;
                let mut flag = 0i32;
                let mut mindist = -1.0_f64;
                for i in 1..=inter.nb_points() {
                    let uu = adjust_on_periodic2d(
                        pc,
                        if j == 1 { reversed1 } else { !reversed2 },
                        fpar,
                        lpar,
                        inter.point(i).param_on_second(),
                    );
                    let dist = if j == 1 {
                        (cfirst1 - uu).abs()
                    } else {
                        (clast2 - uu).abs()
                    };
                    if mindist < 0.0 || mindist > dist {
                        index = i;
                        mindist = dist;
                        flag = 0;
                    }
                }
                for i in 1..=inter.nb_segments() {
                    let is = inter.segment(i);
                    for jj in 1..=2 {
                        let has = if jj == 1 {
                            is.has_first_point()
                        } else {
                            is.has_last_point()
                        };
                        if !has {
                            continue;
                        }
                        let ip = if jj == 1 {
                            *is.first_point()
                        } else {
                            *is.last_point()
                        };
                        let uu = adjust_on_periodic2d(
                            pc,
                            if j == 1 { reversed1 } else { !reversed2 },
                            fpar,
                            lpar,
                            ip.param_on_second(),
                        );
                        let dist = if j == 1 {
                            (cfirst1 - uu).abs()
                        } else {
                            (clast2 - uu).abs()
                        };
                        if mindist < 0.0 || mindist > dist {
                            flag = jj;
                            index = i;
                            mindist = dist;
                        }

                    }
                }
                let ip = if flag == 0 {
                    inter.point(index)
                } else {
                    let is = inter.segment(index);
                    if flag == 1 {
                        *is.first_point()
                    } else {
                        *is.last_point()
                    }
                };
                let uu = adjust_on_periodic2d(
                    pc,
                    if j == 1 { reversed1 } else { !reversed2 },
                    fpar,
                    lpar,
                    ip.param_on_second(),
                );
                if j == 1 && (cfirst1 - uu).abs() > PCONFUSION {
                    *ipar1 = uu;
                    ipnt = *ip.value();
                }
                if j == 2 && (clast2 - uu).abs() > PCONFUSION {
                    *ipar2 = uu;
                    ipnt = *ip.value();
                }
            }
        }
        if j == 1 {
            if reversed1 {
                if *ipar1 > first1 {
                    *ipar1 = first1;
                }
            } else if *ipar1 < last1 {
                *ipar1 = last1;
            }
        } else if reversed2 {
            if *ipar2 < last2 {
                *ipar2 = last2;
            }
        } else if *ipar2 > first2 {
            *ipar2 = first2;
        }
    }
}
