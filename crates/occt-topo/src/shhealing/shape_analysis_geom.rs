//! `ShapeAnalysis_Geom` (`ShapeAnalysis_Geom.cxx`).

use occt_core::gp::{GpAx1, GpAx3, GpDir, GpGTrsf, GpPln, GpPnt, GpTrsf, GpVec, GpXyz};
use occt_geom::gprop_pequation::{GPropPEquation, PEquationType};

use crate::brep_tool::BRepTool;
use crate::shape::Face;

/// Static helpers of `ShapeAnalysis_Geom`.
pub struct ShapeAnalysisGeom;

impl ShapeAnalysisGeom {
    /// `NearestPlane(thePnts, thePln, theMaxDist)` (`cxx:27-96`).
    ///
    /// `Some((plane, max_dist))` is OCCT's `true`; `None` is `false`.
    pub fn nearest_plane(points: &[GpPnt]) -> Option<(GpPln, f64)> {
        let an_eq = GPropPEquation::new(points, 0.0);
        if an_eq.get_type() == PEquationType::None {
            return None;
        }

        let a_dev1 = an_eq.extent(1).unwrap_or(0.0);
        let a_dev2 = an_eq.extent(2).unwrap_or(0.0);
        let a_dev3 = an_eq.extent(3).unwrap_or(0.0);

        let mut an_axis = if a_dev1 < a_dev2 {
            if a_dev1 < a_dev3 {
                1
            } else {
                3
            }
        } else if a_dev2 < a_dev3 {
            2
        } else {
            3
        };

        let the_pln = match an_axis {
            1 => {
                if (2.0 * a_dev1 > a_dev2) || (2.0 * a_dev1 > a_dev3) {
                    an_axis = 0;
                    None
                } else {
                    let n = an_eq.principal_axis(1)?;
                    let d = GpDir::from_xyz(&n.coord).ok()?;
                    Some(GpPln::new(GpAx3::from_ax1(&GpAx1::new(
                        an_eq.barycentre(),
                        d,
                    ))))
                }
            }
            2 => {
                if (2.0 * a_dev2 > a_dev1) || (2.0 * a_dev2 > a_dev3) {
                    an_axis = 0;
                    None
                } else {
                    let n = an_eq.principal_axis(2)?;
                    let d = GpDir::from_xyz(&n.coord).ok()?;
                    Some(GpPln::new(GpAx3::from_ax1(&GpAx1::new(
                        an_eq.barycentre(),
                        d,
                    ))))
                }
            }
            3 => {
                if (2.0 * a_dev3 > a_dev2) || (2.0 * a_dev3 > a_dev1) {
                    an_axis = 0;
                    None
                } else {
                    let n = an_eq.principal_axis(3)?;
                    let d = GpDir::from_xyz(&n.coord).ok()?;
                    Some(GpPln::new(GpAx3::from_ax1(&GpAx1::new(
                        an_eq.barycentre(),
                        d,
                    ))))
                }
            }
            _ => None,
        };

        let mut the_max_dist = f64::NEG_INFINITY;
        if an_axis != 0 {
            let pln = the_pln.as_ref()?;
            for p in points {
                let a_d = pln.distance_pnt(p);
                if the_max_dist < a_d {
                    the_max_dist = a_d;
                }
            }
            Some((pln.clone(), the_max_dist))
        } else {
            None
        }
    }

    /// `PositionTrsf(coefs, trsf, unit, prec)` (`cxx:100-178`).
    ///
    /// `coefs` is a 3x4 row-major matrix (`coefs[row * 4 + col]`, 0-based), or
    /// `None` for a null handle (`cxx:109-112` -> identity / true).
    pub fn position_trsf(coefs: Option<&[f64]>, unit: f64, prec: f64) -> Option<GpTrsf> {
        let mut trsf = GpTrsf::identity();
        let Some(coefs) = coefs else {
            return Some(trsf);
        };
        if coefs.len() < 12 {
            return None;
        }

        let mut gtrsf = GpGTrsf::identity();
        for i in 1..=3 {
            for j in 1..=4 {
                gtrsf.set_value(i, j, coefs[(i - 1) * 4 + (j - 1)]);
            }
        }

        let mut v1 = GpXyz::new(gtrsf.value(1, 1), gtrsf.value(2, 1), gtrsf.value(3, 1));
        let mut v2 = GpXyz::new(gtrsf.value(1, 2), gtrsf.value(2, 2), gtrsf.value(3, 2));
        let mut v3 = GpXyz::new(gtrsf.value(1, 3), gtrsf.value(2, 3), gtrsf.value(3, 3));
        let m1 = v1.modulus();
        let m2 = v2.modulus();
        let m3 = v3.modulus();
        if m1 < prec || m2 < prec || m3 < prec {
            return None;
        }
        let mm = (m1 + m2 + m3) / 3.0;
        let pmm = prec * mm;
        if (m1 - mm).abs() > pmm || (m2 - mm).abs() > pmm || (m3 - mm).abs() > pmm {
            return None;
        }
        v1 = v1.divided(m1);
        v2 = v2.divided(m2);
        v3 = v3.divided(m3);
        if v1.dot(&v2).abs() > prec || v2.dot(&v3).abs() > prec || v3.dot(&v1).abs() > prec {
            return None;
        }

        if !(v1.x() == 1.0
            && v1.y() == 0.0
            && v1.z() == 0.0
            && v2.x() == 0.0
            && v2.y() == 1.0
            && v2.z() == 0.0
            && v3.x() == 0.0
            && v3.y() == 0.0
            && v3.z() == 1.0)
        {
            let d1 = GpDir::from_xyz(&v1).ok()?;
            let d2 = GpDir::from_xyz(&v2).ok()?;
            let mut d3 = GpDir::from_xyz(&v3).ok()?;
            // `gp_Ax3(P, D3, D1)` then YReverse when D3 x D1 dots D2 is negative.
            let mut axes = GpAx3::new(GpPnt::new(0.0, 0.0, 0.0), d3, &d1).ok()?;
            d3 = d3.crossed(&d1).ok()?;
            if d3.dot(&d2) < 0.0 {
                axes.y_reverse();
            }
            trsf.set_transformation(&axes);
        }

        if (mm - 1.0).abs() > prec {
            let _ = trsf.set_scale(&GpPnt::new(0.0, 0.0, 0.0), mm);
        }
        let tp_xyz = gtrsf.translation_part();
        let mut tp = GpVec::new(tp_xyz.x(), tp_xyz.y(), tp_xyz.z());
        if unit != 1.0 {
            tp = GpVec::new(tp.x() * unit, tp.y() * unit, tp.z() * unit);
        }
        if tp.x() != 0.0 || tp.y() != 0.0 || tp.z() != 0.0 {
            trsf.set_translation_part(&tp);
        }
        Some(trsf)
    }
}

/// Sample face poles for strip / pin diagnostics that need a planar fit.
#[allow(dead_code)]
pub fn face_sample_points(face: &Face, n: usize) -> Vec<GpPnt> {
    let Some(surf) = BRepTool::face_surface(face) else {
        return Vec::new();
    };
    let (u1, u2) = surf.u_range();
    let (v1, v2) = surf.v_range();
    let mut out = Vec::with_capacity(n * n);
    if n < 2 {
        return out;
    }
    for i in 0..n {
        let u = u1 + (u2 - u1) * i as f64 / (n - 1) as f64;
        for j in 0..n {
            let v = v1 + (v2 - v1) * j as f64 / (n - 1) as f64;
            out.push(surf.d0(u, v));
        }
    }
    out
}
