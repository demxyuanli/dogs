//! `Intf_Tool::HyprBox` (`Intf_Tool.cxx:967-1119`) and
//! `Intf_Tool::Inters3d(gp_Hypr, Bnd_Box)` (`Intf_Tool.cxx:1123-1302`).

use occt_foundation::precision::Precision;
use occt_gp::bnd::BndBox;
use occt_gp::elib::clib::{hyperbola_d1, hyperbola_value};
use occt_gp::gp::{GpHypr, GpPln, GpXyz};
use occt_gp::intana::IntAnaIntConicQuad;

use super::structure::IntfTool;

/// `IsEqual` on reals (`Standard_Real.hxx`): `|a-b| <= RealEpsilon()`.
fn is_equal_real(a: f64, b: f64) -> bool {
    (a - b).abs() <= f64::EPSILON
}

impl IntfTool {
    /// `Intf_Tool::HyprBox` (`Intf_Tool.cxx:967-1119`).
    pub fn hypr_box(&mut self, the_hypr: &GpHypr, domain: &BndBox, box_hypr: &mut BndBox) {
        self.nb_seg = 0;
        box_hypr.set_void();

        if domain.is_whole() {
            box_hypr.set_whole();
            self.nb_seg = 1;
            // beginOnCurve[0]=-Precision::Infinite();
            // endOnCurve[0]=Precision::Infinite();
            self.begin_on_curve[0] = -100.0;
            self.end_on_curve[0] = 100.0;
            return;
        } else if domain.is_void() {
            return;
        }

        let nb_pi = self.inters3d_hypr(the_hypr, domain);
        if nb_pi > 0 {
            let Some((mut xmin, mut xmax, mut ymin, mut ymax, mut zmin, mut zmax)) = domain.get()
            else {
                return;
            };

            for npi in 0..nb_pi as usize {
                xmin = xmin.min(self.xint[npi]);
                xmax = xmax.max(self.xint[npi]);
                ymin = ymin.min(self.yint[npi]);
                ymax = ymax.max(self.yint[npi]);
                zmin = zmin.min(self.zint[npi]);
                zmax = zmax.max(self.zint[npi]);
            }
            box_hypr.update(xmin, ymin, zmin, xmax, ymax, zmax);

            let mut sinan = 0.0f64;
            let mut out = true;

            for npi in 0..nb_pi as usize {
                let (_, tan) = hyperbola_d1(the_hypr, self.parint[npi]);
                match self.bord[npi] {
                    1 => sinan = GpXyz::new(1.0, 0.0, 0.0).dot(tan.xyz()),
                    2 => sinan = GpXyz::new(0.0, 1.0, 0.0).dot(tan.xyz()),
                    3 => sinan = GpXyz::new(0.0, 0.0, 1.0).dot(tan.xyz()),
                    4 => sinan = GpXyz::new(-1.0, 0.0, 0.0).dot(tan.xyz()),
                    5 => sinan = GpXyz::new(0.0, -1.0, 0.0).dot(tan.xyz()),
                    6 => sinan = GpXyz::new(0.0, 0.0, -1.0).dot(tan.xyz()),
                    _ => {}
                }
                if sinan.abs() > Precision::ANGULAR {
                    if sinan > 0.0 {
                        out = false;
                        self.begin_on_curve[self.nb_seg] = self.parint[npi];
                        //// modified by jgv, 10.11.2009 /////
                        self.end_on_curve[self.nb_seg] = 10.0;
                        //////////////////////////////////////
                        self.nb_seg += 1;
                    } else {
                        if out {
                            // modified by NIZNHY-PKV Fri Jul 11 13:59:10 2008f
                            self.begin_on_curve[self.nb_seg] = -10.0;
                            // beginOnCurve[nbSeg]=-Precision::Infinite();
                            // modified by NIZNHY-PKV Fri Jul 11 13:59:13 2008t
                            self.nb_seg += 1;
                        }
                        self.end_on_curve[self.nb_seg - 1] = self.parint[npi];
                        out = true;

                        // modified by NIZNHY-PKV Fri Jul 11 13:54:54 2008f
                        let mut ipmin = -10.0;
                        if self.begin_on_curve[self.nb_seg - 1] > ipmin {
                            ipmin = self.begin_on_curve[self.nb_seg - 1];
                        }
                        let mut ipmax = 10.0;
                        if self.end_on_curve[self.nb_seg - 1] < ipmax {
                            ipmax = self.end_on_curve[self.nb_seg - 1];
                        }
                        ipmin = ipmin * 10.0 + 1.0;
                        ipmax = ipmax * 10.0 - 1.0;

                        let mut ip = ipmin;
                        while ip <= ipmax {
                            box_hypr.add_point(&hyperbola_value(the_hypr, ip / 10.0));
                            // `pas = 10.; if (fabs(ip) <= 10.) pas = 1.;` (`cxx:1081-1085`).
                            let pas = if ip.abs() <= 10.0 { 1.0 } else { 10.0 };
                            ip += pas;
                        }
                        // modified by NIZNHY-PKV Fri Jul 11 13:55:04 2008t
                    }
                }
            }
        } else if !domain.is_out(&hyperbola_value(the_hypr, 0.0)) {
            *box_hypr = *domain;
            // beginOnCurve[0]=-Precision::Infinite();
            // endOnCurve[0]=Precision::Infinite();
            self.begin_on_curve[0] = -100.0;
            self.end_on_curve[0] = 100.0;
            self.nb_seg = 1;
        }
    }

    /// `Intf_Tool::Inters3d(gp_Hypr, Bnd_Box)` (`Intf_Tool.cxx:1123-1302`).
    fn inters3d_hypr(&mut self, the_curv: &GpHypr, domain: &BndBox) -> i32 {
        let mut nbpi: i32 = 0;

        let Some((xmin, xmax, ymin, ymax, zmin, zmax)) = domain.get() else {
            return 0;
        };

        if !domain.is_open_xmin() {
            let Ok(pln) = GpPln::from_coefficients(1.0, 0.0, 0.0, -xmin) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let y = inters1.point(npi).y();
                    let z = inters1.point(npi).z();
                    self.yint[nbpi as usize] = y;
                    self.zint[nbpi as usize] = z;
                    if ymin <= y && y < ymax && zmin <= z && z < zmax {
                        self.xint[nbpi as usize] = xmin;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 1;
                        nbpi += 1;
                    }
                }
            }
        }

        if !domain.is_open_ymin() {
            let Ok(pln) = GpPln::from_coefficients(0.0, 1.0, 0.0, -ymin) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let x = inters1.point(npi).x();
                    let z = inters1.point(npi).z();
                    self.xint[nbpi as usize] = x;
                    self.zint[nbpi as usize] = z;
                    if xmin < x && x <= xmax && zmin <= z && z < zmax {
                        self.yint[nbpi as usize] = ymin;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 2;
                        nbpi += 1;
                    }
                }
            }
        }

        if !domain.is_open_zmin() {
            let Ok(pln) = GpPln::from_coefficients(0.0, 0.0, 1.0, -zmin) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let x = inters1.point(npi).x();
                    let y = inters1.point(npi).y();
                    self.xint[nbpi as usize] = x;
                    self.yint[nbpi as usize] = y;
                    if xmin < x && x <= xmax && ymin < y && y <= ymax {
                        self.zint[nbpi as usize] = zmin;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 3;
                        nbpi += 1;
                    }
                }
            }
        }

        if !domain.is_open_xmax() {
            let Ok(pln) = GpPln::from_coefficients(-1.0, 0.0, 0.0, xmax) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let y = inters1.point(npi).y();
                    let z = inters1.point(npi).z();
                    self.yint[nbpi as usize] = y;
                    self.zint[nbpi as usize] = z;
                    if ymin < y && y <= ymax && zmin < z && z <= zmax {
                        self.xint[nbpi as usize] = xmax;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 4;
                        nbpi += 1;
                    }
                }
            }
        }

        if !domain.is_open_ymax() {
            let Ok(pln) = GpPln::from_coefficients(0.0, -1.0, 0.0, ymax) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let x = inters1.point(npi).x();
                    let z = inters1.point(npi).z();
                    self.xint[nbpi as usize] = x;
                    self.zint[nbpi as usize] = z;
                    if xmin <= x && x < xmax && zmin < z && z <= zmax {
                        self.yint[nbpi as usize] = ymax;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 5;
                        nbpi += 1;
                    }
                }
            }
        }

        if !domain.is_open_zmax() {
            let Ok(pln) = GpPln::from_coefficients(0.0, 0.0, -1.0, zmax) else {
                return nbpi;
            };
            let inters1 = IntAnaIntConicQuad::hyperbola_plane(the_curv, &pln, Precision::ANGULAR);
            if inters1.is_done() && !inters1.is_in_quadric() {
                for npi in 1..=inters1.nb_points() {
                    let x = inters1.point(npi).x();
                    let y = inters1.point(npi).y();
                    self.xint[nbpi as usize] = x;
                    self.yint[nbpi as usize] = y;
                    if xmin <= x && x < xmax && ymin <= y && y < ymax {
                        self.zint[nbpi as usize] = zmax;
                        self.parint[nbpi as usize] = inters1.param_on_conic(npi);
                        self.bord[nbpi as usize] = 6;
                        nbpi += 1;
                    }
                }
            }
        }

        let mut a_nb_diff_points = nbpi;

        // Sort parint and drop matched values (`Intf_Tool.cxx:1273-1299`).
        for i in (1..nbpi as usize).rev() {
            for j in 0..i {
                if self.parint[i] <= self.parint[j] {
                    self.parint.swap(i, j);
                    self.zint.swap(i, j);
                    self.yint.swap(i, j);
                    self.xint.swap(i, j);
                    self.bord.swap(i, j);
                }

                if (i as i32) < nbpi - 1 && is_equal_real(self.parint[i], self.parint[i + 1]) {
                    a_nb_diff_points -= 1;
                    for k in i..(a_nb_diff_points as usize) {
                        self.parint[k] = self.parint[k + 1];
                        self.zint[k] = self.zint[k + 1];
                        self.yint[k] = self.yint[k + 1];
                        self.xint[k] = self.xint[k + 1];
                        self.bord[k] = self.bord[k + 1];
                    }
                }
            }
        }

        a_nb_diff_points
    }
}
