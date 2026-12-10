impl FaceFace {
    /// Circle / Ellipse `MakeCurve` (`IntTools_FaceFace.cxx:907-1168`).
    ///
    /// Differs from `GeomInt_IntSS::MakeCurve` by splitting parts that cross
    /// parameter 0 and by feeding `BuildPCurves` the surface UV box (via
    /// [`build_pcurves`]/ on the bounded face surfaces). Pcurves are stored
    /// without an extra `Geom2d_TrimmedCurve` wrap.
    pub(crate) fn make_curve_circle_ellipse(
        &mut self,
        line: &GeomIntLine,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Vec<FaceFaceCurve> {
        let typl = line.arc_type();
        if typl != IntPatchIType::Circle && typl != IntPatchIType::Ellipse {
            return Vec::new();
        }
        let Some(gline) = line.as_gline() else {
            return Vec::new();
        };
        let newc: Arc<dyn Curve> = match (typl, &gline.kind) {
            (IntPatchIType::Circle, GLineKind::Circ(c)) => Arc::new(GeomCircle::new(c.clone())),
            (IntPatchIType::Ellipse, GLineKind::Elips(e)) => Arc::new(GeomEllipse::new(e.clone())),
            _ => return Vec::new(),
        };

        // Same domains as Perform (`cxx:475-476` / `:545`):
        // `IntTools_TopolTool(myHS*)` UV-box + ComputeSamplePoints.
        let d1 = TopolTool::from_int_tools_surface(sa);
        let d2 = TopolTool::from_int_tools_surface(sb);
        let mut ctor = LineConstructor::new();
        ctor.load(
            d1.clone(),
            d2.clone(),
            Arc::from(sa.clone_dyn()),
            Arc::from(sb.clone_dyn()),
        );
        ctor.perform(line);
        if !ctor.is_done() || ctor.nb_parts() <= 0 {
            return Vec::new();
        }

        const PERIOD: f64 = std::f64::consts::PI + std::f64::consts::PI;
        // `cxx:719`: `Tolpc = myTolApprox` (the member, not `TolArc`), and
        // `Tolpc` is the in/out `theTol` of `BuildPCurves`.
        let mut tolpc = self.tol_approx;
        let my_tol = tol;

        // `cxx:926-1010`: parts that straddle 0 are split into [f, Period] + [0, l].
        let mut seq_f: Vec<f64> = Vec::new();
        let mut seq_l: Vec<f64> = Vec::new();
        for i in 1..=ctor.nb_parts() {
            let Some((mut fprm, mut lprm)) = ctor.part(i) else {
                continue;
            };
            if fprm < 0.0 && lprm > 0.0 {
                while fprm < 0.0 || fprm > PERIOD {
                    fprm += PERIOD;
                }
                while lprm < 0.0 || lprm > PERIOD {
                    lprm += PERIOD;
                }
                if (PERIOD - fprm) > tolpc {
                    seq_f.push(fprm);
                    seq_l.push(PERIOD);
                } else {
                    let p1 = newc.d0(fprm);
                    let p2 = newc.d0(PERIOD);
                    if p1.distance(&p2) > my_tol {
                        // `cxx:953-967`: `ParameterOutOfBoundary(fprm, ..., lprm, false, ...)`.
                        let mut ctx = self.context.take().unwrap_or_else(IntToolsContext::new);
                        let anew = parameter_out_of_boundary(
                            fprm,
                            newc.as_ref(),
                            fa,
                            fb,
                            lprm,
                            false,
                            my_tol,
                            &mut ctx,
                        );
                        self.context = Some(ctx);
                        if let Some(a) = anew {
                            fprm = a;
                        }
                        seq_f.push(fprm);
                        seq_l.push(PERIOD);
                    }
                }
                if (lprm - 0.0) > tolpc {
                    seq_f.push(0.0);
                    seq_l.push(lprm);
                } else {
                    let p1 = newc.d0(0.0);
                    let p2 = newc.d0(lprm);
                    if p1.distance(&p2) > my_tol {
                        // `cxx:985-997`: `theOtherParameter` is the *updated*
                        // `fprm` of the branch above.
                        let mut ctx = self.context.take().unwrap_or_else(IntToolsContext::new);
                        let anew = parameter_out_of_boundary(
                            lprm,
                            newc.as_ref(),
                            fa,
                            fb,
                            fprm,
                            true,
                            my_tol,
                            &mut ctx,
                        );
                        self.context = Some(ctx);
                        if let Some(a) = anew {
                            lprm = a;
                        }
                        seq_f.push(0.0);
                        seq_l.push(lprm);
                    }
                }
            } else {
                seq_f.push(fprm);
                seq_l.push(lprm);
            }
        }

        let nb_parts = seq_f.len();
        let real_eps = f64::EPSILON;
        let mut out = Vec::new();

        for i in 0..nb_parts {
            let mut fprm = seq_f[i];
            let mut lprm = seq_l[i];
            if fprm.abs() > real_eps || (lprm - PERIOD).abs() > real_eps {
                let tc3d = GeomTrimmedCurveBasis::new(newc.clone(), fprm, lprm);
                fprm = tc3d.first_parameter();
                lprm = tc3d.last_parameter();
                // `cxx:1033-1058`: both `BuildPCurves` calls share the *same*
                // `Tolpc` in/out parameter, so the second starts from the value
                // the first left.
                // Bounded face surfaces carry the IntTools HS UV box in
                // `u_range` / `v_range` (`BuildPCurves` with FirstU..LastV).
                let c1 = if self.approx1 {
                    build_pcurves(fprm, lprm, &mut tolpc, sa, newc.as_ref())
                } else {
                    None
                };
                let c2 = if self.approx2 {
                    build_pcurves(fprm, lprm, &mut tolpc, sb, newc.as_ref())
                } else {
                    None
                };
                out.push(FaceFaceCurve {
                    kind: if typl == IntPatchIType::Circle {
                        CurveKind::Circle
                    } else {
                        CurveKind::Ellipse
                    },
                    curve: Arc::new(tc3d),
                    range: IntRange::new_unchecked(fprm, lprm),
                    face1_idx: 0,
                    face2_idx: 1,
                    pcurve1: c1,
                    pcurve2: c2,
                    tolerance: 0.0,
                    tangential_tolerance: 0.0,
                });
                continue;
            }
            // Full-period part.
            if nb_parts == 1 && fprm.abs() <= real_eps && (lprm - PERIOD).abs() <= real_eps {
                let tc3d = GeomTrimmedCurveBasis::new(newc.clone(), fprm, lprm);
                fprm = tc3d.first_parameter();
                lprm = tc3d.last_parameter();
                // `cxx:1065-1090`: same shared `Tolpc` in/out parameter.
                let c1 = if self.approx1 {
                    build_pcurves(fprm, lprm, &mut tolpc, sa, newc.as_ref())
                } else {
                    None
                };
                let c2 = if self.approx2 {
                    build_pcurves(fprm, lprm, &mut tolpc, sb, newc.as_ref())
                } else {
                    None
                };
                out.push(FaceFaceCurve {
                    kind: if typl == IntPatchIType::Circle {
                        CurveKind::Circle
                    } else {
                        CurveKind::Ellipse
                    },
                    curve: Arc::new(tc3d),
                    range: IntRange::new_unchecked(fprm, lprm),
                    face1_idx: 0,
                    face2_idx: 1,
                    pcurve1: c1,
                    pcurve2: c2,
                    tolerance: 0.0,
                    tangential_tolerance: 0.0,
                });
                break;
            }
            // `Parameters` (`cxx:1113`) throws on a non-quadric, so this
            // full-period part is not kept.
            if !face_face_quadric(sa) || !face_face_quadric(sb) {
                continue;
            }
            // Sample whether to keep the untrimmed full circle.
            let step = PERIOD / 17.0;
            for j in 0..=17 {
                let ptref = newc.d0(j as f64 * step);
                let Some((u1, v1)) = surface_parameters(sa, &ptref) else {
                    continue;
                };
                let Some((u2, v2)) = surface_parameters(sb, &ptref) else {
                    continue;
                };
                if d1.classify(GpPnt2d::new(u1, v1), CONFUSION) == FaceState::Out {
                    continue;
                }
                if d2.classify(GpPnt2d::new(u2, v2), CONFUSION) == FaceState::Out {
                    continue;
                }
                // `cxx:1126-1156`: same shared `Tolpc` in/out parameter.
                let c1 = if self.approx1 {
                    build_pcurves(fprm, lprm, &mut tolpc, sa, newc.as_ref())
                } else {
                    None
                };
                let c2 = if self.approx2 {
                    build_pcurves(fprm, lprm, &mut tolpc, sb, newc.as_ref())
                } else {
                    None
                };
                out.push(FaceFaceCurve {
                    kind: if typl == IntPatchIType::Circle {
                        CurveKind::Circle
                    } else {
                        CurveKind::Ellipse
                    },
                    curve: newc.clone(),
                    range: IntRange::new_unchecked(fprm, lprm),
                    face1_idx: 0,
                    face2_idx: 1,
                    pcurve1: c1,
                    pcurve2: c2,
                    tolerance: 0.0,
                    tangential_tolerance: 0.0,
                });
                break;
            }
        }
        out
    }

    /// Restriction-line `MakeCurve` (`IntTools_FaceFace.cxx:748-750`,
    /// `:1742-1830`): skip `GeomInt_LineConstructor`, `TreatRLine`, then
    /// `TrimILineOnSurfBoundaries` + box enlarge.
    pub(crate) fn make_curve_restriction(
        &self,
        rl: &RLine,
        sa: &dyn Surface,
        sb: &dyn Surface,
        the_toler: f64,
    ) -> Vec<FaceFaceCurve> {
        let sa_arc: Arc<dyn Surface> = Arc::from(sa.clone_dyn());
        let sb_arc: Arc<dyn Surface> = Arc::from(sb.clone_dyn());
        // `cxx:1752-1755`: `aTolReached` is filled by `TreatRLine` but never
        // read -- the curve keeps the `IntTools_Curve` default tolerance (0),
        // and `ComputeTolReached3d` is what sets it later.
        let (c3d, c2d1, c2d2, _tol_reached) = treat_rline(rl, &sa_arc, &sb_arc);
        let Some(c3d) = c3d else {
            return Vec::new();
        };
        let mut box1 = BndBox2d::new();
        let mut box2 = BndBox2d::new();
        let (u1f, u1l) = sa.u_range();
        let (v1f, v1l) = sa.v_range();
        let (u2f, u2l) = sb.u_range();
        let (v2f, v2l) = sb.v_range();
        box1.update_point(u1f, v1f);
        box1.update_point(u1l, v1l);
        box2.update_point(u2f, v2f);
        box2.update_point(u2l, v2l);
        let mut an_array = vec![c3d.first_parameter(), c3d.last_parameter()];
        trim_iline_on_surf_boundaries(
            c2d1.as_deref(),
            c2d2.as_deref(),
            &box1,
            &box2,
            &mut an_array,
        );
        box1.enlarge(the_toler);
        box2.enlarge(the_toler);
        let mut out = Vec::new();
        let n = an_array.len().saturating_sub(1);
        for an_ind in 0..n {
            let par_f = an_array[an_ind];
            let par_l = an_array[an_ind + 1];
            if par_l - par_f <= PCONFUSION {
                // `IntTools_FaceFace.cxx:1793-1797`: `aParL` aliases the next
                // array entry, so a short span pulls that entry back to `aParF`
                // unless it is the last span.
                if an_ind < n - 1 {
                    an_array[an_ind + 1] = par_f;
                }
                continue;
            }
            let par = 0.5 * (par_f + par_l);
            let mut curv2d1 = None;
            let mut curv2d2 = None;
            if let Some(c) = &c2d1 {
                let pt = c.d0(par);
                if box1.is_out(&pt) {
                    continue;
                }
                if self.approx1 {
                    curv2d1 = Some(Arc::new(Geom2dTrimmedCurve::new(c.clone(), par_f, par_l))
                        as Arc<dyn Curve2d>);
                }
            }
            if let Some(c) = &c2d2 {
                let pt = c.d0(par);
                if box2.is_out(&pt) {
                    continue;
                }
                if self.approx2 {
                    curv2d2 = Some(Arc::new(Geom2dTrimmedCurve::new(c.clone(), par_f, par_l))
                        as Arc<dyn Curve2d>);
                }
            }
            let curv3d: Arc<dyn Curve> =
                Arc::new(GeomTrimmedCurveBasis::new(c3d.clone(), par_f, par_l));
            out.push(FaceFaceCurve {
                kind: match crate::geom_abs_curve_type::curve_kind(curv3d.as_ref()) {
                    crate::geom_abs_curve_type::GeomAbsCurveType::Line => CurveKind::Line,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Circle => CurveKind::Circle,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Ellipse => CurveKind::Ellipse,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Parabola => CurveKind::Parabola,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Hyperbola => CurveKind::Hyperbola,
                    crate::geom_abs_curve_type::GeomAbsCurveType::BezierCurve
                    | crate::geom_abs_curve_type::GeomAbsCurveType::BSplineCurve => {
                        CurveKind::BSpline
                    }
                    crate::geom_abs_curve_type::GeomAbsCurveType::OffsetCurve
                    | crate::geom_abs_curve_type::GeomAbsCurveType::OtherCurve => CurveKind::Other,
                },
                curve: curv3d,
                range: IntRange {
                    first: par_f,
                    last: par_l,
                },
                face1_idx: 0,
                face2_idx: 1,
                pcurve1: curv2d1,
                pcurve2: curv2d2,
                // `cxx:1838`: `IntTools_Curve aIC(aCurv3d, aCurv2d1, aCurv2d2)`.
                tolerance: 0.0,
                tangential_tolerance: 0.0,
            });
        }
        out
    }
}
