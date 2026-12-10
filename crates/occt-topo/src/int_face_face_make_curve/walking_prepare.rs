impl FaceFace {
    /// Walking-line `MakeCurve` (`IntTools_FaceFace.cxx` Walking case).
    ///
    /// LineConstructor splits the WLine into in-domain parts, then
    /// `DecompositionOfWLine` cuts periodic-boundary crossings. Each piece is
    /// approximated with `GeomInt_WLApprox`; if that is not done, OCCT's
    /// `MakeBSpline` fallback is used.
    ///
    /// `tol_approx` is `myTolApprox`, the member (`cxx:225`): a
    /// re-approximation that lowers it (`cxx:1727`) persists for the walking
    /// lines that follow, so the caller threads it through `Index` order.
    /// `reApprox` / `rejectSurface` are `MakeCurve` locals (`cxx:700-713`) and
    /// restart at `false` for every line.
    pub(crate) fn make_curve_walking(
        &self,
        wl: &WLine,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        same_surface: bool,
        tol_approx: &mut f64,
    ) -> Vec<FaceFaceCurve> {
        let mut reject_surface = false;
        let mut re_approx = false;
        loop {
            match self.make_curve_walking_attempt(
                wl,
                sa,
                sb,
                fa,
                fb,
                same_surface,
                re_approx,
                tol_approx,
                &mut reject_surface,
            ) {
                WalkingMakeCurveResult::Done(c) => return c,
                WalkingMakeCurveResult::NeedReapprox => {
                    // The attempt already lowered `myTolApprox` (`cxx:1727`);
                    // `goto reapprox` keeps `reApprox` / `rejectSurface`.
                    re_approx = true;
                }
            }
        }
    }

    fn make_curve_walking_attempt(
        &self,
        wl: &WLine,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        same_surface: bool,
        re_approx: bool,
        my_tol_approx: &mut f64,
        reject_surface: &mut bool,
    ) -> WalkingMakeCurveResult {
        if wl.nb_pnts() < 2 {
            return WalkingMakeCurveResult::Done(Vec::new());
        }
        let mut tol_approx_val = *my_tol_approx;

        let sa_arc: Arc<dyn Surface> = Arc::from(sa.clone_dyn());
        let sb_arc: Arc<dyn Surface> = Arc::from(sb.clone_dyn());
        let mut lc = LineConstructor::new();
        // `myLConstruct.Load(dom1, dom2, myHS1, myHS2)` (`cxx:478`): domains are
        // `IntTools_TopolTool(myHS*)` (UV box + ComputeSamplePoints).
        lc.load(
            TopolTool::from_int_tools_surface(sa_arc.as_ref()),
            TopolTool::from_int_tools_surface(sb_arc.as_ref()),
            sa_arc,
            sb_arc,
        );
        lc.perform(&GeomIntLine::Walking(wl.clone()));
        if !lc.is_done() || lc.nb_parts() <= 0 {
            return WalkingMakeCurveResult::Done(Vec::new());
        }
        let line_parts = line_constructor_parts(&lc);
        let b_avoid = false;

        if !self.approx {
            let mut out = Vec::new();
            for &(ifprm, ilprm) in &line_parts {
                if let Some(c) = wline_to_curve(self, wl, ifprm, ilprm, fa, fb) {
                    out.push(c);
                }
            }
            return WalkingMakeCurveResult::Done(out);
        }

        let typs1 = classify_surface(sa);
        let typs2 = classify_surface(sb);
        let mut an_approx1 = self.approx1;
        let mut an_approx2 = self.approx2;
        let mut an_with_pc = true;
        if typs1 == SurfaceKind::Cylinder && typs2 == SurfaceKind::Sphere {
            if let (Some(cyl), Some(sph)) = (gp_cylinder_from_surface(sa), gp_sphere_from_surface(sb)) {
                an_with_pc = approx_with_pcurves(&cyl, &sph);
            }
        } else if typs1 == SurfaceKind::Sphere && typs2 == SurfaceKind::Cylinder {
            if let (Some(sph), Some(cyl)) = (gp_sphere_from_surface(sa), gp_cylinder_from_surface(sb)) {
                an_with_pc = approx_with_pcurves(&cyl, &sph);
            }
        }
        if !an_with_pc {
            // `cxx:1256-1258`: `myTolApprox = aTolApproxImp;` -- the member.
            tol_approx_val = 1.0e-5;
            *my_tol_approx = tol_approx_val;
            an_approx1 = false;
            an_approx2 = false;
        }

        // `IntTools_FaceFace.cxx:1263-1272`: DecompositionOfWLine gets
        // `myContext` (created in Perform when null, `cxx:334-336`).
        let owned_ctx;
        let ctx = match self.context.as_ref() {
            Some(c) => c,
            None => {
                owned_ctx = IntToolsContext::new();
                &owned_ctx
            }
        };
        let mut seq_of_l: Vec<WLine> = Vec::new();
        let b_is_decomposited = decomposition_of_wline(
            wl,
            sa,
            sb,
            fa,
            fb,
            &line_parts,
            b_avoid,
            self.tol,
            &mut seq_of_l,
            ctx,
        );

        let nbiter = if b_is_decomposited {
            seq_of_l.len() as i32
        } else {
            line_parts.len() as i32
        };

        let (i_deg_min, i_deg_max, i_nb_iter) = approx_parameters(sa, sb);

        // `IntTools_FaceFace.cxx:712-717` / `1671-1730`: CheckPCurve failure
        // restarts MakeCurve with PassPoint (`reApprox`) and tol 1.e-5.
        let mut out = Vec::new();
        let mut need_reapprox = false;
            'parts: for i in 1..=nbiter {
                let (piece, ifprm, ilprm): (&WLine, i32, i32) = if b_is_decomposited {
                    let w = &seq_of_l[(i as usize).saturating_sub(1)];
                    (w, 1, w.nb_pnts())
                } else {
                    let (f, l) = line_parts[(i as usize).saturating_sub(1)];
                    (wl, f, l)
                };
                let mut an_approx = self.approx;
                let mut a1 = an_approx1;
                let mut a2 = an_approx2;
                if typs1 == SurfaceKind::Plane {
                    an_approx = false;
                    a1 = true;
                } else if typs2 == SurfaceKind::Plane {
                    an_approx = false;
                    a2 = true;
                }
                let mut theapp3d = WlApprox::new();
                // `ApproxInt_KnotTools::DefineParType` (`IntTools_FaceFace.cxx:1328-1329`).
                let par_type = ParametrizationType::from_approx(
                    crate::approx_int::knot_tools::define_par_type(
                        piece, ifprm, ilprm, an_approx, a1, a2,
                    ),
                );
                // `IntTools_FaceFace.cxx:1330-1348`: `myHS1 == myHS2` forces the
                // surface-free mode and marks the surfaces rejected; `reApprox`
                // uses PassPoint (deg 4..8); otherwise ApproxParameters +
                // tangency=true.
                if same_surface {
                    theapp3d.set_parameters(
                        tol_approx_val,
                        tol_approx_val,
                        4,
                        8,
                        0,
                        30,
                        false,
                        par_type,
                    );
                    *reject_surface = true;
                } else if re_approx && !*reject_surface {
                    theapp3d.set_parameters(
                        tol_approx_val,
                        tol_approx_val,
                        4,
                        8,
                        0,
                        30,
                        false,
                        par_type,
                    );
                } else {
                    theapp3d.set_parameters(
                        tol_approx_val,
                        tol_approx_val,
                        i_deg_min,
                        i_deg_max,
                        i_nb_iter,
                        30,
                        true,
                        par_type,
                    );
                }
                if typs1 == SurfaceKind::Plane {
                    theapp3d.perform(sa, sb, piece, false, true, a2, ifprm, ilprm);
                } else if typs2 == SurfaceKind::Plane {
                    theapp3d.perform(sa, sb, piece, false, a1, true, ifprm, ilprm);
                } else {
                    // `cxx:1365-1386`: NotUseSurfacesForApprox only for two
                    // distinct Bezier/BSpline surfaces; Perform always
                    // approx_xyz=true.
                    let both_bspl = (sa.is_bezier_surface() || sa.is_bspline_surface())
                        && (sb.is_bezier_surface() || sb.is_bspline_surface());
                    if !same_surface && both_bspl {
                        theapp3d.set_parameters(
                            tol_approx_val,
                            tol_approx_val,
                            4,
                            8,
                            0,
                            30,
                            true,
                            par_type,
                        );
                        let b_reject =
                            not_use_surfaces_for_approx_wline(fa, fb, piece, ifprm, ilprm);
                        if b_reject {
                            *reject_surface = true;
                            theapp3d.set_parameters(
                                tol_approx_val,
                                tol_approx_val,
                                4,
                                8,
                                0,
                                30,
                                false,
                                par_type,
                            );
                        }
                    }
                    theapp3d.perform(sa, sb, piece, true, a1, a2, ifprm, ilprm);
                }
                if theapp3d.is_done() {
                    if std::env::var_os("ZZ_MC_DBG").is_some() {
                        eprintln!(
                            "[MC-DBG] wlapprox done reApprox={re_approx} tol3d={:.6} tol2d={:.6} nb={} par={:?} deg=[{i_deg_min},{i_deg_max}]",
                            theapp3d.tol_reached_3d(),
                            theapp3d.tol_reached_2d(),
                            theapp3d.nb_multi_curves(),
                            par_type
                        );
                    }
                    for j in 1..=theapp3d.nb_multi_curves() {
                        if let Some(mbspc) = theapp3d.value(j) {
                            // `cxx:1278-1283`: `aTolC` is `Confusion()` when the
                            // line was decomposed, 0 otherwise.
                            let mut tol_c = if b_is_decomposited { CONFUSION } else { 0.0 };
                            if typs1 == SurfaceKind::Plane || typs2 == SurfaceKind::Plane {
                                // `cxx:1414-1421`: plane/torus floor.
                                if typs1 == SurfaceKind::Torus || typs2 == SurfaceKind::Torus {
                                    tol_c = tol_c.max(1.0e-6);
                                }
                                match super::plane_wline::build_plane_wline_curve(
                                    mbspc,
                                    typs1,
                                    typs2,
                                    sa,
                                    sb,
                                    an_approx1,
                                    an_approx2,
                                    fa,
                                    fb,
                                    *reject_surface,
                                    re_approx,
                                    tol_c,
                                    ctx,
                                ) {
                                    Some(super::plane_wline::PlaneWlineBuild::Reapprox) => {
                                        need_reapprox = true;
                                        break 'parts;
                                    }
                                    Some(super::plane_wline::PlaneWlineBuild::Curve(c)) => {
                                        out.push(c);
                                    }
                                    Some(super::plane_wline::PlaneWlineBuild::PCurvesOut(approx)) => {
                                        let chosen = plane_raw_if_inside(
                                            self, piece, ifprm, ilprm, fa, fb, an_approx1, an_approx2,
                                            tol_c,
                                        )
                                        .unwrap_or(approx);
                                        out.push(chosen);
                                    }
                                    None => {}
                                }
                                continue;
                            }
                            // `cxx:1632-1738`: neither surface is a plane. The
                            // pcurves come from channels 2/3 only when the 2D
                            // approximation actually ran for that side
                            // (`anApprox1` / `anApprox2`); otherwise OCCT
                            // projects the approximated 3D spline onto the
                            // raw surface with `BuildPCurves` (`cxx:1678-1689`,
                            // `:1711-1722`).
                            let raw1 = BRepTool::face_surface_world(fa)
                                .unwrap_or_else(|| Arc::from(sa.clone_dyn()));
                            let raw2 = BRepTool::face_surface_world(fb)
                                .unwrap_or_else(|| Arc::from(sb.clone_dyn()));
                            let Some(curve) = curve3d_from_approx(mbspc) else {
                                continue;
                            };
                            let mut b_is_valid1 = true;
                            let mut b_is_valid2 = true;
                            let mut pcurve1: Option<Arc<dyn Curve2d>> = None;
                            let mut pcurve2: Option<Arc<dyn Curve2d>> = None;
                            if self.approx1 {
                                if an_approx1 {
                                    if let Some(bs1) =
                                        bspline2d_from_mbspc_poles(&mbspc.poles2d_s1, mbspc)
                                    {
                                        let pc: Arc<dyn Curve2d> =
                                            Arc::new(fix_tangent_2d(bs1));
                                        // `cxx:1671-1674`: `if (!reApprox)`.
                                        if !re_approx {
                                            b_is_valid1 =
                                                face_pcurve_check(pc.as_ref(), fa, ctx);
                                        }
                                        pcurve1 = Some(pc);
                                    }
                                } else {
                                    let f = curve.first_parameter();
                                    let l = curve.last_parameter();
                                    let mut a_tol = tol_approx_val;
                                    pcurve1 = build_pcurves(
                                        f,
                                        l,
                                        &mut a_tol,
                                        raw1.as_ref(),
                                        curve.as_ref(),
                                    );
                                }
                            }
                            if self.approx2 {
                                if an_approx2 {
                                    if let Some(bs2) =
                                        bspline2d_from_mbspc_poles(&mbspc.poles2d_s2, mbspc)
                                    {
                                        let pc: Arc<dyn Curve2d> =
                                            Arc::new(fix_tangent_2d(bs2));
                                        if !re_approx {
                                            b_is_valid2 =
                                                face_pcurve_check(pc.as_ref(), fb, ctx);
                                        }
                                        pcurve2 = Some(pc);
                                    }
                                } else {
                                    let f = curve.first_parameter();
                                    let l = curve.last_parameter();
                                    let mut a_tol = tol_approx_val;
                                    pcurve2 = build_pcurves(
                                        f,
                                        l,
                                        &mut a_tol,
                                        raw2.as_ref(),
                                        curve.as_ref(),
                                    );
                                }
                            }
                            if !b_is_valid1 || !b_is_valid2 {
                                if std::env::var_os("ZZ_MC_DBG").is_some() {
                                    eprintln!(
                                        "[MC-DBG] CheckPCurve fail valid1={b_is_valid1} valid2={b_is_valid2} -> reApprox PassPoint"
                                    );
                                }
                                need_reapprox = true;
                                break 'parts;
                            }
                            if std::env::var_os("ZZ_MC_DBG").is_some() {
                                let (a, b) =
                                    (curve.first_parameter(), curve.last_parameter());
                                let p0 = curve.d0(a);
                                let pm = curve.d0(0.5 * (a + b));
                                let p1 = curve.d0(b);
                                eprintln!(
                                    "[MC-DBG] approx part=[{ifprm},{ilprm}] wl_nb={} ends_d={:.6} mid_d={:.6} p0=({:.4},{:.4},{:.4}) pm=({:.4},{:.4},{:.4})",
                                    piece.nb_pnts(),
                                    p0.distance(&p1),
                                    p0.distance(&pm),
                                    p0.x(),
                                    p0.y(),
                                    p0.z(),
                                    pm.x(),
                                    pm.y(),
                                    pm.z()
                                );
                            }
                            out.push(FaceFaceCurve {
                                kind: CurveKind::BSpline,
                                range: curve_range(curve.as_ref()),
                                curve,
                                face1_idx: 0,
                                face2_idx: 1,
                                pcurve1,
                                pcurve2,
                                tolerance: tol_c,
                                tangential_tolerance: 0.0,
                            });
                        }
                    }
                }
                if !theapp3d.is_done() {
                    // `cxx:1389-1408`: `!theapp3d.IsDone()` -> `GeomInt_IntSS::MakeBSpline`.
                    if let Some(c) = wline_to_curve(self, piece, ifprm, ilprm, fa, fb) {
                        out.push(c);
                    }
                }
            }
        if need_reapprox {
            // `cxx:1727-1730`: `myTolApprox = aTolApproxImp; tol2d = myTolApprox;`.
            *my_tol_approx = 1.0e-5;
            return WalkingMakeCurveResult::NeedReapprox;
        }
        WalkingMakeCurveResult::Done(out)
    }

    /// `ComputeTolReached3d` (`IntTools_FaceFace.cxx:613`).
    ///
    /// `tol_f1` / `tol_f2` are `myTolF1` / `myTolF2`, i.e. the face tolerances
    /// already carrying half of the fuzzy value (`cxx:622`).
    pub(crate) fn compute_tol_reached_3d(
        &mut self,
        fa: &Face,
        fb: &Face,
        tol_f1: f64,
        tol_f2: f64,
    ) {
        let tol_f_max = tol_f1.max(tol_f2);
        // `myHS1->Surface()` / `myHS2->Surface()` are the world-frame surfaces
        // the intersector already used (`IntTools_FaceFace.cxx:624-625`, set
        // from `BRepAdaptor_Surface` with location applied). Local
        // `BRep_Tool::Surface` without location makes a located planar face
        // (box top sharing the bottom `Geom_Plane` + Location) report
        // `tol ~= |translation|` against a world-space section circle.
        let Some(s1) = BRepTool::face_surface_world(fa) else {
            return;
        };
        let Some(s2) = BRepTool::face_surface_world(fb) else {
            return;
        };
        for c in &mut self.result.curves {
            let first = c.curve.first_parameter();
            let last = c.curve.last_parameter();
            let mut tol_c = c.tolerance;
            for j in 0..2 {
                let c2d = if j == 0 { &c.pcurve1 } else { &c.pcurve2 };
                if let Some(pc) = c2d {
                    let s = if j == 0 { &s1 } else { &s2 };
                    if let Some((d, _a_t)) =
                        compute_tolerance(&c.curve, pc, s, first, last)
                    {
                        if d > tol_c {
                            tol_c = d;
                        }
                    }
                } else {
                    let f = if j == 0 { fa } else { fb };
                    let Some(ctx) = self.context.as_ref() else {
                        continue;
                    };
                    let d = find_max_distance_face(c.curve.as_ref(), first, last, f, ctx);
                    if d > tol_c {
                        tol_c = d;
                    }
                }
            }
            if std::env::var_os("ZZ_MC_DBG").is_some() {
                let mut sample = String::new();
                let mut max_s1 = 0.0_f64;
                let mut max_s2 = 0.0_f64;
                for k in [0i32, 2, 4, 6, 8] {
                    let t = first + (last - first) * (k as f64) / 8.0;
                    let p3 = c.curve.d0(t);
                    if let Some((u, v)) = crate::geom_int::surface_parameters(s1.as_ref(), &p3) {
                        max_s1 = max_s1.max(p3.distance(&s1.d0(u, v)));
                    }
                    if let Some((u, v)) = crate::geom_int::surface_parameters(s2.as_ref(), &p3) {
                        max_s2 = max_s2.max(p3.distance(&s2.d0(u, v)));
                    }
                    if let Some(pc) = &c.pcurve1 {
                        let uv = pc.d0(t);
                        let p_s = s1.d0(uv.x(), uv.y());
                        sample.push_str(&format!(
                            " t{k}:d={:.4}/uv=({:.3},{:.3})",
                            p3.distance(&p_s),
                            uv.x(),
                            uv.y()
                        ));
                    }
                }
                eprintln!(
                    "[MC-DBG] tol_reached tol={tol_c:.6} (was {:.6}) pc1={} pc2={} tt_max={tol_f_max:.6} onS1={max_s1:.6} onS2={max_s2:.6}{sample}",
                    c.tolerance,
                    c.pcurve1.is_some(),
                    c.pcurve2.is_some()
                );
            }
            c.tolerance = tol_c;
            if c.tangential_tolerance < tol_f_max {
                c.tangential_tolerance = tol_f_max;
            }
        }
    }

    /// `BOPAlgo_FaceFace::ApplyTrsf` (`BOPAlgo_PaveFiller_6.cxx:247-267`).
    ///
    /// Called after `PrepareLines3D` (`_6.cxx:576-578`) with `myTrsf` = inverse
    /// of the origin-shift (`cxx:235`) so 3-D curves and isolated points leave
    /// the shifted intersection frame. Pcurves stay in UV.
    pub fn apply_trsf(&mut self, trsf: &GpTrsf) {
        if trsf.form() == occt_core::gp::TrsfForm::Identity {
            return;
        }
        for c in &mut self.result.curves {
            c.curve = Arc::<dyn Curve>::from(c.curve.transformed(trsf));
        }
        for p in &mut self.result.points {
            p.pnt1 = p.pnt1.transformed(trsf);
            p.pnt2 = p.pnt2.transformed(trsf);
        }
    }

    /// `PrepareLines3D` (`IntTools_FaceFace.cxx:1932`).
    pub fn prepare_lines_3d(&mut self, b_to_split: bool) {
        let mut new_cvs: Vec<FaceFaceCurve> = Vec::new();
        for c in &self.result.curves {
            if b_to_split {
                let split = split_curve(c);
                if split.is_empty() {
                    new_cvs.push(c.clone());
                } else {
                    new_cvs.extend(split);
                }
            } else {
                new_cvs.push(c.clone());
            }
        }
        let type1 = self.face1.as_ref().and_then(BRepTool::face_surface);
        let type2 = self.face2.as_ref().and_then(BRepTool::face_surface);
        let k1 = type1.as_ref().map(|s| classify_surface(s.as_ref()));
        let k2 = type2.as_ref().map(|s| classify_surface(s.as_ref()));
        let plane_cone = matches!(
            (k1, k2),
            (Some(SurfaceKind::Plane), Some(SurfaceKind::Cone))
                | (Some(SurfaceKind::Cone), Some(SurfaceKind::Plane))
        );
        if plane_cone && new_cvs.len() == 4 && new_cvs[0].kind == CurveKind::Line {
            new_cvs = reject_lines(&new_cvs);
        }
        self.result.curves = new_cvs;
    }
}

#[allow(dead_code)]
fn _is_closed_hint(c: &dyn Curve) -> bool {
    is_closed_curve(c)
}

#[allow(dead_code)]
fn _dir2d_x() -> GpDir2d {
    GpDir2d::new(1.0, 0.0).unwrap_or_default()
}

#[allow(dead_code)]
fn _precision_infinite(x: f64) -> bool {
    Precision::is_infinite(x)
}
