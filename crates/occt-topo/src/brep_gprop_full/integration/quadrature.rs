use super::*;

// ---------------------------------------------------------------------------
// Integration — BRepGProp_Gauss
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::brep_gprop_full) enum GaussType {
    Vinert,
    Sinert,
}

/// Direct 2D Gauss over the natural UV rectangle of a face (used for natural
/// restriction, or for trimmed faces whose UV domain is the bounding rectangle).
pub(in crate::brep_gprop_full) fn compute_natural(fa: &FaceGauss, loc: &GpPnt, coeff: &[f64; 3], typ: GaussType) -> Result<Inertia, String> {
    let (u1, u2, v1, v2) = fa.bounds();
    if !(u1.is_finite() && u2.is_finite() && v1.is_finite() && v2.is_finite() && u2 > u1 && v2 > v1) {
        return Ok(Inertia::default());
    }
    let nu = fa.u_integration_order().min(GPM);
    let nv = fa.v_integration_order().min(GPM);
    let (up, uw) = gauss_legendre(u1, u2, nu);
    let (vp, vw) = gauss_legendre(v1, v2, nv);
    let mut total = Inertia::default();
    for j in 0..nv {
        let v = vp[j];
        let mut row = Inertia::default();
        for i in 0..nu {
            let u = up[i];
            let w = uw[i];
            let (p, n) = fa.normal(u, v);
            match typ {
                GaussType::Sinert => compute_s_inertia_elem(&p, &n, loc, w, &mut row),
                GaussType::Vinert => compute_v_inertia_elem(&p, &n, loc, w, coeff, true, &mut row),
            }
        }
        row.mul(vw[j]);
        total.add(&row);
    }
    Ok(total)
}

/// Direct 2D Gauss over the face's UV bounding rectangle.
pub(in crate::brep_gprop_full) fn compute_rect(fa: &FaceGauss, loc: &GpPnt, coeff: &[f64; 3], typ: GaussType) -> Result<Inertia, String> {
    compute_natural(fa, loc, coeff, typ)
}

/// Non-adaptive domain integral (`BRepGProp_Gauss::Compute` with no `Eps`).
///
/// Sinert (`BRepGProp_Gauss.cxx:1126-1211`): `NbG = max(UOrder, VOrder)`,
/// `NbC = max(curveOrder, NbG)`, no UV clamp, single U span `[BU1, Puv.X()]`.
///
/// Vinert (`BRepGProp_Gauss.cxx:1215-1302`): `NbG = max(curveOrder, VOrder)`
/// for both the curve and U loops, OCC104 clamps `u2`/`v` into face Bounds,
/// single U span. Iso-knot splitting belongs only to the adaptive `Eps < 1`
/// overload (`cxx:533+` / `FillIntervalBounds`).
pub(in crate::brep_gprop_full) fn compute_domain(fa: &FaceGauss, loc: &GpPnt, coeff: &[f64; 3], typ: GaussType) -> Result<Inertia, String> {
    let (u1, u2_bound, v1, v2) = fa.surface_ranges();

    match typ {
        GaussType::Sinert => compute_domain_sinert(fa, loc, u1, u2_bound, v1, v2),
        GaussType::Vinert => compute_domain_vinert(fa, loc, coeff, u1, u2_bound, v1, v2),
    }
}

fn compute_domain_sinert(
    fa: &FaceGauss,
    loc: &GpPnt,
    u1: f64,
    _u2_bound: f64,
    _v1: f64,
    _v2: f64,
) -> Result<Inertia, String> {
    let nb_u = fa.u_integration_order().min(GPM);
    let nb_v = fa.v_integration_order().min(GPM);
    let nb_g = nb_u.max(nb_v);
    let (gp_u, gw_u) = gauss_legendre(-1.0, 1.0, nb_g);

    let mut total = Inertia::default();
    for arc in &fa.arcs {
        let l1 = arc.a;
        let l2 = arc.b;
        if !(l1.is_finite() && l2.is_finite() && l2 > l1) {
            continue;
        }
        let nb_c = fa.arc_integration_order(arc).min(GPM).max(nb_g);
        let (cp, cw) = gauss_legendre(-1.0, 1.0, nb_c);
        let lm = 0.5 * (l2 + l1);
        let lr = 0.5 * (l2 - l1);
        let mut c_inertia = Inertia::default();
        for i in 0..nb_c {
            let l = lm + lr * cp[i];
            let (puv, vuv) = arc.d12d(fa.surface.as_ref(), l);
            // Sinert non-adaptive: no clamp on Puv (`cxx:1182-1187`).
            let vv = puv.y();
            let u2v = puv.x();
            let dul = vuv.y() * cw[i];
            let um = 0.5 * (u2v + u1);
            let ur = 0.5 * (u2v - u1);
            let mut local = Inertia::default();
            for j in 0..nb_g {
                let u = um + ur * gp_u[j];
                let w = dul * gw_u[j];
                let (p, n) = fa.normal(u, vv);
                compute_s_inertia_elem(&p, &n, loc, w, &mut local);
            }
            local.mul(ur);
            c_inertia.add(&local);
        }
        c_inertia.mul(lr);
        total.add(&c_inertia);
        if std::env::var_os("OCC_GPROP_DBG") == Some("2".into()) {
            for k in 0..=4 {
                let t = l1 + (l2 - l1) * (k as f64) / 4.0;
                let (puv, vuv) = arc.d12d(fa.surface.as_ref(), t);
                let (_, n) = fa.normal(puv.x(), puv.y());
                eprintln!(
                    "    S{k} t={t:.17} uv=({:.17},{:.17}) d1=({:.17},{:.17}) |N|={:.17}",
                    puv.x(),
                    puv.y(),
                    vuv.x(),
                    vuv.y(),
                    n.magnitude()
                );
            }
            match &arc.geom {
                ArcGeom::Pcurve(pc) => {
                    let kind = if pc.gp_lin2d().is_some() {
                        "Line2d"
                    } else if pc.gp_circ2d().is_some() {
                        "Circ2d"
                    } else if pc.gp_elips2d().is_some() {
                        "Elips2d"
                    } else if pc.bspline_degree().is_some() {
                        "BSpline2d"
                    } else {
                        "Other2d"
                    };
                    eprintln!(
                        "    PC kind={kind} deg={:?} poles={:?} pcrng=[{:.17},{:.17}] rev={}",
                        pc.bspline_degree(),
                        pc.bspline_copy2d().map(|c| c.nb_poles()),
                        pc.first_parameter(),
                        pc.last_parameter(),
                        arc.reversed
                    );
                    if let Some(bs) = pc.bspline_copy2d() {
                        eprintln!("    PCBS knots={}", bs.flat_knots().len());
                        eprintln!("    KNOTS {:?}", bs.flat_knots());
                        for k in 0..bs.nb_poles().min(64) {
                            eprintln!("    P{} {:.17} {:.17}", k + 1, bs.xs[k], bs.ys[k]);
                        }
                    }
                    for k in 0..25 {
                        let t = l1 + (l2 - l1) * (k as f64) / 24.0;
                        let tt = if arc.reversed { l1 + l2 - t } else { t };
                        let q = pc.d0(tt);
                        eprintln!("    SM{k} t={t:.17} uv=({:.17},{:.17})", q.x(), q.y());
                    }
                }
                ArcGeom::Curve3d(..) => eprintln!("    PC kind=Curve3d"),
            }
        }
        if std::env::var_os("OCC_GPROP_DBG").is_some() {
            eprintln!(
                "  ARC a={:.12} b={:.12} nbc={} nbG={} mass={:.17e}",
                l1, l2, nb_c, nb_g, c_inertia.mass * lr
            );
        }
    }
    if std::env::var_os("OCC_GPROP_DBG").is_some() {
        let b = fa.bounds();
        eprintln!(
            "SINERT bounds=({:.12},{:.12},{:.12},{:.12}) narcs={} mass={:.17e}",
            b.0, b.1, b.2, b.3, fa.arcs.len(), total.mass
        );
    }
    Ok(total)
}

fn compute_domain_vinert(
    fa: &FaceGauss,
    loc: &GpPnt,
    coeff: &[f64; 3],
    u1: f64,
    u2_bound: f64,
    v1: f64,
    v2: f64,
) -> Result<Inertia, String> {
    let nb_v = fa.v_integration_order().min(GPM);

    let mut total = Inertia::default();
    for arc in &fa.arcs {
        let l1 = arc.a;
        let l2 = arc.b;
        if !(l1.is_finite() && l2.is_finite() && l2 > l1) {
            continue;
        }
        // Vinert: one point count for both loops
        // (`cxx:1240-1243`: max(IntegrationOrder, VIntegrationOrder)).
        let nb_g = fa.arc_integration_order(arc).min(GPM).max(nb_v);
        let (gp, gw) = gauss_legendre(-1.0, 1.0, nb_g);
        let lm = 0.5 * (l2 + l1);
        let lr = 0.5 * (l2 - l1);
        let mut c_inertia = Inertia::default();
        for i in 0..nb_g {
            let l = lm + lr * gp[i];
            let (puv, vuv) = arc.d12d(fa.surface.as_ref(), l);
            // OCC104 clamp (`cxx:1265-1267`).
            let u2v = puv.x().clamp(u1, u2_bound);
            let vv = puv.y().clamp(v1, v2);
            let dul = vuv.y() * gw[i];
            let um = 0.5 * (u2v + u1);
            let ur = 0.5 * (u2v - u1);
            let mut local = Inertia::default();
            for j in 0..nb_g {
                let u = um + ur * gp[j];
                let w = dul * gw[j];
                let (p, n) = fa.normal(u, vv);
                compute_v_inertia_elem(&p, &n, loc, w, coeff, true, &mut local);
            }
            local.mul(ur);
            c_inertia.add(&local);
        }
        c_inertia.mul(lr);
        total.add(&c_inertia);
    }
    if std::env::var_os("OCC_GPROP_DBG").is_some() {
        let b = fa.bounds();
        eprintln!(
            "VINERT bounds=({:.12},{:.12},{:.12},{:.12}) narcs={} mass={:.17e}",
            b.0,
            b.1,
            b.2,
            b.3,
            fa.arcs.len(),
            total.mass
        );
    }
    Ok(total)
}

/// Compute the face's contribution for the given type, applying the sign
/// correction for the line-integral path.
pub(in crate::brep_gprop_full) fn compute_face(fa: &FaceGauss, loc: &GpPnt, coeff: &[f64; 3], typ: GaussType) -> Result<Inertia, String> {
    // `BRepGProp_Gauss::Compute` (`BRepGProp_Gauss.cxx:533-652`) walks the face's
    // *domain* (`theDomain.More()` + `theSurface.Load(edge)`) for every face that
    // has wires; only `isNaturalRestriction` (`cxx:588`) integrates the natural
    // bounds directly. OCCT has no "UV bounding rectangle" branch: the boundary
    // line integral carries the wire orientation, which is what keeps the sign
    // right when the face's own orientation and the wire's winding differ. The
    // former `rect_domain` / `has_repeated_edges` shortcut is therefore gone.
    let mut inert = if fa.natural {
        compute_natural(fa, loc, coeff, typ)?
    } else {
        let d = compute_domain(fa, loc, coeff, typ)?;
        d
    };
    // Ensure a zero total stays zero (no NaN propagation).
    if !inert.mass.is_finite() {
        inert = Inertia::default();
    }
    Ok(inert)
}
