use super::*;

/// `ShapeFix_Wire::FixIntersectingEdges(const int num)`
/// (`ShapeFix_Wire.cxx:2966-3269`).
///
/// `num` is the 1-based wire position of the second edge of the pair
/// `(num - 1, num)`. The `myContext` (`ShapeBuild_ReShape`) arms of the cxx
/// (`cxx:3005-3010`, `:3073-3108`, `:3216-3228`, `:3241-3243`, `:3248-3250`)
/// are not modelled - the port always runs with a null context - so the edge
/// copies they make are absent and `myFixEdge->FixSameParameter` runs on the
/// call-site face only (see `fix_same_parameter`).
///
/// `topo_mode` is `ShapeFix_Wire::myTopoMode`. It gates the edge cutting
/// (`cxx:3085` `locMayEdit = myTopoMode`) and therefore whether `pnt` becomes
/// the intersection point at `cxx:3224` / `:3234`: with `myTopoMode == false`
/// the vertices are only re-pointed at their existing `pnt`, so an untouched
/// corner vertex stays where the reader put it. OCCT keeps the flag false for
/// faces fixed inside a shell or solid (`ShapeFix_Solid::Perform` /
/// `ShapeFix_Shell::Perform` never set it; only `ShapeFix_Shape::PerformOn`'s
/// FACE arm does, `ShapeFix_Shape.cxx:204-213`). See also
/// `ShapeFix_Wire.hxx:174`: "This flag can be set when fixing a wire on the
/// separate (free) face, and should not be set otherwise."
pub fn fix_intersecting_edges(
    wire: &mut Wire,
    face: &Face,
    num: usize,
    preci: f64,
    topo_mode: bool,
    mut ctx: Option<&mut crate::shape_fix_compose_shell::SharedReShape>,
) -> FixIntersectingEdgesStatus {
    let mut st = FixIntersectingEdgesStatus::default();
    // `cxx:2997-3001`: `sbwd->Edge(n1)` / `sbwd->Edge(n2)`, i.e. WireData
    // order ([`stored_manifold_edges`]), the same list
    // `CheckIntersectingEdges` used.
    let edges = stored_manifold_edges(wire);
    let nb_edges = edges.len();
    // `cxx:2966-2971`.
    if nb_edges < 2 || num > nb_edges {
        return st;
    }

    // `cxx:2972-2989`.
    let check = check_intersecting_edges(wire, face, num, preci);
    if let Some(tgt) = zz_ie_target() {
        let t2 = if num > 0 { num } else { nb_edges };
        let t1 = if t2 > 1 { t2 - 1 } else { nb_edges };
        let near = |v: Option<Vertex>| {
            v.map(|v| BRepTool::vertex_point(&v).distance(&tgt) <= 1e-6)
                .unwrap_or(false)
        };
        let e1p = edges.get(t1 - 1).and_then(last_vertex);
        let e2p = edges.get(t2 - 1).and_then(first_vertex);
        if near(e1p) || near(e2p) {
            eprintln!(
                "ZZ_IEP num={num} nb={nb_edges} n1={t1} n2={t2} done={} failed={} npts={}",
                check.is_done() as i32,
                check.is_failed() as i32,
                check.points3d.len()
            );
        }
    }
    if check.is_failed() {
        st.fail1 = true;
    }
    if !check.is_done() {
        return st;
    }

    // `cxx:2997-3001`.
    let n2 = if num > 0 { num } else { nb_edges };
    let n1 = if n2 > 1 { n2 - 1 } else { nb_edges };
    let e1 = edges[n1 - 1].clone();
    let e2 = edges[n2 - 1].clone();

    // `cxx:3009-3010`.
    let is_forward1 = e1.0.orientation() == Orientation::Forward;
    let is_forward2 = e2.0.orientation() == Orientation::Forward;

    // `cxx:3011-3013`: `BRep_Tool::Range(E, Face(), a, b)`, the pcurve range.
    let (a1, b1) = curve_on_surface_oriented(&e1, face, false)
        .map(|(_, a, b)| (a, b))
        .unwrap_or((0.0, 0.0));
    let (a2, b2) = curve_on_surface_oriented(&e2, face, false)
        .map(|(_, a, b)| (a, b))
        .unwrap_or((0.0, 0.0));

    // `cxx:3015-3021`.
    let (Some(vp), Some(v1), Some(v2), Some(vn)) = (
        first_vertex(&e1),
        last_vertex(&e1),
        first_vertex(&e2),
        last_vertex(&e2),
    ) else {
        return st;
    };
    let mut tol = BRepTool::vertex_tolerance(&v1);
    let mut pnt = vertex_position(&v1);

    // `cxx:3074`: `isChangedEdge` -- set once the copy arm below rebuilt E1/E2.
    let mut is_changed_edge = false;
    let mut vp = vp;
    let mut v1 = v1;
    let mut v2 = v2;
    let mut vn = vn;
    let mut e1 = e1;
    let mut e2 = e2;

    // `cxx:3023-3027`.
    let mut prev_range1 = f64::MAX;
    let mut prev_range2 = f64::MAX;
    let mut cut_edge1 = false;
    let mut cut_edge2 = false;
    let mut is_cut_line = false;

    // `cxx:3032-3204`.
    let nb = check.points3d.len();
    for i in 0..nb {
        let ip = check.points2d[i].clone();
        // `cxx:3035-3036`.
        let param1 = if num == 1 { ip.param_on_second() } else { ip.param_on_first() };
        let param2 = if num == 1 { ip.param_on_first() } else { ip.param_on_second() };

        // `cxx:3038-3042`.
        let new_range1 = ((if is_forward1 { a1 } else { b1 }) - param1).abs();
        let new_range2 = ((if is_forward2 { b2 } else { a2 }) - param2).abs();
        if new_range1 > prev_range1 && new_range2 > prev_range2 {
            continue;
        }

        // `cxx:3044-3046`.
        let pint = check.points3d[i];
        let rad = check.errors[i];
        let mut newtol = 1.0001 * (pnt.distance(&pint) + rad);

        // `cxx:3085`: `locMayEdit = myTopoMode`. The flag is false for every
        // face of a shell or solid, which is why OCCT leaves the corner vertex
        // in place here instead of cutting the two edges back to `pint`.
        let mut loc_may_edit = topo_mode;
        if newtol > tol {
            // `cxx:3056-3060`.
            let te1 = rad
                + compute_local_deviation(
                    &e1,
                    &pint,
                    &pnt,
                    param1,
                    if is_forward1 { b1 } else { a1 },
                    face,
                );
            let te2 = rad
                + compute_local_deviation(
                    &e2,
                    &pint,
                    &pnt,
                    if is_forward2 { a2 } else { b2 },
                    param2,
                    face,
                );
            let maxte = te1.max(te2);
            if zz_ie() {
                eprintln!(
                    "ZZ_IE num={num} i={} nb={nb} v1tol={tol:.9} dist={:.9} rad={:.9} newtol={newtol:.9} e1tol={:.9} e2tol={:.9} pint=({:.9},{:.9},{:.9})",
                    i + 1,
                    pnt.distance(&pint),
                    rad,
                    BRepTool::edge_tolerance(&e1),
                    BRepTool::edge_tolerance(&e2),
                    pint.x(),
                    pint.y(),
                    pint.z()
                );
            }
            // `cxx:3062-3121`.
            if maxte < SHAPE_FIX_MAX_TOLERANCE && maxte < newtol {
                if BRepTool::edge_tolerance(&e1) < te1 || BRepTool::edge_tolerance(&e2) < te2 {
                    // `cxx:3071-3107`: with a context OCCT rebuilds E1/E2 on
                    // copies of their vertices so the raised tolerance does not
                    // leak to neighbouring faces. Without it both arms reduce to
                    // the in-place updates of `cxx:3109-3114`.
                    //
                    // NOT PORTED by default: the arm is behind `ZZ_IE_CTX`
                    // because running it reproduces the same breakage as the
                    // `ShapeFix_Edge::FixVertexTolerance` copy arm - every
                    // vertex of the Honda solid gets a context copy, the model
                    // splits into 14 extra solids (read: V 14868 -> 14870,
                    // SO 180 -> 194) instead of keeping the shared sub-shape.
                    // The in-place update below is the branch the port keeps.
                    let ie_ctx = crate::debug_flags::zz_ie_ctx();
                    if let (Some(ctx), true) = (ctx.as_deref_mut(), ie_ctx) {
                        is_changed_edge = true; // `cxx:3074`
                        let vv1 = {
                            ctx.copy_vertex(&v1.0, 0.0);
                            ctx.apply_option(&v1.0).unwrap_or_else(|| v1.0.clone())
                        };
                        let (vvp, vvn) = if is_same(&vp.0, &vn.0) {
                            // `cxx:3082-3087`: should modify only one vertex.
                            ctx.copy_vertex(&vp.0, 0.0);
                            let vvp = ctx.apply_option(&vp.0).unwrap_or_else(|| vp.0.clone());
                            (vvp.clone(), vvp)
                        } else {
                            ctx.copy_vertex(&vp.0, 0.0);
                            let vvp = ctx.apply_option(&vp.0).unwrap_or_else(|| vp.0.clone());
                            ctx.copy_vertex(&vn.0, 0.0);
                            let vvn = ctx.apply_option(&vn.0).unwrap_or_else(|| vn.0.clone());
                            (vvp, vvn)
                        };
                        if crate::debug_flags::zz_ie_copy() {
                            let p = BRepTool::vertex_point(&v1);
                            eprintln!(
                                "ZZ_IE_COPY num={num} n1={n1} n2={n2} te1={te1:.9} te2={te2:.9} v1=({:.9},{:.9},{:.9})",
                                p.x(),
                                p.y(),
                                p.z()
                            );
                        }
                        let ee1 =
                            copy_replace_vertices_with(&e1, Some(&Vertex(vvp)), Some(&Vertex(vv1.clone())));
                        let ee2 =
                            copy_replace_vertices_with(&e2, Some(&Vertex(vv1)), Some(&Vertex(vvn)));
                        ctx.replace(&e1.0, &ee1.0);
                        ctx.replace(&e2.0, &ee2.0);
                        // `cxx:3100-3106`: `UpdateWire()` then re-read E1/E2.
                        wire_set_edge_composed(wire, n1, &ee1);
                        wire_set_edge_composed(wire, n2, &ee2);
                        let re = stored_manifold_edges(wire);
                        e1 = re[n1 - 1].clone();
                        e2 = re[n2 - 1].clone();
                        let (Some(a1v), Some(b1v), Some(a2v), Some(b2v)) = (
                            first_vertex(&e1),
                            last_vertex(&e1),
                            first_vertex(&e2),
                            last_vertex(&e2),
                        ) else {
                            return st;
                        };
                        vp = a1v;
                        v1 = b1v;
                        v2 = a2v;
                        vn = b2v;
                    }
                    // `cxx:3109-3114`.
                    let tol1 = 1.000001 * te1;
                    let tol2 = 1.000001 * te2;
                    update_edge_tolerance(&e1, tol1);
                    update_vertex_tolerance(&vp, tol1);
                    update_vertex_tolerance(&v1, tol1);
                    update_edge_tolerance(&e2, tol2);
                    update_vertex_tolerance(&v2, tol2);
                    update_vertex_tolerance(&vn, tol2);
                    st.done6 = true;
                    loc_may_edit = false;
                }
                newtol = 1.000001 * maxte;
            }
            if zz_ie() {
                eprintln!(
                    "ZZ_IE   te1={te1:.9} te2={te2:.9} maxte={maxte:.9} maxtol={SHAPE_FIX_MAX_TOLERANCE} locMayEdit={}",
                    if loc_may_edit { 1 } else { 0 }
                );
            }
        }

        // `cxx:3122-3203`.
        if loc_may_edit || newtol <= SHAPE_FIX_MAX_TOLERANCE {
            prev_range1 = new_range1;
            prev_range2 = new_range2;
            if loc_may_edit {
                // `cxx:3129`.
                newtol = 1.0001 * (pnt.distance(&pint) + rad);
                // `cxx:3132-3146`: `ShapeFix_SplitTool aTool; aTool.CutEdge(...)`.
                if !cut_edge(&e1, if is_forward1 { a1 } else { b1 }, param1, face, &mut is_cut_line)
                {
                    if is_same(&v1.0, &vp.0) {
                        st.done3 = true;
                    } else {
                        loc_may_edit = false;
                    }
                } else {
                    cut_edge1 = true;
                }
                // `cxx:3150-3163`.
                if !cut_edge(&e2, if is_forward2 { b2 } else { a2 }, param2, face, &mut is_cut_line)
                {
                    if is_same(&v2.0, &vn.0) {
                        st.done4 = true;
                    } else {
                        loc_may_edit = false;
                    }
                } else {
                    cut_edge2 = true;
                }
            }

            // `cxx:3167-3198`.
            if loc_may_edit
                && new_range1 <= prev_range1
                && new_range2 <= prev_range2
                && BRepTool::same_parameter(&e1)
                && BRepTool::same_parameter(&e2)
            {
                st.done2 = true;
                pnt = pint;
                if tol <= rad {
                    st.done1 = true;
                    tol = 1.001 * rad;
                }
            } else if is_cut_line {
                st.done2 = true;
                pnt = pint;
                if tol <= rad {
                    st.done1 = true;
                    tol = 1.001 * rad;
                }
            } else if tol < newtol {
                // `cxx:3194-3198`: CCI60005-brep.igs.
                st.done1 = true;
                tol = newtol;
            }
        } else {
            // `cxx:3202`.
            st.fail2 = true;
        }
    }

    // `cxx:3207-3209`.
    if !st.is_done() {
        return st;
    }

    // `cxx:3211-3228`: the `isChangedEdge` arm only triggers through a
    // non-null context, so both arms reduce to the same two updates here.
    if zz_ie() {
        eprintln!(
            "ZZ_IE final pnt=({:.9},{:.9},{:.9}) tol={tol:.9} done1={} done2={} done6={} v1=({:.9},{:.9},{:.9}) is_same_v1v2={}",
            pnt.x(),
            pnt.y(),
            pnt.z(),
            st.done1 as i32,
            st.done2 as i32,
            st.done6 as i32,
            BRepTool::vertex_point(&v1).x(),
            BRepTool::vertex_point(&v1).y(),
            BRepTool::vertex_point(&v1).z(),
            is_same(&v1.0, &v2.0) as i32
        );
    }
    // `cxx:3211-3235`: `isChangedEdge` keeps the in-place update on the copies
    // already installed by the arm above; otherwise a context replaces V1/V2
    // with copies carrying the merged position and tolerance, and a null
    // context updates them in place.
    if !is_changed_edge {
        if let Some(ctx) = ctx.as_deref_mut() {
            ctx.copy_vertex_at(&v1.0, &pnt, tol);
            if !is_same(&v1.0, &v2.0) {
                ctx.copy_vertex_at(&v2.0, &pnt, tol);
            }
            // `Apply` the replacements so the edge list and the final
            // tolerances below see the copies (`cxx:3222-3227`).
            if let Some(nv1) = ctx.apply_option(&v1.0) {
                v1 = Vertex(nv1);
            }
            if let Some(nv2) = ctx.apply_option(&v2.0) {
                v2 = Vertex(nv2);
            }
        }
    }
    update_vertex(&v1, pnt, tol);
    update_vertex(&v2, pnt, tol);

    // `cxx:3237-3257`: `myFixEdge->FixSameParameter(E1/E2)`.
    if cut_edge1 {
        fix_same_parameter(&e1, face);
    }
    if cut_edge2 && !is_cut_line {
        fix_same_parameter(&e2, face);
    }
    if cut_edge1 || cut_edge2 {
        st.done7 = true;
    }

    st
}
