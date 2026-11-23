use super::super::*;
use super::statics::fix_dummy_seam;

use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::gcpnts::{abscissa_point_with_tolerance, curve_length_range};

use crate::brep_gprop_full::edge_linear_properties;
use crate::builder::TopoBuilder;
use crate::shhealing::shape_analysis_curve::project_adaptor_bounds;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::transfer_params::TransferParametersProj;
use crate::tgeometry::GeometryRegistry;

/// Out-parameters of `ShapeAnalysis_Wire::CheckTail`
/// (`ShapeAnalysis_Wire.cxx:2347-2599`).
///
/// `edge_x1` is the remove / tail part (or the whole edge when the keep side
/// collapses); `edge_x2` is the keep / remainder part after a split.
#[derive(Clone, Debug)]
pub(in crate::shhealing) struct TailCheck {
    pub edge11: Option<Edge>,
    pub edge12: Option<Edge>,
    pub edge21: Option<Edge>,
    pub edge22: Option<Edge>,
}

/// File-static `Project` (`ShapeAnalysis_Wire.cxx:2316-2343`):
/// `ShapeAnalysis_Curve::Project` on `[first, last]`, clamped to the nearer
/// end when the projected parameter leaves the window.
fn project_tail(
    curve: &dyn Curve,
    first: f64,
    last: f64,
    point: &GpPnt,
    precision: f64,
) -> (f64, f64, GpPnt) {
    let proj = project_adaptor_bounds(curve, point, precision, first, last, true);
    if proj.param >= first && proj.param <= last {
        return (proj.distance, proj.param, proj.point);
    }
    let p0 = curve.d0(first);
    let p1 = curve.d0(last);
    let d0 = point.distance(&p0);
    let d1 = point.distance(&p1);
    if d0 <= d1 {
        (d0, first, p0)
    } else {
        (d1, last, p1)
    }
}

/// `ShapeAnalysis_Wire::CheckTail` (`ShapeAnalysis_Wire.cxx:2347-2599`).
///
/// `IsReady()` is the caller's gate (`FixTails` already requires a loaded face
/// wire); this free function keeps the degenerated / curve3d / geometry arms.
pub(in crate::shhealing) fn check_tail(
    edge1: &Edge,
    edge2: &Edge,
    max_sine: f64,
    max_width: f64,
    max_tolerance: f64,
) -> Option<TailCheck> {
    let edges = [edge1, edge2];
    if BRepTool::is_degenerated(edge1) || BRepTool::is_degenerated(edge2) {
        return None;
    }

    let tol2 = max_width + 0.5 * CONFUSION;
    let tol3 = max_width + CONFUSION;
    let tol4 = max_width + 1.5 * CONFUSION;
    let sq_tol2 = tol2 * tol2;
    let sq_tol3 = tol3 * tol3;

    let mut curves: [Option<Arc<dyn Curve>>; 2] = [None, None];
    let mut ls = [[0.0; 2]; 2];
    let mut vis = [0usize; 2];
    let mut vps = [GpPnt::zero(); 2];
    for ei in 0..2 {
        let (c, f, l) = ShapeAnalysisEdge::curve3d_oriented(edges[ei], false)?;
        curves[ei] = Some(c.clone());
        ls[ei] = [f, l];
        vis[ei] = if edges[ei].0.orientation() == Orientation::Reversed {
            ei
        } else {
            1 - ei
        };
        vps[ei] = c.d0(ls[ei][vis[ei]]);
    }
    if vps[0].square_distance(&vps[1]) > sq_tol2 {
        return None;
    }

    if max_sine >= 0.0 {
        let sq_max_sine = max_sine * max_sine;
        let mut ds = [occt_core::gp::GpXyz::zero(); 2];
        let mut reverse = 0usize;
        for ei in 0..2 {
            let c = curves[ei].as_ref().unwrap().as_ref();
            let len = curve_length_range(c, ls[ei][0], ls[ei][1], 0.25 * CONFUSION);
            if len < 0.5 * CONFUSION {
                return None;
            }
            let abscissa = 0.5 * CONFUSION * (1.0 - 2.0 * vis[ei] as f64);
            let Ok(param) =
                abscissa_point_with_tolerance(c, abscissa, ls[ei][vis[ei]], 0.25 * CONFUSION)
            else {
                return None;
            };
            let mut ps = [occt_core::gp::GpXyz::zero(); 2];
            ps[vis[ei]] = *vps[ei].xyz();
            ps[1 - vis[ei]] = *c.d0(param).xyz();
            ds[ei] = ps[1].subtracted(&ps[0]);
            let dn = ds[ei].modulus();
            if dn < 0.1 * CONFUSION {
                return None;
            }
            ds[ei] = ds[ei].multiplied(1.0 / dn);
            reverse ^= vis[ei];
        }
        if reverse != 0 {
            ds[0].reverse();
        }
        if ds[0].dot(&ds[1]) < 0.0 || ds[0].cross_square_magnitude(&ds[1]) > sq_max_sine {
            return None;
        }
    }

    let mut ps = [GpPnt::zero(); 2];
    let mut params1 = [0.0; 2];
    let mut params2 = [0.0; 2];
    let mut dists = [0.0; 2];
    let mut is_wholes = [true, true];
    for ei in 0..2 {
        let mut param1 = ls[ei][vis[ei]];
        params1[ei] = ls[ei][1 - vis[ei]];
        let c = curves[ei].as_ref().unwrap().as_ref();
        let c_other = curves[1 - ei].as_ref().unwrap().as_ref();
        ps[ei] = c.d0(params1[ei]);
        let (dist, p2, _prj) = project_tail(
            c_other,
            ls[1 - ei][0],
            ls[1 - ei][1],
            &ps[ei],
            0.25 * CONFUSION,
        );
        dists[ei] = dist;
        params2[ei] = p2;
        if dists[ei] <= tol2 {
            continue;
        }
        is_wholes[ei] = false;
        loop {
            let param = (param1 + params1[ei]) * 0.5;
            ps[ei] = c.d0(param);
            let (dist, p2, _prj) = project_tail(
                c_other,
                ls[1 - ei][0],
                ls[1 - ei][1],
                &ps[ei],
                0.25 * CONFUSION,
            );
            params2[ei] = p2;
            if dist <= tol2 {
                param1 = param;
            } else {
                params1[ei] = param;
                if dist <= tol3 {
                    break;
                }
            }
        }
    }

    for ei in 0..2 {
        let c = curves[ei].as_ref().unwrap().as_ref();
        let c_other = curves[1 - ei].as_ref().unwrap().as_ref();
        let param1 = ls[ei][vis[ei]];
        let param2 = params1[ei];
        let step_l = (param2 - param1) / 23.0;
        for step_n in 1..23 {
            let param = param1 + step_n as f64 * step_l;
            let p = c.d0(param);
            let (dist, _, _) = project_tail(
                c_other,
                ls[1 - ei][0],
                ls[1 - ei][1],
                &p,
                0.25 * CONFUSION,
            );
            if dist > tol4 {
                return None;
            }
        }
    }

    if is_wholes[0] && is_wholes[1] && ps[0].square_distance(&ps[1]) <= sq_tol3 {
        return Some(TailCheck {
            edge11: Some(edge1.clone()),
            edge12: None,
            edge21: Some(edge2.clone()),
            edge22: None,
        });
    }

    let mut a_fi = 0usize;
    if is_wholes[0] || is_wholes[1] {
        a_fi = if is_wholes[0] { 0 } else { 1 };
        if dists[1 - a_fi] < dists[a_fi] && is_wholes[1 - a_fi] {
            a_fi = 1 - a_fi;
        }
    }
    let mut params = [0.0; 2];
    params[a_fi] = params1[a_fi];
    params[1 - a_fi] = params2[a_fi];

    let mut out = TailCheck {
        edge11: None,
        edge12: None,
        edge21: None,
        edge22: None,
    };
    let mut results = [1i32, 1];
    for ei in 0..2 {
        if (params[ei] - ls[ei][1 - vis[ei]]).abs() <= PCONFUSION {
            results[ei] = 2;
            match ei {
                0 => out.edge11 = Some(edge1.clone()),
                _ => out.edge21 = Some(edge2.clone()),
            }
        } else if (params[ei] - ls[ei][vis[ei]]).abs() <= PCONFUSION {
            results[ei] = 0;
        }
    }

    for ei in 0..2 {
        if results[ei] != 1 {
            continue;
        }
        let mut a_fe = edges[ei].clone();
        a_fe.0.set_orientation(Orientation::Forward);
        let mut transfer = TransferParametersProj::new();
        transfer.set_max_tolerance(max_tolerance);
        transfer.init(&a_fe, None);
        let split_v = TopoBuilder::new().make_vertex(
            curves[ei].as_ref().unwrap().d0(params[ei]),
            CONFUSION,
        );
        let mut part0 = copy_replace_vertices_with(&a_fe, None, Some(&split_v));
        let mut part1 = copy_replace_vertices_with(&a_fe, Some(&split_v), None);
        copy_pcurves(&part0, &a_fe);
        copy_pcurves(&part1, &a_fe);
        let reg = GeometryRegistry::global();
        reg.set_same_range(&part0.0, false);
        reg.set_same_range(&part1.0, false);
        reg.set_same_parameter(&part0.0, false);
        reg.set_same_parameter(&part1.0, false);
        transfer.transfer_range(&mut part0, ls[ei][0], params[ei], false);
        transfer.transfer_range(&mut part1, params[ei], ls[ei][1], false);
        let parts = [part0, part1];
        let keep_mass = edge_linear_properties(&parts[1 - vis[ei]])
            .map(|g| g.dim)
            .unwrap_or(0.0);
        if keep_mass <= CONFUSION {
            results[ei] = 2;
            match ei {
                0 => {
                    out.edge11 = Some(edges[ei].clone());
                    out.edge12 = None;
                }
                _ => {
                    out.edge21 = Some(edges[ei].clone());
                    out.edge22 = None;
                }
            }
        } else {
            let tail_mass = edge_linear_properties(&parts[vis[ei]])
                .map(|g| g.dim)
                .unwrap_or(0.0);
            if tail_mass <= CONFUSION {
                results[ei] = 0;
                match ei {
                    0 => {
                        out.edge11 = None;
                        out.edge12 = None;
                    }
                    _ => {
                        out.edge21 = None;
                        out.edge22 = None;
                    }
                }
            } else {
                match ei {
                    0 => {
                        out.edge11 = Some(parts[0].clone());
                        out.edge12 = Some(parts[1].clone());
                    }
                    _ => {
                        out.edge21 = Some(parts[0].clone());
                        out.edge22 = Some(parts[1].clone());
                    }
                }
            }
        }
    }

    if results[0] + results[1] == 0 {
        None
    } else {
        Some(out)
    }
}

/// `ShapeFix_Wire::FixTails` (`ShapeFix_Wire.cxx:4314-4478`).
///
/// `Context()` / `UpdateWire()` arms (`cxx:4322-4325`, `:4368-4376`,
/// `:4393-4396`, `:4468-4472`) are expressed as in-place wire mutations, the
/// same convention as [`fix_dummy_seam`] / [`fix_notched_edges`].
pub(in crate::shhealing) fn fix_tails(
    wire: &mut Wire,
    max_tail_angle_sine: f64,
    max_tail_width: f64,
    max_tolerance: f64,
) -> bool {
    if max_tail_width < 0.0 {
        return false;
    }
    let mut done = false;
    let mut e_count = wire_edges_nb(wire);
    let mut e_ns = [e_count, 1usize];
    let mut check_angle = true;
    while e_count >= 2 && e_ns[1] <= e_count {
        let edges = edges_of_wire(wire);
        let (Some(e0), Some(e1)) = (
            edges.get(e_ns[0] - 1).cloned(),
            edges.get(e_ns[1] - 1).cloned(),
        ) else {
            break;
        };
        let sine = if check_angle {
            max_tail_angle_sine
        } else {
            -1.0
        };
        let Some(tail) = check_tail(&e0, &e1, sine, max_tail_width, max_tolerance) else {
            e_ns[0] = e_ns[1];
            e_ns[1] += 1;
            check_angle = true;
            continue;
        };
        let parts = [
            [tail.edge11.clone(), tail.edge12.clone()],
            [tail.edge21.clone(), tail.edge22.clone()],
        ];
        let split_counts = [
            if parts[0][1].is_some() { 1 } else { 0 },
            if parts[1][1].is_some() { 1 } else { 0 },
        ];
        let remove_count = (if parts[0][0].is_some() { 1 } else { 0 })
            + (if parts[1][0].is_some() { 1 } else { 0 });
        if e_count + split_counts[0] + split_counts[1] < 1 + remove_count {
            e_ns[0] = e_ns[1];
            e_ns[1] += 1;
            check_angle = true;
            continue;
        }

        let es = [e0, e1];
        for ei in 0..2 {
            if split_counts[ei] == 0 {
                continue;
            }
            let Some(p0) = parts[ei][0].clone() else {
                continue;
            };
            let Some(p1) = parts[ei][1].clone() else {
                continue;
            };
            let orient = es[ei].0.orientation();
            let mut part0 = p0;
            let mut part1 = p1;
            part0.0.set_orientation(orient);
            part1.0.set_orientation(orient);
            let first_pi = if orient != Orientation::Reversed { 0 } else { 1 };
            let add = if ei == 0 || e_ns[1] < e_ns[0] {
                0
            } else {
                split_counts[0]
            };
            let set_at = e_ns[ei] + add;
            let add_at = e_ns[ei] + 1 + add;
            let set_edge = if first_pi == 0 {
                part0.clone()
            } else {
                part1.clone()
            };
            let add_edge = if first_pi == 0 { part1 } else { part0 };
            wire_set_edge_composed(wire, set_at, &set_edge);
            let mut ins = add_edge;
            if wire.0.orientation() == Orientation::Reversed {
                ins.0.reverse();
            }
            wire_insert_edge_before(wire, add_at, &ins);
        }

        if remove_count == 2 {
            check_angle = true;
            let dummy_at = e_ns[0]
                + split_counts[0]
                + if e_ns[0] < e_ns[1] {
                    0
                } else {
                    split_counts[1]
                };
            fix_dummy_seam(wire, dummy_at, None);
            done = true;

            if split_counts[0] + split_counts[1] == 2 {
                e_ns[0] = e_ns[1];
                e_ns[1] += 1;
                continue;
            }
            if split_counts[0] == split_counts[1] {
                e_count -= 2;
                if e_ns[1] >= 3 {
                    e_ns[0] -= 1;
                    e_ns[1] -= 1;
                } else {
                    e_ns[0] = e_count;
                    e_ns[1] = 1;
                }
                check_angle = false;
            } else {
                e_count -= 1;
                if split_counts[0] != 0 {
                    e_ns[0] = if e_ns[0] <= e_count {
                        e_ns[0]
                    } else {
                        e_count
                    };
                } else if e_ns[1] >= 3 {
                    e_ns[0] -= 1;
                    e_ns[1] -= 1;
                } else {
                    e_ns[0] = e_count;
                    e_ns[1] = 1;
                }
            }
        } else {
            check_angle = false;
            e_count -= 1;
            let a_ri = if parts[0][0].is_none() { 1 } else { 0 };
            if split_counts[a_ri] != 0 {
                if a_ri == 0 {
                    if e_ns[1] >= 3 {
                        e_ns[0] -= 1;
                        e_ns[1] -= 1;
                    } else {
                        e_ns[0] = e_count;
                        e_ns[1] = 1;
                    }
                } else {
                    e_ns[0] = if e_ns[1] > 1 { e_ns[0] } else { e_count };
                }
            }
            let remove_at = e_ns[a_ri]
                + if a_ri != 0 || split_counts[0] == 0 {
                    0
                } else {
                    1
                };
            wire_remove_edge(wire, remove_at);
            done = true;
        }
        e_count = wire_edges_nb(wire);
    }
    done
}
