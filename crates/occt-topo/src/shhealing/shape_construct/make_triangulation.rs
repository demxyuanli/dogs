//! `ShapeConstruct_MakeTriangulation` (`ShapeConstruct_MakeTriangulation.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpAx3, GpDir, GpPln, GpPnt, GpVec, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::plane::GeomPlane;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, Shell, TopoShape, Vertex, Wire};
use crate::shhealing::shape_analysis_curve::is_planar_points;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::wire_self_inter_driver::check_self_intersection;
use crate::topo_tools::edges_of_wire;

/// `ShapeConstruct_MakeTriangulation`.
pub struct ShapeConstructMakeTriangulation {
    precision: f64,
    wire: Option<Wire>,
    shape: Option<TopoShape>,
}

impl ShapeConstructMakeTriangulation {
    /// `ShapeConstruct_MakeTriangulation(pnts, prec)` (`cxx:128-146`).
    pub fn from_points(pnts: &[GpPnt], prec: f64) -> Self {
        let precision = if prec > 0.0 { prec } else { CONFUSION };
        let mut s = Self {
            precision,
            wire: None,
            shape: None,
        };
        if let Some(wire) = make_closed_polygon(pnts) {
            s.wire = Some(wire);
            s.build();
        }
        s
    }

    /// `ShapeConstruct_MakeTriangulation(wire, prec)` (`cxx:150-156`).
    pub fn from_wire(wire: &Wire, prec: f64) -> Self {
        let precision = if prec > 0.0 { prec } else { CONFUSION };
        let mut s = Self {
            precision,
            wire: Some(wire.clone()),
            shape: None,
        };
        s.build();
        s
    }

    /// `Build` (`cxx:160-170`).
    pub fn build(&mut self) {
        if self.shape.is_some() {
            return;
        }
        if let Some(wire) = self.wire.clone() {
            self.triangulate(&wire);
        }
    }

    /// `IsDone` (`cxx:174-177`).
    pub fn is_done(&self) -> bool {
        self.shape.is_some()
    }

    /// Result shape (face or shell).
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `Triangulate` (`cxx:181-457`).
    fn triangulate(&mut self, wire: &Wire) {
        let the_edges = edges_of_wire(wire);
        let nb_edges = the_edges.len();
        if nb_edges < 4 {
            self.add_facet(wire);
            return;
        }

        let mut the_a_pnt = Vec::with_capacity(nb_edges);
        for e in &the_edges {
            let Some(v) = ShapeAnalysisEdge::first_vertex(e) else {
                return;
            };
            the_a_pnt.push(BRepTool::vertex_point(&v));
        }

        let mut norm = GpXyz::new(0.0, 0.0, 0.0);
        if is_planar_points(&the_a_pnt, &mut norm, self.precision) {
            self.add_facet(wire);
            return;
        }

        let mut the_segments: Vec<i32> = Vec::new();
        let mut cindex: i32 = 1;
        let mut seq_flag: i32 = 1;
        let mut llimits = [nb_edges as i32 + 1, nb_edges as i32 + 1];
        let mut rlimits = [0i32, 0i32];

        loop {
            let llimit = llimits[(seq_flag - 1) as usize];
            let mut rlimit = rlimits[(seq_flag - 1) as usize];
            if rlimit <= llimit {
                rlimit += nb_edges as i32;
            }
            if (rlimit - llimit) > (nb_edges as i32 - 2) {
                break;
            }

            let mut the_s_pnt: Vec<GpPnt> = Vec::new();
            let mut lindex = if cindex == 1 {
                nb_edges as i32
            } else {
                cindex - 1
            };
            let mut rindex = if cindex == nb_edges as i32 {
                1
            } else {
                cindex + 1
            };
            the_s_pnt.push(the_a_pnt[(lindex - 1) as usize]);
            the_s_pnt.push(the_a_pnt[(cindex - 1) as usize]);
            the_s_pnt.push(the_a_pnt[(rindex - 1) as usize]);

            let mut is_good = true;
            while is_good {
                cindex = if lindex == 1 {
                    nb_edges as i32
                } else {
                    lindex - 1
                };
                if cindex == rindex {
                    self.add_facet(wire);
                    return;
                }
                let mut cid = cindex;
                if rlimit > nb_edges as i32 && cid <= llimit {
                    cid += nb_edges as i32;
                }
                if cid > llimit && cid < rlimit {
                    is_good = false;
                }
                if is_good {
                    the_s_pnt.insert(0, the_a_pnt[(cindex - 1) as usize]);
                    is_good = is_right_contour(&the_s_pnt, self.precision);
                    if is_good {
                        lindex = cindex;
                    } else {
                        the_s_pnt.remove(0);
                    }
                }
            }

            is_good = true;
            while is_good {
                cindex = if rindex == nb_edges as i32 {
                    1
                } else {
                    rindex + 1
                };
                if cindex == lindex {
                    self.add_facet(wire);
                    return;
                }
                let mut cid = cindex;
                if rlimit > nb_edges as i32 && cid <= llimit {
                    cid += nb_edges as i32;
                }
                if cid > llimit && cid < rlimit {
                    is_good = false;
                }
                if is_good {
                    the_s_pnt.push(the_a_pnt[(cindex - 1) as usize]);
                    is_good = is_right_contour(&the_s_pnt, self.precision);
                    if is_good {
                        rindex = cindex;
                    } else {
                        the_s_pnt.pop();
                    }
                }
            }

            the_segments.push(lindex);
            the_segments.push(rindex);
            cindex = rindex;
            rlimits[(seq_flag - 1) as usize] = rindex;
            if llimit > nb_edges as i32 {
                llimits[(seq_flag - 1) as usize] = lindex;
            }
            seq_flag = if seq_flag == 1 { 2 } else { 1 };
        }

        let mut the_new_wire: Option<Wire> = None;
        let cindex_len = the_segments.len() as i32;
        if cindex_len % 4 == 0 && cindex_len > 0 {
            let the_base_norm = mean_normal(&the_a_pnt);
            let len = cindex_len / 2;
            let mut the_c1 = 0.0;
            let mut the_c2 = 0.0;
            for ii in 0..len {
                let mut lindex = the_segments[(ii * 2) as usize];
                let rindex = the_segments[(ii * 2 + 1) as usize];
                let seqlen = if rindex > lindex {
                    rindex - lindex + 1
                } else {
                    nb_edges as i32 - lindex + rindex + 1
                };
                let mut the_arr = Vec::with_capacity(seqlen as usize);
                for _ in 0..seqlen {
                    the_arr.push(the_a_pnt[(lindex - 1) as usize]);
                    lindex += 1;
                    if lindex > nb_edges as i32 {
                        lindex = 1;
                    }
                }
                let the_c = the_base_norm.dot(&mean_normal(&the_arr));
                if ii % 2 == 1 {
                    the_c2 += the_c;
                } else {
                    the_c1 += the_c;
                }
            }
            let best1 = if the_c1 > the_c2 { 0 } else { 2 };
            let builder = TopoBuilder::new();
            let len4 = cindex_len / 4;
            let special = len4 == 2
                && the_segments[best1 as usize]
                    == the_segments[(4 + best1 + 1) as usize]
                && the_segments[(best1 + 1) as usize]
                    == the_segments[(4 + best1) as usize];
            let mut the_sl_edge: Option<Edge> = None;
            let mut pindex = the_segments[((len4 - 1) * 4 + best1 + 1) as usize];
            for ii in 0..len4 {
                let lindex = the_segments[(ii * 4 + best1) as usize];
                let rindex = the_segments[(ii * 4 + best1 + 1) as usize];
                let the_l_edge = if special {
                    if let Some(ref sle) = the_sl_edge {
                        let mut e = sle.clone();
                        e.0.reverse();
                        e
                    } else {
                        make_bridge_edge(&the_edges, lindex, rindex)
                    }
                } else {
                    let e = make_bridge_edge(&the_edges, lindex, rindex);
                    the_sl_edge = Some(e.clone());
                    e
                };
                let mut facet_edges = Vec::new();
                let mut rev = the_l_edge.clone();
                rev.0.reverse();
                facet_edges.push(rev);
                let mut cur_edge = lindex;
                while cur_edge != rindex {
                    facet_edges.push(the_edges[(cur_edge - 1) as usize].clone());
                    cur_edge = if cur_edge == nb_edges as i32 {
                        1
                    } else {
                        cur_edge + 1
                    };
                }
                let facet_wire = builder.make_wire(&facet_edges);
                self.add_facet(&facet_wire);
                if !special {
                    let mut new_edges = if let Some(ref w) = the_new_wire {
                        edges_of_wire(w)
                    } else {
                        Vec::new()
                    };
                    let mut cur_edge = pindex;
                    while cur_edge != lindex {
                        new_edges.push(the_edges[(cur_edge - 1) as usize].clone());
                        cur_edge = if cur_edge == nb_edges as i32 {
                            1
                        } else {
                            cur_edge + 1
                        };
                    }
                    new_edges.push(the_l_edge);
                    the_new_wire = Some(builder.make_wire(&new_edges));
                    pindex = rindex;
                }
            }
        }

        if let Some(ref nw) = the_new_wire {
            self.triangulate(nw);
        }
    }

    /// `AddFacet` (`cxx:461-557`).
    fn add_facet(&mut self, wire: &Wire) {
        let edges = edges_of_wire(wire);
        if edges.is_empty() {
            return;
        }
        let mut pts = Vec::new();
        for e in &edges {
            let Some(v) = ShapeAnalysisEdge::first_vertex(e) else {
                continue;
            };
            pts.push(BRepTool::vertex_point(&v));
        }
        let nbp = pts.len();
        if nbp < 3 {
            return;
        }

        let mut max_mod = 0.0;
        let mut max_vec = GpXyz::new(0.0, 0.0, 0.0);
        let mut normal = GpXyz::new(0.0, 0.0, 0.0);
        for i in 0..nbp {
            let vb = *pts[i].xyz();
            let v1 = pts[if i + 1 == nbp { 0 } else { i + 1 }]
                .xyz()
                .subtracted(&vb);
            let c_mod = v1.square_modulus();
            if c_mod != 0.0 && c_mod > max_mod {
                max_mod = c_mod;
                max_vec = v1;
            }
            let v2 = pts[if i == 0 { nbp - 1 } else { i - 1 }]
                .xyz()
                .subtracted(&vb);
            let c_mod2 = v2.square_modulus();
            if c_mod2 != 0.0 && c_mod2 > max_mod {
                max_mod = c_mod2;
                max_vec = v2;
            }
            if v1.square_modulus() != 0.0 && v2.square_modulus() != 0.0 {
                normal = normal.add(&v1.crossed(&v2));
            }
        }
        if normal.square_modulus() == 0.0 {
            if max_mod == 0.0 {
                normal = GpXyz::new(0.0, 0.0, 1.0);
            } else if max_vec.x() != 0.0 {
                normal = GpXyz::new(-max_vec.y() / max_vec.x(), 1.0, 0.0);
            } else if max_vec.y() != 0.0 {
                normal = GpXyz::new(0.0, -max_vec.z() / max_vec.y(), 1.0);
            } else {
                normal = GpXyz::new(1.0, 0.0, 0.0);
            }
        }
        let Ok(pd) = GpDir::from_xyz(&normal) else {
            return;
        };
        let Some(pln) = plane_from_point_normal(pts[0], pd) else {
            return;
        };
        let plane = Arc::new(GeomPlane::new(pln));
        let builder = TopoBuilder::new();
        let face = builder.make_face_with_tolerance(plane, &[wire.clone()], CONFUSION);

        match self.shape.take() {
            None => {
                self.shape = Some(face.0);
            }
            Some(existing) if existing.shape_type() == ShapeType::Face => {
                let first = Face(existing);
                let mut shell = Shell::new();
                builder.add_face(&mut shell, &first);
                builder.add_face(&mut shell, &face);
                self.shape = Some(shell.0);
            }
            Some(existing) if existing.shape_type() == ShapeType::Shell => {
                let mut shell = Shell(existing);
                builder.add_face(&mut shell, &face);
                self.shape = Some(shell.0);
            }
            Some(other) => {
                self.shape = Some(other);
            }
        }
    }
}

fn plane_from_point_normal(p: GpPnt, n: GpDir) -> Option<GpPln> {
    let vx = if n.x().abs() < 0.9 {
        GpDir::new(1.0, 0.0, 0.0).ok()?
    } else {
        GpDir::new(0.0, 1.0, 0.0).ok()?
    };
    let ax = GpAx3::new(p, n, &vx).ok()?;
    Some(GpPln::new(ax))
}

fn make_closed_polygon(pnts: &[GpPnt]) -> Option<Wire> {
    if pnts.len() < 3 {
        return None;
    }
    let builder = TopoBuilder::new();
    let verts: Vec<Vertex> = pnts
        .iter()
        .map(|p| builder.make_vertex(*p, CONFUSION))
        .collect();
    let mut edges = Vec::new();
    for i in 0..pnts.len() {
        let j = (i + 1) % pnts.len();
        if pnts[i].distance(&pnts[j]) <= CONFUSION {
            return None;
        }
        edges.push(builder.make_edge_segment_with_vertices(
            &pnts[i],
            &pnts[j],
            &verts[i],
            &verts[j],
        ));
    }
    let mut w = builder.make_wire(&edges);
    w.0.set_closed(true);
    Some(w)
}

fn is_right_contour(pts: &[GpPnt], prec: f64) -> bool {
    if pts.len() < 4 {
        return true;
    }
    let mut norm = GpXyz::new(0.0, 0.0, 0.0);
    if !is_planar_points(pts, &mut norm, prec) {
        return false;
    }
    let Some(wire) = make_closed_polygon(pts) else {
        return false;
    };
    let mut center = GpXyz::new(0.0, 0.0, 0.0);
    for p in pts {
        center = center.add(p.xyz());
    }
    center = center.divide(pts.len() as f64);
    let Ok(pd) = GpDir::from_xyz(&norm) else {
        return false;
    };
    let Some(pln) = plane_from_point_normal(GpPnt::from_xyz(&center), pd) else {
        return false;
    };
    let plane = Arc::new(GeomPlane::new(pln));
    let face = TopoBuilder::new().make_face_with_tolerance(plane, &[wire.clone()], CONFUSION);
    !check_self_intersection(&wire, &face)
}

fn mean_normal(pts: &[GpPnt]) -> GpVec {
    if pts.len() < 3 {
        return GpVec::zero();
    }
    let mut the_center = GpXyz::new(0.0, 0.0, 0.0);
    for p in pts {
        the_center = the_center.add(p.xyz());
    }
    the_center = the_center.divide(pts.len() as f64);
    let mut the_norm = GpXyz::new(0.0, 0.0, 0.0);
    for i in 0..pts.len() {
        let v1 = GpVec::from_xyz(&pts[i].xyz().subtracted(&the_center));
        let v2 = GpVec::from_xyz(
            &pts[if i + 1 == pts.len() { 0 } else { i + 1 }]
                .xyz()
                .subtracted(&the_center),
        );
        the_norm = the_norm.add(v1.crossed(&v2).xyz());
    }
    let v = GpVec::from_xyz(&the_norm);
    if v.magnitude() <= CONFUSION {
        GpVec::zero()
    } else {
        v.normalized()
    }
}

fn make_bridge_edge(edges: &[Edge], lindex: i32, rindex: i32) -> Edge {
    let builder = TopoBuilder::new();
    let v1 = ShapeAnalysisEdge::first_vertex(&edges[(lindex - 1) as usize])
        .unwrap_or_else(|| builder.make_vertex(GpPnt::zero(), CONFUSION));
    let v2 = ShapeAnalysisEdge::first_vertex(&edges[(rindex - 1) as usize])
        .unwrap_or_else(|| builder.make_vertex(GpPnt::zero(), CONFUSION));
    let p1 = BRepTool::vertex_point(&v1);
    let p2 = BRepTool::vertex_point(&v2);
    builder.make_edge_segment_with_vertices(&p1, &p2, &v1, &v2)
}
