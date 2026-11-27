//! Hidden-line removal and projection helpers.
//!
//! [`wireframe_projection`] uses the translated `HLRBRep_Algo` / `HLRBRep_HLRToShape`
//! pipeline. The mesh functions remain available for SVG face-fill and other
//! tessellated rendering tasks; they are not used for exact edge visibility.

use occt_core::gp::{GpAx2, GpDir, GpPnt};
use occt_core::gp::{GpVec, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::gcpnts_quasi_uniform_deflection::QuasiUniformDeflection2d;
use occt_topo::abs::ShapeType;
use occt_topo::topo_tools::explorer_shapes;
use occt_topo::mesh::ShapeMesh;
use std::sync::Arc;

use crate::hlr_algo::HlrAlgoProjector;
use crate::hlrbrep_algo::HlrBRepAlgo;
use crate::hlrbrep_hlr_to_shape::HlrBRepHlrToShape;

/// A vertex projected onto the view plane. `z` is the depth along the view
/// direction; `x`/`y` are the view-plane coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProjectedPoint {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

/// A triangle in the projected mesh. `a`/`b`/`c` index into
/// [`ProjectedMesh::points`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProjectedTriangle {
    pub a: usize,
    pub b: usize,
    pub c: usize,
    /// Average depth (view-axis coordinate) of the three vertices.
    pub depth: f64,
    /// View-axis component of the triangle normal (`normal · view_dir`).
    /// Negative ⇒ facing the viewer; positive ⇒ back-facing.
    pub normal_z: f64,
}

/// A mesh projected onto the plane perpendicular to the view direction.
#[derive(Debug, Clone)]
pub struct ProjectedMesh {
    pub points: Vec<ProjectedPoint>,
    pub triangles: Vec<ProjectedTriangle>,
}

/// Project `mesh` onto the plane perpendicular to `view_dir`.
///
/// An orthonormal basis `(u, v, n)` is built with `n = normalize(view_dir)`;
/// each vertex maps to `(x, y, z) = (p·u, p·v, p·n)`. Triangles whose normal
/// points away from the viewer (`normal · view_dir > 0`) are backface-culled;
/// `depth` is the average of the three projected `z` values.
pub fn orthographic_project(mesh: &ShapeMesh, view_dir: &GpVec) -> ProjectedMesh {
    let n = view_dir.normalized().coord;
    let (u, v) = orthonormal_basis(n);

    let points: Vec<ProjectedPoint> = mesh
        .vertices
        .iter()
        .map(|p| ProjectedPoint {
            x: p.coord.dot(&u),
            y: p.coord.dot(&v),
            z: p.coord.dot(&n),
        })
        .collect();

    let triangles = mesh
        .triangles
        .iter()
        .filter_map(|t| {
            let pa = mesh.vertices[t.n0].coord;
            let pb = mesh.vertices[t.n1].coord;
            let pc = mesh.vertices[t.n2].coord;
            let normal = pb.subtracted(&pa).crossed(&pc.subtracted(&pa));
            let normal_z = normal.dot(&n);
            if normal_z > 0.0 {
                return None; // back-facing → cull
            }
            let depth = (points[t.n0].z + points[t.n1].z + points[t.n2].z) / 3.0;
            Some(ProjectedTriangle { a: t.n0, b: t.n1, c: t.n2, depth, normal_z })
        })
        .collect();

    ProjectedMesh { points, triangles }
}

/// Build an orthonormal basis `(u, v, n)` with `u × v = n`.
fn orthonormal_basis(n: GpXyz) -> (GpXyz, GpXyz) {
    if n.square_modulus() < 1e-30 {
        return (GpXyz::new(1.0, 0.0, 0.0), GpXyz::new(0.0, 1.0, 0.0));
    }
    let n = n.normalized();
    // Pick a reference axis not parallel to n, then u = ref × n, v = n × u.
    let reference = if n.z.abs() < 0.9 {
        GpXyz::new(0.0, 0.0, 1.0)
    } else {
        GpXyz::new(1.0, 0.0, 0.0)
    };
    let u = reference.crossed(&n).normalized();
    let v = n.crossed(&u);
    (u, v)
}

/// Triangle indices sorted far-to-near by depth (painter's algorithm).
pub fn painter_sort(mesh: &ProjectedMesh) -> Vec<usize> {
    let mut indices: Vec<usize> = (0..mesh.triangles.len()).collect();
    indices.sort_by(|&a, &b| {
        mesh.triangles[b]
            .depth
            .partial_cmp(&mesh.triangles[a].depth)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    indices
}

#[derive(Debug, Clone, Copy)]
struct Bounds2d {
    min_x: f64,
    min_y: f64,
    max_x: f64,
    max_y: f64,
}

impl Bounds2d {
    fn segment(a: &ProjectedPoint, b: &ProjectedPoint) -> Self {
        if ![a.x, a.y, b.x, b.y].into_iter().all(f64::is_finite) {
            return Self::infinite();
        }
        Self {
            min_x: a.x.min(b.x),
            min_y: a.y.min(b.y),
            max_x: a.x.max(b.x),
            max_y: a.y.max(b.y),
        }
    }

    fn triangle(mesh: &ProjectedMesh, tri: &ProjectedTriangle, tol: f64) -> Self {
        let a = &mesh.points[tri.a];
        let b = &mesh.points[tri.b];
        let c = &mesh.points[tri.c];
        let mut bounds = Self {
            min_x: a.x.min(b.x).min(c.x),
            min_y: a.y.min(b.y).min(c.y),
            max_x: a.x.max(b.x).max(c.x),
            max_y: a.y.max(b.y).max(c.y),
        };
        if ![a.x, a.y, b.x, b.y, c.x, c.y, tol]
            .into_iter()
            .all(f64::is_finite)
        {
            return Self::infinite();
        }
        let min_edge = (a.x - b.x)
            .hypot(a.y - b.y)
            .min((b.x - c.x).hypot(b.y - c.y))
            .min((c.x - a.x).hypot(c.y - a.y));
        if min_edge <= f64::MIN_POSITIVE {
            // Degenerate triangles can pass the inclusive cross-product test
            // for points outside their geometric bounds.
            return Self::infinite();
        }
        // point_in_triangle compares cross products to tol, so conservatively
        // expand by the corresponding maximum point-to-edge distance.
        let scale = bounds
            .min_x
            .abs()
            .max(bounds.max_x.abs())
            .max(bounds.min_y.abs())
            .max(bounds.max_y.abs())
            .max(1.0);
        let margin = tol.abs() / min_edge + 8.0 * f64::EPSILON * scale;
        if !margin.is_finite() {
            return Self::infinite();
        }
        bounds.min_x -= margin;
        bounds.min_y -= margin;
        bounds.max_x += margin;
        bounds.max_y += margin;
        bounds
    }

    fn infinite() -> Self {
        Self {
            min_x: f64::NEG_INFINITY,
            min_y: f64::NEG_INFINITY,
            max_x: f64::INFINITY,
            max_y: f64::INFINITY,
        }
    }

    fn overlaps(self, other: Self) -> bool {
        !(self.max_x < other.min_x
            || other.max_x < self.min_x
            || self.max_y < other.min_y
            || other.max_y < self.min_y)
    }

    fn union(self, other: Self) -> Self {
        Self {
            min_x: self.min_x.min(other.min_x),
            min_y: self.min_y.min(other.min_y),
            max_x: self.max_x.max(other.max_x),
            max_y: self.max_y.max(other.max_y),
        }
    }

    fn centroid(self, axis: usize) -> f64 {
        if axis == 0 {
            0.5 * (self.min_x + self.max_x)
        } else {
            0.5 * (self.min_y + self.max_y)
        }
    }
}

#[derive(Debug, Clone, Copy)]
struct TriangleAabbNode {
    bounds: Bounds2d,
    left: Option<usize>,
    right: Option<usize>,
    triangle: Option<usize>,
}

#[derive(Debug, Default)]
struct TriangleAabbTree {
    nodes: Vec<TriangleAabbNode>,
    root: Option<usize>,
}

impl TriangleAabbTree {
    fn new(boxes: &[Bounds2d]) -> Self {
        let mut tree = Self::default();
        if !boxes.is_empty() {
            let mut order: Vec<_> = (0..boxes.len()).collect();
            tree.root = Some(Self::build_node(&mut order, boxes, &mut tree.nodes));
        }
        tree
    }

    fn build_node(
        order: &mut [usize],
        boxes: &[Bounds2d],
        nodes: &mut Vec<TriangleAabbNode>,
    ) -> usize {
        let mut bounds = boxes[order[0]];
        for &index in &order[1..] {
            bounds = bounds.union(boxes[index]);
        }
        if order.len() == 1 {
            nodes.push(TriangleAabbNode {
                bounds,
                left: None,
                right: None,
                triangle: Some(order[0]),
            });
            return nodes.len() - 1;
        }

        let axis = usize::from((bounds.max_y - bounds.min_y) > (bounds.max_x - bounds.min_x));
        order.sort_by(|&a, &b| {
            boxes[a]
                .centroid(axis)
                .partial_cmp(&boxes[b].centroid(axis))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let mid = order.len() / 2;
        let (left_order, right_order) = order.split_at_mut(mid);
        let left = Self::build_node(left_order, boxes, nodes);
        let right = Self::build_node(right_order, boxes, nodes);
        nodes.push(TriangleAabbNode {
            bounds,
            left: Some(left),
            right: Some(right),
            triangle: None,
        });
        nodes.len() - 1
    }

    fn select(&self, query: Bounds2d) -> Vec<usize> {
        let mut selected = Vec::new();
        let Some(root) = self.root else {
            return selected;
        };
        let mut stack = vec![root];
        while let Some(index) = stack.pop() {
            let node = self.nodes[index];
            if !node.bounds.overlaps(query) {
                continue;
            }
            if let Some(triangle) = node.triangle {
                selected.push(triangle);
            } else {
                if let Some(left) = node.left {
                    stack.push(left);
                }
                if let Some(right) = node.right {
                    stack.push(right);
                }
            }
        }
        selected
    }
}

/// Visible 2D edge segments of the projected mesh.
///
/// Walks triangles front-to-back (the reverse of [`painter_sort`]). A triangle
/// edge is emitted unless a nearer, already-visited triangle's projected area
/// contains both of its endpoints. `tol` is the tolerance for the
/// point-in-triangle test and for discarding degenerate (zero-length) edges.
///
/// ponytail: conservative segment test — a partial occlusion (an edge crosses
/// a nearer triangle but leaves it) is not detected; upgrade to a
/// segment-clipping pass if partial overlaps matter.
pub fn visible_edges(mesh: &ProjectedMesh, tol: f64) -> Vec<((f64, f64), (f64, f64))> {
    let order = painter_sort(mesh); // far → near
    let near_order: Vec<usize> = order.iter().rev().copied().collect();
    let mut near_rank = vec![0usize; mesh.triangles.len()];
    for (rank, &triangle) in near_order.iter().enumerate() {
        near_rank[triangle] = rank;
    }
    let bounds: Vec<_> = mesh
        .triangles
        .iter()
        .map(|tri| Bounds2d::triangle(mesh, tri, tol))
        .collect();
    let tree = TriangleAabbTree::new(&bounds);
    let mut out = Vec::new();

    for (rank, &ti) in near_order.iter().enumerate() {
        let tri = &mesh.triangles[ti];
        for (i, j) in [(tri.a, tri.b), (tri.b, tri.c), (tri.c, tri.a)] {
            let p = &mesh.points[i];
            let q = &mesh.points[j];
            if (p.x - q.x).hypot(p.y - q.y) <= tol {
                continue; // degenerate edge (edge-on triangle)
            }
            let edge_bounds = Bounds2d::segment(p, q);
            let covered = tree.select(edge_bounds).into_iter().any(|nj| {
                if near_rank[nj] >= rank {
                    return false;
                }
                let nt = &mesh.triangles[nj];
                point_in_triangle(&mesh.points, nt, p, tol)
                    && point_in_triangle(&mesh.points, nt, q, tol)
            });
            if !covered {
                out.push(((p.x, p.y), (q.x, q.y)));
            }
        }
    }
    out
}

/// Point-in-triangle test in view-plane coordinates, inclusive within `tol`.
fn point_in_triangle(
    points: &[ProjectedPoint],
    tri: &ProjectedTriangle,
    p: &ProjectedPoint,
    tol: f64,
) -> bool {
    let a = (points[tri.a].x, points[tri.a].y);
    let b = (points[tri.b].x, points[tri.b].y);
    let c = (points[tri.c].x, points[tri.c].y);
    let d1 = cross2d(a, b, p.x, p.y);
    let d2 = cross2d(b, c, p.x, p.y);
    let d3 = cross2d(c, a, p.x, p.y);
    let has_neg = d1 < -tol || d2 < -tol || d3 < -tol;
    let has_pos = d1 > tol || d2 > tol || d3 > tol;
    !(has_neg && has_pos)
}

/// 2D cross product of `(b − a)` with `(p − a)`.
fn cross2d(a: (f64, f64), b: (f64, f64), px: f64, py: f64) -> f64 {
    (b.0 - a.0) * (py - a.1) - (b.1 - a.1) * (px - a.0)
}

/// Run OCCT's exact BRep hidden-line algorithm and return visible projected
/// edge polylines as line segments. `deflection` controls the output curve
/// tessellation only; it does not affect HLR classification.
pub fn wireframe_projection(
    shape: &occt_topo::shape::TopoShape,
    view_dir: &GpVec,
    deflection: f64,
) -> Vec<((f64, f64), (f64, f64))> {
    wireframe_projection_many(std::slice::from_ref(shape), view_dir, deflection)
}

/// Run OCCT HLR over several shapes together, so occlusion is resolved across
/// shape boundaries as it is when multiple shapes are loaded into one algo.
pub fn wireframe_projection_many(
    shapes: &[occt_topo::shape::TopoShape],
    view_dir: &GpVec,
    deflection: f64,
) -> Vec<((f64, f64), (f64, f64))> {
    if shapes.is_empty() {
        return Vec::new();
    }
    let n = view_dir.normalized().coord;
    if n.square_modulus() <= f64::MIN_POSITIVE {
        return Vec::new();
    }
    let (u, _) = orthonormal_basis(n);
    let (Ok(axis), Ok(x_axis)) = (
        GpDir::new(n.x, n.y, n.z),
        GpDir::new(u.x, u.y, u.z),
    ) else {
        return Vec::new();
    };
    let Ok(ax2) = GpAx2::new(GpPnt::new(0.0, 0.0, 0.0), axis, x_axis) else {
        return Vec::new();
    };
    let Ok(projector) = HlrAlgoProjector::from_ax2(&ax2) else {
        return Vec::new();
    };

    let mut algo = HlrBRepAlgo::new();
    algo.base_mut().set_projector(Arc::new(projector));
    for shape in shapes {
        algo.add(shape, 0);
    }
    if algo.base_mut().update().is_err() {
        return Vec::new();
    }
    algo.base_mut().hide();
    let mut result = HlrBRepHlrToShape::new(HlrBRepAlgo::from(&algo));
    let visible_compounds = [
        result.v_compound(),
        result.rg1_line_v_compound(),
        result.rgn_line_v_compound(),
    ];
    if visible_compounds.iter().all(Option::is_none) {
        return Vec::new();
    }

    let mut segments = Vec::new();
    for edge in visible_compounds
        .iter()
        .filter_map(Option::as_ref)
        .flat_map(|compound| explorer_shapes(compound, ShapeType::Edge))
    {
        // HLRToShape deliberately emits 2D edges with a null 3D curve, so read
        // their pcurve representation directly from the edge TShape.
        let (curve, range) = {
            let ts = edge.tshape.read().expect("poisoned TShape lock");
            let Some(pcurves) = ts.edge_pcurves() else { continue };
            let Some((key, curves)) = pcurves.curves.iter().next() else { continue };
            let Some(curve) = curves.first() else { continue };
            (curve.clone(), pcurves.ranges.get(key).copied())
        };
        let (first, last) = range.unwrap_or((curve.first_parameter(), curve.last_parameter()));
        if !first.is_finite() || !last.is_finite() || first == last { continue; }
        let curve_deflection = if deflection.is_finite() && deflection > 0.0 {
            deflection
        } else {
            CONFUSION
        };
        let mut discretizer = QuasiUniformDeflection2d::new();
        discretizer.initialize(curve.as_ref(), curve_deflection, first, last, 0);
        if discretizer.is_done() && discretizer.nb_points() >= 2 {
            let mut previous = discretizer.value(1).expect("point count checked");
            for i in 2..=discretizer.nb_points() {
                let current = discretizer.value(i).expect("point count checked");
                segments.push(((previous.x(), previous.y()), (current.x(), current.y())));
                previous = current;
            }
        }
    }
    segments
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_core::gp::GpPnt;
    use occt_core::poly::triangulation::Triangle;

    fn box_mesh() -> ShapeMesh {
        occt_topo::mesh::mesh_box((GpPnt::new(0.0, 0.0, 0.0), GpPnt::new(1.0, 1.0, 1.0)))
    }

    #[test]
    fn box_along_z_backface_culls_front_face() {
        let pm = orthographic_project(&box_mesh(), &GpVec::new(0.0, 0.0, 1.0));
        // 12 input triangles; the two +Z (front) triangles are culled. The
        // four side faces are edge-on (normal_z == 0) and survive.
        assert_eq!(pm.triangles.len(), 10);
        // No surviving triangle faces the viewer.
        assert!(pm.triangles.iter().all(|t| t.normal_z <= 0.0));
        // The culled triangles are exactly the two +Z ones.
        assert_eq!(
            pm.triangles.iter().filter(|t| t.normal_z < 0.0).count(),
            2,
            "only the -Z face is strictly front-facing"
        );
    }

    #[test]
    fn visible_edges_of_single_triangle() {
        // Triangle in the z=0 plane wound to face -Z, so it survives a +Z view.
        let mesh = ShapeMesh {
            vertices: vec![
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(0.0, 1.0, 0.0),
                GpPnt::new(1.0, 0.0, 0.0),
            ],
            triangles: vec![Triangle::new(0, 1, 2)],
            source_shape: occt_topo::abs::ShapeType::Face,
        };
        let pm = orthographic_project(&mesh, &GpVec::new(0.0, 0.0, 1.0));
        assert_eq!(pm.triangles.len(), 1);
        let edges = visible_edges(&pm, 1e-9);
        assert_eq!(edges.len(), 3);
    }

    #[test]
    fn painter_sort_orders_by_depth() {
        // Two -Z-facing triangles at z=0 and z=2 (both survive a +Z view).
        let mesh = ShapeMesh {
            vertices: vec![
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(0.0, 1.0, 0.0),
                GpPnt::new(1.0, 0.0, 0.0),
                GpPnt::new(0.0, 0.0, 2.0),
                GpPnt::new(0.0, 1.0, 2.0),
                GpPnt::new(1.0, 0.0, 2.0),
            ],
            triangles: vec![
                Triangle::new(0, 1, 2), // depth 0 (near)
                Triangle::new(3, 4, 5), // depth 2 (far)
            ],
            source_shape: occt_topo::abs::ShapeType::Face,
        };
        let pm = orthographic_project(&mesh, &GpVec::new(0.0, 0.0, 1.0));
        assert_eq!(pm.triangles.len(), 2);
        let order = painter_sort(&pm);
        // Far-to-near: triangle 1 (z=2) first, triangle 0 (z=0) last.
        assert!(pm.triangles[order[0]].depth >= pm.triangles[order[1]].depth);
        assert_eq!(order, vec![1, 0]);
    }

    #[test]
    fn wireframe_projection_of_box_nonempty() {
        let box_shape = occt_topo::primitives::BRepPrimBox::make_box(1.0, 1.0, 1.0).solid;
        let edges = wireframe_projection(&box_shape, &GpVec::new(0.0, 0.0, 1.0), 0.25);
        assert!(!edges.is_empty());
    }
}
