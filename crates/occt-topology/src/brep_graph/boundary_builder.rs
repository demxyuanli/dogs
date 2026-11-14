//! `BRepGraphInc_BoundaryBuilder` — natural UV-bound wire synthesis.
//!
//! Source: `BRepGraphInc_BoundaryBuilder.pxx` (`BuildSurfaceBoundary`).

use std::sync::Arc;

use occt_core::gp::{GpDir2d, GpPnt, GpPnt2d};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::curve::Curve;
use occt_geom::surface::Surface;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::line::Geom2dLine;

use super::parity_orientation::ParityOrientation;

/// `SurfaceBoundaryVertex`.
#[derive(Clone, Debug)]
pub struct SurfaceBoundaryVertex {
    pub point: GpPnt,
}

/// `SurfaceBoundaryEdge`.
#[derive(Clone)]
pub struct SurfaceBoundaryEdge {
    pub start_vertex: usize,
    pub end_vertex: usize,
    pub curve3d: Option<Arc<dyn Curve>>,
    pub first: f64,
    pub last: f64,
    pub is_degenerate: bool,
}

/// `SurfaceBoundaryCoEdge`.
#[derive(Clone)]
pub struct SurfaceBoundaryCoEdge {
    pub edge_index: usize,
    pub orientation: ParityOrientation,
    pub pcurve: Option<Arc<dyn Curve2d>>,
    pub first: f64,
    pub last: f64,
}

/// `SurfaceBoundary`.
#[derive(Clone, Default)]
pub struct SurfaceBoundary {
    pub vertices: Vec<SurfaceBoundaryVertex>,
    pub edges: Vec<SurfaceBoundaryEdge>,
    pub coedges: Vec<SurfaceBoundaryCoEdge>,
}

fn is_full_period(
    surface: &dyn Surface,
    u_period: bool,
    first: f64,
    last: f64,
    tolerance: f64,
) -> bool {
    if u_period && !surface.is_u_periodic() {
        return false;
    }
    if !u_period && !surface.is_v_periodic() {
        return false;
    }
    let period = if u_period {
        surface.u_period()
    } else {
        surface.v_period()
    };
    ((last - first).abs() - period).abs() <= tolerance
}

fn add_surface_vertex(boundary: &mut SurfaceBoundary, point: GpPnt, tolerance: f64) -> usize {
    let tol2 = tolerance * tolerance;
    for (idx, v) in boundary.vertices.iter().enumerate() {
        if v.point.square_distance(&point) <= tol2 {
            return idx;
        }
    }
    boundary.vertices.push(SurfaceBoundaryVertex { point });
    boundary.vertices.len() - 1
}

fn is_degenerate_iso_curve(curve: Option<&Arc<dyn Curve>>, tolerance: f64) -> bool {
    let Some(c) = curve else {
        return false;
    };
    match c.circle_radius() {
        Some(r) => r <= tolerance,
        None => false,
    }
}

fn add_surface_edge(
    boundary: &mut SurfaceBoundary,
    start_vertex: usize,
    end_vertex: usize,
    curve: Option<Arc<dyn Curve>>,
    first: f64,
    last: f64,
    is_degenerate: bool,
) -> usize {
    boundary.edges.push(SurfaceBoundaryEdge {
        start_vertex,
        end_vertex,
        curve3d: curve,
        first,
        last,
        is_degenerate,
    });
    boundary.edges.len() - 1
}

fn add_surface_coedge(
    boundary: &mut SurfaceBoundary,
    edge_index: usize,
    orientation: ParityOrientation,
    pcurve: Arc<dyn Curve2d>,
    first: f64,
    last: f64,
) {
    boundary.coedges.push(SurfaceBoundaryCoEdge {
        edge_index,
        orientation,
        pcurve: Some(pcurve),
        first,
        last,
    });
}

fn iso_line2d(origin: GpPnt2d, dir: (f64, f64)) -> Arc<dyn Curve2d> {
    let d = GpDir2d::new(dir.0, dir.1).unwrap_or_else(|_| GpDir2d::new(1.0, 0.0).unwrap());
    Arc::new(Geom2dLine::from_pnt_dir(origin, d))
}

/// `BuildSurfaceBoundary` (`pxx:152-284`).
pub fn build_surface_boundary(
    boundary: &mut SurfaceBoundary,
    surface: &dyn Surface,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
    tolerance: f64,
) -> bool {
    boundary.vertices.clear();
    boundary.edges.clear();
    boundary.coedges.clear();

    let a_tol = tolerance.max(CONFUSION);
    let period_tol = PCONFUSION;

    let is_u_closed = is_full_period(surface, true, u_min, u_max, period_tol);
    let is_v_closed = is_full_period(surface, false, v_min, v_max, period_tol);

    let v00 = add_surface_vertex(boundary, surface.d0(u_min, v_min), a_tol);
    let mut v10 = add_surface_vertex(boundary, surface.d0(u_max, v_min), a_tol);
    let mut v11 = add_surface_vertex(boundary, surface.d0(u_max, v_max), a_tol);
    let mut v01 = add_surface_vertex(boundary, surface.d0(u_min, v_max), a_tol);

    if is_u_closed {
        v10 = v00;
        v11 = v01;
    }
    if is_v_closed {
        v01 = v00;
        v11 = v10;
    }

    let bottom_curve = surface.v_iso_curve(v_min);
    let right_curve = surface.u_iso_curve(u_max);
    let top_curve = surface.v_iso_curve(v_max);
    let left_curve = surface.u_iso_curve(u_min);

    let bottom_degen = is_degenerate_iso_curve(bottom_curve.as_ref(), a_tol);
    let right_degen = is_degenerate_iso_curve(right_curve.as_ref(), a_tol);
    let top_degen = is_degenerate_iso_curve(top_curve.as_ref(), a_tol);
    let left_degen = is_degenerate_iso_curve(left_curve.as_ref(), a_tol);

    let bottom_edge = add_surface_edge(
        boundary,
        v00,
        v10,
        bottom_curve,
        u_min,
        u_max,
        bottom_degen,
    );
    let mut right_edge = 0usize;
    if !is_u_closed {
        right_edge = add_surface_edge(
            boundary,
            v10,
            v11,
            right_curve,
            v_min,
            v_max,
            right_degen,
        );
    }
    let mut top_edge = 0usize;
    if !is_v_closed {
        top_edge = add_surface_edge(boundary, v01, v11, top_curve, u_min, u_max, top_degen);
    }
    let left_edge = add_surface_edge(
        boundary,
        v00,
        v01,
        left_curve,
        v_min,
        v_max,
        left_degen,
    );

    add_surface_coedge(
        boundary,
        bottom_edge,
        ParityOrientation::forward(),
        iso_line2d(GpPnt2d::new(u_min, v_min), (1.0, 0.0)),
        u_min,
        u_max,
    );

    if !is_u_closed {
        add_surface_coedge(
            boundary,
            right_edge,
            ParityOrientation::forward(),
            iso_line2d(GpPnt2d::new(u_max, v_min), (0.0, 1.0)),
            v_min,
            v_max,
        );
    } else {
        add_surface_coedge(
            boundary,
            left_edge,
            ParityOrientation::forward(),
            iso_line2d(GpPnt2d::new(u_min, v_min), (0.0, 1.0)),
            v_min,
            v_max,
        );
    }

    if !is_v_closed {
        add_surface_coedge(
            boundary,
            top_edge,
            ParityOrientation::reversed(),
            iso_line2d(GpPnt2d::new(u_min, v_max), (1.0, 0.0)),
            u_min,
            u_max,
        );
    } else {
        add_surface_coedge(
            boundary,
            bottom_edge,
            ParityOrientation::reversed(),
            iso_line2d(GpPnt2d::new(u_min, v_max), (1.0, 0.0)),
            u_min,
            u_max,
        );
    }

    if !is_u_closed {
        add_surface_coedge(
            boundary,
            left_edge,
            ParityOrientation::reversed(),
            iso_line2d(GpPnt2d::new(u_min, v_min), (0.0, 1.0)),
            v_min,
            v_max,
        );
    } else {
        add_surface_coedge(
            boundary,
            left_edge,
            ParityOrientation::reversed(),
            iso_line2d(GpPnt2d::new(u_max, v_min), (0.0, 1.0)),
            v_min,
            v_max,
        );
    }

    !boundary.vertices.is_empty() && !boundary.edges.is_empty() && !boundary.coedges.is_empty()
}
