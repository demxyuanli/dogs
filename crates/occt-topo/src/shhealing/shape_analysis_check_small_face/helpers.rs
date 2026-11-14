//! Shared helpers for `ShapeAnalysis_CheckSmallFace`.

use occt_core::gp::GpPnt;
use occt_core::precision::Precision;
use occt_geom::Surface;
pub(super) fn min_max_pnt(
    p: &GpPnt,
    nb: &mut i32,
    minx: &mut f64,
    miny: &mut f64,
    minz: &mut f64,
    maxx: &mut f64,
    maxy: &mut f64,
    maxz: &mut f64,
) {
    let (x, y, z) = (p.x(), p.y(), p.z());
    if *nb < 1 {
        *minx = x;
        *maxx = x;
        *miny = y;
        *maxy = y;
        *minz = z;
        *maxz = z;
    } else {
        *minx = minx.min(x);
        *maxx = maxx.max(x);
        *miny = miny.min(y);
        *maxy = maxy.max(y);
        *minz = minz.min(z);
        *maxz = maxz.max(z);
    }
    *nb += 1;
}

pub(super) fn min_max_small(
    minx: f64,
    miny: f64,
    minz: f64,
    maxx: f64,
    maxy: f64,
    maxz: f64,
    toler: f64,
) -> bool {
    let dx = maxx - minx;
    let dy = maxy - miny;
    let dz = maxz - minz;
    (dx <= toler || Precision::is_infinite(dx))
        && (dy <= toler || Precision::is_infinite(dy))
        && (dz <= toler || Precision::is_infinite(dz))
}

pub(super) fn surface_poles(surf: &dyn Surface) -> Option<(usize, usize, Vec<GpPnt>)> {
    if let Some(rows) = surf.bspline_surface_poles() {
        let nbu = rows.len();
        let nbv = rows.first()?.len();
        let mut grid = Vec::with_capacity(nbu * nbv);
        for row in rows {
            grid.extend_from_slice(row);
        }
        return Some((nbu, nbv, grid));
    }
    if let Some((poles, nbu, nbv)) = surf.bezier_control_grid() {
        return Some((nbu, nbv, poles));
    }
    None
}

pub(super) fn is_elementary_surface(surf: &dyn Surface) -> bool {
    surf.gp_pln().is_some()
        || surf.gp_cylinder().is_some()
        || surf.gp_cone().is_some()
        || surf.gp_sphere().is_some()
        || surf.gp_torus().is_some()
}

pub(super) fn iso_stat(
    poles: &[GpPnt],
    nbu: usize,
    nbv: usize,
    uorv: i32,
    rank: usize,
    tolpin: f64,
    toler: f64,
) -> i32 {
    let mut np = 0i32;
    let mut xmin = 0.0;
    let mut ymin = 0.0;
    let mut zmin = 0.0;
    let mut xmax = 0.0;
    let mut ymax = 0.0;
    let mut zmax = 0.0;
    if uorv == 1 {
        if rank == 0 || rank > nbu {
            return 0;
        }
        for i in 0..nbv {
            min_max_pnt(
                &poles[(rank - 1) * nbv + i],
                &mut np,
                &mut xmin,
                &mut ymin,
                &mut zmin,
                &mut xmax,
                &mut ymax,
                &mut zmax,
            );
        }
    } else {
        if rank == 0 || rank > nbv {
            return 0;
        }
        for i in 0..nbu {
            min_max_pnt(
                &poles[i * nbv + (rank - 1)],
                &mut np,
                &mut xmin,
                &mut ymin,
                &mut zmin,
                &mut xmax,
                &mut ymax,
                &mut zmax,
            );
        }
    }
    if min_max_small(xmin, ymin, zmin, xmax, ymax, zmax, tolpin) {
        return 0;
    }
    if min_max_small(xmin, ymin, zmin, xmax, ymax, zmax, toler) {
        return 1;
    }
    2
}

pub(super) fn check_poles(poles: &[GpPnt], nbu: usize, nbv: usize, uorv: i32, rank: usize) -> bool {
    if uorv == 1 {
        if rank == 0 || rank > nbu || nbv < 2 {
            return false;
        }
        for i in 0..nbv - 1 {
            let a = &poles[(rank - 1) * nbv + i];
            let b = &poles[(rank - 1) * nbv + i + 1];
            if a.is_equal_with_tolerance(b, 1e-15) {
                return true;
            }
        }
    } else {
        if rank == 0 || rank > nbv || nbu < 2 {
            return false;
        }
        for i in 0..nbu - 1 {
            let a = &poles[i * nbv + (rank - 1)];
            let b = &poles[(i + 1) * nbv + (rank - 1)];
            if a.is_equal_with_tolerance(b, 1e-15) {
                return true;
            }
        }
    }
    false
}

pub(super) fn twisted_norm(x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64) -> f64 {
    x1 * x2 + y1 * y2 + z1 * z2
}

