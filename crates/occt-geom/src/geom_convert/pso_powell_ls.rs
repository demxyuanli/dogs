//! Shared `math_PSO` + `math_Powell` solve used by
//! `GeomConvert_SurfToAnaSurf::GetCylByLS` and
//! `ShapeAnalysis_CanonicalRecognition::GetSurfaceByLS`.

use occt_core::gp::{GpAx3, GpDir, GpPln, GpPnt};
use occt_core::precision::CONFUSION;
use occt_math::{MathMatrix, MathMultipleVarFunction, MathVector, Powell, Pso};

/// Run PSO then optional Powell refinement on `func`.
///
/// Mirrors `GetSurfaceByLS` (`ShapeAnalysis_CanonicalRecognition.cxx:884-927`)
/// and `GetCylByLS` (`GeomConvert_SurfToAnaSurf.cxx:297-338`).
///
/// When `perp_to_axis` is `Some(dir)`, the first three Powell search directions
/// are set to the plane frame of `pos` (cylinder/cone location search).
pub fn pso_powell_perform(
    func: &dyn MathMultipleVarFunction,
    start: &mut MathVector,
    f_bnd: &MathVector,
    l_bnd: &MathVector,
    perp_to_axis: Option<(GpPnt, GpDir)>,
) {
    let nb = start.len();
    let mut steps = MathVector::new(1, nb);
    let nb_int = 10.0;
    for i in 1..=nb {
        steps.set_value(i, (l_bnd.value(i) - f_bnd.value(i)) / nb_int);
    }
    let mut pso = Pso::new(f_bnd.clone(), l_bnd.clone(), steps.clone(), 32, 100);
    let mut ls_dist = 0.0;
    pso.perform(func, &steps, &mut ls_dist, start, 100);

    let mut dir_matrix = MathMatrix::new(1, nb, 1, nb);
    for i in 1..=nb {
        dir_matrix.set_value(i, i, 1.0);
    }
    if let Some((loc, dir)) = perp_to_axis {
        let Ok(pos) = GpAx3::from_point_dir(loc, dir) else {
            return;
        };
        let pln = GpPln::new(pos);
        let a_u = *pln.position().x_direction();
        let a_v = *pln.position().y_direction();
        let Ok(a_uv) = GpDir::new(
            a_u.x() + a_v.x(),
            a_u.y() + a_v.y(),
            a_u.z() + a_v.z(),
        ) else {
            run_powell(func, start, &dir_matrix);
            return;
        };
        for i in 1..=3 {
            let iu = match i {
                1 => a_u.x(),
                2 => a_u.y(),
                _ => a_u.z(),
            };
            let iv = match i {
                1 => a_v.x(),
                2 => a_v.y(),
                _ => a_v.z(),
            };
            let iuv = match i {
                1 => a_uv.x(),
                2 => a_uv.y(),
                _ => a_uv.z(),
            };
            dir_matrix.set_value(i, 1, iu);
            dir_matrix.set_value(i, 2, iv);
            dir_matrix.set_value(i, 3, iuv);
        }
    }
    run_powell(func, start, &dir_matrix);
}

fn run_powell(func: &dyn MathMultipleVarFunction, start: &mut MathVector, dir_matrix: &MathMatrix) {
    let nb = start.len();
    let mut solver = Powell::with_tolerance(nb, CONFUSION);
    solver.perform(func, start, dir_matrix);
    if solver.is_done() {
        *start = solver.location();
    }
}
