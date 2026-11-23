//! `StepToGeom::MakeTrimmedCurve` / `ExtractParameter`
//! (`StepToGeom.cxx:2323-2496`, `2221-2317`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom::{Curve, GeomTrimmedCurveBasis};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    CartesianPoint, StepGeomHandle, TrimmedCurve, TrimmingPreference, TrimmingSelectSide,
};

use super::cartesian_point::make_cartesian_point;
use super::curve::{make_curve, CurveInput};
use super::line::{make_line, Line as LineInput};
use super::vector::make_vector_with_magnitude;

/// `StepToGeom::ExtractParameter` (`cxx:2221-2317`).
pub fn extract_parameter(
    curve: &dyn Curve,
    side: &TrimmingSelectSide,
    master_rep: i32,
    fact: f64,
    shift: f64,
    factors: &StepDataFactors,
) -> Option<f64> {
    if master_rep == 2 {
        if let Some(p) = side.params.first() {
            return Some(shift + fact * p);
        }
    } else if master_rep == 1 {
        if let Some(cp) = side.points.first() {
            let p = make_cartesian_point(cp, factors)?;
            return occt_topo::int_tools_vertex_line::project_point_on_curve_param(curve, &p);
        }
    }
    if let Some(p) = side.params.first() {
        return Some(shift + fact * p);
    }
    if let Some(cp) = side.points.first() {
        let p = make_cartesian_point(cp, factors)?;
        return occt_topo::int_tools_vertex_line::project_point_on_curve_param(curve, &p);
    }
    None
}

/// `StepToGeom::MakeTrimmedCurve` (`cxx:2323-2496`).
pub fn make_trimmed_curve(
    sc: &TrimmedCurve,
    factors: &StepDataFactors,
) -> Option<Arc<dyn Curve>> {
    let basis_input = CurveInput::from_handle(&sc.basis_curve)?;
    let the_curve = make_curve(&basis_input, factors)?;

    let mut master_rep = sc.master_representation.as_master_rep();
    let n1 = sc.trim1.nb_selects();
    let n2 = sc.trim2.nb_selects();
    let is_point = (master_rep == 0 || (master_rep == 2 && n1 > 1 && n2 > 1))
        && !sc.trim1.points.is_empty()
        && !sc.trim2.points.is_empty();

    let (mut fact, mut shift) = (1.0, 0.0);
    match sc.basis_curve.as_ref() {
        StepGeomHandle::Line(line) => {
            let lin_in = LineInput {
                pnt: (*line.pnt).clone(),
                dir: (*line.dir).clone(),
            };
            if let Some(v) = make_vector_with_magnitude(&lin_in.dir, factors) {
                fact = v.xyz().modulus();
            }
        }
        StepGeomHandle::Circle(_) => {
            fact = factors.plane_angle_factor;
        }
        StepGeomHandle::Ellipse(e) => {
            fact = factors.plane_angle_factor;
            if e.semi_axis1 - e.semi_axis2 < 0.0 {
                shift = 0.5 * PI;
            }
        }
        _ => {}
    }

    // Conic without ref direction + parameter trim → full period (`cxx:2394-2425`).
    if matches!(
        sc.basis_curve.as_ref(),
        StepGeomHandle::Circle(_) | StepGeomHandle::Ellipse(_)
    ) && !is_point
        && master_rep != 1
    {
        let missing_ref = match sc.basis_curve.as_ref() {
            StepGeomHandle::Circle(c) => !c.position.has_ref_direction(),
            StepGeomHandle::Ellipse(e) => !e.position.has_ref_direction(),
            _ => false,
        };
        if missing_ref {
            if is_point {
                master_rep = 1;
            } else {
                // `Geom_TrimmedCurve(C, 0, 2*PI)` → SetTrim + AdjustPeriodic.
                return Some(Arc::new(
                    GeomTrimmedCurveBasis::with_sense(the_curve, 0.0, 2.0 * PI, true).ok()?,
                ) as Arc<dyn Curve>);
            }
        }
    }

    let t1 = extract_parameter(
        &*the_curve,
        &sc.trim1,
        master_rep,
        fact,
        shift,
        factors,
    )?;
    let t2 = extract_parameter(
        &*the_curve,
        &sc.trim2,
        master_rep,
        fact,
        shift,
        factors,
    )?;
    let mut trim1 = t1;
    let mut trim2 = t2;
    let cf = the_curve.first_parameter();
    let cl = the_curve.last_parameter();
    if !the_curve.is_periodic() {
        trim1 = trim1.clamp(cf, cl);
        trim2 = trim2.clamp(cf, cl);
    }
    if (trim1 - trim2).abs() < PCONFUSION {
        if the_curve.is_periodic() {
            occt_core::elib::clib2d::adjust_periodic(cf, cl, PCONFUSION, &mut trim1, &mut trim2);
        } else if the_curve.is_closed() {
            // `cxx:2466-2475`: closed non-periodic arm.
            if (trim1 - cf).abs() < PCONFUSION {
                trim2 += cl;
            } else {
                trim1 -= cl;
            }
        } else {
            return None;
        }
    }
    // `cxx:2486-2493`: SenseAgreement swaps U1/U2; ctor Sense defaults to true.
    let (u1, u2) = if sc.sense_agreement {
        (trim1, trim2)
    } else {
        (trim2, trim1)
    };
    Some(Arc::new(GeomTrimmedCurveBasis::with_sense(the_curve, u1, u2, true).ok()?)
        as Arc<dyn Curve>)
}

/// Convenience for cartesian-point trim lists built outside typed decode.
pub fn trim_side_from_params_points(
    params: Vec<f64>,
    points: Vec<CartesianPoint>,
) -> TrimmingSelectSide {
    TrimmingSelectSide {
        params,
        points: points.into_iter().map(Arc::new).collect(),
    }
}
