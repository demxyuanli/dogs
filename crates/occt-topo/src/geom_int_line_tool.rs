//! `GeomInt_LineTool`. Source: `GeomInt_LineTool.cxx`.

use occt_core::gp::{GpPnt, GpPnt2d, GpVec2d};
use occt_core::precision::{Precision, ANGULAR, PCONFUSION};
use occt_geom::geom_api::project_point_on_surface;
use occt_geom::Surface;

use crate::geom_int::types::{GeomIntLine, IntPatchIType};
use crate::geom_int::LineConstructor;
use crate::int_tools_wline::{PatchPoint, WLine};

#[path = "geom_int_line_tool_decomp.rs"]
mod decomp;

/// `GeomInt_LineTool` anonymous `ProjectPointOnSurf` (`GeomInt_LineTool.cxx:35-123`).
///
/// Thin Extrema_ExtPS wrapper: `Init` records the surface window; `Perform`
/// projects with `Precision::PConfusion()` (`cxx:72-76`, `:103-107`) and keeps
/// the lowest-distance UV (`cxx:81-98`).
#[derive(Default)]
pub(crate) struct ProjectPointOnSurf<'a> {
    done: bool,
    u: f64,
    v: f64,
    dist: f64,
    surface: Option<&'a dyn Surface>,
}

impl<'a> ProjectPointOnSurf<'a> {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// `Init(Surface, Umin, Usup, Vmin, Vsup)` (`cxx:66-77`).
    pub(crate) fn init(
        &mut self,
        surface: &'a dyn Surface,
        _umin: f64,
        _umax: f64,
        _vmin: f64,
        _vmax: f64,
    ) {
        self.surface = Some(surface);
        self.done = false;
    }

    /// `Perform(P)` (`cxx:103-107`) then the private `Init()` distance pick
    /// (`cxx:81-98`).
    pub(crate) fn perform(&mut self, p: &GpPnt) {
        self.done = false;
        let Some(surface) = self.surface else {
            return;
        };
        if let Some(proj) = project_point_on_surface(surface, p, PCONFUSION) {
            self.done = true;
            self.u = proj.u;
            self.v = proj.v;
            self.dist = proj.distance;
        }
    }

    pub(crate) fn is_done(&self) -> bool {
        self.done
    }

    /// `LowerDistanceParameters` (`cxx:111-115`).
    pub(crate) fn lower_distance_parameters(&self) -> (f64, f64) {
        (self.u, self.v)
    }

    /// `LowerDistance` (`cxx:119-123`).
    pub(crate) fn lower_distance(&self) -> f64 {
        self.dist
    }
}

/// `AdjustPeriodic` (`GeomInt_LineTool.cxx:128-147`).
#[allow(dead_code)]
pub(crate) fn adjust_periodic(
    the_parameter: f64,
    parmin: f64,
    parmax: f64,
    the_period: f64,
) -> (f64, f64) {
    let mut aresult = the_parameter;
    let mut the_offset = 0.0;
    while aresult < parmin {
        aresult += the_period;
        the_offset += the_period;
    }
    while aresult > parmax {
        aresult -= the_period;
        the_offset -= the_period;
    }
    (aresult, the_offset)
}

/// `IsPointOnBoundary` (`GeomInt_LineTool.cxx:151-168`).
pub(crate) fn is_point_on_boundary(
    the_parameter: f64,
    the_first_boundary: f64,
    the_second_boundary: f64,
    the_resolution: f64,
    is_on_first_boundary: &mut bool,
) -> bool {
    *is_on_first_boundary = true;
    if (the_parameter - the_first_boundary).abs() < the_resolution {
        return true;
    }
    if (the_parameter - the_second_boundary).abs() < the_resolution {
        *is_on_first_boundary = false;
        return true;
    }
    false
}

/// `FindPoint` (`GeomInt_LineTool.cxx:172-277`).
///
/// GeomInt-local (no IntTools `bIsOut` / `Reverse` / `refine_vector` bleed).
pub(crate) fn find_point(
    the_first_point: &GpPnt2d,
    the_last_point: &GpPnt2d,
    the_umin: f64,
    the_umax: f64,
    the_vmin: f64,
    the_vmax: f64,
) -> Option<GpPnt2d> {
    let a_vec = GpVec2d::new(
        the_last_point.x() - the_first_point.x(),
        the_last_point.y() - the_first_point.y(),
    );
    for i in 0..4 {
        let (an_other_vec, an_other_vec_normal, mut aprojpoint) = if i % 2 == 0 {
            let mut p = *the_last_point;
            if i < 2 {
                p.set_x(the_umin);
            } else {
                p.set_x(the_umax);
            }
            (GpVec2d::new(0.0, 1.0), GpVec2d::new(1.0, 0.0), p)
        } else {
            let mut p = *the_last_point;
            if i < 2 {
                p.set_y(the_vmin);
            } else {
                p.set_y(the_vmax);
            }
            (GpVec2d::new(1.0, 0.0), GpVec2d::new(0.0, 1.0), p)
        };
        let Ok(anormvec) = a_vec.normalized() else {
            continue;
        };
        let adot1 = anormvec.dot(&an_other_vec_normal);
        if adot1.abs() < ANGULAR {
            continue;
        }
        let adist = if i % 2 == 0 {
            if i < 2 {
                (the_last_point.x() - the_umin).abs()
            } else {
                (the_last_point.x() - the_umax).abs()
            }
        } else if i < 2 {
            (the_last_point.y() - the_vmin).abs()
        } else {
            (the_last_point.y() - the_vmax).abs()
        };
        let mut anoffset = adist * an_other_vec.dot(&anormvec) / adot1;
        for j in 0..2 {
            anoffset = if j == 0 { anoffset } else { -anoffset };
            let shift = an_other_vec.multiplied_scalar(anoffset);
            let acurpoint =
                GpPnt2d::new(aprojpoint.x() + shift.x(), aprojpoint.y() + shift.y());
            let acurvec = GpVec2d::new(
                acurpoint.x() - the_last_point.x(),
                acurpoint.y() - the_last_point.y(),
            );
            let a_dot_x = a_vec.dot(&acurvec);
            let an_angle_x = a_vec.angle(&acurvec);
            if a_dot_x > 0.0 && an_angle_x.abs() < PCONFUSION {
                if i % 2 == 0 {
                    if acurpoint.y() >= the_vmin && acurpoint.y() <= the_vmax {
                        return Some(acurpoint);
                    }
                } else if acurpoint.x() >= the_umin && acurpoint.x() <= the_umax {
                    return Some(acurpoint);
                }
            }
        }
        let _ = &mut aprojpoint;
    }
    None
}

/// `GeomInt_LineTool::NbVertex` (`cxx:281-295`).
pub fn nb_vertex(l: &GeomIntLine) -> i32 {
    match l {
        GeomIntLine::Analytic(a) => a.nb_vertex(),
        GeomIntLine::Restriction(r) => r.nb_vertex(),
        GeomIntLine::Walking(w) => w.nb_vertex(),
        GeomIntLine::Geometric(g) => g.nb_vertex(),
    }
}

/// `GeomInt_LineTool::Vertex` (`cxx:299-313`).
pub fn vertex(l: &GeomIntLine, i: i32) -> PatchPoint {
    match l {
        GeomIntLine::Analytic(a) => a.vertex(i).clone(),
        GeomIntLine::Restriction(r) => r.vertex(i).clone(),
        GeomIntLine::Walking(w) => w.vertex(i).clone(),
        GeomIntLine::Geometric(g) => g.vertex(i).clone(),
    }
}

/// `GeomInt_LineTool::FirstParameter`.
pub fn line_tool_first_parameter(l: &GeomIntLine) -> f64 {
    match l.arc_type() {
        IntPatchIType::Analytic => {
            let a = l.as_aline().expect("analytic");
            if a.has_first_point {
                a.vertex(1).parameter_on_line()
            } else {
                let mut firstp = a.curve.first_parameter();
                firstp += firstp.abs() * f64::EPSILON;
                firstp
            }
        }
        IntPatchIType::Restriction => {
            let r = l.as_rline().expect("rline");
            if r.has_first_point {
                r.vertex(1).parameter_on_line()
            } else {
                -Precision::INFINITE
            }
        }
        IntPatchIType::Walking => {
            // `cxx:344-347`: `HasFirstPoint() ? FirstPoint().ParameterOnLine() : 1.`
            let w = l.as_wline().expect("wline");
            if w.has_first_point {
                w.first_point().parameter_on_line()
            } else {
                1.0
            }
        }
        IntPatchIType::Lin | IntPatchIType::Parabola | IntPatchIType::Hyperbola => {
            let g = l.as_gline().expect("gline");
            if g.has_first_point && !g.vertices.is_empty() {
                g.vertex(1).parameter_on_line()
            } else {
                -Precision::INFINITE
            }
        }
        IntPatchIType::Circle | IntPatchIType::Ellipse => {
            let g = l.as_gline().expect("gline");
            if g.has_first_point && !g.vertices.is_empty() {
                g.vertex(1).parameter_on_line()
            } else {
                0.0
            }
        }
    }
}

/// `GeomInt_LineTool::LastParameter`.
pub fn line_tool_last_parameter(l: &GeomIntLine) -> f64 {
    match l.arc_type() {
        IntPatchIType::Analytic => {
            let a = l.as_aline().expect("analytic");
            if a.has_last_point && a.nb_vertex() > 0 {
                a.vertex(a.nb_vertex()).parameter_on_line()
            } else {
                let mut lastp = a.curve.last_parameter();
                lastp -= lastp.abs() * f64::EPSILON;
                lastp
            }
        }
        IntPatchIType::Restriction => {
            let r = l.as_rline().expect("rline");
            if r.has_last_point && r.nb_vertex() > 0 {
                r.vertex(r.nb_vertex()).parameter_on_line()
            } else {
                Precision::INFINITE
            }
        }
        IntPatchIType::Walking => {
            // `cxx:398-401`: `HasLastPoint() ? LastPoint().ParameterOnLine() : NbPnts()`.
            let w = l.as_wline().expect("wline");
            if w.has_last_point {
                w.last_point().parameter_on_line()
            } else {
                w.nb_pnts() as f64
            }
        }
        IntPatchIType::Lin | IntPatchIType::Parabola | IntPatchIType::Hyperbola => {
            let g = l.as_gline().expect("gline");
            if g.has_last_point && g.nb_vertex() > 0 {
                g.vertex(g.nb_vertex()).parameter_on_line()
            } else {
                Precision::INFINITE
            }
        }
        IntPatchIType::Circle | IntPatchIType::Ellipse => {
            let g = l.as_gline().expect("gline");
            if g.has_last_point && g.nb_vertex() > 0 {
                g.vertex(g.nb_vertex()).parameter_on_line()
            } else {
                2.0 * std::f64::consts::PI
            }
        }
    }
}

/// `GeomInt_LineTool::DecompositionOfWLine` (`cxx:428-1141`).
///
/// Uses the GeomInt-local `ProjectPointOnSurf` path and the cda002/I3 arm; see
/// [`decomp`] module fork notes vs IntTools.
pub fn decomposition_from_constructor(
    wline: &WLine,
    surface1: &dyn Surface,
    surface2: &dyn Surface,
    tol_sum: f64,
    l_constructor: &LineConstructor,
    new_lines: &mut Vec<WLine>,
) -> bool {
    let nb_parts_val = l_constructor.nb_parts();
    let nb_pnts_val = wline.nb_pnts();
    if nb_pnts_val == 0 || nb_parts_val <= 0 {
        return false;
    }
    let mut line_parts = Vec::with_capacity(nb_parts_val as usize);
    for i in 1..=nb_parts_val {
        if let Some((f, l)) = l_constructor.part(i) {
            line_parts.push((f as i32, l as i32));
        }
    }
    decomp::decomposition_of_wline(wline, surface1, surface2, &line_parts, tol_sum, new_lines)
}
