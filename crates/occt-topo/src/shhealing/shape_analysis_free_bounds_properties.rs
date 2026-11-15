//! `ShapeAnalysis_FreeBoundsProperties`
//! (`ShapeAnalysis_FreeBoundsProperties.cxx`, ~367 lines).

use occt_core::gp::GpXyz;
use occt_core::precision::CONFUSION;
use occt_geom::extrema_pc::point_curve_extrema_range;

use crate::abs::Orientation;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, TopoShape, Wire};
use crate::shhealing::free_bounds::ShapeAnalysisFreeBounds;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::shape_analysis_free_bound_data::ShapeAnalysisFreeBoundData;
use crate::topo_tools::edges_of_wire;

const NB_CONTROL: i32 = 23;

/// `ShapeAnalysis_FreeBoundsProperties` (`ShapeAnalysis_FreeBoundsProperties.hxx`).
pub struct ShapeAnalysisFreeBoundsProperties {
    shape: Option<TopoShape>,
    tolerance: f64,
    split_closed: bool,
    split_open: bool,
    closed_free_bounds: Vec<ShapeAnalysisFreeBoundData>,
    open_free_bounds: Vec<ShapeAnalysisFreeBoundData>,
}

impl Default for ShapeAnalysisFreeBoundsProperties {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisFreeBoundsProperties {
    /// Empty constructor (`cxx:91-96`).
    pub fn new() -> Self {
        Self {
            shape: None,
            tolerance: 0.0,
            split_closed: false,
            split_open: false,
            closed_free_bounds: Vec::new(),
            open_free_bounds: Vec::new(),
        }
    }

    /// Constructor with tolerance (`cxx:104-112`).
    pub fn with_tolerance(
        shape: &TopoShape,
        tolerance: f64,
        split_closed: bool,
        split_open: bool,
    ) -> Self {
        let mut s = Self::new();
        s.init_with_tolerance(shape, tolerance, split_closed, split_open);
        s
    }

    /// Constructor without tolerance (`cxx:120-128`).
    pub fn with_shape(shape: &TopoShape, split_closed: bool, split_open: bool) -> Self {
        let mut s = Self::new();
        s.init(shape, split_closed, split_open);
        s
    }

    /// `Init(shape, tolerance, ...)` (`cxx:136-143`).
    pub fn init_with_tolerance(
        &mut self,
        shape: &TopoShape,
        tolerance: f64,
        split_closed: bool,
        split_open: bool,
    ) {
        self.init(shape, split_closed, split_open);
        self.tolerance = tolerance;
    }

    /// `Init(shape, splitclosed, splitopen)` (`cxx:151-158`).
    pub fn init(&mut self, shape: &TopoShape, split_closed: bool, split_open: bool) {
        self.shape = Some(shape.clone());
        self.split_closed = split_closed;
        self.split_open = split_open;
    }

    /// `Perform` (`cxx:176-183`).
    pub fn perform(&mut self) -> bool {
        let mut result = false;
        result |= self.dispatch_bounds();
        result |= self.check_notches(0.0);
        result |= self.check_contours(0.0);
        result
    }

    /// `IsLoaded`.
    pub fn is_loaded(&self) -> bool {
        self.shape.is_some()
    }

    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    pub fn nb_free_bounds(&self) -> i32 {
        (self.closed_free_bounds.len() + self.open_free_bounds.len()) as i32
    }

    pub fn nb_closed_free_bounds(&self) -> i32 {
        self.closed_free_bounds.len() as i32
    }

    pub fn nb_open_free_bounds(&self) -> i32 {
        self.open_free_bounds.len() as i32
    }

    pub fn closed_free_bounds(&self) -> &[ShapeAnalysisFreeBoundData] {
        &self.closed_free_bounds
    }

    pub fn open_free_bounds(&self) -> &[ShapeAnalysisFreeBoundData] {
        &self.open_free_bounds
    }

    /// 1-based.
    pub fn closed_free_bound(&self, index: i32) -> Option<&ShapeAnalysisFreeBoundData> {
        self.closed_free_bounds
            .get((index as usize).checked_sub(1)?)
    }

    /// 1-based.
    pub fn open_free_bound(&self, index: i32) -> Option<&ShapeAnalysisFreeBoundData> {
        self.open_free_bounds
            .get((index as usize).checked_sub(1)?)
    }

    /// `DispatchBounds` (`cxx:187-...`).
    pub fn dispatch_bounds(&mut self) -> bool {
        if !self.is_loaded() {
            return false;
        }
        let shape = self.shape.as_ref().unwrap();
        let fb = if self.tolerance > 0.0 {
            ShapeAnalysisFreeBounds::forecast(
                shape,
                self.tolerance,
                self.split_closed,
                self.split_open,
            )
        } else {
            ShapeAnalysisFreeBounds::of_shells(
                shape,
                self.split_closed,
                self.split_open,
                false,
            )
        };
        self.closed_free_bounds.clear();
        self.open_free_bounds.clear();
        for w in crate::topo_tools::explorer_shapes(&fb.closed_wires().0, crate::abs::ShapeType::Wire)
        {
            if let Some(wire) = Wire::wrap(w) {
                self.closed_free_bounds
                    .push(ShapeAnalysisFreeBoundData::with_freebound(wire));
            }
        }
        for w in crate::topo_tools::explorer_shapes(&fb.open_wires().0, crate::abs::ShapeType::Wire)
        {
            if let Some(wire) = Wire::wrap(w) {
                self.open_free_bounds
                    .push(ShapeAnalysisFreeBoundData::with_freebound(wire));
            }
        }
        !self.closed_free_bounds.is_empty() || !self.open_free_bounds.is_empty()
    }

    /// `CheckContours` (`cxx`).
    pub fn check_contours(&mut self, prec: f64) -> bool {
        let mut ok = false;
        let n_closed = self.closed_free_bounds.len();
        for i in 0..n_closed {
            ok |= Self::fill_properties_static(&mut self.closed_free_bounds[i], prec);
        }
        let n_open = self.open_free_bounds.len();
        for i in 0..n_open {
            ok |= Self::fill_properties_static(&mut self.open_free_bounds[i], prec);
        }
        ok
    }

    fn fill_properties_static(fb: &mut ShapeAnalysisFreeBoundData, prec: f64) -> bool {
        let tmp = ShapeAnalysisFreeBoundsProperties::new();
        tmp.fill_properties(fb, prec)
    }

    /// `CheckNotches` over all bounds.
    pub fn check_notches(&mut self, prec: f64) -> bool {
        let mut ok = false;
        let n_closed = self.closed_free_bounds.len();
        for i in 0..n_closed {
            ok |= self.check_notches_data(i, true, prec);
        }
        let n_open = self.open_free_bounds.len();
        for i in 0..n_open {
            ok |= self.check_notches_data(i, false, prec);
        }
        ok
    }

    fn check_notches_data(&mut self, index: usize, closed: bool, prec: f64) -> bool {
        let tol = self.tolerance;
        let fb = if closed {
            &mut self.closed_free_bounds[index]
        } else {
            &mut self.open_free_bounds[index]
        };
        let Some(wire) = fb.freebound().cloned() else {
            return false;
        };
        let edges = edges_of_wire(&wire);
        let mut found = false;
        for num in 1..=edges.len() as i32 {
            let mut notch = Wire::new();
            let mut dist_max = 0.0;
            if Self::check_notches_wire_tol(tol, &wire, num, &mut notch, &mut dist_max, prec) {
                fb.add_notch(notch, dist_max);
                found = true;
            }
        }
        found
    }

    /// `CheckNotches(wire, num, notch, distMax, prec)` (`cxx:299-387`).
    ///
    /// `prec` is unused in OCCT (`cxx:301`); `my_tol` is `myTolerance`.
    pub fn check_notches_wire(
        &self,
        freebound: &Wire,
        num: i32,
        notch: &mut Wire,
        dist_max: &mut f64,
        prec: f64,
    ) -> bool {
        Self::check_notches_wire_tol(self.tolerance, freebound, num, notch, dist_max, prec)
    }

    fn check_notches_wire_tol(
        my_tol: f64,
        freebound: &Wire,
        num: i32,
        notch: &mut Wire,
        dist_max: &mut f64,
        _prec: f64,
    ) -> bool {
        let tol = my_tol.max(CONFUSION);
        let edges = edges_of_wire(freebound);
        let nb = edges.len() as i32;
        if num <= 0 || num > nb {
            return false;
        }

        let b = crate::builder::TopoBuilder::new();
        *notch = Wire::new();

        // `cxx:313-314`: `n1 = (num > 0 ? num : NbEdges())` — `num > 0` already.
        let n1 = num;
        let mut n2 = if n1 < nb { n1 + 1 } else { 1 };

        let e1 = &edges[(n1 - 1) as usize];
        b.add_edge(notch, e1);

        // `saw->CheckSmall(n2, tol)` (`cxx:319-326`) without a face: use the
        // Curve3d arm of `ShapeAnalysis_Wire::CheckSmall` (`cxx:765-834`).
        if check_small_edge_no_face(&edges[(n2 - 1) as usize], tol) {
            b.add_edge(notch, &edges[(n2 - 1) as usize]);
            n2 = if n2 < nb { n2 + 1 } else { 1 };
        }

        let e2 = &edges[(n2 - 1) as usize];
        b.add_edge(notch, e2);

        let (Some((c3d1, first1, last1)), Some((c3d2, first2, last2))) = (
            ShapeAnalysisEdge::curve3d_oriented(e1, true),
            ShapeAnalysisEdge::curve3d_oriented(e2, true),
        ) else {
            return false;
        };

        let (_p1, mut vec1) = c3d1.d1(last1);
        let (_p2, mut vec2) = c3d2.d1(first2);
        if e1.0.orientation() == Orientation::Reversed {
            vec1.reverse();
        }
        if e2.0.orientation() == Orientation::Reversed {
            vec2.reverse();
        }

        let angl = vec1.angle(&vec2).abs();
        if angl > 0.95 * std::f64::consts::PI {
            *dist_max = 0.0;
            for i in 0..NB_CONTROL {
                let prm = ((NB_CONTROL - 1 - i) as f64 * first1 + i as f64 * last1)
                    / (NB_CONTROL - 1) as f64;
                let pnt_curr = c3d1.d0(prm);
                let (p1, p2) = if first2 < last2 {
                    (first2, last2)
                } else {
                    (last2, first2)
                };
                // `GeomAPI_ProjectPointOnCurve(pntCurr, c3d2, p1, p2)` (`cxx:375-376`).
                let new_dist = point_curve_extrema_range(c3d2.as_ref(), &pnt_curr, p1, p2)
                    .map(|e| e.distance)
                    .unwrap_or(0.0);
                if new_dist > *dist_max {
                    *dist_max = new_dist;
                }
            }
            return true;
        }

        false
    }

    /// `FillProperties` (`cxx` FillProperties + ContourProperties).
    pub fn fill_properties(&self, fb: &mut ShapeAnalysisFreeBoundData, _prec: f64) -> bool {
        let Some(wire) = fb.freebound().cloned() else {
            return false;
        };
        let (area, length) = contour_properties(&wire);
        if length <= 0.0 {
            return false;
        }
        fb.set_area(area);
        fb.set_perimeter(length);
        // ratio / width from area and perimeter (cxx FillProperties formulas).
        let r = if area > 0.0 {
            (length * length) / (4.0 * std::f64::consts::PI * area)
        } else {
            -1.0
        };
        fb.set_ratio(r);
        let width = if length > 0.0 { 2.0 * area / length } else { -1.0 };
        fb.set_width(width);
        true
    }
}

/// `ContourProperties` (`cxx:43-87`).
fn contour_properties(wire: &Wire) -> (f64, f64) {
    let mut nbe = 0;
    let mut length = 0.0;
    let mut area = GpXyz::new(0.0, 0.0, 0.0);
    let mut prev = GpXyz::new(0.0, 0.0, 0.0);
    let mut cont = GpXyz::new(0.0, 0.0, 0.0);
    for edge in edges_of_wire(wire) {
        nbe += 1;
        let Some(c3d) = BRepTool::edge_curve_world(&edge) else {
            continue;
        };
        let (first, last) = BRepTool::edge_parameters(&edge);
        let mut ibeg = 0;
        if nbe == 1 {
            let pnt_ini = c3d.d0(first);
            prev = pnt_ini.coord;
            cont = prev;
            ibeg = 1;
        }
        for i in ibeg..NB_CONTROL {
            let prm = ((NB_CONTROL - 1 - i) as f64 * first + i as f64 * last)
                / (NB_CONTROL - 1) as f64;
            let pnt_curr = c3d.d0(prm);
            let curr = pnt_curr.coord;
            let delta = GpXyz::new(curr.x() - prev.x(), curr.y() - prev.y(), curr.z() - prev.z());
            length += delta.modulus();
            area = GpXyz::new(
                area.x() + (curr.y() * prev.z() - curr.z() * prev.y()),
                area.y() + (curr.z() * prev.x() - curr.x() * prev.z()),
                area.z() + (curr.x() * prev.y() - curr.y() * prev.x()),
            );
            prev = curr;
        }
    }
    area = GpXyz::new(
        area.x() + (cont.y() * prev.z() - cont.z() * prev.y()),
        area.y() + (cont.z() * prev.x() - cont.x() * prev.z()),
        area.z() + (cont.x() * prev.y() - cont.y() * prev.x()),
    );
    (area.modulus() / 2.0, length)
}

/// Face-less arm of `ShapeAnalysis_Wire::CheckSmall` (`cxx:765-834`) as used by
/// `CheckNotches` (`cxx:319-322`) when no face is set on the analyser.
fn check_small_edge_no_face(edge: &Edge, prec: f64) -> bool {
    if BRepTool::is_degenerated(edge) {
        // No face => `HasPCurve` arm skipped; status FAIL1 still counts as true
        // return path only after midpoint checks below — OCCT returns after
        // setting FAIL1 only when degen+pcurve. Without face, fall through.
    }
    let (Some(v1), Some(v2)) = (
        ShapeAnalysisEdge::first_vertex(edge),
        ShapeAnalysisEdge::last_vertex(edge),
    ) else {
        return false;
    };
    let p1 = BRepTool::vertex_point(&v1);
    let p2 = BRepTool::vertex_point(&v2);
    if p1.distance(&p2) > prec {
        return false;
    }
    let midpoint = if let Some((c3d, cf, cl)) = ShapeAnalysisEdge::curve3d_oriented(edge, false) {
        c3d.d0(0.5 * (cf + cl))
    } else {
        // No face / no pcurve => FAIL1 and midpoint = p1 (`cxx:822-825`).
        p1
    };
    if midpoint.distance(&p1) > prec || midpoint.distance(&p2) > prec {
        return false;
    }
    true
}
