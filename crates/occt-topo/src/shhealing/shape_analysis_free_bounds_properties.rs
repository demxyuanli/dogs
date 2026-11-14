//! `ShapeAnalysis_FreeBoundsProperties`
//! (`ShapeAnalysis_FreeBoundsProperties.cxx`, ~367 lines).

use occt_core::gp::{GpPnt, GpVec, GpXyz};
use occt_core::precision::CONFUSION;
use occt_geom::Curve;

use crate::brep_tool::BRepTool;
use crate::shape::{TopoShape, Wire};
use crate::shhealing::free_bounds::ShapeAnalysisFreeBounds;
use crate::shhealing::shape_analysis_free_bound_data::ShapeAnalysisFreeBoundData;
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::topo_tools::{edges_of_wire, is_same};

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
            if Self::check_notches_wire(&wire, num, &mut notch, &mut dist_max, prec) {
                fb.add_notch(notch, dist_max);
                found = true;
            }
        }
        found
    }

    /// `CheckNotches(wire, num, notch, distMax, prec)` (`cxx`).
    pub fn check_notches_wire(
        freebound: &Wire,
        num: i32,
        notch: &mut Wire,
        dist_max: &mut f64,
        prec: f64,
    ) -> bool {
        let edges = edges_of_wire(freebound);
        if edges.len() < 2 || num < 1 || num as usize > edges.len() {
            return false;
        }
        // Notch detection: sample adjacent edges around `num` and measure the
        // max deviation of intermediate vertices from the chord — mirrors the
        // cxx projection-based notch width estimate at a high level.
        let i0 = (num as usize - 1) % edges.len();
        let i1 = num as usize % edges.len();
        let e0 = &edges[i0];
        let e1 = &edges[i1];
        let Some(c0) = BRepTool::edge_curve_world(e0) else {
            return false;
        };
        let Some(c1) = BRepTool::edge_curve_world(e1) else {
            return false;
        };
        let (f0, l0) = BRepTool::edge_parameters(e0);
        let (f1, l1) = BRepTool::edge_parameters(e1);
        let p_a = c0.d0(l0);
        let p_b = c1.d0(f1);
        let chord = p_a.distance(&p_b);
        if chord <= prec.max(CONFUSION) {
            return false;
        }
        // Build a two-edge notch wire.
        let b = crate::builder::TopoBuilder::new();
        *notch = Wire::new();
        b.add_edge(notch, e0);
        b.add_edge(notch, e1);
        // Width estimate: mid-sample distance to chord.
        let mid0 = c0.d0(0.5 * (f0 + l0));
        let mid1 = c1.d0(0.5 * (f1 + l1));
        *dist_max = dist_point_to_segment(&mid0, &p_a, &p_b)
            .max(dist_point_to_segment(&mid1, &p_a, &p_b));
        // UNPORTED: full GeomAPI_ProjectPointOnCurve notch walk of the cxx.
        *dist_max > prec.max(CONFUSION)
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

fn dist_point_to_segment(p: &GpPnt, a: &GpPnt, b: &GpPnt) -> f64 {
    let ab = GpVec::new(b.x() - a.x(), b.y() - a.y(), b.z() - a.z());
    let ap = GpVec::new(p.x() - a.x(), p.y() - a.y(), p.z() - a.z());
    let ab2 = ab.square_magnitude();
    if ab2 <= CONFUSION * CONFUSION {
        return p.distance(a);
    }
    let t = (ap.dot(&ab) / ab2).clamp(0.0, 1.0);
    let proj = GpPnt::new(a.x() + ab.x() * t, a.y() + ab.y() * t, a.z() + ab.z() * t);
    p.distance(&proj)
}
