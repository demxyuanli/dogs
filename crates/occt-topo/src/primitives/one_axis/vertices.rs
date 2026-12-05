//! The six vertices of `BRepPrim_OneAxis`.
//!
//! Source: `BRepPrim_OneAxis.cxx:1286-1537` (OCCT 8.0.1). Every getter first
//! tries to *deduce* the vertex from an already built neighbour (on-axis
//! meridians, equal heights, closed meridian), and only otherwise makes a new
//! one. `None` is the `Standard_DomainError` arm of the `Raise_if` guards
//! (`cxx:1311-1312`, `:1351-1352`).

use occt_core::gp::{GpPnt, GpVec};
use occt_core::precision::CONFUSION;

use crate::builder::TopoBuilder;
use crate::shape::Vertex;

use super::{
    OneAxis, VAXISBOT, VAXISTOP, VBOTEND, VBOTSTART, VTOPEND, VTOPSTART,
};

impl OneAxis {
    /// `AxisTopVertex()` (`cxx:1286-1323`).
    pub fn axis_top_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VAXISTOP] {
            if self.meridian_on_axis(self.v_max) && self.vertices_built[VTOPSTART] {
                self.vertices[VAXISTOP] = self.vertices[VTOPSTART].clone();
            } else if self.meridian_on_axis(self.v_max) && self.vertices_built[VTOPEND] {
                self.vertices[VAXISTOP] = self.vertices[VTOPEND].clone();
            } else if self.vertices_built[VAXISBOT] && self.are_heights_equal() {
                self.vertices[VAXISTOP] = self.vertices[VAXISBOT].clone();
            } else {
                if self.meridian_closed() || self.v_max_infinite() {
                    return None;
                }
                let y = self.meridian_value(self.v_max).y();
                let v = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(y);
                let p = self.axes.location().translated_vec(&v);
                self.vertices[VAXISTOP] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VAXISTOP] = true;
        }
        self.vertices[VAXISTOP].clone()
    }

    /// `AxisBottomVertex()` (`cxx:1327-1364`).
    pub fn axis_bottom_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VAXISBOT] {
            if self.meridian_on_axis(self.v_min) && self.vertices_built[VBOTSTART] {
                self.vertices[VAXISBOT] = self.vertices[VBOTSTART].clone();
            } else if self.meridian_on_axis(self.v_min) && self.vertices_built[VBOTEND] {
                self.vertices[VAXISBOT] = self.vertices[VBOTEND].clone();
            } else if self.vertices_built[VAXISTOP] && self.are_heights_equal() {
                self.vertices[VAXISBOT] = self.vertices[VAXISTOP].clone();
            } else {
                if self.meridian_closed() || self.v_min_infinite() {
                    return None;
                }
                let y = self.meridian_value(self.v_min).y();
                let v = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(y);
                let p = self.axes.location().translated_vec(&v);
                self.vertices[VAXISBOT] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VAXISBOT] = true;
        }
        self.vertices[VAXISBOT].clone()
    }

    /// `TopStartVertex()` (`cxx:1367-1406`).
    pub fn top_start_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VTOPSTART] {
            if self.meridian_on_axis(self.v_max) && self.vertices_built[VAXISTOP] {
                self.vertices[VTOPSTART] = self.vertices[VAXISTOP].clone();
            } else if (self.meridian_on_axis(self.v_max) || !self.has_sides())
                && self.vertices_built[VTOPEND]
            {
                self.vertices[VTOPSTART] = self.vertices[VTOPEND].clone();
            } else if self.meridian_closed() && self.vertices_built[VBOTSTART] {
                self.vertices[VTOPSTART] = self.vertices[VBOTSTART].clone();
            } else if self.meridian_closed() && !self.has_sides() && self.vertices_built[VBOTEND] {
                self.vertices[VTOPSTART] = self.vertices[VBOTEND].clone();
            } else {
                let p = self.meridian_point(self.v_max, false);
                self.vertices[VTOPSTART] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VTOPSTART] = true;
        }
        self.vertices[VTOPSTART].clone()
    }

    /// `TopEndVertex()` (`cxx:1412-1451`).
    pub fn top_end_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VTOPEND] {
            if self.meridian_on_axis(self.v_max) && self.vertices_built[VAXISTOP] {
                self.vertices[VTOPEND] = self.vertices[VAXISTOP].clone();
            } else if (self.meridian_on_axis(self.v_max) || !self.has_sides())
                && self.vertices_built[VTOPSTART]
            {
                self.vertices[VTOPEND] = self.vertices[VTOPSTART].clone();
            } else if self.meridian_closed() && self.vertices_built[VBOTEND] {
                self.vertices[VTOPEND] = self.vertices[VBOTEND].clone();
            } else if self.meridian_closed() && !self.has_sides() && self.vertices_built[VBOTSTART] {
                self.vertices[VTOPEND] = self.vertices[VBOTSTART].clone();
            } else {
                let p = self.meridian_point(self.v_max, true);
                self.vertices[VTOPEND] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VTOPEND] = true;
        }
        self.vertices[VTOPEND].clone()
    }

    /// `BottomStartVertex()` (`cxx:1457-1495`).
    pub fn bottom_start_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VBOTSTART] {
            if self.meridian_on_axis(self.v_min) && self.vertices_built[VAXISBOT] {
                self.vertices[VBOTSTART] = self.vertices[VAXISBOT].clone();
            } else if (self.meridian_on_axis(self.v_min) || !self.has_sides())
                && self.vertices_built[VBOTEND]
            {
                self.vertices[VBOTSTART] = self.vertices[VBOTEND].clone();
            } else if self.meridian_closed() && self.vertices_built[VTOPSTART] {
                self.vertices[VBOTSTART] = self.vertices[VTOPSTART].clone();
            } else if self.meridian_closed() && !self.has_sides() && self.vertices_built[VTOPEND] {
                self.vertices[VBOTSTART] = self.vertices[VTOPEND].clone();
            } else {
                let p = self.meridian_point(self.v_min, false);
                self.vertices[VBOTSTART] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VBOTSTART] = true;
        }
        self.vertices[VBOTSTART].clone()
    }

    /// `BottomEndVertex()` (`cxx:1501-1537`).
    pub fn bottom_end_vertex(&mut self) -> Option<Vertex> {
        if !self.vertices_built[VBOTEND] {
            if self.meridian_on_axis(self.v_min) && self.vertices_built[VAXISBOT] {
                self.vertices[VBOTEND] = self.vertices[VAXISBOT].clone();
            } else if (self.meridian_on_axis(self.v_min) || !self.has_sides())
                && self.vertices_built[VBOTSTART]
            {
                self.vertices[VBOTEND] = self.vertices[VBOTSTART].clone();
            } else if self.meridian_closed() && self.vertices_built[VTOPEND] {
                self.vertices[VBOTEND] = self.vertices[VTOPEND].clone();
            } else if self.meridian_closed() && !self.has_sides() && self.vertices_built[VTOPSTART] {
                self.vertices[VBOTEND] = self.vertices[VTOPSTART].clone();
            } else {
                let p = self.meridian_point(self.v_min, true);
                self.vertices[VBOTEND] = Some(TopoBuilder::new().make_vertex(p, CONFUSION));
            }
            self.vertices_built[VBOTEND] = true;
        }
        self.vertices[VBOTEND].clone()
    }

    /// The shared body of the four off-axis vertex arms
    /// (`cxx:1420-1401`, `:1436-1445`, `:1480-1488`, `:1522-1532`):
    /// `P = Location + Y*Direction + X*XDirection`, then `P.Rotate(Axis, Angle)`
    /// for the `*End` variants.
    fn meridian_point(&self, v: f64, rotate: bool) -> GpPnt {
        let mp = self.meridian_value(v);
        let shift = GpVec::from_xyz(self.axes.direction().xyz()).multiplied_scalar(mp.y());
        let mut p = self.axes.location().translated_vec(&shift);
        let shift = GpVec::from_xyz(self.axes.x_direction().xyz()).multiplied_scalar(mp.x());
        p.translate_vec(&shift);
        if rotate {
            p.rotate(self.axes.axis(), self.angle);
        }
        p
    }
}
