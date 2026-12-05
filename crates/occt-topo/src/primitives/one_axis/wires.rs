//! The nine wires of `BRepPrim_OneAxis`.
//!
//! Source: `BRepPrim_OneAxis.cxx:660-913` (OCCT 8.0.1). `CompleteWire` is
//! `BRepPrim_Builder::CompleteWire` (`BRepPrim_Builder.cxx:217-221`):
//! `W.Closed(BRep_Tool::IsClosed(W))`.
//!
//! `None` is the `Standard_DomainError` arm of a `Raise_if`.

use crate::abs::Orientation;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Wire};

use super::{
    OneAxis, WAXISEND, WAXISSTART, WBOTTOM, WEND, WLATERAL, WLATERALEND, WLATERALSTART, WSTART,
    WTOP,
};

impl OneAxis {
    /// `LateralWire()` (`cxx:660-683`).
    pub fn lateral_wire(&mut self) -> Wire {
        if !self.wires_built[WLATERAL] {
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            if !self.v_max_infinite() {
                let e = self.top_edge();
                Self::add_wire_edge(&mut w, e, false);
            }
            let e = self.end_edge();
            Self::add_wire_edge(&mut w, e, true);
            if !self.v_min_infinite() {
                let e = self.bottom_edge();
                Self::add_wire_edge(&mut w, e, true);
            }
            let e = self.start_edge();
            Self::add_wire_edge(&mut w, e, false);
            Self::complete_wire(&mut w);
            self.wires[WLATERAL] = Some(w);
            self.wires_built[WLATERAL] = true;
        }
        self.wires[WLATERAL].clone().unwrap_or_else(Wire::new)
    }

    /// `LateralStartWire()` (`cxx:687-703`).
    pub fn lateral_start_wire(&mut self) -> Wire {
        if !self.wires_built[WLATERALSTART] {
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.start_edge();
            Self::add_wire_edge(&mut w, e, false);
            Self::complete_wire(&mut w);
            self.wires[WLATERALSTART] = Some(w);
            self.wires_built[WLATERALSTART] = true;
        }
        self.wires[WLATERALSTART].clone().unwrap_or_else(Wire::new)
    }

    /// `LateralEndWire()` (`cxx:707-722`).
    pub fn lateral_end_wire(&mut self) -> Wire {
        if !self.wires_built[WLATERALEND] {
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.end_edge();
            Self::add_wire_edge(&mut w, e, true);
            Self::complete_wire(&mut w);
            self.wires[WLATERALEND] = Some(w);
            self.wires_built[WLATERALEND] = true;
        }
        self.wires[WLATERALEND].clone().unwrap_or_else(Wire::new)
    }

    /// `TopWire()` (`cxx:726-746`).
    pub fn top_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WTOP] {
            if !self.has_top() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.top_edge();
            Self::add_wire_edge(&mut w, e, true);
            if self.has_sides() {
                let e = self.start_top_edge();
                Self::add_wire_edge(&mut w, e, true);
                let e = self.end_top_edge();
                Self::add_wire_edge(&mut w, e, false);
            }
            Self::complete_wire(&mut w);
            self.wires[WTOP] = Some(w);
            self.wires_built[WTOP] = true;
        }
        self.wires[WTOP].clone()
    }

    /// `BottomWire()` (`cxx:751-773`).
    pub fn bottom_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WBOTTOM] {
            if !self.has_bottom() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.bottom_edge();
            Self::add_wire_edge(&mut w, e, false);
            if self.has_sides() {
                let e = self.end_bottom_edge();
                Self::add_wire_edge(&mut w, e, true);
                let e = self.start_bottom_edge();
                Self::add_wire_edge(&mut w, e, false);
            }
            Self::complete_wire(&mut w);
            self.wires[WBOTTOM] = Some(w);
            self.wires_built[WBOTTOM] = true;
        }
        self.wires[WBOTTOM].clone()
    }

    /// `StartWire()` (`cxx:778-816`).
    pub fn start_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WSTART] {
            if !self.has_sides() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let inverted = self.is_height_inverted();
            let heights_equal = self.are_heights_equal();
            if self.has_bottom() {
                let e = self.start_bottom_edge();
                Self::add_wire_edge(&mut w, e, true);
            }
            if !self.meridian_closed() && !heights_equal {
                if !(self.v_max_infinite() && self.v_min_infinite()) {
                    let e = self.axis_edge();
                    Self::add_wire_edge(&mut w, e, inverted);
                }
            }
            if self.has_top() {
                let e = self.start_top_edge();
                Self::add_wire_edge(&mut w, e, false);
            }
            let e = self.start_edge();
            Self::add_wire_edge(&mut w, e, true);
            Self::complete_wire(&mut w);
            self.wires[WSTART] = Some(w);
            self.wires_built[WSTART] = true;
        }
        self.wires[WSTART].clone()
    }

    /// `AxisStartWire()` (`cxx:822-845`).
    pub fn axis_start_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WAXISSTART] {
            if !self.has_sides() || !(self.v_max_infinite() && self.v_min_infinite()) {
                return None;
            }
            if self.meridian_closed() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.axis_edge();
            Self::add_wire_edge(&mut w, e, false);
            Self::complete_wire(&mut w);
            self.wires[WAXISSTART] = Some(w);
            self.wires_built[WAXISSTART] = true;
        }
        self.wires[WAXISSTART].clone()
    }

    /// `EndWire()` (`cxx:849-887`).
    pub fn end_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WEND] {
            if !self.has_sides() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let inverted = self.is_height_inverted();
            let heights_equal = self.are_heights_equal();
            if self.has_top() {
                let e = self.end_top_edge();
                Self::add_wire_edge(&mut w, e, true);
            }
            if !self.meridian_closed() && !heights_equal {
                if !(self.v_max_infinite() && self.v_min_infinite()) {
                    let e = self.axis_edge();
                    Self::add_wire_edge(&mut w, e, !inverted);
                }
            }
            if self.has_bottom() {
                let e = self.end_bottom_edge();
                Self::add_wire_edge(&mut w, e, false);
            }
            let e = self.end_edge();
            Self::add_wire_edge(&mut w, e, false);
            Self::complete_wire(&mut w);
            self.wires[WEND] = Some(w);
            self.wires_built[WEND] = true;
        }
        self.wires[WEND].clone()
    }

    /// `AxisEndWire()` (`cxx:891-912`).
    pub fn axis_end_wire(&mut self) -> Option<Wire> {
        if !self.wires_built[WAXISEND] {
            if !self.has_sides() || !(self.v_max_infinite() && self.v_min_infinite()) {
                return None;
            }
            if self.meridian_closed() {
                return None;
            }
            let b = TopoBuilder::new();
            let mut w = b.make_wire(&[]);
            let e = self.axis_edge();
            Self::add_wire_edge(&mut w, e, true);
            Self::complete_wire(&mut w);
            self.wires[WAXISEND] = Some(w);
            self.wires_built[WAXISEND] = true;
        }
        self.wires[WAXISEND].clone()
    }

    /// `BRepPrim_Builder::AddWireEdge(W, E, direct)`
    /// (`BRepPrim_Builder.cxx:184-192`): `direct == false` reverses the edge.
    fn add_wire_edge(w: &mut Wire, e: Option<Edge>, direct: bool) {
        let Some(e) = e else {
            return;
        };
        let b = TopoBuilder::new();
        let ee = e.0.oriented(if direct {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        b.add(&mut w.0, &ee);
    }

    /// `BRepPrim_Builder::CompleteWire(W)` (`BRepPrim_Builder.cxx:217-221`):
    /// `W.Closed(BRep_Tool::IsClosed(W))`.
    fn complete_wire(w: &mut Wire) {
        let closed = BRepTool::is_closed(&w.0);
        w.0.set_closed(closed);
    }
}
