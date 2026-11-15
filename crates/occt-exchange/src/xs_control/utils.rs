//! `XSControl_Utils` (`XSControl_Utils.cxx`) — shape / sequence helpers.

use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Compound, TopoShape, Wire};
use occt_topo::ShapeType;

use crate::transfer::binder::Binder;
use crate::transfer::finder::ShapeMapper;
use crate::transfer::shape_result::shape_result_from_binder;
use crate::transfer::shape_result::binder_from_shape;

/// `XSControl_Utils`.
#[derive(Debug, Default, Clone, Copy)]
pub struct Utils;

impl Utils {
    pub fn new() -> Self {
        Self
    }

    pub fn trace_line(&self, line: &str) {
        println!("{line}");
    }

    /// `CompoundFromSeq` (`cxx:448-460`).
    pub fn compound_from_seq(&self, seq: &[TopoShape]) -> TopoShape {
        let b = TopoBuilder::new();
        b.make_compound_of(seq).0
    }

    /// `ShapeType` (`cxx:462-513`).
    pub fn shape_type(&self, shape: &TopoShape, compound: bool) -> ShapeType {
        let mut res = shape.shape_type();
        if !compound || res != ShapeType::Compound {
            return res;
        }
        res = ShapeType::Shape;
        let children = shape
            .tshape
            .read()
            .map(|t| t.children.clone())
            .unwrap_or_default();
        for sh in children {
            let mut typ = sh.shape_type();
            if typ == ShapeType::Compound {
                typ = self.shape_type(&sh, compound);
            }
            if res == ShapeType::Shape {
                res = typ;
            } else if res == ShapeType::Edge && typ == ShapeType::Wire {
                res = typ;
            } else if res == ShapeType::Wire && typ == ShapeType::Edge {
                continue;
            } else if res == ShapeType::Face && typ == ShapeType::Shell {
                res = typ;
            } else if res == ShapeType::Shell && typ == ShapeType::Face {
                continue;
            } else if res != typ {
                return ShapeType::Compound;
            }
        }
        res
    }

    /// `ShapeValue`.
    pub fn shape_value(&self, seq: &[TopoShape], num: i32) -> Option<TopoShape> {
        if num > 0 && (num as usize) <= seq.len() {
            Some(seq[(num as usize) - 1].clone())
        } else {
            None
        }
    }

    /// `ShapeBinder` (`cxx:680-691`) — hs=true stores shape as binder.
    pub fn shape_binder(&self, shape: TopoShape, _hs: bool) -> std::sync::Arc<dyn Binder> {
        binder_from_shape(shape)
    }

    /// `BinderShape` (`cxx:693-712`).
    pub fn binder_shape_opt(&self, tr: Option<&dyn Binder>) -> Option<TopoShape> {
        if let Some(b) = tr {
            if let Some(sh) = shape_result_from_binder(Some(b)) {
                return Some(sh);
            }
        }
        None
    }

    pub fn binder_shape_from_mapper(&self, mapper: &ShapeMapper) -> TopoShape {
        mapper.value().clone()
    }

    /// `SortedCompound` (`cxx:515-647`) — explore path simplified.
    pub fn sorted_compound(
        &self,
        shape: &TopoShape,
        ty: ShapeType,
        explore: bool,
        compound: bool,
    ) -> Option<TopoShape> {
        let typ = shape.shape_type();
        if typ == ShapeType::Compound || typ == ShapeType::CompSolid {
            let b = TopoBuilder::new();
            let mut parts = Vec::new();
            let children = shape
                .tshape
                .read()
                .map(|t| t.children.clone())
                .unwrap_or_default();
            for child in children {
                if let Some(sh0) = self.sorted_compound(&child, ty, explore, compound) {
                    if sh0.shape_type() == ShapeType::Compound && !compound {
                        let sub = sh0
                            .tshape
                            .read()
                            .map(|t| t.children.clone())
                            .unwrap_or_default();
                        parts.extend(sub);
                    } else {
                        parts.push(sh0);
                    }
                }
            }
            return match parts.len() {
                0 => None,
                1 => Some(parts.into_iter().next().unwrap()),
                _ => Some(b.make_compound_of(&parts).0),
            };
        }
        if typ == ty {
            return Some(shape.clone());
        }
        if typ == ShapeType::Edge && ty == ShapeType::Wire {
            let b = TopoBuilder::new();
            let mut w = Wire::new();
            // add edge into wire via builder if available
            let _ = (&b, &mut w);
            return Some(shape.clone()); // keep edge if wire make incomplete
        }
        if typ == ShapeType::Face && ty == ShapeType::Shell {
            return Some(shape.clone());
        }
        if !explore {
            return None;
        }
        // Classical explore: collect matching type descendants.
        let mut parts = Vec::new();
        collect_of_type(shape, ty, &mut parts);
        match parts.len() {
            0 => None,
            1 => Some(parts.into_iter().next().unwrap()),
            _ => {
                let b = TopoBuilder::new();
                Some(b.make_compound_of(&parts).0)
            }
        }
    }

    pub fn seq_length_shapes(&self, seq: &[TopoShape]) -> i32 {
        seq.len() as i32
    }
}

fn collect_of_type(shape: &TopoShape, ty: ShapeType, out: &mut Vec<TopoShape>) {
    if shape.shape_type() == ty {
        out.push(shape.clone());
        return;
    }
    let children = shape
        .tshape
        .read()
        .map(|t| t.children.clone())
        .unwrap_or_default();
    for c in children {
        collect_of_type(&c, ty, out);
    }
}

// Silence unused Compound import if make path unused
#[allow(dead_code)]
fn _use_compound(_: &Compound) {}
