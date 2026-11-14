//! `ShapeExtend_Explorer` (`ShapeExtend_Explorer.cxx`, ~380 lines).
//!
//! Compound/sequence conversion, type homogenisation and list dispatch.
//! `SeqFromCompound` / `CompoundFromSeq` / `FillList` also appear as private
//! helpers in `free_bounds`; this type is the public ShapeExtend API.

use crate::abs::ShapeType;
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Shell, TopoShape, Wire};
use crate::topo_tools::{children_keep_orientation, explorer_shapes};

/// `ShapeExtend_Explorer`.
#[derive(Debug, Default, Clone, Copy)]
pub struct ShapeExtendExplorer;

impl ShapeExtendExplorer {
    /// `ShapeExtend_Explorer()` (`cxx:28`).
    pub fn new() -> Self {
        Self
    }

    /// `CompoundFromSeq` (`cxx:32-44`).
    pub fn compound_from_seq(&self, seq: &[TopoShape]) -> TopoShape {
        let builder = TopoBuilder::new();
        let mut c = Compound::new();
        for s in seq {
            builder.add_compound(&mut c, s);
        }
        c.0
    }

    /// `SeqFromCompound` (`cxx:70-86`).
    pub fn seq_from_compound(&self, comp: &TopoShape, expcomp: bool) -> Vec<TopoShape> {
        let mut list = Vec::new();
        if comp.is_null() {
            return list;
        }
        if comp.shape_type() != ShapeType::Compound {
            list.push(comp.clone());
            return list;
        }
        fill_list(&mut list, comp, expcomp);
        list
    }

    /// `ListFromSeq` (`cxx:90-108`).
    pub fn list_from_seq(&self, seq: &[TopoShape], clear: bool, out: &mut Vec<TopoShape>) {
        if clear {
            out.clear();
        }
        out.extend(seq.iter().cloned());
    }

    /// `SeqFromList` (`cxx:112-123`).
    pub fn seq_from_list(&self, list: &[TopoShape]) -> Vec<TopoShape> {
        list.to_vec()
    }

    /// `ShapeType` (`cxx:127-179`).
    pub fn shape_type(&self, shape: &TopoShape, compound: bool) -> ShapeType {
        if shape.is_null() {
            return ShapeType::Shape;
        }
        let mut res = shape.shape_type();
        if !compound || res != ShapeType::Compound {
            return res;
        }
        res = ShapeType::Shape;
        for sh in children_keep_orientation(shape) {
            if sh.is_null() {
                continue;
            }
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

    /// `SortedCompound` (`cxx:183-315`).
    pub fn sorted_compound(
        &self,
        shape: &TopoShape,
        ty: ShapeType,
        explore: bool,
        compound: bool,
    ) -> Option<TopoShape> {
        if shape.is_null() {
            return Some(shape.clone());
        }
        let mut typ = shape.shape_type();
        let mut sh = shape.clone();
        let mut sh0: Option<TopoShape> = None;
        let mut nb = 0i32;

        if typ == ShapeType::Compound || typ == ShapeType::CompSolid {
            let builder = TopoBuilder::new();
            let mut c = Compound::new();
            for child in children_keep_orientation(shape) {
                let Some(got) = self.sorted_compound(&child, ty, explore, compound) else {
                    continue;
                };
                if got.is_null() {
                    continue;
                }
                sh0 = Some(got.clone());
                sh = got.clone();
                typ = sh.shape_type();
                if typ == ShapeType::Compound && !compound {
                    for sub in children_keep_orientation(&sh) {
                        nb += 1;
                        sh = sub.clone();
                        builder.add_compound(&mut c, &sub);
                    }
                } else {
                    nb += 1;
                    builder.add_compound(&mut c, &sh);
                }
            }
            if nb == 0 {
                return None;
            } else if nb == 1 {
                return sh0;
            }
            return Some(c.0);
        }

        if typ == ty {
            return Some(shape.clone());
        }
        if typ == ShapeType::Edge && ty == ShapeType::Wire {
            let builder = TopoBuilder::new();
            let mut w = Wire::new();
            builder.add(&mut w.0, shape);
            return Some(w.0);
        }
        if typ == ShapeType::Face && ty == ShapeType::Shell {
            let builder = TopoBuilder::new();
            let mut s = Shell::new();
            builder.add(&mut s.0, shape);
            return Some(s.0);
        }

        if !explore {
            return None;
        }

        if typ == ShapeType::Solid && compound {
            let builder = TopoBuilder::new();
            let mut c = Compound::new();
            for child in children_keep_orientation(shape) {
                let Some(got) = self.sorted_compound(&child, ty, explore, compound) else {
                    continue;
                };
                if got.is_null() {
                    continue;
                }
                sh0 = Some(got.clone());
                sh = got;
                nb += 1;
                builder.add_compound(&mut c, &sh);
            }
            if nb == 0 {
                return None;
            } else if nb == 1 {
                return sh0;
            }
            return Some(c.0);
        }

        let builder = TopoBuilder::new();
        let mut cc = Compound::new();
        for cur in explorer_shapes(shape, ty) {
            nb += 1;
            sh = cur.clone();
            builder.add_compound(&mut cc, &cur);
        }
        if nb == 0 {
            None
        } else if nb == 1 {
            Some(sh)
        } else {
            Some(cc.0)
        }
    }

    /// `DispatchList` (`cxx:319-405`).
    pub fn dispatch_list(
        &self,
        list: &[TopoShape],
        vertices: &mut Vec<TopoShape>,
        edges: &mut Vec<TopoShape>,
        wires: &mut Vec<TopoShape>,
        faces: &mut Vec<TopoShape>,
        shells: &mut Vec<TopoShape>,
        solids: &mut Vec<TopoShape>,
        compsols: &mut Vec<TopoShape>,
        compounds: &mut Vec<TopoShape>,
    ) {
        for sh in list {
            if sh.is_null() {
                continue;
            }
            match sh.shape_type() {
                ShapeType::Vertex => vertices.push(sh.clone()),
                ShapeType::Edge => edges.push(sh.clone()),
                ShapeType::Wire => wires.push(sh.clone()),
                ShapeType::Face => faces.push(sh.clone()),
                ShapeType::Shell => shells.push(sh.clone()),
                ShapeType::Solid => solids.push(sh.clone()),
                ShapeType::CompSolid => compsols.push(sh.clone()),
                ShapeType::Compound => compounds.push(sh.clone()),
                ShapeType::Shape => {}
            }
        }
    }
}

/// `FillList` (`cxx:48-68`).
fn fill_list(list: &mut Vec<TopoShape>, comp: &TopoShape, expcomp: bool) {
    for sub in children_keep_orientation(comp) {
        if sub.shape_type() != ShapeType::Compound {
            list.push(sub);
        } else if !expcomp {
            list.push(sub);
        } else {
            fill_list(list, &sub, expcomp);
        }
    }
}
