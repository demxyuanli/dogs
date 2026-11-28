//! `BRepToIGESBRep_Entity` — B-rep write mode (`write.iges.brep.mode = 1`).
//!
//! Source: `BRepToIGESBRep_Entity.cxx`. Faces mode (`write_mode = 0`) stays on
//! `emit_face` / `emit_shell` / `emit_solid`. This module is the
//! `IGESControl_Writer.cxx:119-123` B1 arm.
//!
//! Emit order differs from OCCT's handle-then-Init pattern: vertices/edges are
//! pre-collected so 502/504 DEs exist before 508 Loop params are written. Entity
//! content follows the `.cxx` WriteOwnParams layouts.

use super::prelude::*;
use super::*;

use occt_topo::abs::Orientation;
use occt_topo::brep_tools_wire_explorer::WireExplorer;
use occt_topo::shape::Wire;
use occt_topo::shape_analysis::outer_wire;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

/// Shared VertexList / EdgeList maps for one `TransferShape` call
/// (`BRepToIGESBRep_Entity.hxx` myVertices / myEdges / myCurves). The keys are
/// `TopTools_ShapeMapHasher` keys: `myVertices` / `myEdges` are
/// `TopTools_IndexedMapOfShape` (`BRepToIGESBRep_Entity.hxx`), whose index is
/// `TopoDS_Shape::IsSame` — the `TShape` plus its `TopLoc_Location`.
struct BRepIgesMaps {
    vertices: HashMap<ShapeMapKey, i32>,
    vertex_points: Vec<[f64; 3]>,
    edges: HashMap<ShapeMapKey, i32>,
    edge_curves: Vec<usize>,
    edge_starts: Vec<i32>,
    edge_ends: Vec<i32>,
}

impl BRepIgesMaps {
    fn new() -> Self {
        Self {
            vertices: HashMap::new(),
            vertex_points: Vec::new(),
            edges: HashMap::new(),
            edge_curves: Vec::new(),
            edge_starts: Vec::new(),
            edge_ends: Vec::new(),
        }
    }

    /// `AddVertex` (`cxx:146-161`). `GetUnit` default is 1.0.
    fn add_vertex(&mut self, v: &Vertex) -> i32 {
        let key = shape_map_key(&v.0);
        if let Some(&i) = self.vertices.get(&key) {
            return i;
        }
        // `BRep_Tool::Pnt(myvertex)` (`cxx:124`): the placed point.
        let p = BRepTool::vertex_point_world(v);
        self.vertex_points.push([p.x(), p.y(), p.z()]);
        let idx = self.vertex_points.len() as i32;
        self.vertices.insert(key, idx);
        idx
    }

    fn index_edge(&self, e: &Edge) -> i32 {
        let key = shape_map_key(&e.0);
        self.edges.get(&key).copied().unwrap_or(0)
    }

    /// `AddEdge` (`cxx:227-245`).
    fn add_edge(&mut self, e: &Edge, curve_de: usize) -> i32 {
        let key = shape_map_key(&e.0);
        if let Some(&i) = self.edges.get(&key) {
            return i;
        }
        let (v1, v2) = edge_vertices(e);
        let start = v1.as_ref().map(|v| self.add_vertex(v)).unwrap_or(0);
        let end = v2.as_ref().map(|v| self.add_vertex(v)).unwrap_or(0);
        self.edge_curves.push(curve_de);
        self.edge_starts.push(start);
        self.edge_ends.push(end);
        let idx = self.edge_curves.len() as i32;
        self.edges.insert(key, idx);
        idx
    }
}

impl IgesWriter {
    /// `BRepToIGESBRep_Entity::TransferShape` (`cxx:249-330`).
    pub(super) fn emit_shape_brep(&mut self, shape: &TopoShape) -> Option<usize> {
        let mut maps = BRepIgesMaps::new();
        self.brep_precollect_shape(shape, &mut maps);
        let (vlist, elist) = self.brep_emit_lists(&maps);
        let vlist_de = vlist.unwrap_or(0);
        let elist_de = elist.unwrap_or(0);
        match shape.shape_type() {
            ShapeType::Face => {
                self.brep_transfer_face(&Face(shape.clone()), &maps, elist_de, vlist_de)
            }
            ShapeType::Shell => {
                self.brep_transfer_shell(&Shell(shape.clone()), &maps, elist_de, vlist_de)
            }
            ShapeType::Solid => {
                self.brep_transfer_solid(&Solid(shape.clone()), &maps, elist_de, vlist_de)
            }
            ShapeType::CompSolid => {
                self.brep_transfer_compsolid(shape, &maps, elist_de, vlist_de)
            }
            ShapeType::Compound => {
                self.brep_transfer_compound(shape, &maps, elist_de, vlist_de)
            }
            // `cxx:261-288`: alone Vertex/Edge/Wire are not IGESBRep entities.
            _ => None,
        }
    }

    /// Walk the shape, emit 3-D edge curves, fill vertex/edge maps.
    fn brep_precollect_shape(&mut self, shape: &TopoShape, maps: &mut BRepIgesMaps) {
        match shape.shape_type() {
            ShapeType::Face => self.brep_precollect_face(&Face(shape.clone()), maps),
            ShapeType::Shell | ShapeType::Solid | ShapeType::CompSolid | ShapeType::Compound => {
                for child in occt_topo::iterator::cumulated_children(shape) {
                    self.brep_precollect_shape(&child, maps);
                }
            }
            ShapeType::Edge => {
                let e = Edge(shape.clone());
                self.brep_register_edge(&e, maps);
            }
            _ => {}
        }
    }

    fn brep_precollect_face(&mut self, f: &Face, maps: &mut BRepIgesMaps) {
        let mut face = f.clone();
        if face.0.orientation() == Orientation::Reversed {
            face.0.reverse();
        }
        for w in wires_of_face(&face) {
            let mut we = WireExplorer::of_wire_on_face(&w, &face);
            while we.more() {
                if let Some(e) = we.current_edge() {
                    self.brep_register_edge(&e, maps);
                }
                we.next();
            }
        }
    }

    fn brep_register_edge(&mut self, e: &Edge, maps: &mut BRepIgesMaps) {
        if BRepTool::is_degenerated(e) {
            let (v1, _) = edge_vertices(e);
            if let Some(v) = v1 {
                maps.add_vertex(&v);
            }
            return;
        }
        if maps.index_edge(e) != 0 {
            return;
        }
        if let Some(c3d) = self.brep_emit_edge_curve3d(e) {
            maps.add_edge(e, c3d);
        }
    }

    /// `TransferVertexList` / `TransferEdgeList` (`cxx:107-211`).
    fn brep_emit_lists(&mut self, maps: &BRepIgesMaps) -> (Option<usize>, Option<usize>) {
        let vlist = if maps.vertex_points.is_empty() {
            None
        } else {
            let mut params = format!("502,{}", maps.vertex_points.len());
            for p in &maps.vertex_points {
                params.push_str(&format!(",{},{},{}", num(p[0]), num(p[1]), num(p[2])));
            }
            params.push(';');
            Some(self.emit(502, 1, params))
        };
        let elist = if maps.edge_curves.is_empty() {
            None
        } else {
            let n = maps.edge_curves.len();
            let mut refs = Vec::new();
            let mut params = format!("504,{n}");
            let vlist_de = vlist.unwrap_or(0);
            for i in 0..n {
                let ck = refs.len();
                refs.push(maps.edge_curves[i]);
                params.push_str(&format!(",#{ck}"));
                if vlist_de != 0 {
                    let vk = refs.len();
                    refs.push(vlist_de);
                    params.push_str(&format!(",#{vk},{}", maps.edge_starts[i]));
                    let vk2 = refs.len();
                    refs.push(vlist_de);
                    params.push_str(&format!(",#{vk2},{}", maps.edge_ends[i]));
                } else {
                    params.push_str(&format!(",0,{},0,{}", maps.edge_starts[i], maps.edge_ends[i]));
                }
            }
            params.push(';');
            Some(self.emit_refs(504, 1, params, &refs))
        };
        (vlist, elist)
    }

    /// BRep-mode 3-D edge (`BRWire.cxx:303-312`): do not reverse on REVERSED.
    fn brep_emit_edge_curve3d(&mut self, e: &Edge) -> Option<usize> {
        if BRepTool::is_degenerated(e) {
            return None;
        }
        // `BRWire.cxx:282-302`: `BRep_Tool::Curve(theEdge, L, First, Last)` then
        // `Curve3d->Transformed(L.Transformation())`.
        let curve = BRepTool::edge_curve_world(e)?;
        let (first, last) = BRepTool::edge_parameters(e);
        match self.emit_curve_range(curve.as_ref(), first, last) {
            Some(idx) => Some(idx),
            None => {
                let p1 = curve.d0(first);
                let p2 = curve.d0(last);
                Some(self.emit_line(&p1, &p2))
            }
        }
    }

    /// `TransferWire` (`cxx:395-528`) -> 508.
    fn brep_transfer_wire(
        &mut self,
        wire: &Wire,
        face: &Face,
        maps: &BRepIgesMaps,
        edge_list_de: usize,
        vertex_list_de: usize,
    ) -> Option<usize> {
        let mut types = Vec::new();
        let mut indices = Vec::new();
        let mut orients = Vec::new();
        let mut curves2d: Vec<Option<usize>> = Vec::new();
        let uv = face_uv_bounds_finite(face);

        let mut we = WireExplorer::of_wire_on_face(wire, face);
        while we.more() {
            let Some(e) = we.current_edge() else {
                we.next();
                continue;
            };
            // `BRepToIGESBRep_Entity::TransferWire` (`cxx:427`) ->
            // `TransferEdge(edge, face, length)` (`cxx:358-389`) ->
            // `BR.TransferEdge(edge, face, anEmptyMap, length, true)`
            // (`cxx:374`): the BRep-mode caller passes `theIsBRepMode = true`, so
            // a degenerated edge still gets its p-curve.
            let ent2d = self.transfer_edge_uv(&e, face, uv, None, true);
            curves2d.push(ent2d);
            if BRepTool::is_degenerated(&e) {
                let (v1, _) = edge_vertices(&e);
                let idx = v1
                    .as_ref()
                    .and_then(|v| {
                        let key = shape_map_key(&v.0);
                        maps.vertices.get(&key).copied()
                    })
                    .unwrap_or(0);
                types.push(1);
                indices.push(idx);
            } else {
                types.push(0);
                indices.push(maps.index_edge(&e));
            }
            orients.push(e.0.orientation() == Orientation::Forward);
            we.next();
        }
        if types.is_empty() {
            return None;
        }
        let n = types.len();
        let mut refs = Vec::new();
        let mut params = format!("508,{n}");
        for i in 0..n {
            params.push_str(&format!(",{}", types[i]));
            let list_de = if types[i] == 0 {
                edge_list_de
            } else {
                vertex_list_de
            };
            if list_de != 0 {
                let k = refs.len();
                refs.push(list_de);
                params.push_str(&format!(",#{k},{}", indices[i]));
            } else {
                params.push_str(&format!(",0,{}", indices[i]));
            }
            params.push_str(if orients[i] { ",1" } else { ",0" });
            match curves2d[i] {
                Some(c) => {
                    let ck = refs.len();
                    refs.push(c);
                    params.push_str(&format!(",1,0,#{ck}"));
                }
                None => params.push_str(",0"),
            }
        }
        params.push(';');
        Some(self.emit_refs(508, 1, params, &refs))
    }

    /// `TransferFace` (`cxx:535-657`) -> 510.
    fn brep_transfer_face(
        &mut self,
        f: &Face,
        maps: &BRepIgesMaps,
        elist_de: usize,
        vlist_de: usize,
    ) -> Option<usize> {
        let mut face = f.clone();
        let mut reversed = false;
        if face.0.orientation() == Orientation::Reversed {
            face.0.reverse();
            reversed = true;
        }
        let surf = self.emit_face_surface(&face, None)?;
        let outer = outer_wire(&face);
        let wires = wires_of_face(&face);
        let mut loop_des = Vec::new();
        let mut has_outer = false;
        if let Some(ref ow) = outer {
            if let Some(lp) = self.brep_transfer_wire(ow, &face, maps, elist_de, vlist_de) {
                loop_des.push(lp);
                has_outer = true;
            }
        }
        for w in &wires {
            if let Some(ref ow) = outer {
                if Arc::ptr_eq(&ow.0.tshape, &w.0.tshape) {
                    continue;
                }
            }
            if let Some(lp) = self.brep_transfer_wire(w, &face, maps, elist_de, vlist_de) {
                loop_des.push(lp);
            }
        }
        if reversed {
            face.0.reverse();
        }
        let mut refs = Vec::with_capacity(1 + loop_des.len());
        refs.push(surf);
        refs.extend(loop_des.iter().copied());
        let nb_loops = loop_des.len();
        let mut params = format!("510,#0,{nb_loops},{}", if has_outer { 1 } else { 0 });
        for i in 0..nb_loops {
            params.push_str(&format!(",#{}", i + 1));
        }
        params.push(';');
        Some(self.emit_refs(510, 1, params, &refs))
    }

    /// `TransferShell` (`cxx:663-732`) -> 514.
    fn brep_transfer_shell(
        &mut self,
        sh: &Shell,
        maps: &BRepIgesMaps,
        elist_de: usize,
        vlist_de: usize,
    ) -> Option<usize> {
        let faces: Vec<TopoShape> = occt_topo::iterator::cumulated_children(&sh.0)
            .into_iter()
            .filter(|h| h.shape_type() == ShapeType::Face)
            .collect();
        let mut face_des = Vec::new();
        let mut flags = Vec::new();
        for fshape in &faces {
            let mut f = Face(fshape.clone());
            if sh.0.orientation() == Orientation::Reversed {
                f.0.reverse();
            }
            let ori_fwd = f.0.orientation() == Orientation::Forward;
            if let Some(de) = self.brep_transfer_face(&f, maps, elist_de, vlist_de) {
                face_des.push(de);
                flags.push(ori_fwd);
            }
        }
        if face_des.is_empty() {
            return None;
        }
        let n = face_des.len();
        let mut params = format!("514,{n}");
        for i in 0..n {
            params.push_str(&format!(",#{i},{}", if flags[i] { 1 } else { 0 }));
        }
        params.push(';');
        Some(self.emit_refs(514, 1, params, &face_des))
    }

    /// `TransferSolid` (`cxx:738-800`) -> 186.
    fn brep_transfer_solid(
        &mut self,
        s: &Solid,
        maps: &BRepIgesMaps,
        elist_de: usize,
        vlist_de: usize,
    ) -> Option<usize> {
        let shells: Vec<TopoShape> = occt_topo::iterator::cumulated_children(&s.0)
            .into_iter()
            .filter(|h| h.shape_type() == ShapeType::Shell)
            .collect();
        let mut shell_des = Vec::new();
        let mut flags = Vec::new();
        for sh in &shells {
            let shell = Shell(sh.clone());
            let ori_fwd = shell.0.orientation() == Orientation::Forward;
            if let Some(de) = self.brep_transfer_shell(&shell, maps, elist_de, vlist_de) {
                shell_des.push(de);
                flags.push(ori_fwd);
            }
        }
        if shell_des.is_empty() {
            return None;
        }
        let nvoid = shell_des.len().saturating_sub(1);
        let mut params = format!("186,#0,{},{nvoid}", if flags[0] { 1 } else { 0 });
        for i in 0..nvoid {
            params.push_str(&format!(
                ",#{},{}",
                i + 1,
                if flags[i + 1] { 1 } else { 0 }
            ));
        }
        params.push(';');
        Some(self.emit_refs(186, 0, params, &shell_des))
    }

    fn brep_transfer_compsolid(
        &mut self,
        shape: &TopoShape,
        maps: &BRepIgesMaps,
        elist_de: usize,
        vlist_de: usize,
    ) -> Option<usize> {
        let solids: Vec<TopoShape> = occt_topo::iterator::cumulated_children(shape)
            .into_iter()
            .filter(|h| h.shape_type() == ShapeType::Solid)
            .collect();
        let refs: Vec<usize> = solids
            .iter()
            .filter_map(|s| self.brep_transfer_solid(&Solid(s.clone()), maps, elist_de, vlist_de))
            .collect();
        self.group_or_single(refs)
    }

    fn brep_transfer_compound(
        &mut self,
        shape: &TopoShape,
        maps: &BRepIgesMaps,
        elist_de: usize,
        vlist_de: usize,
    ) -> Option<usize> {
        let kids: Vec<TopoShape> = shape.tshape.read().ok()?.children.clone();
        let mut refs = Vec::new();
        for k in &kids {
            let r = match k.shape_type() {
                ShapeType::Solid => {
                    self.brep_transfer_solid(&Solid(k.clone()), maps, elist_de, vlist_de)
                }
                ShapeType::Shell => {
                    self.brep_transfer_shell(&Shell(k.clone()), maps, elist_de, vlist_de)
                }
                ShapeType::Face => {
                    self.brep_transfer_face(&Face(k.clone()), maps, elist_de, vlist_de)
                }
                ShapeType::CompSolid => {
                    self.brep_transfer_compsolid(k, maps, elist_de, vlist_de)
                }
                ShapeType::Compound => {
                    self.brep_transfer_compound(k, maps, elist_de, vlist_de)
                }
                _ => None,
            };
            if let Some(de) = r {
                refs.push(de);
            }
        }
        self.group_or_single(refs)
    }
}
