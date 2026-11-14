use super::prelude::*;
use super::ShapeFixWireframe;

impl ShapeFixWireframe {
    pub fn fix_small_edges(&mut self) -> bool {
        let mut small = HashSet::new();
        let mut e2f = HashMap::new();
        let mut fws = HashMap::new();
        let mut multy = HashSet::new();
        if !self.check_small_edges(&mut small, &mut e2f, &mut fws, &mut multy) {
            return false;
        }
        let drop = self.mode_drop_small_edges;
        self.merge_small_edges(&mut small, &mut e2f, &mut fws, &mut multy, drop, self.limit_angle)
    }
    pub fn check_small_edges(
        &self,
        small_edges: &mut HashSet<ShapeMapKey>,
        edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        multy_edges: &mut HashSet<ShapeMapKey>,
    ) -> bool {
        let Some(shape) = self.shape.as_ref() else {
            return false;
        };
        small_edges.clear();
        edge_to_faces.clear();
        face_with_small.clear();
        multy_edges.clear();
        for face in faces_of(shape) {
            for edge in edges_of(&face.0) {
                edge_to_faces
                    .entry(shape_map_key(&edge.0))
                    .or_default()
                    .push(face.0.clone());
            }
        }
        for (ek, faces) in edge_to_faces.iter() {
            if faces.len() > 2 {
                multy_edges.insert(ek.clone());
            }
        }
        let preci = self.precision.max(CONFUSION);
        for edge_s in explorer_shapes(shape, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(edge_s.clone()) else {
                continue;
            };
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
            let Some(c) = BRepTool::edge_curve_world(&edge) else {
                continue;
            };
            let (f, l) = BRepTool::edge_parameters(&edge);
            if c.d0(f).distance(&c.d0(l)) < preci {
                let ek = shape_map_key(&edge.0);
                small_edges.insert(ek.clone());
                if let Some(flist) = edge_to_faces.get(&ek) {
                    for face in flist {
                        face_with_small
                            .entry(shape_map_key(face))
                            .or_default()
                            .push(edge.0.clone());
                    }
                }
            }
        }
        !small_edges.is_empty()
    }
    pub fn merge_small_edges(
        &mut self,
        small_edges: &mut HashSet<ShapeMapKey>,
        edge_to_faces: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        face_with_small: &mut HashMap<ShapeMapKey, Vec<TopoShape>>,
        multy_edges: &mut HashSet<ShapeMapKey>,
        mode_drop: bool,
        limit_angle: f64,
    ) -> bool {
        let Some(shape) = self.shape.clone() else {
            return false;
        };
        let (done, status) = merge_small_edges_impl(
            &shape,
            &mut self.context,
            small_edges,
            edge_to_faces,
            face_with_small,
            multy_edges,
            mode_drop,
            limit_angle,
            self.limit_angle,
            self.mode_drop_small_edges,
            self.precision,
        );
        self.status_small_edges |= status;
        if done {
            self.shape = Some(self.context.apply(&shape));
        }
        done
    }
}
