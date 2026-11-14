//! `FillGap` adjacent-face extend/trim (`BOPAlgo_RemoveFeatures.cxx:364-898`)
//! plus file-local helpers used by the trim path (`cxx:1424-1969` subset).

use std::collections::{HashMap, HashSet};

use crate::abs::{Orientation, ShapeType};
use crate::algo_tools::AlgoTools;
use crate::algo_tools_face::is_split_to_reverse;
use crate::bop_builder2::BopBuilder;
use crate::bop_hist::{is_supported_type, BopHistory};
use crate::bop_occt_util::{explore, shape_key};
use crate::brep_bnd_lib;
use crate::brep_lib_extend_face::extend_face;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::int_tools_full::IntToolsContext;
use crate::pave_filler::GlueEnum;
use crate::shape::{Edge, Face, TopoShape};
use crate::topo_tools::{
    children_keep_orientation, explorer_shapes, is_same, map_shapes_and_ancestors, shape_map_key,
    ShapeMapKey,
};
use occt_core::bnd::BndBox;

/// `FillGap` (`cxx:371-892`).
pub struct FillGap {
    feature: TopoShape,
    ef_map: HashMap<ShapeMapKey, Vec<TopoShape>>,
    fs_map: HashMap<ShapeMapKey, Vec<TopoShape>>,
    feature_faces: HashSet<ShapeMapKey>,
    has_adjacent_faces: bool,
    solids: Vec<TopoShape>,
    solid_fence: HashSet<ShapeMapKey>,
    /// Original adjacent face -> trimmed images.
    faces: Vec<(TopoShape, Vec<TopoShape>)>,
    history: BopHistory,
}

impl FillGap {
    pub fn new() -> Self {
        Self {
            feature: TopoShape::new(ShapeType::Compound),
            ef_map: HashMap::new(),
            fs_map: HashMap::new(),
            feature_faces: HashSet::new(),
            has_adjacent_faces: false,
            solids: Vec::new(),
            solid_fence: HashSet::new(),
            faces: Vec::new(),
            history: BopHistory::new(),
        }
    }

    pub fn set_feature(&mut self, feature: TopoShape) {
        self.feature = feature;
    }

    pub fn set_ef_map(&mut self, m: HashMap<ShapeMapKey, Vec<TopoShape>>) {
        self.ef_map = m;
    }

    pub fn set_fs_map(&mut self, m: HashMap<ShapeMapKey, Vec<TopoShape>>) {
        self.fs_map = m;
    }

    pub fn has_adjacent_faces(&self) -> bool {
        self.has_adjacent_faces
    }

    pub fn faces(&self) -> &[(TopoShape, Vec<TopoShape>)] {
        &self.faces
    }

    pub fn solids(&self) -> &[TopoShape] {
        &self.solids
    }

    pub fn history(&self) -> &BopHistory {
        &self.history
    }

    pub fn feature_faces_map(&self) -> &HashSet<ShapeMapKey> {
        &self.feature_faces
    }

    /// `FillGap::Perform` (`cxx:419-461`).
    pub fn perform(&mut self) {
        self.history = BopHistory::new();
        let mut mf_adjacent: Vec<TopoShape> = Vec::new();
        let mut adj_fence: HashSet<ShapeMapKey> = HashSet::new();
        self.find_adjacent_faces(&mut mf_adjacent, &mut adj_fence);
        self.has_adjacent_faces = !mf_adjacent.is_empty();
        if !self.has_adjacent_faces {
            return;
        }
        let mut face_ext: Vec<(TopoShape, TopoShape)> = Vec::new();
        self.extend_adjacent_faces(&mf_adjacent, &mut face_ext);
        self.trim_extended_faces(&face_ext);
    }

    /// `FindAdjacentFaces` (`cxx:490-574`).
    fn find_adjacent_faces(
        &mut self,
        mf_adjacent: &mut Vec<TopoShape>,
        adj_fence: &mut HashSet<ShapeMapKey>,
    ) {
        for f in children_keep_orientation(&self.feature) {
            self.feature_faces.insert(shape_key(&f));
        }
        for f in children_keep_orientation(&self.feature) {
            for e in explore(&f, ShapeType::Edge) {
                if let Some(list) = self.ef_map.get(&shape_map_key(&e)) {
                    for af in list {
                        let k = shape_key(af);
                        if !self.feature_faces.contains(&k) && adj_fence.insert(k) {
                            mf_adjacent.push(af.clone());
                        }
                    }
                }
            }
            if let Some(list) = self.fs_map.get(&shape_map_key(&f)) {
                for sol in list {
                    if self.solid_fence.insert(shape_key(sol)) {
                        self.solids.push(sol.clone());
                    }
                }
            }
        }
        for af in mf_adjacent.iter() {
            for e in explore(af, ShapeType::Edge) {
                if let Some(lfaa) = self.ef_map.get(&shape_map_key(&e)) {
                    for faa in lfaa {
                        if let Some(ls) = self.fs_map.get(&shape_map_key(faa)) {
                            for sol in ls {
                                if self.solid_fence.insert(shape_key(sol)) {
                                    self.solids.push(sol.clone());
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// `ExtendAdjacentFaces` (`cxx:577-600`).
    fn extend_adjacent_faces(
        &mut self,
        mf_adjacent: &[TopoShape],
        face_ext: &mut Vec<(TopoShape, TopoShape)>,
    ) {
        let mut feature_box = BndBox::new();
        brep_bnd_lib::add(&self.feature, &mut feature_box, true);
        let an_ext_length = feature_box.square_extent().sqrt();
        for a_f in mf_adjacent {
            let a_f_ext = extend_face(a_f, an_ext_length, true, true, true, true);
            let _ = self.history.add_modified(a_f, a_f_ext.clone());
            face_ext.push((a_f.clone(), a_f_ext));
        }
    }

    /// `TrimExtendedFaces` (`cxx:604-662`).
    fn trim_extended_faces(&mut self, face_ext: &[(TopoShape, TopoShape)]) {
        let mut gf_inter = BopBuilder::new();
        for (_orig, ext) in face_ext {
            gf_inter.add_argument(ext);
        }
        let int_result = if gf_inter.arguments().len() > 1 {
            match gf_inter.perform() {
                Ok(s) => {
                    self.history.merge(gf_inter.history());
                    s
                }
                Err(_) => return,
            }
        } else if let Some(first) = gf_inter.arguments().first() {
            first.clone()
        } else {
            return;
        };

        let ef_ext_map = map_shapes_and_ancestors(&int_result, ShapeType::Edge, ShapeType::Face);
        let feature_edges: HashSet<ShapeMapKey> = explore(&self.feature, ShapeType::Edge)
            .into_iter()
            .map(|e| shape_key(&e))
            .collect();

        for (f_original, f_ext) in face_ext {
            self.trim_face(
                f_ext,
                f_original,
                &feature_edges,
                &ef_ext_map,
                &gf_inter,
            );
        }
    }

    /// `TrimFace` (`cxx:666-874`).
    fn trim_face(
        &mut self,
        the_f_ext: &TopoShape,
        the_f_original: &TopoShape,
        feature_edges: &HashSet<ShapeMapKey>,
        ef_ext_map: &HashMap<ShapeMapKey, Vec<TopoShape>>,
        gf_inter: &BopBuilder,
    ) {
        let Some(f_ext) = Face::wrap(the_f_ext.clone()) else {
            return;
        };
        let Some(f_original) = Face::wrap(the_f_original.clone()) else {
            return;
        };

        let mut m_ext_edges: HashSet<ShapeMapKey> = HashSet::new();
        for e in explore(the_f_ext, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(e.clone()) else {
                continue;
            };
            if BRepTool::is_degenerated(&edge) || BRepTool::is_closed_edge_face(&edge, &f_ext) {
                continue;
            }
            let le_im = take_modified(&e, gf_inter);
            for e_im in le_im {
                if ef_ext_map
                    .get(&shape_map_key(&e_im))
                    .map(|l| l.len() == 1)
                    .unwrap_or(false)
                {
                    m_ext_edges.insert(shape_key(&e_im));
                }
            }
        }

        let mut gf_trim = BopBuilder::new();
        let ext_splits = take_modified(the_f_ext, gf_inter);
        gf_trim.set_arguments(&ext_splits);

        let mut edges_to_check_ori: HashSet<ShapeMapKey> = HashSet::new();
        let mut edges_to_check_ori_shapes: HashMap<ShapeMapKey, TopoShape> = HashMap::new();
        for e in explore(the_f_original, ShapeType::Edge) {
            if feature_edges.contains(&shape_key(&e)) {
                continue;
            }
            gf_trim.add_argument(&e);
            let Some(edge) = Edge::wrap(e.clone()) else {
                continue;
            };
            if !BRepTool::is_degenerated(&edge)
                && !BRepTool::is_closed_edge_face(&edge, &f_original)
            {
                let k = shape_key(&e);
                if !edges_to_check_ori.insert(k.clone()) {
                    edges_to_check_ori.remove(&k);
                    edges_to_check_ori_shapes.remove(&k);
                } else {
                    edges_to_check_ori_shapes.insert(k, e);
                }
            }
        }

        gf_trim.set_glue(GlueEnum::Shift);
        gf_trim.set_non_destructive(true);
        if gf_trim.perform().is_err() {
            return;
        }
        let splits = gf_trim.result().clone();

        let mut lf_trimmed: Vec<TopoShape> = Vec::new();
        for sp in explore(&splits, ShapeType::Face) {
            let mut has_ext = false;
            for e in explore(&sp, ShapeType::Edge) {
                if m_ext_edges.contains(&shape_key(&e)) {
                    has_ext = true;
                    break;
                }
            }
            if !has_ext {
                lf_trimmed.push(sp);
            }
        }

        if lf_trimmed.len() > 1 {
            let mut ef_map: HashMap<ShapeMapKey, Vec<TopoShape>> = HashMap::new();
            for f in &lf_trimmed {
                for (e, faces) in map_shapes_and_ancestors(f, ShapeType::Edge, ShapeType::Face) {
                    ef_map.entry(e).or_default().extend(faces);
                }
            }
            let check_keys: Vec<ShapeMapKey> =
                edges_to_check_ori_shapes.keys().cloned().collect();
            let mut faces_to_avoid: HashSet<ShapeMapKey> = HashSet::new();
            let mut valid_faces: HashSet<ShapeMapKey> = HashSet::new();
            find_extra_shapes(
                &ef_map,
                &edges_to_check_ori_shapes,
                &check_keys,
                &gf_trim,
                &mut faces_to_avoid,
                Some(&mut valid_faces),
            );

            if lf_trimmed.len().saturating_sub(faces_to_avoid.len()) > 1 {
                let kept: Vec<TopoShape> = lf_trimmed
                    .iter()
                    .filter(|f| !faces_to_avoid.contains(&shape_key(f)))
                    .cloned()
                    .collect();
                let bb = TopoBuilder::new();
                let cf = bb.make_compound_of(&kept).0;
                let lcb =
                    AlgoTools::make_connexity_blocks_in(&cf, ShapeType::Edge, ShapeType::Face);
                if lcb.len() > 1 {
                    for cb in &lcb {
                        let mut has_valid = false;
                        for f in children_keep_orientation(cb) {
                            if valid_faces.contains(&shape_key(&f)) {
                                has_valid = true;
                                break;
                            }
                        }
                        if !has_valid {
                            for f in children_keep_orientation(cb) {
                                faces_to_avoid.insert(shape_key(&f));
                            }
                        }
                    }
                }
            }

            lf_trimmed.retain(|f| !faces_to_avoid.contains(&shape_key(f)));
        } else if lf_trimmed.is_empty() {
            for sp in explore(&splits, ShapeType::Face) {
                lf_trimmed.push(sp);
            }
        }

        if !lf_trimmed.is_empty() {
            remove_internal_wires(&mut lf_trimmed);
            self.faces
                .push((the_f_original.clone(), lf_trimmed.clone()));
        }

        self.history.merge(gf_trim.history());

        let mut hist_rem = BopHistory::new();
        let mut res_map: HashSet<ShapeMapKey> = HashSet::new();
        for f in &lf_trimmed {
            for s in explorer_shapes(f, ShapeType::Vertex)
                .into_iter()
                .chain(explorer_shapes(f, ShapeType::Edge))
                .chain(explorer_shapes(f, ShapeType::Face))
            {
                res_map.insert(shape_key(&s));
            }
            res_map.insert(shape_key(f));
        }
        make_removed(&[splits], &mut hist_rem, &res_map);
        self.history.merge(&hist_rem);
    }
}

impl Default for FillGap {
    fn default() -> Self {
        Self::new()
    }
}

/// `TakeModified` list overload (`cxx:1929-1946`).
fn take_modified(the_s: &TopoShape, the_builder: &BopBuilder) -> Vec<TopoShape> {
    let modified = the_builder
        .history()
        .modified(the_s)
        .map(|m| m.to_vec())
        .unwrap_or_default();
    if modified.is_empty() && !the_builder.history().is_deleted(the_s) {
        vec![the_s.clone()]
    } else {
        modified
    }
}

/// `MakeRemoved` (`cxx:1428-1448`).
fn make_removed(the_shapes: &[TopoShape], history: &mut BopHistory, keep: &HashSet<ShapeMapKey>) {
    let mut shapes_map: HashSet<ShapeMapKey> = HashSet::new();
    let mut shapes: Vec<TopoShape> = Vec::new();
    for s in the_shapes {
        for sub in explorer_shapes(s, ShapeType::Vertex)
            .into_iter()
            .chain(explorer_shapes(s, ShapeType::Edge))
            .chain(explorer_shapes(s, ShapeType::Face))
            .chain(explorer_shapes(s, ShapeType::Solid))
        {
            let k = shape_key(&sub);
            if shapes_map.insert(k) {
                shapes.push(sub);
            }
        }
        let k = shape_key(s);
        if shapes_map.insert(k) {
            shapes.push(s.clone());
        }
    }
    for s in shapes {
        if !keep.contains(&shape_key(&s)) && is_supported_type(&s) {
            let _ = history.add_removed(s);
        }
    }
}

/// `FindInternals` + `RemoveInternalWires` (`cxx:1454-1512`).
fn remove_internal_wires(the_shapes: &mut [TopoShape]) {
    let bb = TopoBuilder::new();
    for shape in the_shapes.iter_mut() {
        for mut face in explore(shape, ShapeType::Face) {
            let mut to_remove = Vec::new();
            for ss in children_keep_orientation(&face) {
                if ss.orientation() == Orientation::Internal {
                    to_remove.push(ss);
                } else {
                    for child in children_keep_orientation(&ss) {
                        if child.orientation() == Orientation::Internal {
                            to_remove.push(ss.clone());
                            break;
                        }
                    }
                }
            }
            if !to_remove.is_empty() {
                face.set_free(true);
                for w in &to_remove {
                    bb.remove(&mut face, w);
                }
                face.set_free(false);
            }
        }
    }
}

/// `FindShape` (`cxx:1636-1648`).
fn find_shape(what: &TopoShape, r#where: &TopoShape) -> Option<TopoShape> {
    for s in explore(r#where, what.shape_type()) {
        if is_same(&s, what) {
            return Some(s);
        }
    }
    None
}

/// `FindExtraShapes` (`cxx:1738-1801`).
fn find_extra_shapes(
    connection_map: &HashMap<ShapeMapKey, Vec<TopoShape>>,
    shapes_to_check: &HashMap<ShapeMapKey, TopoShape>,
    shapes_to_check_keys: &[ShapeMapKey],
    the_builder: &BopBuilder,
    shapes_to_avoid: &mut HashSet<ShapeMapKey>,
    valid_shapes: Option<&mut HashSet<ShapeMapKey>>,
) {
    let mut local_valid = HashSet::new();
    let valid = valid_shapes.unwrap_or(&mut local_valid);
    let mut ctx = IntToolsContext::new();
    for k in shapes_to_check_keys {
        let Some(s_to_check) = shapes_to_check.get(k) else {
            continue;
        };
        let ls_im = take_modified(s_to_check, the_builder);
        for s_im in ls_im {
            let Some(to_validate) = connection_map.get(&shape_map_key(&s_im)) else {
                continue;
            };
            for shape_to_validate in to_validate {
                if valid.contains(&shape_key(shape_to_validate)) {
                    continue;
                }
                let Some(s_in_shape) = find_shape(&s_im, shape_to_validate) else {
                    continue;
                };
                let same_ori = !is_split_to_reverse(&s_in_shape, s_to_check, &mut ctx)
                    .unwrap_or(false);
                if same_ori {
                    valid.insert(shape_key(shape_to_validate));
                } else {
                    shapes_to_avoid.insert(shape_key(shape_to_validate));
                }
            }
        }
    }
    for k in valid.iter() {
        shapes_to_avoid.remove(k);
    }
}
