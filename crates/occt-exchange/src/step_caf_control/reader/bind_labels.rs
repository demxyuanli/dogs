//! Bind STEP representation-item entity ids to XCAF shape labels and
//! TransferBRep binders so `createGDTObjectInXCAF` / `getShapeLabel` resolve
//! non-empty `shape_labels_*` (`STEPCAFControl_Reader.cxx:3305-3324`,
//! SettleShapeData `cxx:6074-6158`).

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::transfer::process::TransientProcess;
use crate::transfer_brep::set_shape_result;
use crate::xcaf_doc::{ShapeTool, XcafDocument};
use crate::xs_control::XsWorkSession;

use super::CafReader;

impl CafReader {
    /// After AddShape, bind ABSR / MSB / shell / face representation items to
    /// labels and install TransferBRep shape binders on the session TP.
    pub(crate) fn bind_entity_labels_from_transfer(
        &mut self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        root_labels: &[usize],
    ) {
        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => return,
        };
        let idx = match GdtEntityIndex::from_content(&content) {
            Ok(i) => i,
            Err(_) => return,
        };

        // Ensure a TransientProcess is available for ShapeResult lookups.
        let tp = self.ensure_transient_process(4096);

        let mut root_shapes: Vec<(usize, TopoShape)> = Vec::new();
        for &lab in root_labels {
            if let Some(sh) = doc.get(lab).and_then(|l| l.shape.clone()) {
                root_shapes.push((lab, sh));
            }
        }
        if root_shapes.is_empty() {
            // Fall back to shape_map values.
            for (_key, &lab) in &self.shape_map {
                if let Some(sh) = doc.get(lab).and_then(|l| l.shape.clone()) {
                    root_shapes.push((lab, sh));
                }
            }
        }

        let mut absr_ids: Vec<usize> = Vec::new();
        let mut msb_ids: Vec<usize> = Vec::new();
        for (&id, ty) in &idx.type_of {
            let u = type_upper(ty);
            if u.contains("ADVANCED_BREP_SHAPE_REPRESENTATION")
                || u.contains("MANIFOLD_SURFACE_SHAPE_REPRESENTATION")
                || u == "SHAPE_REPRESENTATION"
            {
                absr_ids.push(id);
            }
            if u.contains("MANIFOLD_SOLID_BREP") || u.contains("BREP_WITH_VOIDS") {
                msb_ids.push(id);
            }
        }
        absr_ids.sort_unstable();
        msb_ids.sort_unstable();

        // Pair top-level representation entities with transferred root labels
        // in file order (`getShapeLabel` + binder path).
        for (i, &lab) in root_shapes.iter().map(|(l, _)| l).enumerate() {
            if let Some(&absr) = absr_ids.get(i) {
                self.entity_labels.insert(absr, lab);
                if let Some((_, sh)) = root_shapes.get(i) {
                    set_shape_result(tp.as_ref(), absr as EntityId, sh.clone());
                    // Also bind first MSB under this ABSR.
                    for &shared in idx.shareds_of(absr) {
                        let u = idx.type_name(shared).map(type_upper).unwrap_or_default();
                        if u.contains("MANIFOLD_SOLID_BREP") || u.contains("BREP_WITH_VOIDS") {
                            self.entity_labels.insert(shared, lab);
                            set_shape_result(tp.as_ref(), shared as EntityId, sh.clone());
                        }
                    }
                }
            } else if let Some(&msb) = msb_ids.get(i) {
                self.entity_labels.insert(msb, lab);
                if let Some((_, sh)) = root_shapes.get(i) {
                    set_shape_result(tp.as_ref(), msb as EntityId, sh.clone());
                }
            }
        }

        // SettleShapeData-style: named representation items under bound roots
        // get sub-labels when binders resolve (`cxx:6074-6158`).
        let bound: Vec<(usize, usize)> = self.entity_labels.iter().map(|(&e, &l)| (e, l)).collect();
        for (ent_id, root_lab) in bound {
            self.settle_named_subshapes(&idx, doc, s_tool, tp.as_ref(), ent_id, root_lab);
        }
    }

    fn settle_named_subshapes(
        &mut self,
        idx: &GdtEntityIndex,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        tp: &TransientProcess,
        repr_or_item: usize,
        root_lab: usize,
    ) {
        let items: Vec<usize> = if let Some(rec) = idx.records.get(&repr_or_item) {
            let mut ids = crate::step::dim_tol::parse_util::ref_or_list(
                rec.args.get(1).map(String::as_str),
            );
            if ids.is_empty() {
                ids = idx.shareds_of(repr_or_item).to_vec();
            }
            ids
        } else {
            idx.shareds_of(repr_or_item).to_vec()
        };
        for item in items {
            let name = idx
                .records
                .get(&item)
                .and_then(|r| r.args.first())
                .map(|s| crate::step::dim_tol::parse_util::req_str(Some(s.as_str())))
                .unwrap_or_default();
            if name.is_empty() {
                continue;
            }
            // Prefer binder shape (`cxx:6092-6098`).
            let shape = crate::transfer_brep::shape_result(tp, item as EntityId);
            if let Some(sh) = shape {
                if let Ok((sub_l, _is_new)) = s_tool.add_sub_shape(doc, root_lab, sh.clone()) {
                    doc.set_name(sub_l, name);
                    s_tool.set_shape(doc, sub_l, sh);
                    self.entity_labels.insert(item, sub_l);
                }
            } else if let Some(&existing) = self.entity_labels.get(&item) {
                let _ = existing;
            }
        }
    }

    fn ensure_transient_process(&mut self, nb: i32) -> Arc<TransientProcess> {
        if let Some(tp) = self.transient_process() {
            return tp;
        }
        let ws = match &self.session {
            Some(s) => s.clone(),
            None => {
                let ws = Arc::new(std::sync::Mutex::new(XsWorkSession::new()));
                self.session = Some(ws.clone());
                ws
            }
        };
        let tp = TransientProcess::new(nb);
        if let Ok(guard) = ws.lock() {
            guard.transfer_reader().set_transient_process(Some(tp.clone()));
        }
        tp
    }
}
