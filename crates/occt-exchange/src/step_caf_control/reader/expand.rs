//! `ExpandSubShapes` and related helpers
//! (`STEPCAFControl_Reader.cxx:6074-6405`).

use std::collections::HashMap;

use occt_topo::topo_tools::ShapeMapKey;

use crate::if_select::Static;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::xcaf_doc::{ShapeTool, XcafDocument};

use super::add_shape::ProductDefId;
use super::CafReader;

impl CafReader {
    /// `ExpandSubShapes` (`cxx:6162-6284`).
    ///
    /// Early-out mirrors `ReadSubshapeNames` static (`cxx:6173-6176`, default 0
    /// from `Controller.cxx:73`). When on, walks typed ShapeRepresentation items
    /// for ManifoldSolidBrep / SBSM / Shell expand.
    pub fn expand_sub_shapes(
        &mut self,
        s_tool: &mut ShapeTool,
        doc: &mut XcafDocument,
        shape_pd_map: &HashMap<ShapeMapKey, ProductDefId>,
    ) {
        let read_names = Static::ival("read.stepcaf.subshapes.name");
        if read_names == 0 {
            return;
        }

        if shape_pd_map.is_empty() {
            return;
        }

        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => return,
        };
        let idx = match GdtEntityIndex::from_content(&content) {
            Ok(i) => i,
            Err(_) => return,
        };

        for (_key, &pd) in shape_pd_map {
            // TypedSharings(PD, ShapeDefinitionRepresentation) (`cxx:6193-6280`).
            for &sdr in idx.sharings_of(pd) {
                if !idx.is_kind(sdr, "SHAPE_DEFINITION_REPRESENTATION") {
                    continue;
                }
                for &repr in idx.shareds_of(sdr) {
                    self.expand_representation_items(&idx, s_tool, doc, repr);
                }
            }
        }
    }

    fn expand_representation_items(
        &mut self,
        idx: &GdtEntityIndex,
        s_tool: &mut ShapeTool,
        doc: &mut XcafDocument,
        repr: usize,
    ) {
        let item_ids: Vec<usize> = if let Some(rec) = idx.records.get(&repr) {
            let mut ids = crate::step::dim_tol::parse_util::ref_or_list(
                rec.args.get(1).map(String::as_str),
            );
            if ids.is_empty() {
                ids = idx.shareds_of(repr).to_vec();
            }
            ids
        } else {
            idx.shareds_of(repr).to_vec()
        };

        for item in item_ids {
            let Some(ty) = idx.type_name(item).map(type_upper) else {
                continue;
            };
            // SettleShapeData name attach (`cxx:6074-6158`) — TransferBRep binder
            // lookup UNPORTED; only walk structure when labels exist.
            let root_lab = self.entity_labels.get(&item).copied();
            if ty.contains("MANIFOLD_SOLID_BREP") || ty.contains("BREP_WITH_VOIDS") {
                if let Some(lab) = root_lab {
                    self.expand_manifold_solid_brep(idx, doc, s_tool, lab, item);
                } else {
                    self.expand_manifold_solid_brep(idx, doc, s_tool, 0, item);
                }
            } else if ty.contains("SHELL_BASED_SURFACE_MODEL") {
                if let Some(lab) = root_lab {
                    self.expand_sbsm(idx, doc, s_tool, lab, item);
                } else {
                    self.expand_sbsm(idx, doc, s_tool, 0, item);
                }
            } else if ty.contains("OPEN_SHELL") || ty.contains("CLOSED_SHELL") {
                if let Some(lab) = root_lab {
                    self.expand_shell(idx, doc, s_tool, lab, item);
                } else {
                    self.expand_shell(idx, doc, s_tool, 0, item);
                }
            }
        }
    }

    /// `SettleShapeData` (`cxx:6074-6158`).
    ///
    /// RepresentationItem name + TransferBRep shape binder -> ShapeTool
    /// sub-label. Falls back to `entity_labels` when binders are absent.
    pub fn settle_shape_data(
        &mut self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        root_lab: usize,
        item_id: usize,
    ) -> Option<usize> {
        if let Some(&lab) = self.entity_labels.get(&item_id) {
            return Some(lab);
        }
        let name = self
            .gdt_index
            .as_ref()
            .and_then(|idx| idx.records.get(&item_id))
            .and_then(|r| r.args.first())
            .map(|s| crate::step::dim_tol::parse_util::req_str(Some(s.as_str())))
            .filter(|n| !n.is_empty());
        let Some(name) = name else {
            return if root_lab > 0 { Some(root_lab) } else { None };
        };
        let shape = self.transient_process().and_then(|tp| {
            crate::transfer_brep::shape_result(tp.as_ref(), item_id as crate::if_select::graph::EntityId)
        });
        let Some(sh) = shape else {
            return if root_lab > 0 { Some(root_lab) } else { None };
        };
        let (sub_l, _) = s_tool.add_sub_shape(doc, root_lab, sh.clone()).ok()?;
        doc.set_name(sub_l, name);
        s_tool.set_shape(doc, sub_l, sh);
        self.entity_labels.insert(item_id, sub_l);
        Some(sub_l)
    }

    /// `ExpandManifoldSolidBrep` (`cxx:6284-6330`).
    pub fn expand_manifold_solid_brep(
        &mut self,
        idx: &GdtEntityIndex,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        root_lab: usize,
        msb_id: usize,
    ) {
        // Outer shell ref (`cxx:6295-6310`).
        let shell_ids: Vec<usize> = if let Some(rec) = idx.records.get(&msb_id) {
            crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str))
        } else {
            idx.shareds_of(msb_id).to_vec()
        };
        for shell in shell_ids {
            self.expand_shell(idx, doc, s_tool, root_lab, shell);
        }
        // BREP_WITH_VOIDS voids list — same ExpandShell walk.
        if let Some(rec) = idx.records.get(&msb_id) {
            if idx
                .type_name(msb_id)
                .map(|t| type_upper(t).contains("BREP_WITH_VOIDS"))
                .unwrap_or(false)
            {
                let voids = crate::step::dim_tol::parse_util::ref_or_list(
                    rec.args.get(2).map(String::as_str),
                );
                for v in voids {
                    self.expand_shell(idx, doc, s_tool, root_lab, v);
                }
            }
        }
    }

    /// `ExpandSBSM` (`cxx:6330-6365`).
    pub fn expand_sbsm(
        &mut self,
        idx: &GdtEntityIndex,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        root_lab: usize,
        sbsm_id: usize,
    ) {
        let shells: Vec<usize> = if let Some(rec) = idx.records.get(&sbsm_id) {
            crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str))
        } else {
            idx.shareds_of(sbsm_id).to_vec()
        };
        for shell in shells {
            self.expand_shell(idx, doc, s_tool, root_lab, shell);
        }
    }

    /// `ExpandShell` (`cxx:6365-6405`).
    pub fn expand_shell(
        &mut self,
        idx: &GdtEntityIndex,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        root_lab: usize,
        shell_id: usize,
    ) {
        let faces: Vec<usize> = if let Some(rec) = idx.records.get(&shell_id) {
            let mut ids =
                crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str));
            if ids.is_empty() {
                ids = idx.shareds_of(shell_id).to_vec();
            }
            ids
        } else {
            idx.shareds_of(shell_id).to_vec()
        };
        for face in faces {
            // SettleShapeData per cfs face (`cxx:6380-6395`).
            let _ = self.settle_shape_data(doc, s_tool, root_lab, face);
            let _ = idx.type_name(face);
        }
    }
}
