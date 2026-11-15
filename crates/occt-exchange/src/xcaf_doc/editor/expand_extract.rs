//! Editor Expand / Extract / tree filter (`XCAFDoc_Editor.cxx:61-245`, `:603-700`).

use super::super::label::XcafDocument;
use super::super::shape_tool::ShapeTool;

/// Stateless editor helpers (OCCT `XCAFDoc_Editor` static methods).
pub struct Editor;

impl Editor {
    /// `Expand(theDoc, theShape, recursively)` (`cxx:61-150`).
    pub fn expand(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        shape_l: usize,
        recursively: bool,
    ) -> bool {
        if !shape_tool.expand(doc, shape_l) {
            return false;
        }
        if recursively {
            let comps = shape_tool.get_components(doc, shape_l, false);
            for comp in comps {
                if let Some(ref_l) = shape_tool.get_referred_shape(doc, comp) {
                    Self::expand(doc, shape_tool, ref_l, true);
                }
            }
        }
        true
    }

    /// `Expand(theDoc, recursively)` over free shapes (`cxx:153-176`).
    pub fn expand_all(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        recursively: bool,
    ) -> bool {
        let free = shape_tool.get_free_shapes(doc);
        let mut ok = false;
        for f in free {
            let item = shape_tool.get_referred_shape(doc, f).unwrap_or(f);
            if Self::expand(doc, shape_tool, item, recursively) {
                ok = true;
            }
        }
        ok
    }

    /// `Extract` (`cxx:180-243`) — clone shape labels into destination assembly.
    pub fn extract(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        src_labels: &[usize],
        dst_assembly: usize,
    ) -> bool {
        if src_labels.is_empty() {
            return false;
        }
        for &src in src_labels {
            let _ = Self::clone_shape_label(doc, shape_tool, src, dst_assembly);
        }
        true
    }

    /// `GetChildShapeLabels` (`cxx:603-628`).
    pub fn get_child_shape_labels(doc: &XcafDocument, shape_tool: &ShapeTool, lab: usize) -> Vec<usize> {
        let mut out = Vec::new();
        Self::collect_children(doc, shape_tool, lab, &mut out);
        out
    }

    fn collect_children(
        doc: &XcafDocument,
        shape_tool: &ShapeTool,
        lab: usize,
        out: &mut Vec<usize>,
    ) {
        if shape_tool.is_assembly(doc, lab) {
            for comp in shape_tool.get_components(doc, lab, false) {
                out.push(comp);
                if let Some(ref_l) = shape_tool.get_referred_shape(doc, comp) {
                    Self::collect_children(doc, shape_tool, ref_l, out);
                }
            }
        }
        for sub in shape_tool.get_sub_shapes(doc, lab) {
            out.push(sub);
        }
    }

    /// `GetParentShapeLabels` (`cxx:632-662`).
    pub fn get_parent_shape_labels(
        doc: &XcafDocument,
        shape_tool: &ShapeTool,
        lab: usize,
    ) -> Vec<usize> {
        let mut out = Vec::new();
        for user in shape_tool.get_users(doc, lab, false) {
            out.push(user);
            if let Some(parent) = doc.get(user).and_then(|l| l.parent) {
                out.push(parent);
            }
        }
        out
    }

    /// `FilterShapeTree` (`cxx:666-702`) — keep only labels in `keep`.
    pub fn filter_shape_tree(
        doc: &mut XcafDocument,
        shape_tool: &mut ShapeTool,
        keep: &[usize],
    ) -> bool {
        let keep_set: std::collections::HashSet<usize> = keep.iter().copied().collect();
        let all = shape_tool.get_shapes(doc);
        for lab in all {
            if !keep_set.contains(&lab) && shape_tool.is_free(doc, lab) {
                let _ = shape_tool.remove_shape(doc, lab, true);
            }
        }
        true
    }
}
