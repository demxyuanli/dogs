//! `STEPSelections_AssemblyExplorer` (`STEPSelections_AssemblyExplorer.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};

use super::assembly_component::AssemblyComponent;
use super::assembly_link::AssemblyLink;
use super::{is_kind, type_of};

/// Walks ShapeDefinitionRepresentation roots into an assembly tree.
#[derive(Clone, Default)]
pub struct AssemblyExplorer {
    roots: Vec<Arc<AssemblyComponent>>,
    map: HashMap<EntityId, Arc<AssemblyComponent>>,
}

impl AssemblyExplorer {
    /// `STEPSelections_AssemblyExplorer(G)` (`cxx:36-40`).
    pub fn new(graph: &GraphView) -> Self {
        let mut e = Self::default();
        e.init(graph);
        e
    }

    /// `Init` (`cxx:181-198`).
    pub fn init(&mut self, graph: &GraphView) {
        self.roots.clear();
        self.map.clear();
        let model = graph.model();
        for &root in graph.root_entities().items() {
            if is_kind(model.as_ref(), root, "SHAPE_DEFINITION_REPRESENTATION") {
                let cmp = Arc::new(AssemblyComponent::with_sdr(root));
                self.fill_list_with_graph(graph, &cmp);
                self.roots.push(cmp);
            }
        }
    }

    pub fn nb_roots(&self) -> usize {
        self.roots.len()
    }

    pub fn root(&self, num: usize) -> Option<&Arc<AssemblyComponent>> {
        self.roots.get(num.wrapping_sub(1))
    }

    pub fn roots(&self) -> &[Arc<AssemblyComponent>] {
        &self.roots
    }

    /// `FindItemWithNAUO` (`cxx:42-95`).
    pub fn find_item_with_nauo(&self, graph: &GraphView, nauo: EntityId) -> EntityId {
        let model = graph.model();
        let mut pds = 0i32;
        for &s in graph.sharings(nauo).items() {
            if is_kind(model.as_ref(), s, "PRODUCT_DEFINITION_SHAPE") {
                pds = s;
                break;
            }
        }
        if pds <= 0 {
            return 0;
        }
        let mut shdefrep = 0i32;
        for &itmp in graph.sharings(pds).items() {
            if is_kind(model.as_ref(), itmp, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
                return itmp;
            }
            if is_kind(model.as_ref(), itmp, "SHAPE_DEFINITION_REPRESENTATION") {
                shdefrep = itmp;
            }
        }
        if shdefrep <= 0 {
            return 0;
        }
        for &srep in graph.shareds(shdefrep).items() {
            if !is_kind(model.as_ref(), srep, "SHAPE_REPRESENTATION") {
                continue;
            }
            for &repitem in graph.shareds(srep).items() {
                if is_kind(model.as_ref(), repitem, "MAPPED_ITEM") {
                    return repitem;
                }
            }
        }
        0
    }

    /// `FindSDRWithProduct` (`cxx:97-118`).
    pub fn find_sdr_with_product(&self, graph: &GraphView, product: EntityId) -> EntityId {
        let model = graph.model();
        for &s in graph.sharings(product).items() {
            if !is_kind(model.as_ref(), s, "PROPERTY_DEFINITION")
                && !is_kind(model.as_ref(), s, "PRODUCT_DEFINITION_SHAPE")
            {
                continue;
            }
            for &s1 in graph.sharings(s).items() {
                if is_kind(model.as_ref(), s1, "SHAPE_DEFINITION_REPRESENTATION") {
                    return s1;
                }
            }
        }
        0
    }

    /// `FillListWithGraph` (`cxx:120-179`).
    pub fn fill_list_with_graph(&mut self, graph: &GraphView, cmp: &Arc<AssemblyComponent>) {
        let model = graph.model();
        let sdr = cmp.sdr();
        // PDS <- SDR definition; PD <- PDS definition.
        let mut pdf = 0i32;
        for &s in graph.shareds(sdr).items() {
            let st = type_of(model.as_ref(), s);
            if st.contains("PRODUCT_DEFINITION_SHAPE") || st.contains("PROPERTY_DEFINITION") {
                for &p in graph.shareds(s).items() {
                    if is_kind(model.as_ref(), p, "PRODUCT_DEFINITION")
                        && !is_kind(model.as_ref(), p, "SHAPE")
                        && !is_kind(model.as_ref(), p, "RELATIONSHIP")
                    {
                        pdf = p;
                        break;
                    }
                }
            }
            if pdf > 0 {
                break;
            }
        }
        if pdf <= 0 {
            return;
        }
        for &sub in graph.sharings(pdf).items() {
            if !is_kind(model.as_ref(), sub, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                continue;
            }
            // RelatingProductDefinition == pdf.
            let ends: Vec<EntityId> = graph.shareds(sub).items().to_vec();
            let relating = ends.first().copied().unwrap_or(0);
            if relating != pdf && !ends.contains(&pdf) {
                // Accept if any shared PD equals pdf as relating stand-in.
                continue;
            }
            let mut link = AssemblyLink::new();
            link.set_nauo(sub);
            link.set_item(self.find_item_with_nauo(graph, sub));
            let pdr_component = ends.iter().copied().find(|&e| e != pdf).unwrap_or(0);
            if pdr_component <= 0 {
                continue;
            }
            let sub_sdr = self.find_sdr_with_product(graph, pdr_component);
            if sub_sdr <= 0 {
                continue;
            }
            if let Some(existing) = self.map.get(&sub_sdr) {
                link.set_component(Some(existing.clone()));
            } else {
                let sub_cmp = Arc::new(AssemblyComponent::with_sdr(sub_sdr));
                self.fill_list_with_graph(graph, &sub_cmp);
                link.set_component(Some(sub_cmp.clone()));
                self.map.insert(sub_sdr, sub_cmp);
            }
            cmp.append_link(Arc::new(link));
        }
    }

    /// `Dump` residual — product / link summary lines.
    pub fn dump_lines(&self, graph: &GraphView) -> Vec<String> {
        let model = graph.model();
        let mut lines = Vec::new();
        for (i, root) in self.roots.iter().enumerate() {
            lines.push(format!("Assembly N: {}", i + 1));
            self.dump_sub(&mut lines, graph, root, 0, model.as_ref());
        }
        lines
    }

    fn dump_sub(
        &self,
        lines: &mut Vec<String>,
        graph: &GraphView,
        cmp: &AssemblyComponent,
        level: i32,
        model: &dyn crate::if_select::model::InterfaceModel,
    ) {
        let indent = "\t".repeat(level as usize);
        lines.push(format!(
            "{indent}SDR: #{} type={}",
            cmp.sdr(),
            model.type_name(cmp.sdr())
        ));
        for link in cmp.links_snapshot() {
            let kind = if is_kind(model, link.item(), "MAPPED_ITEM") {
                "MI"
            } else if is_kind(model, link.item(), "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
                "CDSR"
            } else {
                "UNKNOWN LINK!!!"
            };
            lines.push(format!(
                "{indent}\tNAUO :#{}; {kind}",
                link.nauo()
            ));
            if let Some(child) = link.component() {
                self.dump_sub(lines, graph, child, level + 1, model);
            }
        }
    }
}
