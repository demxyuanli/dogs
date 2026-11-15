//! `STEPSelections_Counter` (`STEPSelections_Counter.cxx`).

use std::collections::HashSet;

use crate::if_select::graph::{EntityId, GraphView};
use crate::step::construct::Assembly;

use super::{is_kind, type_of};

/// `STEPSelections_Counter` — tallies solids/shells/faces/wires/edges under a start.
#[derive(Debug, Clone, Default)]
pub struct Counter {
    pub nb_faces: i32,
    pub nb_shells: i32,
    pub nb_solids: i32,
    pub nb_wires: i32,
    pub nb_edges: i32,
    pub map_of_faces: HashSet<EntityId>,
    pub map_of_shells: HashSet<EntityId>,
    pub map_of_solids: HashSet<EntityId>,
    pub map_of_wires: HashSet<EntityId>,
    pub map_of_edges: HashSet<EntityId>,
}

impl Counter {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.map_of_faces.clear();
        self.map_of_shells.clear();
        self.map_of_solids.clear();
        self.map_of_wires.clear();
        self.map_of_edges.clear();
        self.nb_faces = 0;
        self.nb_shells = 0;
        self.nb_solids = 0;
        self.nb_wires = 0;
        self.nb_edges = 0;
    }

    /// `Count` (`cxx:55-262`).
    pub fn count(&mut self, graph: &GraphView, start: EntityId) {
        if start <= 0 {
            return;
        }
        let model = graph.model();
        let ty = type_of(model.as_ref(), start);

        if ty.contains("PRODUCT_RELATED_PRODUCT_CATEGORY") {
            return;
        }

        if ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
            // UsedRepresentation is typically first shared ShapeRepresentation.
            for &sub in graph.shareds(start).items() {
                if is_kind(model.as_ref(), sub, "SHAPE_REPRESENTATION")
                    || is_kind(model.as_ref(), sub, "REPRESENTATION")
                {
                    self.count(graph, sub);
                }
            }
            for &sub in graph.shareds(start).items() {
                if is_kind(model.as_ref(), sub, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
                    self.count(graph, sub);
                }
            }
            return;
        }

        if ty.contains("SHAPE_REPRESENTATION") && !ty.contains("RELATIONSHIP") {
            for &item in graph.shareds(start).items() {
                self.count(graph, item);
            }
            return;
        }

        if ty.contains("FACETED_BREP") && !ty.contains("AND") && !ty.contains("VOID") {
            self.map_of_solids.insert(start);
            self.nb_solids += 1;
            for &s in graph.shareds(start).items() {
                if is_kind(model.as_ref(), s, "CLOSED_SHELL")
                    || is_kind(model.as_ref(), s, "CONNECTED_FACE_SET")
                {
                    self.add_shell(graph, s);
                }
            }
            return;
        }

        if ty.contains("BREP_WITH_VOIDS") && !ty.contains("FACETED") {
            self.map_of_solids.insert(start);
            self.nb_solids += 1;
            for &s in graph.shareds(start).items() {
                if is_kind(model.as_ref(), s, "SHELL")
                    || is_kind(model.as_ref(), s, "CONNECTED_FACE_SET")
                {
                    self.add_shell(graph, s);
                }
            }
            return;
        }

        if ty.contains("MANIFOLD_SOLID_BREP") {
            self.map_of_solids.insert(start);
            self.nb_solids += 1;
            for &s in graph.shareds(start).items() {
                if is_kind(model.as_ref(), s, "SHELL")
                    || is_kind(model.as_ref(), s, "CONNECTED_FACE_SET")
                {
                    self.add_shell(graph, s);
                }
            }
            return;
        }

        if ty.contains("SHELL_BASED_SURFACE_MODEL") {
            for &b in graph.shareds(start).items() {
                if is_kind(model.as_ref(), b, "OPEN_SHELL")
                    || is_kind(model.as_ref(), b, "CLOSED_SHELL")
                    || is_kind(model.as_ref(), b, "CONNECTED_FACE_SET")
                {
                    self.add_shell(graph, b);
                }
            }
            return;
        }

        if ty.contains("FACETED_BREP_AND_BREP_WITH_VOIDS") {
            self.map_of_solids.insert(start);
            self.nb_solids += 1;
            for &s in graph.shareds(start).items() {
                if is_kind(model.as_ref(), s, "SHELL")
                    || is_kind(model.as_ref(), s, "CONNECTED_FACE_SET")
                {
                    self.add_shell(graph, s);
                }
            }
            return;
        }

        if ty.contains("GEOMETRIC_SET") {
            for &el in graph.shareds(start).items() {
                let et = type_of(model.as_ref(), el);
                if et.contains("COMPOSITE_CURVE") {
                    self.nb_wires += 1;
                    self.map_of_wires.insert(el);
                    self.add_composite_curve(graph, el);
                } else if et.contains("CURVE") {
                    self.nb_edges += 1;
                    self.map_of_edges.insert(el);
                } else if et.contains("SURFACE") {
                    self.nb_faces += 1;
                    self.map_of_faces.insert(el);
                }
            }
        }

        if ty.contains("MAPPED_ITEM") {
            for &s in graph.shareds(start).items() {
                self.count(graph, s);
            }
            return;
        }

        if ty.contains("FACE_SURFACE") || ty == "ADVANCED_FACE" {
            self.nb_faces += 1;
            self.map_of_faces.insert(start);
            return;
        }

        if ty.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            // SRR + CheckSRRReversesNAUO pick Rep1/Rep2 then walk Sharings for SDR.
            let mut rep1 = 0i32;
            let mut rep2 = 0i32;
            let mut nauo_relating = 0i32;
            let mut nauo_related = 0i32;
            for &s in graph.shareds(start).items() {
                let st = type_of(model.as_ref(), s);
                if st.contains("SHAPE_REPRESENTATION_RELATIONSHIP")
                    || st.contains("REPRESENTATION_RELATIONSHIP")
                {
                    let reps: Vec<EntityId> = graph.shareds(s).items().to_vec();
                    if !reps.is_empty() {
                        rep1 = reps[0];
                    }
                    if reps.len() > 1 {
                        rep2 = reps[1];
                    }
                }
                if st.contains("PRODUCT_DEFINITION_SHAPE") {
                    for &n in graph.shareds(s).items() {
                        if is_kind(model.as_ref(), n, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                            let ends: Vec<EntityId> = graph.shareds(n).items().to_vec();
                            if ends.len() >= 2 {
                                nauo_relating = ends[0];
                                nauo_related = ends[1];
                            }
                        }
                    }
                }
            }
            let reversed = Assembly::check_srr_reverses_nauo(
                graph,
                start,
                nauo_related,
                nauo_relating,
                rep1,
                rep2,
            );
            let rep = if reversed { rep2 } else { rep1 };
            if rep > 0 {
                for &sdr in graph.sharings(rep).items() {
                    if is_kind(model.as_ref(), sdr, "SHAPE_DEFINITION_REPRESENTATION") {
                        self.count(graph, sdr);
                    }
                }
            }
            return;
        }

        if ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP")
            || ty.contains("REPRESENTATION_RELATIONSHIP")
        {
            for &a in graph.shareds(start).items() {
                self.count(graph, a);
            }
        }
    }

    /// `AddShell` (`cxx:278-288`).
    pub fn add_shell(&mut self, graph: &GraphView, cfs: EntityId) {
        self.map_of_shells.insert(cfs);
        self.nb_shells += 1;
        let model = graph.model();
        let mut nbf = 0i32;
        for &f in graph.shareds(cfs).items() {
            if is_kind(model.as_ref(), f, "FACE") {
                self.map_of_faces.insert(f);
                nbf += 1;
            }
        }
        self.nb_faces += nbf;
    }

    /// `AddCompositeCurve` (`cxx:290-308`).
    pub fn add_composite_curve(&mut self, graph: &GraphView, ccurve: EntityId) {
        let model = graph.model();
        for &seg in graph.shareds(ccurve).items() {
            if !is_kind(model.as_ref(), seg, "COMPOSITE_CURVE_SEGMENT")
                && !is_kind(model.as_ref(), seg, "CURVE")
            {
                continue;
            }
            // Parent curve is shared of segment, or the segment itself if curve.
            let crv = if is_kind(model.as_ref(), seg, "COMPOSITE_CURVE_SEGMENT") {
                graph
                    .shareds(seg)
                    .items()
                    .iter()
                    .copied()
                    .find(|&c| is_kind(model.as_ref(), c, "CURVE"))
                    .unwrap_or(0)
            } else {
                seg
            };
            if crv <= 0 {
                continue;
            }
            if is_kind(model.as_ref(), crv, "COMPOSITE_CURVE") {
                self.add_composite_curve(graph, crv);
            } else {
                self.nb_edges += 1;
                self.map_of_edges.insert(crv);
            }
        }
    }
}
