//! `BRepGraph_Validate` — structural invariant checker.
//!
//! Source: `BRepGraph_Validate.hxx` / `.cxx` (`Perform` `:1358+`,
//! `checkCrossReferenceBounds` `:102+`). Mutation-boundary Editor checks and
//! full Audit matrix remain partial.

use super::editor::BoundaryIssue;
use super::graph::BRepGraph;
use super::node_id::NodeId;

mod cross_refs;
mod geometry;
mod structure;

/// `BRepGraph_Validate::Severity`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ValidateSeverity {
    Warning,
    Error,
}

/// `BRepGraph_Validate::Mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ValidateMode {
    #[default]
    Lightweight,
    Audit,
}

/// `BRepGraph_Validate::Issue`.
#[derive(Debug, Clone)]
pub struct ValidateIssue {
    pub severity: ValidateSeverity,
    pub node_id: NodeId,
    pub description: String,
}

/// `BRepGraph_Validate::Result`.
#[derive(Debug, Clone, Default)]
pub struct ValidateResult {
    pub issues: Vec<ValidateIssue>,
}

impl ValidateResult {
    pub fn is_valid(&self) -> bool {
        !self
            .issues
            .iter()
            .any(|i| i.severity == ValidateSeverity::Error)
    }

    pub fn nb_issues(&self, sev: ValidateSeverity) -> usize {
        self.issues.iter().filter(|i| i.severity == sev).count()
    }
}

/// `BRepGraph_Validate::Options`.
#[derive(Debug, Clone, Copy, Default)]
pub struct ValidateOptions {
    pub mode: ValidateMode,
}

impl ValidateOptions {
    pub fn lightweight() -> Self {
        Self {
            mode: ValidateMode::Lightweight,
        }
    }

    pub fn audit() -> Self {
        Self {
            mode: ValidateMode::Audit,
        }
    }
}

pub(crate) fn push_error(issues: &mut Vec<ValidateIssue>, node: NodeId, description: impl Into<String>) {
    issues.push(ValidateIssue {
        severity: ValidateSeverity::Error,
        node_id: node,
        description: description.into(),
    });
}

pub(crate) fn push_warning(issues: &mut Vec<ValidateIssue>, node: NodeId, description: impl Into<String>) {
    issues.push(ValidateIssue {
        severity: ValidateSeverity::Warning,
        node_id: node,
        description: description.into(),
    });
}

pub(crate) fn is_valid_node_id(graph: &BRepGraph, id: NodeId) -> bool {
    if !id.is_valid() {
        return false;
    }
    id.is_valid_in(graph.storage().nb(id.kind))
}

/// `BRepGraph_Validate::Perform` default = Lightweight (`cxx:1341-1344`).
pub fn validate_perform(graph: &BRepGraph) -> ValidateResult {
    validate_perform_with(graph, ValidateOptions::lightweight())
}

/// `Perform(graph, Options)` (`cxx:1358-1412` subset).
pub fn validate_perform_with(graph: &BRepGraph, options: ValidateOptions) -> ValidateResult {
    let mut result = ValidateResult::default();
    if graph.is_empty() {
        return result;
    }

    let mut boundary_issues = Vec::<BoundaryIssue>::new();
    if !graph
        .editor()
        .validate_mutation_boundary(Some(&mut boundary_issues))
    {
        structure::append_mutation_boundary_issues(&boundary_issues, &mut result.issues);
    }

    if options.mode == ValidateMode::Lightweight {
        structure::check_removed_node_isolation(graph, &mut result.issues);
        structure::check_document_root_products(graph, &mut result.issues);
        return result;
    }

    cross_refs::check_cross_reference_bounds(graph, &mut result.issues);
    cross_refs::check_relation_consistency(graph, &mut result.issues);
    cross_refs::check_relation_face_count_cache(graph, &mut result.issues);
    cross_refs::check_incidence_ref_consistency(graph, &mut result.issues);
    geometry::check_geometry_references(graph, &mut result.issues);
    geometry::check_owned_use_references(graph, &mut result.issues);
    structure::check_removed_node_isolation(graph, &mut result.issues);
    geometry::check_wire_connectivity(graph, &mut result.issues);
    // checkActiveCounts covered by ValidateMutationBoundary NbActive vs count.
    structure::check_document_root_products(graph, &mut result.issues);
    // LayerTopoSupplement::Validate bookkeeping — entries already gated on Add.
    structure::check_uid_integrity(graph, &mut result.issues);
    structure::check_assembly_dag_cycles(graph, &mut result.issues);
    structure::check_compound_cycles(graph, &mut result.issues);
    structure::check_ref_ownership(graph, &mut result.issues);
    result
}
