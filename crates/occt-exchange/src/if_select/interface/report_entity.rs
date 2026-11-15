//! `Interface_ReportEntity` (`Interface_ReportEntity.cxx`).

use std::sync::Arc;

use super::check::Check;
use super::entity_cluster::EntityHandle;

/// Report binding a Check to a concerned entity (`cxx:23-103`).
#[derive(Clone)]
pub struct ReportEntity {
    check: Check,
    concerned: Option<EntityHandle>,
    content: Option<EntityHandle>,
}

impl std::fmt::Debug for ReportEntity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ReportEntity")
            .field("is_error", &self.is_error())
            .field("is_unknown", &self.is_unknown())
            .finish()
    }
}

impl ReportEntity {
    /// Unknown report (`cxx:23-28`).
    pub fn unknown(unknown: EntityHandle) -> Self {
        Self {
            check: Check::new(),
            concerned: Some(unknown.clone()),
            content: Some(unknown),
        }
    }

    /// Check + concerned (`cxx:31-38`).
    pub fn with_check(mut acheck: Check, concerned: EntityHandle) -> Self {
        acheck.set_entity(concerned.clone());
        Self {
            check: acheck,
            concerned: Some(concerned),
            content: None,
        }
    }

    pub fn set_content(&mut self, content: EntityHandle) {
        self.content = Some(content);
    }

    pub fn check(&self) -> &Check {
        &self.check
    }

    pub fn check_mut(&mut self) -> &mut Check {
        &mut self.check
    }

    pub fn concerned(&self) -> Option<&EntityHandle> {
        self.concerned.as_ref()
    }

    pub fn has_content(&self) -> bool {
        self.content.is_some()
    }

    pub fn has_new_content(&self) -> bool {
        match (&self.content, &self.concerned) {
            (Some(c), Some(k)) => !Arc::ptr_eq(c, k),
            (Some(_), None) => true,
            _ => false,
        }
    }

    pub fn content(&self) -> Option<&EntityHandle> {
        self.content.as_ref()
    }

    pub fn is_error(&self) -> bool {
        self.check.nb_fails() > 0
    }

    pub fn is_unknown(&self) -> bool {
        self.check.nb_fails() == 0
            && self.check.nb_warnings() == 0
            && match (&self.concerned, &self.content) {
                (Some(a), Some(b)) => Arc::ptr_eq(a, b),
                _ => false,
            }
    }
}
