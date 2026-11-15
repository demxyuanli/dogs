//! `StepToTopoDS_NMTool` stand-in used by ActorRead I-DEAS / non-manifold paths.

/// Minimal NM tool state (`StepToTopoDS_NMTool`).
#[derive(Debug, Clone, Default)]
pub struct NmTool {
    ideas_case: bool,
    non_manifold: bool,
}

impl NmTool {
    pub fn set_ideas_case(&mut self, v: bool) {
        self.ideas_case = v;
    }

    pub fn is_ideas_case(&self) -> bool {
        self.ideas_case
    }

    pub fn set_non_manifold(&mut self, v: bool) {
        self.non_manifold = v;
    }

    pub fn is_non_manifold(&self) -> bool {
        self.non_manifold
    }
}
