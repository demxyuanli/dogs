//! `TopoDSToStep_Root` (`TopoDSToStep_Root.cxx`).

/// Shared done flag for TopoDSToStep makers.
#[derive(Debug, Clone, Default)]
pub struct TopoDsToStepRoot {
    pub done: bool,
    pub toler: f64,
}

impl TopoDsToStepRoot {
    pub fn new() -> Self {
        Self {
            done: false,
            toler: 0.0,
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn tolerance(&self) -> f64 {
        self.toler
    }

    pub fn set_tolerance(&mut self, t: f64) {
        self.toler = t;
    }
}
