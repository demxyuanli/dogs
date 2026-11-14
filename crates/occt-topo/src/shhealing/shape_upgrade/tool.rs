//! `ShapeUpgrade_Tool` (`ShapeUpgrade_Tool.cxx:26-40`, `.lxx:19-83`).

use occt_core::precision::CONFUSION;

use crate::shape_fix_compose_shell::{MapReShape, SharedReShape};

/// `ShapeUpgrade_Tool` — context, precision and tolerance limits for splitters.
#[derive(Clone)]
pub struct ShapeUpgradeTool {
    /// `myContext`.
    context: SharedReShape,
    /// `myPrecision`.
    precision: f64,
    /// `myMinTol`.
    min_tol: f64,
    /// `myMaxTol`.
    max_tol: f64,
}

impl Default for ShapeUpgradeTool {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeUpgradeTool {
    /// `ShapeUpgrade_Tool()` (`cxx:26-30`): precision = minTol = Confusion,
    /// maxTol = 1.
    pub fn new() -> Self {
        Self {
            context: SharedReShape::new(),
            precision: CONFUSION,
            min_tol: CONFUSION,
            max_tol: 1.0,
        }
    }

    /// `Set(tool)` (`cxx:34-40`).
    pub fn set_from(&mut self, tool: &ShapeUpgradeTool) {
        self.context = tool.context.clone();
        self.precision = tool.precision;
        self.min_tol = tool.min_tol;
        self.max_tol = tool.max_tol;
    }

    /// `SetContext` (`.lxx:19-22`).
    pub fn set_context(&mut self, context: SharedReShape) {
        self.context = context;
    }

    /// `Context` (`.lxx:26-29`).
    pub fn context(&self) -> &SharedReShape {
        &self.context
    }

    /// Mutable context handle.
    pub fn context_mut(&mut self) -> &mut SharedReShape {
        &mut self.context
    }

    /// Direct `MapReShape` borrow for `Remove` (`BRepTools_ReShape.cxx:137-142`).
    pub fn map_reshape_mut(&mut self) -> std::cell::RefMut<'_, MapReShape> {
        self.context.map_mut()
    }

    /// `SetPrecision` (`.lxx:33-40`).
    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
        if self.max_tol < self.precision {
            self.max_tol = self.precision;
        }
        if self.min_tol > self.precision {
            self.min_tol = self.precision;
        }
    }

    /// `Precision` (`.lxx:44-47`).
    pub fn precision(&self) -> f64 {
        self.precision
    }

    /// `SetMinTolerance` (`.lxx:51-54`).
    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.min_tol = mintol;
    }

    /// `MinTolerance` (`.lxx:58-61`).
    pub fn min_tolerance(&self) -> f64 {
        self.min_tol
    }

    /// `SetMaxTolerance` (`.lxx:65-68`).
    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.max_tol = maxtol;
    }

    /// `MaxTolerance` (`.lxx:72-75`).
    pub fn max_tolerance(&self) -> f64 {
        self.max_tol
    }

    /// `LimitTolerance` (`.lxx:79-83`): only the max clamp is implemented.
    pub fn limit_tolerance(&self, toler: f64) -> f64 {
        self.max_tol.min(toler)
    }
}
