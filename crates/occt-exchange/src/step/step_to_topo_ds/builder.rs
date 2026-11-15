//! `StepToTopoDS_Builder` (`StepToTopoDS_Builder.cxx`) — ActorRead Init arms.
//!
//! Dispatches geometric representation item types onto `Resolver::resolve_shape`
//! (`TranslateTool` / TranslateShell / TranslateSolid), matching the
//! `Init(ManifoldSolidBrep|ShellBasedSurfaceModel|BrepWithVoids|...)` control
//! flow in `cxx:119-459` and the ActorRead TransferEntity geometry arm
//! (`STEPControl_ActorRead.cxx:1773-1968`).

use std::collections::HashMap;

use occt_topo::shape::TopoShape;

use crate::step::control::write_params::StepDataFactors;
use crate::step::transfer::{Record, Resolver};

/// `StepToTopoDS_BuilderError`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BuilderError {
    BuilderDone,
    NoFaceMapped,
    #[default]
    BuilderOther,
}

/// `StepToTopoDS_Builder`.
#[derive(Debug, Default)]
pub struct Builder {
    done: bool,
    error: BuilderError,
    value: Option<TopoShape>,
    precision: f64,
    max_tol: f64,
}

impl Builder {
    pub fn new() -> Self {
        Self {
            done: false,
            error: BuilderError::BuilderOther,
            value: None,
            precision: 1.0e-7,
            max_tol: 1.0,
        }
    }

    pub fn set_precision(&mut self, p: f64) {
        self.precision = p;
    }

    pub fn set_max_tol(&mut self, t: f64) {
        self.max_tol = t;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn value(&self) -> Option<&TopoShape> {
        self.value.as_ref()
    }

    pub fn error(&self) -> BuilderError {
        self.error
    }

    /// `Init` for a geometric representation item identified by file entity id
    /// and type name (`ActorRead.cxx:1822-1913` kind switch).
    pub fn init_geometric_item(
        &mut self,
        file_id: usize,
        type_name: &str,
        records: &HashMap<usize, Record>,
        factors: &StepDataFactors,
    ) {
        let ty = type_name.to_ascii_uppercase();
        // Kinds handled by StepToTopoDS_Builder Init overloads that map onto
        // Resolver::resolve_shape today.
        let supported = ty.contains("FACETED_BREP")
            || ty.contains("BREP_WITH_VOIDS")
            || ty.contains("MANIFOLD_SOLID_BREP")
            || ty.contains("SHELL_BASED_SURFACE_MODEL")
            || ty.contains("GEOMETRIC_SET")
            || ty.contains("GEOMETRIC_CURVE_SET")
            || ty.contains("EDGE_BASED_WIREFRAME_MODEL")
            || ty.contains("FACE_BASED_SURFACE_MODEL")
            || ty.contains("TESSELLATED_")
            || ty == "CLOSED_SHELL"
            || ty == "OPEN_SHELL"
            || ty == "ADVANCED_FACE"
            || ty.contains("FACE_SURFACE");

        if !supported {
            self.done = false;
            self.error = BuilderError::BuilderOther;
            self.value = None;
            return;
        }

        let mut resolver = Resolver::new(records);
        // Prefer ActorRead local factors when PrepareUnits already ran.
        if factors.length_factor > 0.0 {
            resolver.length_factor = factors.length_factor;
        }
        if factors.plane_angle_factor > 0.0 {
            resolver.plane_angle_factor = factors.plane_angle_factor;
        }
        if self.precision > 0.0 {
            resolver.precision = self.precision;
        }
        let _ = self.max_tol;

        match resolver.resolve_shape(file_id) {
            Ok(shape) => {
                self.value = Some(shape);
                self.done = true;
                self.error = BuilderError::BuilderDone;
            }
            Err(_) => {
                // GeometricSet / FaceBased / EdgeBased / Tessellated may not be
                // on resolve_shape yet — mark residual without inventing shape.
                self.value = None;
                self.done = false;
                self.error = BuilderError::BuilderOther;
            }
        }
    }
}
