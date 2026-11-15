//! `STEPCAFControl_ActorWrite` (`STEPCAFControl_ActorWrite.cxx`).

use std::collections::HashSet;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

/// `STEPCAFControl_ActorWrite` — assembly registration for CAF write.
#[derive(Debug, Clone, Default)]
pub struct ActorWrite {
    std_mode: bool,
    /// Registered assembly compounds (`myMap`).
    assemblies: HashSet<ShapeMapKey>,
}

impl ActorWrite {
    /// `STEPCAFControl_ActorWrite()` (`cxx:23-26`).
    pub fn new() -> Self {
        Self {
            std_mode: true,
            assemblies: HashSet::new(),
        }
    }

    /// `SetStdMode` (`cxx:30-37`).
    pub fn set_std_mode(&mut self, stdmode: bool) {
        self.std_mode = stdmode;
        if self.std_mode {
            self.clear_map();
        }
    }

    pub fn std_mode(&self) -> bool {
        self.std_mode
    }

    /// `ClearMap` (`cxx:41-44`).
    pub fn clear_map(&mut self) {
        self.assemblies.clear();
    }

    /// `RegisterAssembly` (`cxx:48-54`).
    pub fn register_assembly(&mut self, s: &TopoShape) {
        if !self.std_mode && s.shape_type() == ShapeType::Compound {
            self.assemblies.insert(shape_map_key(s));
        }
    }

    /// `IsAssembly` (`cxx:58-66`).
    ///
    /// When `std_mode`, defers to `STEPControl_ActorWrite::IsAssembly`
    /// (`cxx:61-64`) which is UNPORTED without a live `StepData_StepModel`
    /// write actor; returns false so callers use ShapeTool assembly flags.
    pub fn is_assembly(&self, s: &TopoShape) -> bool {
        if self.std_mode {
            // UNPORTED: STEPControl_ActorWrite::IsAssembly (ActorWrite.cxx:61-64)
            return false;
        }
        self.assemblies.contains(&shape_map_key(s))
    }
}
