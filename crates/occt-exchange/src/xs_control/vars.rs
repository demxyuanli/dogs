//! `XSControl_Vars` (`XSControl_Vars.cxx`).

use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use occt_core::gp::GpPnt;
use occt_topo::shape::TopoShape;

/// Opaque named value (`Standard_Transient` stand-in).
pub type VarValue = Arc<dyn std::any::Any + Send + Sync>;

/// `XSControl_Vars` — named external variables (shapes / points / geometry).
#[derive(Default)]
pub struct Vars {
    vars: RwLock<HashMap<String, VarValue>>,
}

impl Vars {
    /// `XSControl_Vars::XSControl_Vars` (`cxx:30`).
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    /// `Set` (`cxx:32-35`).
    pub fn set(&self, name: &str, val: VarValue) {
        if let Ok(mut m) = self.vars.write() {
            m.insert(name.to_string(), val);
        }
    }

    /// `Get` (`cxx:37-45`).
    pub fn get(&self, name: &str) -> Option<VarValue> {
        self.vars.read().ok().and_then(|m| m.get(name).cloned())
    }

    /// `GetGeom` — downcast to Any; callers cast further.
    pub fn get_geom(&self, name: &str) -> Option<VarValue> {
        self.get(name)
    }

    /// `SetPoint` (`cxx:67-70`) — store GpPnt.
    pub fn set_point(&self, name: &str, val: GpPnt) {
        self.set(name, Arc::new(val));
    }

    /// `GetPoint` (`cxx:72-81`).
    pub fn get_point(&self, name: &str) -> Option<GpPnt> {
        self.get(name)?.downcast_ref::<GpPnt>().copied()
    }

    /// `SetPoint2d` (`cxx:83-86`) — stores opaque Any; callers cast.
    pub fn set_point2d(&self, name: &str, val: VarValue) {
        self.set(name, val);
    }

    /// `GetPoint2d` (`cxx:88-97`).
    pub fn get_point2d(&self, name: &str) -> Option<VarValue> {
        self.get(name)
    }

    /// `SetShape` (`cxx:99-102`).
    pub fn set_shape(&self, name: &str, val: TopoShape) {
        self.set(name, Arc::new(val));
    }

    /// `GetShape` (`cxx:104-113`).
    pub fn get_shape(&self, name: &str) -> Option<TopoShape> {
        self.get(name)?
            .downcast_ref::<TopoShape>()
            .cloned()
    }
}
