//! `BRepBuilderAPI_GTransform` (`BRepBuilderAPI_GTransform.cxx:28-58`).
//!
//! Thin shell: `NurbsConvert` then `GTrsfModification` via `BRepTools_Modifier`.

use occt_core::gp::GpGTrsf;

use crate::brep_tools_modifier::{GTrsfModification, Modifier, NurbsConvertModification};
use crate::shape::TopoShape;

/// `BRepBuilderAPI_GTransform` (`BRepBuilderAPI_GTransform.hxx`).
pub struct BRepBuilderApiGTransform {
    /// `myGTrsf`.
    my_gtrsf: GpGTrsf,
    /// Result shape after [`Self::perform`].
    my_shape: Option<TopoShape>,
    /// `myDone`.
    my_done: bool,
}

impl BRepBuilderApiGTransform {
    /// `BRepBuilderAPI_GTransform(const gp_GTrsf& T)` (`cxx:28-32`).
    pub fn new(trsf: GpGTrsf) -> Self {
        Self {
            my_gtrsf: trsf,
            my_shape: None,
            my_done: false,
        }
    }

    /// `BRepBuilderAPI_GTransform(S, T, Copy)` (`cxx:36-43`).
    pub fn on_shape(shape: &TopoShape, trsf: GpGTrsf, copy: bool) -> Result<Self, String> {
        let mut this = Self::new(trsf);
        this.perform(shape, copy)?;
        Ok(this)
    }

    /// `Perform(S, Copy)` (`cxx:47-57`). The `Copy` flag is accepted for API
    /// parity; the Modifier always rebuilds geometry.
    pub fn perform(&mut self, shape: &TopoShape, _copy: bool) -> Result<(), String> {
        self.my_done = false;
        let nurbs = NurbsConvertModification::new();
        let mod_n = Modifier::on_shape_with(shape, &nurbs)?;
        let local = mod_n.modified_shape(shape)?;
        let gmod = GTrsfModification::new(self.my_gtrsf);
        let mod_g = Modifier::on_shape_with(&local, &gmod)?;
        self.my_shape = Some(mod_g.modified_shape(&local)?);
        self.my_done = true;
        Ok(())
    }

    /// `IsDone()`.
    pub fn is_done(&self) -> bool {
        self.my_done
    }

    /// `Shape()`.
    pub fn shape(&self) -> Option<&TopoShape> {
        self.my_shape.as_ref()
    }
}
