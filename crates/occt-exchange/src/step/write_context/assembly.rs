use super::super::prelude::*;
use super::super::*;

use occt_core::gp::GpTrsf;

/// Write a shape to a STEP file on disk, using the spline-capable writer.
pub fn write_step_file_with_splines(path: &str, shape: &TopoShape) -> std::io::Result<()> {
    let content = write_step_with_splines(shape).map_err(|e| std::io::Error::other(e))?;
    std::fs::write(path, content)
}

/// Write an assembly to a STEP file on disk.
pub fn write_step_assembly_file(path: &str, a: &StepAssembly) -> std::io::Result<()> {
    let content = write_step_assembly(a).map_err(|e| std::io::Error::other(e))?;
    std::fs::write(path, content)
}

/// One child occurrence under a parent in [`StepAssembly::children`].
///
/// `trsf` is the placement relative to the parent (`gp_Trsf`); `None` means
/// identity (`ITEM_DEFINED_TRANSFORMATION` with Ax0 = AxLoc). Non-unit scale
/// selects `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (`TransferSubShape` arm).
#[derive(Debug, Clone)]
pub struct AssemblyOccurrence {
    pub name: String,
    pub trsf: Option<GpTrsf>,
    /// Optional instance-level NAUO name; defaults to the referenced product.
    pub instance_name: Option<String>,
    /// Source NEXT_ASSEMBLY_USAGE_OCCURRENCE id on read; absent for caller-built
    /// assembly descriptions.
    pub source_id: Option<usize>,
}

impl AssemblyOccurrence {
    /// Identity placement (name only).
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            trsf: None,
            instance_name: None,
            source_id: None,
        }
    }

    /// Named occurrence with an explicit placement transform.
    pub fn placed(name: impl Into<String>, trsf: GpTrsf) -> Self {
        Self {
            name: name.into(),
            trsf: Some(trsf),
            instance_name: None,
            source_id: None,
        }
    }
}

impl From<&str> for AssemblyOccurrence {
    fn from(s: &str) -> Self {
        Self::new(s)
    }
}

impl From<String> for AssemblyOccurrence {
    fn from(s: String) -> Self {
        Self::new(s)
    }
}

/// A lightweight assembly description: named parts plus a parent→children tree.
///
/// The top-level `name` is emitted as the assembly's own product definition,
/// so assembly trees may reference it as a parent in `children`.
#[derive(Debug, Clone)]
pub struct StepAssembly {
    pub name: String,
    pub products: Vec<(String, TopoShape)>,
    pub children: Vec<(String, Vec<AssemblyOccurrence>)>,
}

/// Serialize an assembly: a `PRODUCT` / `PRODUCT_DEFINITION` pair per part
/// (with the part's shape representation), plus `NEXT_ASSEMBLY_USAGE_OCCURRENCE`
/// records linking the product definitions along the assembly tree.
///
/// Every name in `children` (both parents and children) must be either the
/// assembly `name` or a key of `products`; unknown names return an error.
pub fn write_step_assembly(a: &StepAssembly) -> Result<String, String> {
    write_assembly_inner(a, false, false)
}

/// Internal CAF-writer variant which also returns NAUO entity ids in the same
/// order as the flattened `children` occurrence sequence.
pub(crate) fn write_step_assembly_with_occurrence_ids(
    a: &StepAssembly,
) -> Result<(String, Vec<usize>), String> {
    super::super::transfer::write_assembly_inner_with_occurrences(a, false, false)
}

/// Internal CAF variant returning representation item ids for subshape styles.
pub(crate) fn write_step_assembly_with_occurrence_ids_and_items(
    a: &StepAssembly,
) -> Result<(String, Vec<usize>, std::collections::HashMap<occt_topo::topo_tools::ShapeMapKey, usize>), String> {
    super::super::transfer::write_assembly_inner_with_occurrences_and_items(a, false, false)
}

/// Serialize an assembly with B-spline output for non-analytic part geometry.
///
/// Equivalent to [`write_step_assembly`] with the spline-capable geometry
/// classification enabled, so parts whose faces/edges are B-spline (or
/// otherwise non-analytic) round-trip through `B_SPLINE_SURFACE_WITH_KNOTS` /
/// `B_SPLINE_CURVE_WITH_KNOTS`.
pub fn write_step_assembly_with_splines(a: &StepAssembly) -> Result<String, String> {
    write_assembly_inner(a, true, false)
}

/// Serialize an assembly with `write.step.scaling.trsf` enabled
/// (`TransferSubShape` CTO arm for non-unit scale placements).
pub fn write_step_assembly_with_scaling_trsf(a: &StepAssembly) -> Result<String, String> {
    write_assembly_inner(a, false, true)
}
