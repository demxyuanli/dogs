//! `XCAFDoc_MaterialTool` (`XCAFDoc_MaterialTool.cxx`).

use super::attrs::material::MaterialData;
use super::document_tool::DocumentTool;
use super::guids::{MATERIAL_REF_GUID, MATERIAL_TOOL_ID};
use super::label::{LabelId, XcafDocument};

/// Classical (density) material table tool — distinct from VisMaterialTool.
#[derive(Debug, Clone)]
pub struct MaterialTool {
    pub base: usize,
}

impl MaterialTool {
    pub fn get_id() -> &'static str {
        MATERIAL_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::materials_label(doc, access);
        Self { base }
    }

    pub fn base_label(&self) -> usize {
        self.base
    }

    /// `IsMaterial` (`cxx:80-84`).
    pub fn is_material(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).and_then(|l| l.material_attr.as_ref()).is_some()
    }

    /// `GetMaterialLabels` (`cxx:88-100`).
    pub fn get_material_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| self.is_material(doc, c))
            .collect()
    }

    /// `AddMaterial` (`cxx:104-117`).
    pub fn add_material(
        &self,
        doc: &mut XcafDocument,
        name: &str,
        description: &str,
        density: f64,
        dens_name: &str,
        dens_val_type: &str,
    ) -> usize {
        let lab = doc.new_child(self.base);
        let data = MaterialData::new(name, description, density, dens_name, dens_val_type);
        if let Some(l) = doc.get_mut(lab) {
            l.material_attr = Some(data);
            l.alive = true;
        }
        doc.set_name(lab, name);
        lab
    }

    /// `SetMaterial(L, MatL)` (`cxx:121-129`).
    pub fn set_material(&self, doc: &mut XcafDocument, lab: usize, mat_l: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.material_link = Some(mat_l);
            let _ = MATERIAL_REF_GUID;
        }
        if let Some(m) = doc.get_mut(mat_l) {
            if !m.material_users.contains(&lab) {
                m.material_users.push(lab);
            }
        }
    }

    pub fn set_material_props(
        &self,
        doc: &mut XcafDocument,
        lab: usize,
        name: &str,
        description: &str,
        density: f64,
        dens_name: &str,
        dens_val_type: &str,
    ) {
        let mat_l = self.add_material(doc, name, description, density, dens_name, dens_val_type);
        self.set_material(doc, lab, mat_l);
    }

    /// `GetMaterial` (`cxx:147-166`).
    pub fn get_material(&self, doc: &XcafDocument, mat_l: usize) -> Option<MaterialData> {
        doc.get(mat_l).and_then(|l| l.material_attr.clone())
    }

    /// `GetDensityForShape` (`cxx:170-188`): g/cm^3 -> * 0.001 for mm units.
    pub fn get_density_for_shape(&self, doc: &XcafDocument, shape_l: usize) -> f64 {
        let Some(mat_l) = doc.get(shape_l).and_then(|l| l.material_link) else {
            return 0.0;
        };
        let Some(mat) = self.get_material(doc, mat_l) else {
            return 0.0;
        };
        mat.density * 0.001
    }

    pub fn material_link_of(&self, doc: &XcafDocument, shape_l: usize) -> LabelId {
        doc.get(shape_l).and_then(|l| l.material_link)
    }
}
