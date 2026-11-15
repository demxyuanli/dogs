//! `XCAFDoc_Material` (`XCAFDoc_Material.cxx`).

/// Material table entry payload.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MaterialData {
    pub name: String,
    pub description: String,
    pub density: f64,
    pub dens_name: String,
    pub dens_val_type: String,
}

impl MaterialData {
    pub fn new(
        name: impl Into<String>,
        description: impl Into<String>,
        density: f64,
        dens_name: impl Into<String>,
        dens_val_type: impl Into<String>,
    ) -> Self {
        Self {
            name: name.into(),
            description: description.into(),
            density,
            dens_name: dens_name.into(),
            dens_val_type: dens_val_type.into(),
        }
    }
}
