//! Mode getters/setters for `STEPCAFControl_Writer`.

use super::CafWriter;

impl CafWriter {
    pub fn set_color_mode(&mut self, colormode: bool) {
        self.color_mode = colormode;
    }
    pub fn get_color_mode(&self) -> bool {
        self.color_mode
    }

    pub fn set_name_mode(&mut self, namemode: bool) {
        self.name_mode = namemode;
    }
    pub fn get_name_mode(&self) -> bool {
        self.name_mode
    }

    pub fn set_layer_mode(&mut self, layermode: bool) {
        self.layer_mode = layermode;
    }
    pub fn get_layer_mode(&self) -> bool {
        self.layer_mode
    }

    pub fn set_props_mode(&mut self, propsmode: bool) {
        self.props_mode = propsmode;
    }
    pub fn get_props_mode(&self) -> bool {
        self.props_mode
    }

    pub fn set_metadata_mode(&mut self, mode: bool) {
        self.metadata_mode = mode;
    }
    pub fn get_metadata_mode(&self) -> bool {
        self.metadata_mode
    }

    pub fn set_shuo_mode(&mut self, mode: bool) {
        self.shuo_mode = mode;
    }
    pub fn get_shuo_mode(&self) -> bool {
        self.shuo_mode
    }

    /// `SetDimTolMode` / `GetDimTolMode`.
    pub fn set_dim_tol_mode(&mut self, gdtmode: bool) {
        self.gdt_mode = gdtmode;
    }
    pub fn get_dim_tol_mode(&self) -> bool {
        self.gdt_mode
    }

    pub fn set_material_mode(&mut self, matmode: bool) {
        self.mat_mode = matmode;
    }
    pub fn get_material_mode(&self) -> bool {
        self.mat_mode
    }

    pub fn set_vis_material_mode(&mut self, mode: bool) {
        self.vis_mat_mode = mode;
    }
    pub fn get_vis_material_mode(&self) -> bool {
        self.vis_mat_mode
    }

    pub fn set_clean_duplicates(&mut self, flag: bool) {
        self.is_clean_duplicates = flag;
    }
    pub fn get_clean_duplicates(&self) -> bool {
        self.is_clean_duplicates
    }
}
