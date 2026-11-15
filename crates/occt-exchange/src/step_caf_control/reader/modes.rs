//! Mode getters/setters for `STEPCAFControl_Reader`
//! (`STEPCAFControl_Reader.cxx:6410-6543`).

use super::CafReader;

impl CafReader {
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

    pub fn set_meta_mode(&mut self, the_meta_mode: bool) {
        self.meta_mode = the_meta_mode;
    }
    pub fn get_meta_mode(&self) -> bool {
        self.meta_mode
    }

    pub fn set_product_meta_mode(&mut self, the_product_meta_mode: bool) {
        self.product_meta_mode = the_product_meta_mode;
    }
    pub fn get_product_meta_mode(&self) -> bool {
        self.product_meta_mode
    }

    pub fn set_shuo_mode(&mut self, mode: bool) {
        self.shuo_mode = mode;
    }
    pub fn get_shuo_mode(&self) -> bool {
        self.shuo_mode
    }

    pub fn set_gdt_mode(&mut self, gdtmode: bool) {
        self.gdt_mode = gdtmode;
    }
    pub fn get_gdt_mode(&self) -> bool {
        self.gdt_mode
    }

    pub fn set_mat_mode(&mut self, matmode: bool) {
        self.mat_mode = matmode;
    }
    pub fn get_mat_mode(&self) -> bool {
        self.mat_mode
    }

    pub fn set_view_mode(&mut self, viewmode: bool) {
        self.view_mode = viewmode;
    }
    pub fn get_view_mode(&self) -> bool {
        self.view_mode
    }
}
