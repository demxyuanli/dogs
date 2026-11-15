//! `XCAFDoc` GUID table (`XCAFDoc.cxx:43-247`).
//!
//! GUID strings are the OCCT literals; they identify attribute / TreeNode links
//! in the document. Without a full `TDF` GUID type the port keeps them as `&'static str`.

use super::color_type::ColorType;

/// `XCAFDoc::ShapeRefGUID` (`cxx:43-47`).
pub const SHAPE_REF_GUID: &str = "5b896afe-3adf-11d4-b9b7-0060b0ee281b";
/// `XCAFDoc::AssemblyGUID` (`cxx:51-55`).
pub const ASSEMBLY_GUID: &str = "5b896b00-3adf-11d4-b9b7-0060b0ee281b";
/// `XCAFDoc::ExternRefGUID` (`cxx:59-63`).
pub const EXTERN_REF_GUID: &str = "6b896b01-3adf-11d4-b9b7-0060b0ee281b";
/// `XCAFDoc::DimTolRefGUID` (`cxx:87-93`).
pub const DIM_TOL_REF_GUID: &str = "efd212e9-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::DimensionRefFirstGUID` (`cxx:97-101`).
pub const DIMENSION_REF_FIRST_GUID: &str = "efd212e3-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::DimensionRefSecondGUID` (`cxx:105-109`).
pub const DIMENSION_REF_SECOND_GUID: &str = "efd212e0-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::GeomToleranceRefGUID` (`cxx:113-117`).
pub const GEOM_TOLERANCE_REF_GUID: &str = "efd213e3-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::DatumRefGUID` (`cxx:121-125`).
pub const DATUM_REF_GUID: &str = "efd212e2-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::DatumTolRefGUID` (`cxx:129-135`).
pub const DATUM_TOL_REF_GUID: &str = "efd212e7-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::LayerRefGUID` (`cxx:139-143`).
pub const LAYER_REF_GUID: &str = "efd212e8-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::MaterialRefGUID` (`cxx:147-151`).
pub const MATERIAL_REF_GUID: &str = "efd212f7-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::VisMaterialRefGUID` (`cxx:155-159`).
pub const VIS_MATERIAL_REF_GUID: &str = "936F4070-5369-405D-A7AD-2AC76C860EC8";
/// `XCAFDoc::NoteRefGUID` (`cxx:163-167`).
pub const NOTE_REF_GUID: &str = "F3599E50-F84A-493e-8D1B-1284E79322F1";
/// `XCAFDoc::InvisibleGUID` (`cxx:171-175`).
pub const INVISIBLE_GUID: &str = "5b896aff-3adf-11d4-b9b7-0060b0ee281b";
/// `XCAFDoc::ColorByLayerGUID` (`cxx:179-183`).
pub const COLOR_BY_LAYER_GUID: &str = "279e8c1e-70af-4130-b626-9cc52a537db8";
/// `XCAFDoc::SHUORefGUID` (`cxx:187-191`).
pub const SHUO_REF_GUID: &str = "efd212ea-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::ViewRefGUID` (`cxx:195-199`).
pub const VIEW_REF_GUID: &str = "efd213e5-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::ViewRefShapeGUID` (`cxx:203-207`).
pub const VIEW_REF_SHAPE_GUID: &str = "efd213e6-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::ViewRefGDTGUID` (`cxx:211-215`).
pub const VIEW_REF_GDT_GUID: &str = "efd213e7-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::ViewRefPlaneGUID` (`cxx:219-223`).
pub const VIEW_REF_PLANE_GUID: &str = "efd213e9-6dfd-11d4-b9c8-0060b0ee281b";
/// `XCAFDoc::ViewRefNoteGUID` (`cxx:227-231`).
pub const VIEW_REF_NOTE_GUID: &str = "C814ACC6-43AC-4812-9B2A-4E9A2A549354";
/// `XCAFDoc::ViewRefAnnotationGUID` (`cxx:235-239`).
pub const VIEW_REF_ANNOTATION_GUID: &str = "A2B5BA42-DD00-43f5-8882-4B5F8E76B9D2";
/// `XCAFDoc::LockGUID` (`cxx:243-247`).
pub const LOCK_GUID: &str = "efd213eb-6dfd-11d4-b9c8-0060b0ee281b";

/// Tool attribute IDs.
pub const DOCUMENT_TOOL_ID: &str = "efd212ec-6dfd-11d4-b9c8-0060b0ee281b";
pub const DOCUMENT_TOOL_REF_ID: &str = "efd212eb-6dfd-11d4-b9c8-0060b0ee281b";
pub const SHAPE_TOOL_ID: &str = "efd212ee-6dfd-11d4-b9c8-0060b0ee281b";
pub const COLOR_TOOL_ID: &str = "efd212ed-6dfd-11d4-b9c8-0060b0ee281b";
pub const LAYER_TOOL_ID: &str = "efd212f4-6dfd-11d4-b9c8-0060b0ee281b";
pub const MATERIAL_TOOL_ID: &str = "efd212f9-6dfd-11d4-b9c8-0060b0ee281b";
pub const COLOR_ATTR_ID: &str = "efd212f0-6dfd-11d4-b9c8-0060b0ee281b";

/// Gen / Surf / Curv color link GUIDs (`XCAFDoc::ColorRefGUID`, `cxx:67-83`).
pub fn color_ref_guid(ty: ColorType) -> &'static str {
    match ty {
        ColorType::Gen => "efd212e4-6dfd-11d4-b9c8-0060b0ee281b",
        ColorType::Surf => "efd212e5-6dfd-11d4-b9c8-0060b0ee281b",
        ColorType::Curv => "efd212e6-6dfd-11d4-b9c8-0060b0ee281b",
    }
}
