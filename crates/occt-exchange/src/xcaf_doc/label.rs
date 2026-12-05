//! Lightweight stand-in for `TDF_Label` / document label tree used by XCAFDoc tools.
//!
//! OCCT keys every attribute by `TDF_Label`. This crate has no OCAF document, so a
//! label is an index into [`XcafDocument::labels`]. Control flow of the tools
//! follows the `.cxx` files; attribute storage is flattened onto [`LabelData`].

use occt_core::quantity::ColorRGBA;
use occt_core::toploc::TopLocLocation;
use occt_topo::shape::TopoShape;

use super::attrs::dim_tol::DgtAttr;
use super::attrs::material::MaterialData;
use super::attrs::note::NoteData;
use super::attrs::shape_map::ShapeMapTool;
use crate::xcaf_doc_vis_material::XcafDocVisMaterial;
use super::color_type::ColorType;
use super::graph_node::GraphNodeLinks;

/// Label identity (`TDF_Label`); `None` mirrors a null handle.
pub type LabelId = Option<usize>;

/// One document label's attribute payload.
#[derive(Debug, Clone, Default)]
pub struct LabelData {
    pub name: Option<String>,
    pub parent: LabelId,
    pub children: Vec<usize>,
    /// Tag under the father (`TDF_TagSource` child order).
    pub tag: i32,
    /// `TNaming_NamedShape` payload.
    pub shape: Option<TopoShape>,
    /// `XCAFDoc_ShapeMapTool` sub-shape index (`SetShape` path).
    pub shape_map: Option<ShapeMapTool>,
    /// `XCAFDoc_Location` on a reference label.
    pub location: Option<TopLocLocation>,
    /// ShapeRef TreeNode father (product) when this label is a reference.
    pub shape_ref: LabelId,
    /// Reverse ShapeRef users (components pointing here).
    pub shape_users: Vec<usize>,
    /// `AssemblyGUID` UAttribute.
    pub is_assembly: bool,
    /// `ExternRefGUID` UAttribute.
    pub is_extern_ref: bool,
    /// Extern-ref string entries (`SetExternRefs`).
    pub extern_refs: Vec<String>,
    /// `InvisibleGUID`.
    pub invisible: bool,
    /// `ColorByLayerGUID`.
    pub color_by_layer: bool,
    /// `LockGUID`.
    pub locked: bool,
    /// `XCAFDoc_Color` attribute when this label is a color-table entry.
    pub color_attr: Option<ColorRGBA>,
    /// Color TreeNode fathers keyed by [`ColorType::index`].
    pub color_links: [LabelId; 3],
    /// Reverse color users per type.
    pub color_users: [Vec<usize>; 3],
    /// Layer TreeNode fathers (GraphNode children of layer labels).
    pub layer_links: Vec<usize>,
    /// Reverse layer users.
    pub layer_users: Vec<usize>,
    /// Material TreeNode father.
    pub material_link: LabelId,
    pub material_users: Vec<usize>,
    /// XCAF visual material table reference (`XCAFDoc_VisMaterialTool`).
    pub vis_material_link: LabelId,
    pub vis_material_users: Vec<usize>,
    /// `XCAFDoc_VisMaterial` payload on a VisMaterials table label.
    pub vis_material_attr: Option<XcafDocVisMaterial>,
    /// `XCAFDoc_Material` attribute.
    pub material_attr: Option<MaterialData>,
    /// DimTol / Dimension / Datum / GeomTolerance attribute payloads.
    pub dgt: Option<DgtAttr>,
    pub dim_tol_links: Vec<usize>,
    pub dim_tol_users: Vec<usize>,
    /// `DimensionRefFirstGUID` / `DimensionRefSecondGUID` fathers, kept apart so
    /// `GetRefShapeLabel(L, first, second)` can report the two slots
    /// (`XCAFDoc_DimTolTool.cxx:507-523`).
    pub dim_tol_first_refs: Vec<usize>,
    pub dim_tol_second_refs: Vec<usize>,
    /// Note attribute.
    pub note: Option<NoteData>,
    pub note_links: Vec<usize>,
    pub note_users: Vec<usize>,
    /// Volume / Area / Centroid validation attributes.
    pub volume: Option<f64>,
    pub area: Option<f64>,
    pub centroid: Option<(f64, f64, f64)>,
    /// `TDataStd_NamedData` string entries. `ReadProductMetadata` fills
    /// `ProductID` / `ProductName` / `Description` / `ProductDefinition`
    /// (`STEPCAFControl_Reader.cxx:6940-6960`); `ReadMetadata` fills the
    /// `PropertyDefinition` keys (`STEPCAFControl_Reader.cxx:7044-7186`).
    pub named_data: super::attrs::named_data::NamedData,
    /// Length unit on the document root (`XCAFDoc_LengthUnit`).
    pub length_unit_name: Option<String>,
    pub length_unit_value: Option<f64>,
    /// GraphNode edges used by SHUO / layer / GDT links.
    pub graph: GraphNodeLinks,
    /// Sub-label section name ("Shapes", "Colors", ...).
    pub section_name: Option<&'static str>,
    /// Whether this label still carries attributes (`ForgetAllAttributes` clears).
    pub alive: bool,
}

impl LabelData {
    pub fn new() -> Self {
        Self {
            alive: true,
            ..Default::default()
        }
    }

    pub fn forget_all(&mut self) {
        let parent = self.parent;
        let children = self.children.clone();
        let tag = self.tag;
        *self = Self::new();
        self.parent = parent;
        self.children = children;
        self.tag = tag;
        self.alive = false;
    }

    pub fn color_link(&self, ty: ColorType) -> LabelId {
        self.color_links[ty.index()]
    }

    pub fn set_color_link(&mut self, ty: ColorType, color_l: LabelId) {
        self.color_links[ty.index()] = color_l;
    }
}

/// Document sections under `DocLabel` (`XCAFDoc_DocumentTool.cxx:120-197`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DocSection {
    Shapes = 1,
    Colors = 2,
    Layers = 3,
    Dgts = 4,
    Materials = 5,
    Views = 7,
    ClippingPlanes = 8,
    Notes = 9,
    VisMaterials = 10,
}

/// XCAF document label store.
#[derive(Debug, Clone)]
pub struct XcafDocument {
    pub labels: Vec<LabelData>,
    /// Root label (index 0).
    pub root: usize,
    /// `DocLabel` (child 1 of root by default).
    pub doc_label: usize,
    pub has_document_tool: bool,
    pub length_unit: Option<(String, f64)>,
}

impl Default for XcafDocument {
    fn default() -> Self {
        Self::new()
    }
}

impl XcafDocument {
    /// Empty document with a root label.
    pub fn new() -> Self {
        let mut labels = Vec::new();
        labels.push(LabelData::new()); // root = 0
        Self {
            labels,
            root: 0,
            doc_label: 0,
            has_document_tool: false,
            length_unit: None,
        }
    }

    pub fn get(&self, id: usize) -> Option<&LabelData> {
        self.labels.get(id)
    }

    pub fn get_mut(&mut self, id: usize) -> Option<&mut LabelData> {
        self.labels.get_mut(id)
    }

    /// `TDF_TagSource::NewChild(father)`.
    pub fn new_child(&mut self, father: usize) -> usize {
        let tag = self
            .labels
            .get(father)
            .map(|l| l.children.len() as i32 + 1)
            .unwrap_or(1);
        let id = self.labels.len();
        let mut data = LabelData::new();
        data.parent = Some(father);
        data.tag = tag;
        self.labels.push(data);
        if let Some(f) = self.labels.get_mut(father) {
            f.children.push(id);
        }
        id
    }

    /// Find or create tagged child of `father` (`TDF_Label::FindChild(tag, create)`).
    pub fn find_child(&mut self, father: usize, tag: i32, create: bool) -> LabelId {
        if let Some(f) = self.labels.get(father) {
            for &c in &f.children {
                if self.labels.get(c).map(|l| l.tag) == Some(tag) {
                    return Some(c);
                }
            }
        }
        if !create {
            return None;
        }
        let id = self.labels.len();
        let mut data = LabelData::new();
        data.parent = Some(father);
        data.tag = tag;
        self.labels.push(data);
        if let Some(f) = self.labels.get_mut(father) {
            f.children.push(id);
        }
        Some(id)
    }

    pub fn set_name(&mut self, id: usize, name: impl Into<String>) {
        if let Some(l) = self.labels.get_mut(id) {
            l.name = Some(name.into());
        }
    }

    pub fn name(&self, id: usize) -> Option<&str> {
        self.labels.get(id).and_then(|l| l.name.as_deref())
    }

    /// Entry string similar to `TDF_Tool::Entry` (`0:1:2`).
    pub fn entry(&self, id: usize) -> String {
        let mut tags = Vec::new();
        let mut cur = Some(id);
        while let Some(c) = cur {
            if c == self.root {
                tags.push(0);
                break;
            }
            let tag = self.labels.get(c).map(|l| l.tag).unwrap_or(0);
            tags.push(tag);
            cur = self.labels.get(c).and_then(|l| l.parent);
        }
        tags.reverse();
        tags.iter()
            .map(|t| t.to_string())
            .collect::<Vec<_>>()
            .join(":")
    }

    pub fn is_null_label(id: LabelId) -> bool {
        id.is_none()
    }

    /// Shape identity key for maps (`TopoDS` same TShape + identity flag).
    pub fn shape_key(shape: &TopoShape) -> (u64, bool) {
        (shape.shape_id(), shape.location().is_identity())
    }

    /// Same TShape (IsSame without location compare).
    pub fn same_shape(a: &TopoShape, b: &TopoShape) -> bool {
        a.same_tshape(b) && a.location().is_identity() == b.location().is_identity()
    }
}
