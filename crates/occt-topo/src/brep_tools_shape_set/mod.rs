//! `BRepTools_ShapeSet` — BRep geometry tables on top of `TopTools_ShapeSet`.
//!
//! Source: `BRepTools_ShapeSet.cxx` (AddGeometry / WriteGeometry / ReadGeometry, OCCT 8.0.1).
//! Note: `myPolygons2D` is populated under WithTriangles in OCCT AddGeometry but has
//! no Write/Read stream arm — kept as Add/Clear-only [`AsciiPolygon2DSet`].

mod add_geometry;
mod mesh_tables;
mod read_geometry;
mod write_geometry;

use occt_core::toploc::LocationSet;
use occt_geom::geom_tools::{Curve2dSet, CurveSet, SurfaceSet};
use occt_topology::abs::ShapeType;
use occt_topology::builder::TopoBuilder;
use occt_topology::shape::TopoShape;
use occt_topology::top_tools_shape_set::{ShapeSet, ShapeSetGeomHooks};

use add_geometry::add_geometry_of;
use mesh_tables::{AsciiPolygon2DSet, AsciiPolygon3DSet, AsciiPotSet, AsciiTriangulationSet};
use read_geometry::{read_geometry_of_shape, read_geometry_tables};
use write_geometry::{write_geometry_of_shape, write_geometry_tables};

/// `BRepTools_ShapeSet` (`cxx:65-80`).
pub struct BRepShapeSet {
    shapes: ShapeSet,
    curves: CurveSet,
    curves2d: Curve2dSet,
    surfaces: SurfaceSet,
    polygons3d: AsciiPolygon3DSet,
    pots: AsciiPotSet,
    triangulations: AsciiTriangulationSet,
    /// AddGeometry-only; no stream Write/Read in OCCT 8.0.1.
    polygons2d: AsciiPolygon2DSet,
    with_triangles: bool,
    with_normals: bool,
}

impl Default for BRepShapeSet {
    fn default() -> Self {
        Self::new()
    }
}

impl BRepShapeSet {
    /// `BRepTools_ShapeSet(theWithTriangles=false, theWithNormals=false)`.
    pub fn new() -> Self {
        Self {
            shapes: ShapeSet::new(),
            curves: CurveSet::new(),
            curves2d: Curve2dSet::new(),
            surfaces: SurfaceSet::new(),
            polygons3d: AsciiPolygon3DSet::new(),
            pots: AsciiPotSet::new(),
            triangulations: AsciiTriangulationSet::new(),
            polygons2d: AsciiPolygon2DSet::new(),
            with_triangles: false,
            with_normals: false,
        }
    }

    pub fn with_triangles(mut self, v: bool) -> Self {
        self.with_triangles = v;
        self
    }

    pub fn with_normals(mut self, v: bool) -> Self {
        self.with_normals = v;
        self
    }

    pub fn set_format_nb(&mut self, n: i32) {
        self.shapes.set_format_nb(n);
    }

    pub fn format_nb(&self) -> i32 {
        self.shapes.format_nb()
    }

    pub fn clear(&mut self) {
        self.curves.clear();
        self.curves2d.clear();
        self.surfaces.clear();
        self.polygons3d.clear();
        self.pots.clear();
        self.triangulations.clear();
        self.polygons2d.clear();
        self.shapes.clear();
    }

    pub fn extent(&self) -> usize {
        self.shapes.extent()
    }

    pub fn shape(&self, i: usize) -> Option<&TopoShape> {
        self.shapes.shape(i)
    }

    pub fn locations(&self) -> &LocationSet {
        self.shapes.locations()
    }

    /// `BRepTools_ShapeSet::Add` via `TopTools_ShapeSet::Add` + AddGeometry.
    pub fn add(&mut self, s: &TopoShape) -> usize {
        let mut hooks = BRepGeomHooks {
            curves: &mut self.curves,
            curves2d: &mut self.curves2d,
            surfaces: &mut self.surfaces,
            polygons3d: &mut self.polygons3d,
            pots: &mut self.pots,
            triangulations: &mut self.triangulations,
            polygons2d: &mut self.polygons2d,
            with_triangles: self.with_triangles,
            with_normals: self.with_normals,
            format_nb: self.shapes.format_nb(),
        };
        self.shapes.add_with(s, &mut hooks)
    }

    /// Full ASCII stream (`TopTools_ShapeSet::Write` + BRep geometry).
    pub fn write(&self, out: &mut String) {
        let view = BRepGeomView {
            curves: &self.curves,
            curves2d: &self.curves2d,
            surfaces: &self.surfaces,
            polygons3d: &self.polygons3d,
            pots: &self.pots,
            triangulations: &self.triangulations,
            with_triangles: self.with_triangles,
            format_nb: self.shapes.format_nb(),
        };
        self.shapes.write_with(out, &view);
    }

    /// Full ASCII Read (`TopTools_ShapeSet::Read` + BRep geometry).
    /// Returns leftover tokens after `TShapes` (root shape ref).
    pub fn read(&mut self, input: &str) -> Vec<String> {
        let mut hooks = BRepGeomHooks {
            curves: &mut self.curves,
            curves2d: &mut self.curves2d,
            surfaces: &mut self.surfaces,
            polygons3d: &mut self.polygons3d,
            pots: &mut self.pots,
            triangulations: &mut self.triangulations,
            polygons2d: &mut self.polygons2d,
            with_triangles: self.with_triangles,
            with_normals: self.with_normals,
            format_nb: self.shapes.format_nb(),
        };
        self.shapes.read_with(input, &mut hooks)
    }

    /// Append root shape ref (`TopTools_ShapeSet::Write(const TopoDS_Shape&)`,
    /// `cxx:748-758`).
    pub fn write_root_ref(&self, root: &TopoShape, out: &mut String) {
        self.shapes.write_shape_ref(root, out);
    }

    /// Resolve root shape ref tokens after [`Self::read`].
    pub fn read_root_ref(&self, tokens: &[String]) -> Option<TopoShape> {
        let ori_idx = tokens.first()?;
        let loc_i = tokens
            .get(1)
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(0);
        self.shapes.shape_from_ref(ori_idx, loc_i)
    }

    pub fn curves(&self) -> &CurveSet {
        &self.curves
    }

    pub fn surfaces(&self) -> &SurfaceSet {
        &self.surfaces
    }

    pub fn curves2d(&self) -> &Curve2dSet {
        &self.curves2d
    }
}

/// Immutable view for Write.
struct BRepGeomView<'a> {
    curves: &'a CurveSet,
    curves2d: &'a Curve2dSet,
    surfaces: &'a SurfaceSet,
    polygons3d: &'a AsciiPolygon3DSet,
    pots: &'a AsciiPotSet,
    triangulations: &'a AsciiTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
}

impl ShapeSetGeomHooks for BRepGeomView<'_> {
    fn write_geometry(&self, out: &mut String) {
        write_geometry_tables(
            self.curves2d,
            self.curves,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.format_nb,
            out,
        );
    }

    fn write_geometry_of(&self, s: &TopoShape, locations: &LocationSet, out: &mut String) {
        write_geometry_of_shape(
            s,
            locations,
            self.curves,
            self.curves2d,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.with_triangles,
            self.format_nb,
            out,
        );
    }
}

/// Mutable hooks for Add / Read.
struct BRepGeomHooks<'a> {
    curves: &'a mut CurveSet,
    curves2d: &'a mut Curve2dSet,
    surfaces: &'a mut SurfaceSet,
    polygons3d: &'a mut AsciiPolygon3DSet,
    pots: &'a mut AsciiPotSet,
    triangulations: &'a mut AsciiTriangulationSet,
    polygons2d: &'a mut AsciiPolygon2DSet,
    with_triangles: bool,
    with_normals: bool,
    format_nb: i32,
}

impl ShapeSetGeomHooks for BRepGeomHooks<'_> {
    fn clear_geometry(&mut self) {
        self.curves.clear();
        self.curves2d.clear();
        self.surfaces.clear();
        self.polygons3d.clear();
        self.pots.clear();
        self.triangulations.clear();
        self.polygons2d.clear();
    }

    fn add_geometry(&mut self, s: &TopoShape, locations: &mut LocationSet) {
        add_geometry_of(
            s,
            locations,
            self.curves,
            self.curves2d,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.polygons2d,
            self.with_triangles,
            self.with_normals,
        );
    }

    fn write_geometry(&self, out: &mut String) {
        write_geometry_tables(
            self.curves2d,
            self.curves,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.format_nb,
            out,
        );
    }

    fn write_geometry_of(&self, s: &TopoShape, locations: &LocationSet, out: &mut String) {
        write_geometry_of_shape(
            s,
            locations,
            self.curves,
            self.curves2d,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.with_triangles,
            self.format_nb,
            out,
        );
    }

    fn read_geometry<I: Iterator<Item = String>>(
        &mut self,
        tokens: &mut std::iter::Peekable<I>,
        format_nb: i32,
    ) {
        // Prefer the file version from `read_with` over the hooks snapshot
        // taken before the banner was parsed (`A-17` / audit).
        read_geometry_tables(
            tokens,
            self.curves2d,
            self.curves,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            format_nb,
        );
    }

    fn read_geometry_of<I: Iterator<Item = String>>(
        &mut self,
        t: ShapeType,
        tokens: &mut std::iter::Peekable<I>,
        s: &mut TopoShape,
        locations: &LocationSet,
        format_nb: i32,
    ) {
        read_geometry_of_shape(
            t,
            tokens,
            s,
            locations,
            self.curves,
            self.curves2d,
            self.surfaces,
            self.polygons3d,
            self.pots,
            self.triangulations,
            self.with_triangles,
            format_nb,
        );
    }

    fn add_shapes(&self, parent: &mut TopoShape, child: &TopoShape) {
        TopoBuilder::new().add(parent, child);
    }
}
