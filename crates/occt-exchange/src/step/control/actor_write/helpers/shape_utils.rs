use super::*;

pub fn collect_by_type(shape: &TopoShape, ty: ShapeType) -> Vec<TopoShape> {
    explorer_shapes(shape, ty)
}

pub fn collect_by_type_avoiding(
    shape: &TopoShape,
    ty: ShapeType,
    avoid: ShapeType,
) -> Vec<TopoShape> {
    explorer_shapes_avoiding(shape, ty, avoid)
}

pub fn direct_children(shape: &TopoShape) -> Vec<TopoShape> {
    children_keep_orientation(shape)
}

pub fn make_compound_of(shapes: &[TopoShape]) -> TopoShape {
    let b = TopoBuilder::new();
    b.make_compound_of(shapes).0
}

pub fn same_shape(a: &TopoShape, b: &TopoShape) -> bool {
    is_same(a, b)
}

pub fn shells_of_solid(solid: &TopoShape) -> Vec<TopoShape> {
    shapes_of(solid, ShapeType::Shell)
}
