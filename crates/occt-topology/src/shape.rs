//! TopoDS shape wrappers — typed views over shared TShape data.
//! Source: `TopoDS_Shape`, `TopoDS_Vertex`, etc.
use std::sync::{Arc, RwLock};
use crate::abs::{ShapeType, Orientation};
use crate::tshape::{HandleTShape, TShape};
use occt_core::toploc::TopLocLocation;

/// Topological shape — shared data + location + orientation.
/// Mirrors OCCT's TopoDS_Shape (handle to TShape + Location + Orientation).
///
/// `kind` / `id` / `addr` are an immutable copy of the TShape's own head
/// fields (`TopoDS_TShape` is constructed with `myShapeType` and never
/// reassigns it, `TopoDS_TShape.hxx:32-34`), so type dispatch and shape
/// identity do not have to take the shared `RwLock`. They must stay in sync
/// with the TShape they were read from: every constructor goes through
/// [`TopoShape::from_handle`], and the copies are carried over by
/// [`TopoShape::oriented`] / [`TopoShape::located`] / `Clone`.
#[derive(Debug, Clone)]
pub struct TopoShape {
    pub tshape: HandleTShape,
    pub location: TopLocLocation,
    pub orientation: Orientation,
    /// `TopoDS_TShape::ShapeType()` — `TShape::shape_type`.
    kind: ShapeType,
    /// `TShape::id` (process-unique, assigned at construction).
    id: u64,
    /// Address of the `TShape` inside its lock (`GeometryRegistry::shape_key`).
    addr: usize,
}

impl TopoShape {
    /// Wrap an existing TShape handle.
    pub fn from_handle(tshape: HandleTShape) -> Self {
        let (kind, id, addr) = {
            let lock = tshape.read().expect("poisoned TShape lock");
            (lock.shape_type, lock.id, std::ptr::addr_of!(*lock) as usize)
        };
        Self {
            tshape,
            location: TopLocLocation::identity(),
            orientation: Orientation::Forward,
            kind,
            id,
            addr,
        }
    }

    /// Create a new empty shape of given type.
    pub fn new(shape_type: ShapeType) -> Self {
        Self::from_handle(Arc::new(RwLock::new(TShape::new(shape_type))))
    }

    /// `TopoDS_Shape::ShapeType()` — carried on the view, no TShape lock.
    pub fn shape_type(&self) -> ShapeType {
        self.kind
    }

    /// The TShape's process-unique id (`TShape::id`), read at construction.
    pub fn shape_id(&self) -> u64 {
        self.id
    }

    /// Address of the `TShape` inside its lock — the `GeometryRegistry` key.
    /// Stable for the lifetime of the `Arc` (the `TShape` never moves).
    pub fn shape_addr(&self) -> usize {
        self.addr
    }

    pub fn is_null(&self) -> bool {
        // Port sentinel for OCCT's null `TopoDS_Shape` (null TShape handle):
        // `TopoShape::new(ShapeType::Shape)` — see `NullShape` / `null_shape()`.
        self.kind == ShapeType::Shape
    }

    pub fn is_vertex(&self) -> bool { self.shape_type() == ShapeType::Vertex }
    pub fn is_edge(&self) -> bool { self.shape_type() == ShapeType::Edge }
    pub fn is_wire(&self) -> bool { self.shape_type() == ShapeType::Wire }
    pub fn is_face(&self) -> bool { self.shape_type() == ShapeType::Face }
    pub fn is_shell(&self) -> bool { self.shape_type() == ShapeType::Shell }
    pub fn is_solid(&self) -> bool { self.shape_type() == ShapeType::Solid }
    pub fn is_compsolid(&self) -> bool { self.shape_type() == ShapeType::CompSolid }
    pub fn is_compound(&self) -> bool { self.shape_type() == ShapeType::Compound }

    pub fn free(&self) -> bool { self.tshape.read().unwrap().free() }
    pub fn set_free(&self, v: bool) { self.tshape.write().unwrap().set_free(v); }
    pub fn is_closed(&self) -> bool { self.tshape.read().unwrap().is_closed() }
    pub fn set_closed(&self, v: bool) { self.tshape.write().unwrap().set_closed(v); }
    /// `TopoDS_Shape::Infinite()` (`TopoDS_Shape.hxx`), i.e. the `myInfinite`
    /// flag of `TopoDS_TShape` (`TopoDS_TShape.lxx:30-33`).
    pub fn infinite(&self) -> bool { self.tshape.read().unwrap().infinite() }
    pub fn set_infinite(&self, v: bool) { self.tshape.write().unwrap().set_infinite(v); }

    pub fn location(&self) -> &TopLocLocation { &self.location }
    pub fn set_location(&mut self, l: &TopLocLocation) { self.location = l.clone(); }
    /// `TopoDS_Shape::Move` (`TopoDS_Shape.hxx:193-201`):
    /// `myLocation = thePosition * myLocation`, keeping the position's datum
    /// handles so the placement still compares equal to itself.
    pub fn move_location(&mut self, l: &TopLocLocation) {
        self.location = l.multiplied(&self.location);
    }

    pub fn orientation(&self) -> Orientation { self.orientation }
    pub fn set_orientation(&mut self, o: Orientation) { self.orientation = o; }

    /// `TopoDS_Shape::Reverse` — swap Forward/Reversed; Internal/External unchanged.
    pub fn reverse(&mut self) {
        self.orientation = self.orientation.reversed();
    }

    /// Copy with reversed orientation.
    pub fn oriented(&self, o: Orientation) -> Self {
        Self {
            tshape: self.tshape.clone(),
            location: self.location.clone(),
            orientation: o,
            kind: self.kind,
            id: self.id,
            addr: self.addr,
        }
    }

    /// Copy with same location, no transform.
    pub fn located(&self, l: &TopLocLocation) -> Self {
        Self {
            tshape: self.tshape.clone(),
            location: l.clone(),
            orientation: self.orientation,
            kind: self.kind,
            id: self.id,
            addr: self.addr,
        }
    }

    /// Deep-ish copy (shares TShape data, copies view).
    pub fn copied(&self) -> Self { self.clone() }

    /// `TopoDS_Shape::EmptyCopied()` (`TopoDS_Shape.hxx:290-302`): same
    /// orientation and location over a new TShape of the same type with no
    /// sub-shapes.
    ///
    /// The per-class `EmptyCopy` overrides copy the geometry of the *BRep*
    /// TShapes (`BRep_TEdge.cxx:105-133`, `BRep_TFace.cxx:36-43`,
    /// `BRep_TVertex.cxx:33-39`); that part lives in the geometry side-table,
    /// so callers that need it (`TopOpeBRepDS_BuildTool::CopyEdge` /
    /// `CopyFace`) re-register it after calling this.
    pub fn empty_copied(&self) -> Self {
        let mut s = Self::new(self.kind);
        s.location = self.location.clone();
        s.orientation = self.orientation;
        s
    }

    /// True if shapes share the same TShape data.
    pub fn same_tshape(&self, other: &Self) -> bool { Arc::ptr_eq(&self.tshape, &other.tshape) }
}

// Typed shape wrappers — thin newtypes delegating to TopoShape.
macro_rules! typed_shape {
    ($name:ident, $ty:ident, $check:ident) => {
        #[derive(Debug, Clone)]
        pub struct $name(pub TopoShape);
        impl $name {
            pub fn new() -> Self { Self(TopoShape::new(ShapeType::$ty)) }
            pub fn wrap(s: TopoShape) -> Option<Self> { if s.$check() { Some(Self(s)) } else { None } }
            pub fn shape(&self) -> &TopoShape { &self.0 }
        }
        impl From<$name> for TopoShape { fn from(v: $name) -> Self { v.0 } }
        impl std::ops::Deref for $name { type Target = TopoShape; fn deref(&self) -> &TopoShape { &self.0 } }
    };
}

typed_shape!(Vertex, Vertex, is_vertex);
typed_shape!(Edge, Edge, is_edge);
typed_shape!(Wire, Wire, is_wire);
typed_shape!(Face, Face, is_face);
typed_shape!(Shell, Shell, is_shell);
typed_shape!(Solid, Solid, is_solid);
typed_shape!(CompSolid, CompSolid, is_compsolid);
typed_shape!(Compound, Compound, is_compound);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shape_types() {
        let s = TopoShape::new(ShapeType::Vertex);
        assert!(s.is_vertex());
        assert!(!s.is_face());
        assert_eq!(s.shape_type(), ShapeType::Vertex);
    }

    #[test]
    fn orientation_flip() {
        let mut s = TopoShape::new(ShapeType::Face);
        assert!(s.orientation().is_forward());
        s.set_orientation(Orientation::Reversed);
        assert!(s.orientation().is_reversed());
    }

    #[test]
    fn typed_wrappers() {
        let v = Vertex::new();
        assert!(v.is_vertex());
        let s: TopoShape = v.into();
        assert!(s.is_vertex());
        let cs = CompSolid::new();
        assert!(cs.is_compsolid());
        assert!(CompSolid::wrap(cs.0.clone()).is_some());
    }
}
