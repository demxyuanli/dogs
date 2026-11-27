//! `GeomTools` — ASCII print/read of `Geom` curves and surfaces for BRep `.brep`.
//!
//! Source: `GeomTools.cxx`, `GeomTools_CurveSet.cxx`, `GeomTools_Curve2dSet.cxx`,
//! `GeomTools_SurfaceSet.cxx`.

mod curve2d_set;
mod curve_set;
mod get_real;
mod surface_set;
mod undefined_type_handler;

pub use curve2d_set::{print_curve2d, read_curve2d, Curve2dSet};
pub use curve_set::{print_curve, read_curve, CurveSet};
pub use get_real::{
    get_real, read_dir, read_dir2d, read_pnt, read_pnt2d, write_dir, write_dir2d, write_pnt,
    write_pnt2d, write_real, write_real_at,
};
pub use surface_set::{print_surface, read_surface, SurfaceSet};
pub use undefined_type_handler::{
    get_undefined_type_handler, set_undefined_type_handler, DefaultUndefinedTypeHandler,
    UndefinedTypeHandler,
};
