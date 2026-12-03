//! `TopOpeBRepTool_2d.cxx` — the `FC2D_*` p-curve helpers of the classic
//! boolean engine.
//!
//! Source: `ModelingAlgorithms/TKBool/TopOpeBRepTool/TopOpeBRepTool_2d.cxx`
//! (OCCT 8.0.0):
//!
//! | OCCT | lines | port |
//! |---|---|---|
//! | `FC2D_Prepare` | `96-135` | [`fc2d_prepare`] |
//! | `FC2D_HasC3D` | `137-145` | [`fc2d_has_c3d`] |
//! | `FC2D_HasCurveOnSurface` | `146-155` | [`fc2d_has_curve_on_surface`] |
//! | `FC2D_HasOldCurveOnSurface` | `156-178` | [`fc2d_has_old_curve_on_surface`] |
//! | `FC2D_PNewCurveOnSurface` | `181-206` | private |
//! | `FC2D_HasNewCurveOnSurface` | `207-231` | [`fc2d_has_new_curve_on_surface`] |
//! | `FC2D_AddNewCurveOnSurface` | `233-254` | [`fc2d_add_new_curve_on_surface`] |
//! | `FC2D_make2d` (no `EF`) | `258-336` | [`fc2d_make_curve_on_surface`] |
//! | `FC2D_MakeCurveOnSurface` | `342-352` | [`fc2d_make_curve_on_surface`] |
//! | `FC2D_CurveOnSurface` | `356-375` | [`fc2d_curve_on_surface`] |
//! | `FC2D_EditableCurveOnSurface` | `379-406` | [`fc2d_editable_curve_on_surface`] |
//! | `FC2D_translate` | `410-447` | [`fc2d_translate`] |
//! | `FC2D_CurveOnSurface` (`EF` overload) | `450-566` | [`fc2d_curve_on_surface_with_ef`] |
//!
//! OCCT keeps two p-curve stores: the one `BRep_Tool::CurveOnSurface` reads
//! (the edge's own geometry, "old"), and `GLOBAL_pmosloc2df`, a temporary
//! per-edge list of curves built during an operation ("new"). They are
//! different answers for the same `(E, F)` pair, so the port mirrors the
//! second one in [`NEW_CURVES`] instead of reusing the `GeometryRegistry`
//! p-curve table, which stands for the first.
//!
//! `FC2D_AddNewCurveOnSurface` `Bind`s the edge key, which *replaces* any list
//! already stored for that edge, and only then appends (`cxx:250-253`): an edge
//! therefore holds one "new" curve per call, not one per face. The port keeps
//! that shape of the store (a `Vec` of length one per edge).
//!
//! The no-C3D arm of `FC2D_make2d` (`cxx:307-328`) is
//! [`fc2d_f_ancestor_e`] + `BRepAdaptor_Curve(E, FE)` as
//! [`occt_geom::curve_on_surface::CurveOnSurface`] +
//! `ProjLib_ProjectedCurve` + local `MakePCurve`. Null ancestor face still
//! answers null as at `cxx:312-315`. `OCCT_DEBUG` blocks stay unported.
//!
//! The 3d projection arm of `FC2D_make2d` uses
//! [`super::curve_tool::CurveTool::make_pcurve_on_face`] (`cxx:301`).

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::sync::Arc;

use occt_core::gp::{GpTrsf2d, GpVec2d};
use occt_geom::curve::Curve;
use occt_geom::curve_on_surface::CurveOnSurface;
use occt_geom::projlib::ProjectedCurve;
use occt_geom2d::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::Orientation;
use crate::shape::{Edge, Face, TopoShape};
use crate::boptools_2d;
use crate::brep_tool::BRepTool;
use crate::topo_tools::{shape_map_key, ShapeMapKey};
use crate::topopebrep::tool::h_box_tool::HBoxTool;
use crate::topopebrep::tool::iso::uv_iso_curve;
use crate::topopebrep::tool::tol::ftol_face_tolerances3d_faces;

/// `TopOpeBRepTool_C2DF` (`TopOpeBRepTool_C2DF.hxx:53-63`): a p-curve with its
/// `2d` range, tolerance and the face it belongs to.
#[derive(Clone)]
pub struct C2dF {
    /// `myPC`
    pub curve: Option<Arc<dyn Curve2d>>,
    /// `myf2d`
    pub first: f64,
    /// `myl2d`
    pub last: f64,
    /// `mytol`
    pub tol: f64,
    /// `myFace`
    pub face: Option<TopoShape>,
}

impl C2dF {
    /// `TopOpeBRepTool_C2DF(PC, f2d, l2d, tol, F)` (`.cxx:34-45`).
    pub fn new(curve: Arc<dyn Curve2d>, first: f64, last: f64, tol: f64, face: &TopoShape) -> Self {
        Self {
            curve: Some(curve),
            first,
            last,
            tol,
            face: Some(face.clone()),
        }
    }

    /// `PC(f2d, l2d, tol)` (`.cxx:66-74`): the curve, with its stored range and
    /// tolerance.
    pub fn pc(&self) -> (Option<Arc<dyn Curve2d>>, f64, f64, f64) {
        (self.curve.clone(), self.first, self.last, self.tol)
    }

    /// `SetPC(PC, f2d, l2d, tol)` (`.cxx:47-57`).
    pub fn set_pc(&mut self, curve: Arc<dyn Curve2d>, first: f64, last: f64, tol: f64) {
        self.curve = Some(curve);
        self.first = first;
        self.last = last;
        self.tol = tol;
    }

    /// `IsFace(F)` (`.cxx:88-93`): `F.IsEqual(myFace)`.
    pub fn is_face(&self, f: &TopoShape) -> bool {
        match &self.face {
            Some(face) => crate::topo_tools::is_equal(face, f),
            None => false,
        }
    }
}

thread_local! {
    /// `GLOBAL_pmosloc2df` (`cxx:60-64`): per-edge "new" p-curves.
    static NEW_CURVES: RefCell<HashMap<ShapeMapKey, Vec<C2dF>>> = RefCell::new(HashMap::new());
    /// `GLOBAL_pS1c2df` / `GLOBAL_pS2c2df` (`cxx:122-131`): shapes whose
    /// edge→face ancestors feed [`fc2d_f_ancestor_e`].
    static PREPARE_SHAPES: RefCell<(Option<TopoShape>, Option<TopoShape>)> =
        RefCell::new((None, None));
    /// `GLOBAL_pidmoslosc2df` (`cxx:107-113`): edge→face ancestor map, filled
    /// lazily by [`fc2d_f_ancestor_e`].
    static EDGE_FACE_ANCESTORS: RefCell<HashMap<ShapeMapKey, Vec<TopoShape>>> =
        RefCell::new(HashMap::new());
    /// Whether [`fc2d_f_ancestor_e`] has already run the MapShapesAndAncestors
    /// fill for the current prepare (`ancemp == 0` gate at `cxx:69`).
    static ANCESTORS_FILLED: Cell<bool> = Cell::new(false);
}

/// `FC2D_Prepare(S1, S2)` (`cxx:96-135`): clears the "new" store and the
/// edge→face ancestor map, and remembers `S1`/`S2` for [`fc2d_f_ancestor_e`].
pub fn fc2d_prepare(s1: &TopoShape, s2: &TopoShape) {
    NEW_CURVES.with(|m| m.borrow_mut().clear());
    EDGE_FACE_ANCESTORS.with(|m| m.borrow_mut().clear());
    ANCESTORS_FILLED.set(false);
    PREPARE_SHAPES.with(|s| *s.borrow_mut() = (Some(s1.clone()), Some(s2.clone())));
}

/// `FC2D_FancestorE(E)` (`cxx:57-93`): first face ancestor of `E` among the
/// shapes last passed to [`fc2d_prepare`]. `None` when unbound / empty
/// (OCCT's null `GLOBAL_pFc2df`).
pub fn fc2d_f_ancestor_e(e: &TopoShape) -> Option<TopoShape> {
    use crate::abs::ShapeType;
    use crate::topo_tools::explorer_shapes;
    if !ANCESTORS_FILLED.get() {
        EDGE_FACE_ANCESTORS.with(|m| {
            let mut map = m.borrow_mut();
            PREPARE_SHAPES.with(|s| {
                let (s1, s2) = s.borrow().clone();
                for shape in [s1, s2].into_iter().flatten() {
                    // `TopExp::MapShapesAndAncestors(S, EDGE, FACE, map)`.
                    for face in explorer_shapes(&shape, ShapeType::Face) {
                        for edge in explorer_shapes(&face, ShapeType::Edge) {
                            map.entry(shape_map_key(&edge))
                                .or_default()
                                .push(face.clone());
                        }
                    }
                }
            });
        });
        ANCESTORS_FILLED.set(true);
    }
    EDGE_FACE_ANCESTORS.with(|m| {
        m.borrow()
            .get(&shape_map_key(e))
            .and_then(|faces| faces.first())
            .cloned()
    })
}

/// `FC2D_HasC3D(E)` (`cxx:137-145`).
pub fn fc2d_has_c3d(e: &TopoShape) -> bool {
    BRepTool::edge_curve_world(&Edge(e.clone())).is_some()
}

/// `FC2D_HasCurveOnSurface(E, F)` (`cxx:146-155`).
pub fn fc2d_has_curve_on_surface(e: &TopoShape, f: &TopoShape) -> bool {
    fc2d_has_old_curve_on_surface(e, f).is_some() || fc2d_has_new_curve_on_surface(e, f).is_some()
}

/// `FC2D_HasOldCurveOnSurface(E, F, C2D, f2d, l2d, tol)` (`cxx:156-169`):
/// `BRep_Tool::CurveOnSurface(E, F, f2d, l2d)` with `tol = Tolerance(E)`.
pub fn fc2d_has_old_curve_on_surface(e: &TopoShape, f: &TopoShape) -> Option<C2dF> {
    let tol = BRepTool::edge_tolerance(&Edge(e.clone()));
    let (curve, first, last) =
        boptools_2d::curve_on_surface_range(&Edge(e.clone()), &Face(f.clone()))?;
    Some(C2dF {
        curve: Some(curve),
        first,
        last,
        tol,
        face: Some(f.clone()),
    })
}

/// `FC2D_PNewCurveOnSurface(E, F)` (`cxx:181-206`).
fn fc2d_new_curve_on_surface(e: &TopoShape, f: &TopoShape) -> Option<C2dF> {
    NEW_CURVES.with(|m| {
        let map = m.borrow();
        let list = map.get(&shape_map_key(e))?;
        list.iter().find(|c2df| c2df.is_face(f)).cloned()
    })
}

/// `FC2D_HasNewCurveOnSurface(E, F, C2D, f2d, l2d, tol)` (`cxx:207-231`).
pub fn fc2d_has_new_curve_on_surface(e: &TopoShape, f: &TopoShape) -> Option<C2dF> {
    fc2d_new_curve_on_surface(e, f)
}

/// `FC2D_AddNewCurveOnSurface(C2D, E, F, f2d, l2d, tol)` (`cxx:233-254`).
///
/// Answers `1` for a null curve or an unprepared store, `0` otherwise.
pub fn fc2d_add_new_curve_on_surface(
    curve: &Arc<dyn Curve2d>,
    e: &TopoShape,
    f: &TopoShape,
    first: f64,
    last: f64,
    tol: f64,
) -> i32 {
    let c2df = C2dF::new(curve.clone(), first, last, tol, f);
    NEW_CURVES.with(|m| {
        let mut map = m.borrow_mut();
        map.insert(shape_map_key(e), vec![c2df]);
    });
    0
}

/// `FC2D_make2d(E, F, f2d, l2d, tol)` (`cxx:258-336`), without the
/// `FC2D_AddNewCurveOnSurface` that `FC2D_MakeCurveOnSurface` adds.
///
/// Built arm (`cxx:282-305`): `TopOpeBRepTool_CurveTool::MakePCurveOnFace`
/// with `tol` = `tolReached2d`. `trim3d` selects the projection window
/// (`cxx:294-300`); `f2d`/`l2d` stay the edge 3d range either way
/// (`cxx:302-303`). No-C3D arm (`cxx:307-328`): ancestor face + CurveOnSurface
/// + `ProjLib_ProjectedCurve` + local `MakePCurve`.
fn fc2d_make2d(e: &TopoShape, f: &TopoShape, trim3d: bool) -> Option<C2dF> {
    if let Some(old) = fc2d_has_old_curve_on_surface(e, f) {
        return Some(old);
    }
    let edge = Edge(e.clone());
    let (f3d, l3d) = BRepTool::edge_parameters(&edge);
    let face = Face(f.clone());
    if let Some(c3d) = BRepTool::edge_curve_world(&edge) {
        // `cxx:282-305`: `C1 = BRep_Tool::Curve(E, eloc, f3d, l3d)` then
        // `C2 = C1->Transformed(eloc)` (`cxx:284-295`), i.e. the **world**
        // curve, handed to `MakePCurveOnFace(F, C2, ...)`. That helper builds
        // `BRepAdaptor_Surface BAS(F, false)` (`TopOpeBRepTool_CurveTool.cxx:1056`),
        // whose `myTrsf` is `L` from `BRep_Tool::Surface(F, L)`
        // (`BRepAdaptor_Surface.cxx:77-80`), so `ProjLib_ProjectedCurve` sees a
        // **world** surface. Both sides must be world.
        let Some(surface) = BRepTool::face_surface_world(&face) else {
            return None;
        };
        let bounds = BRepTool::uv_bounds(&face);
        let (proj_f, proj_l) = if trim3d { (f3d, l3d) } else { (0.0, 0.0) };
        let (Some(curve), tol) = super::curve_tool::CurveTool::make_pcurve_on_face(
            surface,
            c3d,
            proj_f,
            proj_l,
            Some(bounds),
        ) else {
            return None;
        };
        return Some(C2dF::new(curve, f3d, l3d, tol, f));
    }

    // `cxx:307-328`: E has no 2d on F and no 3d — project CurveOnSurface(E, FE).
    let fe = fc2d_f_ancestor_e(e)?;
    let fe_face = Face(fe);
    let (pc, pc_f, pc_l) = boptools_2d::curve_on_surface_range(&edge, &fe_face)?;
    let Some(fe_surf) = BRepTool::face_surface(&fe_face) else {
        return None;
    };
    let Some(f_surf) = BRepTool::face_surface(&face) else {
        return None;
    };
    // `BRepAdaptor_Curve(E, FE)` loads the pcurve on `[pc_f, pc_l]`.
    let pc_trim: Arc<dyn Curve2d> = if (pc.first_parameter() - pc_f).abs() > 1.0e-12
        || (pc.last_parameter() - pc_l).abs() > 1.0e-12
    {
        Arc::new(Geom2dTrimmedCurve::new(pc, pc_f, pc_l))
    } else {
        pc
    };
    let cos: Arc<dyn Curve> = Arc::new(CurveOnSurface::new(pc_trim, fe_surf));
    let hbt = HBoxTool::new();
    let mut tolin = 0.0;
    ftol_face_tolerances3d_faces(&hbt, &face, &fe_face, &mut tolin);
    let projcurv = ProjectedCurve::with_surface_curve_tol(f_surf, cos, tolin);
    let curve = super::curve_tool::make_pcurve(&projcurv)?;
    let tol = projcurv.get_tolerance();
    // `cxx:325-327`: `BRep_Tool::Range(E, f, l)`.
    Some(C2dF::new(curve, f3d, l3d, tol, f))
}

/// `FC2D_make2d(E, F, f2d, l2d, tol)` (`cxx:258-336`) followed by
/// `FC2D_AddNewCurveOnSurface` — `FC2D_MakeCurveOnSurface` (`cxx:342-352`).
pub fn fc2d_make_curve_on_surface(
    e: &TopoShape,
    f: &TopoShape,
    trim3d: bool,
) -> Option<C2dF> {
    let c2df = fc2d_make2d(e, f, trim3d)?;
    if let Some(curve) = &c2df.curve {
        fc2d_add_new_curve_on_surface(curve, e, f, c2df.first, c2df.last, c2df.tol);
    }
    Some(c2df)
}

/// `FC2D_CurveOnSurface(E, F, f, l, tol, trim3d)` (`cxx:356-375`): old, then
/// new, then build.
pub fn fc2d_curve_on_surface(e: &TopoShape, f: &TopoShape, trim3d: bool) -> Option<C2dF> {
    if let Some(old) = fc2d_has_old_curve_on_surface(e, f) {
        return Some(old);
    }
    if let Some(new) = fc2d_has_new_curve_on_surface(e, f) {
        return Some(new);
    }
    fc2d_make_curve_on_surface(e, f, trim3d)
}

/// `FC2D_EditableCurveOnSurface(E, F, f, l, tol, trim3d)` (`cxx:379-406`):
/// the old curve is handed out as a *copy*, because the caller edits it.
pub fn fc2d_editable_curve_on_surface(e: &TopoShape, f: &TopoShape, trim3d: bool) -> Option<C2dF> {
    // `cxx:386-395`
    if let Some(mut old) = fc2d_has_old_curve_on_surface(e, f) {
        if let Some(pc) = &old.curve {
            old.curve = Some(Arc::from(pc.clone_dyn()));
        }
        return Some(old);
    }
    // `cxx:396-403`
    if let Some(new) = fc2d_has_new_curve_on_surface(e, f) {
        return Some(new);
    }
    // `cxx:404`
    fc2d_make_curve_on_surface(e, f, trim3d)
}

/// `FC2D_translate(C2D, E, F, EF)` (`cxx:410-447`): on a periodic surface,
/// shift an iso-parametric p-curve so its origin matches the origin that `EF`'s
/// p-curve on `F` starts at.
///
/// Both early exits of OCCT are kept: `UVISO` (`cxx:421`) answers nothing for a
/// curve that is not a line parallel to a parametric axis, and a null `EF`
/// stops the block at `cxx:423`. The `|factor| > 1.e-6` gate (`cxx:435`) then
/// skips an already-aligned curve.
///
/// OCCT mutates the handle in place (`C2D->Translate`); the port's curves are
/// immutable, so the translated copy is returned and the caller re-stores it
/// where OCCT's `SetPC` would.
pub fn fc2d_translate(
    c2d: Arc<dyn Curve2d>,
    f: &TopoShape,
    ef: Option<&TopoShape>,
) -> Arc<dyn Curve2d> {
    let Some(surface) = BRepTool::face_surface_world(&Face(f.clone())) else {
        return c2d;
    };
    // `cxx:417-418`: `S1->IsUPeriodic() || S1->IsVPeriodic()`.
    let is_perio = surface.is_u_periodic() || surface.is_v_periodic();
    let Some(iso) = uv_iso_curve(c2d.as_ref()) else {
        return c2d;
    };
    if !is_perio {
        return c2d;
    }
    let Some(ef) = ef else {
        return c2d;
    };

    // `cxx:428-429`: `TopoDS_Face FFOR = F; FFOR.Orientation(TopAbs_FORWARD);`
    let mut ffor = f.clone();
    ffor.set_orientation(Orientation::Forward);
    let (p1, _p2) = BRepTool::uv_points(&Edge(ef.clone()), &Face(ffor));
    // `cxx:432-434`
    let p_ef = if iso.iso_u { p1.x() } else { p1.y() };
    let p_c2d = if iso.iso_u {
        iso.origin.x()
    } else {
        iso.origin.y()
    };
    let factor = p_ef - p_c2d;
    if factor.abs() <= 1e-6 {
        return c2d;
    }
    // `cxx:438-443`: `gp_Vec2d(1., 0.)`, or `(0., 1.)` for an iso-V curve.
    let transl = if iso.iso_v {
        GpVec2d::new(0.0, factor)
    } else {
        GpVec2d::new(factor, 0.0)
    };
    let mut a_tr = GpTrsf2d::identity();
    a_tr.set_translation_vec(&transl);
    Arc::from(c2d.transformed(&a_tr))
}

/// `pc2df->SetPC(C2D, f2d, l2d, tol)` (`TopOpeBRepTool_C2DF.cxx:47-57`) on the
/// entry `FC2D_PNewCurveOnSurface` returned.
fn fc2d_store_new_curve(c2df: &C2dF, e: &TopoShape) {
    NEW_CURVES.with(|m| {
        m.borrow_mut().insert(shape_map_key(e), vec![c2df.clone()]);
    });
}

/// `FC2D_CurveOnSurface(E, F, EF, f2d, l2d, tol, trim3d)` (`cxx:450-566`): the
/// seven-argument overload used by `TopOpeBRepBuild_Section.cxx:684`.
///
/// `FC2D_make2d` has a second body in OCCT whose only difference is the
/// `FC2D_translate` calls at `cxx:499` and `cxx:524`. Both sit after the
/// "already stored" early return (`cxx:467-470`), so one [`fc2d_make2d`] plus
/// the translation here reproduces the same control flow.
pub fn fc2d_curve_on_surface_with_ef(
    e: &TopoShape,
    f: &TopoShape,
    ef: Option<&TopoShape>,
    trim3d: bool,
) -> Option<C2dF> {
    // `cxx:548-551`
    if let Some(old) = fc2d_has_old_curve_on_surface(e, f) {
        return Some(old);
    }
    // `cxx:554-561`: the stored "new" curve is translated, then re-stored.
    if let Some(mut new) = fc2d_new_curve_on_surface(e, f) {
        if let Some(pc) = &new.curve {
            new.curve = Some(fc2d_translate(pc.clone(), f, ef));
        }
        fc2d_store_new_curve(&new, e);
        return Some(new);
    }
    // `cxx:563-565`: `FC2D_make2d(E, F, EF, ...)` then `Add`.
    let mut c2df = fc2d_make2d(e, f, trim3d)?;
    if let Some(pc) = &c2df.curve {
        let translated = fc2d_translate(pc.clone(), f, ef);
        c2df.curve = Some(translated.clone());
        fc2d_add_new_curve_on_surface(&translated, e, f, c2df.first, c2df.last, c2df.tol);
    }
    Some(c2df)
}
