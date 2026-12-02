//! `ShapeAnalysis_Wire::CheckSmallArea` (`ShapeAnalysis_Wire.cxx:2004-2098`).

use occt_core::gp::{GpPnt2d, GpVec};
use occt_core::precision::CONFUSION;

use crate::boptools_2d;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Face, Wire};
use crate::topo_tools::edges_of_wire;

/// `ShapeAnalysis_Wire::CheckSmallArea(theWire)` (`ShapeAnalysis_Wire.cxx:2004-2098`).
///
/// Returns `true` when the wire encloses a null/small area on `face`:
/// the sampled 3D cross-product area estimator is below `length * Precision`,
/// and the exact `BRepGProp::SurfaceProperties` area of a temporary face
/// carrying only this wire is below `0.5 * LinearProperties.Mass() * Precision`.
///
/// `myPrecision` is `ShapeFix_Root::Precision()` = `Precision::Confusion()`
/// (`ShapeFix_Root.cxx`) for the default tool; [`check_small_area_with_precision`]
/// is the same body with the tool's own precision.
pub fn check_small_area(wire: &Wire, face: &Face) -> bool {
    check_small_area_with_precision(wire, face, CONFUSION)
}

/// [`check_small_area`] with an explicit `myPrecision`.
pub fn check_small_area_with_precision(wire: &Wire, face: &Face, precision: f64) -> bool {
    let Some(surf) = BRepTool::face_surface(face) else {
        return false;
    };
    let edges = edges_of_wire(wire);
    let nb_edges = edges.len();
    if nb_edges < 1 {
        return false;
    }
    const A_NB_CONTROL: usize = 23;
    let an_inv = 1.0 / (A_NB_CONTROL - 1) as f64;

    // cxx:2019-2036: mid point for the closed contour, averaged over every
    // edge's 22 interior samples.
    let mut cx = 0.0f64;
    let mut cy = 0.0f64;
    for e in &edges {
        let Some((c2d, f, l)) = boptools_2d::curve_on_surface_range(e, face) else {
            return false; // cxx:2024-2028 FAIL2
        };
        if crate::debug_flags::record_phase() {
            let pf = c2d.d0(f);
            let pl = c2d.d0(l);
            eprintln!(
                "PHASE area-pc f={f:.17} l={l:.17} pf=({:.17},{:.17}) pl=({:.17},{:.17})",
                pf.x(),
                pf.y(),
                pl.x(),
                pl.y()
            );
        }
        for i in 1..A_NB_CONTROL {
            let v = an_inv * ((A_NB_CONTROL - 1 - i) as f64 * f + i as f64 * l);
            let p = c2d.d0(v);
            cx += p.x();
            cy += p.y();
        }
    }
    let inv = 1.0 / (nb_edges * (A_NB_CONTROL - 1)) as f64;
    let center2d = GpPnt2d::new(cx * inv, cy * inv);

    // cxx:2038-2077: approximated area in 3D.
    let center = surf.d0(center2d.x(), center2d.y());
    let mut cross = GpVec::new(0.0, 0.0, 0.0);
    let mut length = 0.0f64;
    // cxx:2039-2040: aPnt3d / aPrev3d carry over from one edge to the next.
    let mut pnt3d = occt_core::gp::GpPnt::new(0.0, 0.0, 0.0);
    let mut prev3d = GpVec::new(0.0, 0.0, 0.0);
    for (j, e) in edges.iter().enumerate() {
        let Some(c3d) = BRepTool::edge_curve(e) else {
            return false; // cxx:2046-2051 FAIL2
        };
        let (f, l) = BRepTool::edge_parameters(e);
        if !(f.is_finite() && l.is_finite()) {
            continue; // cxx:2052-2055
        }
        let begin = if j == 0 {
            let p = c3d.d0(f);
            pnt3d = p;
            prev3d = GpVec::from_pnts(&center, &p);
            1
        } else {
            0
        };
        for i in begin..A_NB_CONTROL {
            let u = an_inv * ((A_NB_CONTROL - 1 - i) as f64 * f + i as f64 * l);
            let pnt = c3d.d0(u);
            let v = GpVec::from_pnts(&center, &pnt);
            cross = cross.added(&prev3d.crossed(&v));
            length += pnt3d.distance(&pnt);
            pnt3d = pnt;
            prev3d = v;
        }
    }

    // cxx:2079-2096: exact check when the estimator says the area is small.
    let tolerance = length * precision;
    if crate::debug_flags::record_phase() {
        eprintln!(
            "PHASE area nbE={nb_edges} cross={:.17e} tol={:.17e}",
            cross.magnitude(),
            tolerance
        );
    }
    if cross.magnitude() < tolerance {
        // cxx:2085-2086: `TopoDS_Face aFace = TopoDS::Face(myFace.EmptyCopied());
        // BRep_Builder().Add(aFace, theWire);`. `EmptyCopied` keeps `myFace`'s
        // orientation, and that orientation decides which pcurve slot
        // `BRep_Tool::CurveOnSurface` reads for a seam edge, so the temporary
        // face has to carry it instead of being a fresh FORWARD face.
        let builder = TopoBuilder::new();
        let mut face_val = crate::shhealing::face_geom_helpers::empty_copied_face(face);
        face_val.0.set_orientation(face.0.orientation());
        builder.add(&mut face_val.0, &wire.0);
        if crate::debug_flags::record_phase() {
            let (bu1, bu2, bv1, bv2) = crate::brep_tools::uv_bounds(&face_val);
            eprintln!("PHASE area-temp box=({bu1:.17},{bu2:.17},{bv1:.17},{bv2:.17})");
            let key = crate::tgeometry::GeometryRegistry::shape_key(&face_val.0);
            let reg = crate::tgeometry::GeometryRegistry::global();
            let rep = reg.debug_repr_key(key);
            let src_key = crate::tgeometry::GeometryRegistry::shape_key(&face.0);
            let src_rep = reg.debug_repr_key(src_key);
            eprintln!(
                "PHASE area-temp face src_key={src_key:#x} src_rep={src_rep:#x} key={key:#x} rep={rep:#x} src_ori={:?} temp_ori={:?}",
                face.0.orientation(),
                face_val.0.orientation()
            );
            for e in &edges {
                let pcs = reg.edge_pcurves_on_face(&e.0, &face_val.0);
                let mut desc: Vec<String> = Vec::new();
                for pc in &pcs {
                    let mut bb = occt_core::bnd::BndBox2d::new();
                    occt_geom::geom_bnd_lib::add2d::add_geom2d_range(
                        pc.as_ref(),
                        pc.first_parameter(),
                        pc.last_parameter(),
                        0.0,
                        &mut bb,
                    );
                    desc.push(format!("{:?}", bb.get()));
                }
                let found = boptools_2d::curve_on_surface_range(e, &face_val);
                eprintln!(
                    "PHASE area-temp-edge npc={} eori={:?} found={} pcs=[{}]",
                    pcs.len(),
                    e.0.orientation(),
                    found.is_some() as u8,
                    desc.join(" ")
                );
            }
        }
        if let (Ok((sp, _)), Ok(lp)) = (
            crate::brep_gprop_full::surface_properties(&face_val.0),
            crate::brep_gprop_full::linear_properties(&face_val.0),
        ) {
            let new_tolerance = lp.mass() * precision;
            if crate::debug_flags::record_phase() {
                eprintln!(
                    "PHASE area-exact surf={:.17e} lin={:.17e} newtol={:.17e}",
                    sp.mass(),
                    lp.mass(),
                    new_tolerance
                );
            }
            if sp.mass().abs() < 0.5 * new_tolerance {
                return true; // cxx:2091-2095 DONE1
            }
        }
    }
    false
}
