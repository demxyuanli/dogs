//! TEMPORARY probe: near-miss Line/Line intersection as `ShapeAnalysis_Wire::
//! CheckIntersectingEdges` asks for it on `data/occ/flex/end4.stp` face 5942.
//!
//! Two pcurves that do not meet: the horizontal one ends 1.19e-8 short of the
//! vertical one's u. The vertical one's first point lies exactly on the
//! horizontal line, so `IntCurve_IntConicConic::Perform(Lin, D1, Lin, D2, ...)`
//! (`IntCurve_IntConicConic_1.cxx:1465-1480`) widens the interval to that
//! parameter and reports one point. This measures the port on the same input.
use occt_core::gp::{GpDir2d, GpPnt2d};
use occt_core::intres2d::IntRes2dDomain;
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use occt_geom2d::Geom2dLine;

fn main() {
    let a1 = GpPnt2d::new(4.555865797553, -196.399999999293);
    let b1 = GpPnt2d::new(4.868912250082, -196.399999999293);
    let a2 = GpPnt2d::new(4.868912261999, -196.399999999293);
    let b2 = GpPnt2d::new(4.868912261999, 196.400000000004);

    let l1 = Geom2dLine::from_pnt_dir(a1, GpDir2d::new(1.0, 0.0).unwrap());
    let l2 = Geom2dLine::from_pnt_dir(a2, GpDir2d::new(0.0, 1.0).unwrap());

    let p1 = occt_geom2d::Curve2d::d0(&l1, 0.0);
    let p2 = occt_geom2d::Curve2d::d0(&l2, 0.0);
    println!("p1=({:.15},{:.15}) p2=({:.15},{:.15})", p1.x(), p1.y(), p2.x(), p2.y());

    let end1 = b1.x() - a1.x();
    let end2 = b2.y() - a2.y();
    let d1 = IntRes2dDomain::bounded(
        &occt_geom2d::Curve2d::d0(&l1, 0.0),
        0.0,
        1e-10,
        &occt_geom2d::Curve2d::d0(&l1, end1),
        end1,
        1e-10,
    );
    let d2 = IntRes2dDomain::bounded(
        &occt_geom2d::Curve2d::d0(&l2, 0.0),
        0.0,
        1e-10,
        &occt_geom2d::Curve2d::d0(&l2, end2),
        end2,
        1e-10,
    );

    let mut inter = Geom2dIntGInter::new();
    inter.perform(&l1, &d1, &l2, &d2, 1e-10, 1e-10);
    println!(
        "lin-lin is_done={} nbp={} nbs={}",
        inter.is_done(),
        inter.nb_points(),
        inter.nb_segments()
    );
    for i in 1..=inter.nb_points() {
        let p = inter.point(i);
        println!(
            "  point[{i}] t1={:.17e} t2={:.17e}",
            p.param_on_first(),
            p.param_on_second()
        );
    }
}
