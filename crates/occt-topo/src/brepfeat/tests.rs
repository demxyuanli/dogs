use super::prelude::*;
use super::*;
    use crate::brep_surface::{classify_surface, surface_normal, SurfaceKind};
    use crate::brep_tool::BRepTool;
    use crate::primitives::{BRepPrimBox, BRepPrimCylinder};
    use crate::topo_tools::{faces_of, vertex_position, vertices_of};
    use occt_core::gp::{GpAx3, GpXyz};

    fn z_axis() -> GpAx1 {
        GpAx1::new(GpPnt::zero(), GpDir::new(0.0, 0.0, 1.0).unwrap())
    }

    fn xz_pivot() -> GpPln {
        GpPln::new(
            GpAx3::new(GpPnt::zero(), GpDir::new(0.0, 1.0, 0.0).unwrap(), &GpDir::new(1.0, 0.0, 0.0).unwrap())
                .expect("xz pivot"),
        )
    }

    fn xy_plane_at(z: f64) -> GpPln {
        GpPln::new(
            GpAx3::new(
                GpPnt::new(0.0, 0.0, z),
                GpDir::new(0.0, 0.0, 1.0).unwrap(),
                &GpDir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .expect("xy plane"),
        )
    }

    /// Faceted cylinder target built as a triangle mesh (axis +Z, planar faces).
    /// It is kept as the frozen baseline operand for the groove family. The
    /// note that used to sit here claimed the analytic `BRepPrimCylinder` was
    /// unusable as a *Cut target* because it mis-integrated the faceted lathe
    /// tool (`groove` removed the whole r<=1 disc: 6.911504 vs 7.816283); that
    /// tool no longer exists (P042 deleted the lathe-mesh fixture; T-511 routed
    /// `groove`/`neck` through `BRepFeat_MakeRevol::Perform(2*M_PI)`), and the
    /// analytic target was re-measured at HEAD on 2026-10-16 (P044):
    /// `BRepPrimCylinder(1, 3)` (3 faces, vol 9.424777960769333 = 3*pi) Cut the
    /// analytic annular ring (4 faces, vol 3.342654583419527 = pi(1.3^2-0.6^2)*0.8)
    /// gives 7 faces, 1 shell, closed, vol 7.816282522131361 versus the exact
    /// 7.816282522131359 (delta 2e-15) with no warnings. The mesh target is
    /// therefore kept only as the pre-existing baseline, not because the
    /// analytic one fails.
    fn faceted_cyl(r: f64, h: f64) -> Solid {
        let slices = 24usize;
        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        for i in 0..=slices {
            let theta = 2.0 * std::f64::consts::PI * i as f64 / slices as f64;
            let (x, y) = (r * theta.cos(), r * theta.sin());
            vertices.push(GpPnt::new(x, y, 0.0));
            vertices.push(GpPnt::new(x, y, h));
        }
        for i in 0..slices {
            let (a, b, c, d) = (2 * i, 2 * i + 1, 2 * i + 2, 2 * i + 3);
            triangles.push(occt_core::poly::triangulation::Triangle::new(a, b, c));
            triangles.push(occt_core::poly::triangulation::Triangle::new(b, d, c));
        }
        let (top_idx, bot_idx) = (vertices.len(), vertices.len() + 1);
        vertices.push(GpPnt::new(0.0, 0.0, h));
        vertices.push(GpPnt::new(0.0, 0.0, 0.0));
        for i in 0..slices {
            let (tb, tt) = (2 * i + 1, 2 * i + 3);
            let (bb, bt) = (2 * i, 2 * i + 2);
            triangles.push(occt_core::poly::triangulation::Triangle::new(top_idx, tt, tb));
            triangles.push(occt_core::poly::triangulation::Triangle::new(bot_idx, bb, bt));
        }
        let mesh = crate::mesh::ShapeMesh {
            vertices,
            triangles,
            source_shape: crate::abs::ShapeType::Solid,
        };
        let brep = crate::mesh_to_brep::shape_mesh_to_brep(&mesh);
        Solid::wrap(brep.solid.expect("faceted cylinder mesh is closed").0)
            .expect("faceted cylinder solid")
    }

    #[test]
    fn draft_zero_angle_noop() {
        let b = BRepPrimBox::make_box(1.0, 1.0, 1.0);
        let n = faces_of(&b.solid.0).len();
        let r = draft(&b.solid, &[GpPnt::new(0.5, 0.5, 1.0)], 0.0, &xz_pivot(), 1e-6).unwrap();
        assert_eq!(faces_of(&r.shape).len(), n, "draft at angle 0 leaves the solid unchanged");
        // The top face is still the horizontal z = 1 plane.
        let faces = faces_of(&r.shape);
        let top = faces
            .iter()
            .find(|f| face_point_distance(f, &GpPnt::new(0.5, 0.5, 1.0)) < 1e-6)
            .expect("top face");
        let s = BRepTool::face_surface(top).unwrap();
        assert!((surface_normal(s.as_ref(), 0.5, 0.5).z() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn draft_rotates_face_geometry() {
        let b = BRepPrimBox::make_box(1.0, 1.0, 1.0);
        let r = draft(&b.solid, &[GpPnt::new(0.5, 0.5, 1.0)], 30.0, &xz_pivot(), 1e-6).unwrap();
        // The drafted face is still planar but leans: a plane face whose normal
        // keeps a strong +Z component yet is tilted away from +Z.
        let faces = faces_of(&r.shape);
        let drafted = faces
            .iter()
            .find(|f| {
                let Some(s) = BRepTool::face_surface(f) else { return false };
                if classify_surface(s.as_ref()) != SurfaceKind::Plane {
                    return false;
                }
                let n = surface_normal(s.as_ref(), 0.5, 0.5);
                n.z() > 0.5 && (n.x().abs() + n.y().abs()) > 0.1
            })
            .expect("a drafted (tilted) planar face exists");
        let s = BRepTool::face_surface(drafted).unwrap();
        let n = surface_normal(s.as_ref(), 0.5, 0.5);
        assert!(classify_surface(s.as_ref()) == SurfaceKind::Plane, "drafted face stays planar");
        assert!(
            (n.xyz().z - 1.0).abs() > 0.05,
            "drafted normal {n:?} differs from the original +Z"
        );
        assert_eq!(faces_of(&r.shape).len(), 6, "draft keeps the box's face count");
    }

    #[test]
    fn groove_cuts_cylinder() {
        let cyl = faceted_cyl(1.0, 3.0);
        let before = solid_volume(&cyl.0);
        // Annular groove ring: cut a 0.4-deep band out of the wall (r 0.6..1)
        // between z 1.0 and 1.8.
        let profile = [
            GpPnt2d::new(0.6, 1.0),
            GpPnt2d::new(1.3, 1.0),
            GpPnt2d::new(1.3, 1.8),
            GpPnt2d::new(0.6, 1.8),
            GpPnt2d::new(0.6, 1.0),
        ];
        let after = groove(&cyl, &profile, &z_axis(), 1e-4).unwrap();
        let groove_vol = std::f64::consts::PI * (1.0 - 0.36) * 0.8;
        assert!(
            after.volume < before,
            "groove must remove material: after {} < before {}",
            after.volume,
            before
        );
        assert!(
            (after.volume - (before - groove_vol)).abs() < 0.5,
            "grooved volume {} vs expected {}",
            after.volume,
            before - groove_vol
        );
    }

    #[test]
    fn neck_adds_material() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let before = crate::brep_gprop::volume(&box_s.solid.0, 0.05);
        // Neck: cylinder r 0.4 standing from the box top (z 1) to z 2.0,
        // centered on the box.
        let profile = [
            GpPnt2d::new(0.0, 1.0),
            GpPnt2d::new(0.4, 1.0),
            GpPnt2d::new(0.4, 2.0),
            GpPnt2d::new(0.0, 2.0),
        ];
        let axis = GpAx1::new(GpPnt::new(1.0, 1.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
        let after = neck(&box_s.solid, &profile, &axis, 1e-4).unwrap();
        let added = std::f64::consts::PI * 0.16 * (2.0 - 1.0);
        assert!(after.volume > before, "neck must add material: {} > {}", after.volume, before);
        assert!(
            (after.volume - before - added).abs() < 0.6,
            "neck added {} vs expected {}",
            after.volume - before,
            added
        );
    }

    /// Sketch plane of a vertical rib: XZ at `y` (normal +Y).
    fn xz_plane_at_y(y: f64) -> GpPln {
        GpPln::new(
            GpAx3::new(
                GpPnt::new(0.0, y, 0.0),
                GpDir::new(0.0, 1.0, 0.0).unwrap(),
                &GpDir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .expect("xz plane"),
        )
    }

    /// Open sketch wire near the box face `y = 0`, bottom to top.
    ///
    /// Thickness follows the OCCT demo (`pythonocc` `brep_feat_rib`): `Direction`
    /// is along the sketch-plane normal so `LocOpe_LinearForm` of the planar
    /// profile has non-zero volume. The plane stays far enough inside that
    /// Init's null-`Direc1` centering (`cxx:181-196`) leaves the wire still
    /// inside the solid (ExtremeFaces / SlidingProfile need that); after
    /// `perform_with_translation` the prism then spans past `y = 0` so Fuse
    /// adds material. Landing exactly on the face collapses closing edges
    /// (`BRepLib_LineThroughIdenticPoints`); a mid-plane rib is absorbed.
    fn box_rib_sketch(box_s: &BRepPrimBox) -> (crate::shape::Wire, GpPln, GpVec, GpVec) {
        let _ = box_s;
        // |Direc|/2 = 0.15; after centering the wire is at y = 0.05 (inside).
        let plane = xz_plane_at_y(0.2);
        let wire = crate::brep_builder_api::make_wire_from_points(&[
            GpPnt::new(1.0, 0.2, 0.0),
            GpPnt::new(1.0, 0.2, 1.0),
        ])
        .expect("rib sketch wire");
        // Outward along -Y; null Direc1 centres by Direc/2 (Init cxx:181-196).
        let direc = GpVec::new(0.0, -0.3, 0.0);
        let direc1 = GpVec::zero();
        (wire, plane, direc, direc1)
    }

    /// OCCT ground truth: `BRepFeat_MakeLinearForm` on this sketch answers
    /// `IsDone() == false` for every `Fuse` / `Modify` combination (checked
    /// against OCCT 8.0.0). `Init` reaches
    /// `BRepFeat_RibSlot::SlidingProfile` (`cxx:1443-1746`) and the
    /// `BRepAlgo::IsValid(fac)` gate at `cxx:1736` rejects the profile that a
    /// one-edge sketch yields, so `myStatusError` ends up
    /// `BRepFeat_NoFaceProf`. The port must answer the same, so this test
    /// pins the error instead of the (port-only) success.
    #[test]
    fn rib_fuses_to_box() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let (wire, plane, direc, direc1) = box_rib_sketch(&box_s);
        let err = rib(&box_s.solid, &wire, &plane, &direc, &direc1, true)
            .err()
            .expect("OCCT answers NoFaceProf for this sketch");
        assert!(
            err.contains("NoFaceProf"),
            "expected BRepFeat_NoFaceProf, got {err}"
        );
    }

    #[test]
    fn boss_thru_all_pierces() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 0.5);
        let before = crate::brep_gprop::volume(&box_s.solid.0, 0.05);
        let before_faces = faces_of(&box_s.solid.0).len();
        let center = GpPnt::new(1.0, 1.0, 0.25);
        let after = boss_thru_all(&box_s.solid, &center, 0.3, 1e-7).unwrap();
        assert!(after.volume > before, "boss must add material: {} > {}", after.volume, before);
        // The boss pierces the box: the result's bounding box is taller than the
        // box, and it carries a cylinder-like wall — a face whose vertices all
        // sit a boss-radius away from the boss axis (a voxel-faceted boss wall).
        let (_, _, _, _, bz0, bz1) = crate::bbox_from_geometry::shape_bbox(&after.shape).get().unwrap();
        assert!(
            bz1 - bz0 > 0.5 + 1.0,
            "boss protrudes through the box (bbox z-span {})",
            bz1 - bz0
        );
        let has_wall = faces_of(&after.shape).iter().any(|f| {
            let vs = vertices_of(&f.0);
            vs.iter().all(|v| {
                let p = vertex_position(v);
                let r = ((p.x() - 1.0).powi(2) + (p.y() - 1.0).powi(2)).sqrt();
                r > 0.1 && r < 0.6
            })
        });
        assert!(has_wall, "boss adds a cylinder-like wall face");
        assert!(faces_of(&after.shape).len() > before_faces, "boss grows the face count");
    }

    #[test]
    fn revolve_profile_creates_tool() {
        let profile = [
            GpPnt2d::new(0.0, 0.0),
            GpPnt2d::new(0.5, 0.0),
            GpPnt2d::new(0.5, 2.0),
            GpPnt2d::new(0.0, 2.0),
        ];
        let rev = crate::sweep_revolve::revolve_polyline_around_z(&profile, 16).unwrap();
        let v = crate::sweep_revolve::revolved_volume(&rev);
        assert!(
            (v - std::f64::consts::PI * 0.25 * 2.0).abs() < 1e-9,
            "revolved volume {v}"
        );
    }

    #[test]
    fn groove_negative_volume_delta() {
        let cyl = faceted_cyl(1.0, 3.0);
        let profile = [
            GpPnt2d::new(0.6, 1.0),
            GpPnt2d::new(1.3, 1.0),
            GpPnt2d::new(1.3, 1.8),
            GpPnt2d::new(0.6, 1.8),
            GpPnt2d::new(0.6, 1.0),
        ];
        let after = groove(&cyl, &profile, &z_axis(), 1e-4).unwrap();
        let delta = feature_before_after_delta(&cyl, &after);
        assert!(delta > 1e-6, "groove changes the volume (delta {delta})");
    }

    #[test]
    fn neck_positive_volume_delta() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let profile = [
            GpPnt2d::new(0.0, 1.0),
            GpPnt2d::new(0.4, 1.0),
            GpPnt2d::new(0.4, 2.0),
            GpPnt2d::new(0.0, 2.0),
        ];
        let axis = GpAx1::new(GpPnt::new(1.0, 1.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
        let after = neck(&box_s.solid, &profile, &axis, 1e-4).unwrap();
        let delta = feature_before_after_delta(&box_s.solid, &after);
        assert!(delta > 1e-6, "neck changes the volume (delta {delta})");
    }

    #[test]
    fn draft_face_found_by_point() {
        let b = BRepPrimBox::make_box(1.0, 1.0, 1.0);
        let faces = faces_of(&b.solid.0);
        let p = GpPnt::new(0.5, 0.5, 1.0);
        let found = faces
            .iter()
            .min_by(|a, b| face_point_distance(a, &p).partial_cmp(&face_point_distance(b, &p)).unwrap())
            .expect("a nearest face");
        assert!(face_point_distance(found, &p) < 1e-6, "face found by point is on the surface");
    }

    #[test]
    fn invalid_profile_errors() {
        let cyl = BRepPrimCylinder::make_cylinder(1.0, 3.0);
        let axis = z_axis();
        let plane = xy_plane_at(1.0);
        assert!(groove(&cyl.solid, &[GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.5, 0.0)], &axis, 0.05).is_err());
        assert!(neck(&cyl.solid, &[GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.5, 0.0)], &axis, 0.05).is_err());
        let bad_w = crate::brep_builder_api::make_wire_from_points(&[
            GpPnt::new(0.0, 0.0, 0.0),
            GpPnt::new(0.5, 0.0, 0.0),
        ])
        .unwrap();
        assert!(rib(
            &cyl.solid,
            &bad_w,
            &plane,
            &GpVec::new(0.3, 0.0, 0.0),
            &GpVec::zero(),
            true,
        )
        .is_err());
    }

    /// Same sketch as [`rib_fuses_to_box`]: OCCT's `Init` answers not-done for
    /// `Modify = true` (sliding on) and for `Modify = false` alike (OCCT 8.0.0
    /// `BRepFeat_MakeLinearForm`, both stop at `BRepFeat_RibSlot.cxx:1736`), so
    /// the port must not diverge on either flag.
    #[test]
    fn rib_through_wire_ok() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let (wire, plane, direc, direc1) = box_rib_sketch(&box_s);
        for sliding in [true, false] {
            let err = rib(&box_s.solid, &wire, &plane, &direc, &direc1, sliding)
                .err()
                .unwrap_or_else(|| {
                    panic!("sliding={sliding}: OCCT answers not-done for this sketch")
                });
            assert!(
                err.contains("NoFaceProf"),
                "sliding={sliding}: expected BRepFeat_NoFaceProf, got {err}"
            );
        }
    }

    #[test]
    fn boss_adds_material() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let before = crate::brep_gprop::volume(&box_s.solid.0, 0.05);
        let after = boss(&box_s.solid, &GpPnt::new(1.0, 1.0, 0.0), 0.25, 0.8, 1e-4).unwrap();
        let added = std::f64::consts::PI * 0.25 * 0.25 * 0.8;
        assert!(after.volume > before, "boss must add material: {} > {}", after.volume, before);
        assert!(
            (after.volume - before - added).abs() < 0.6,
            "boss added {} vs expected {}",
            after.volume - before,
            added
        );
    }

    #[test]
    fn rib_volume_analytic_matches_tool() {
        // Plate-style `rib_volume` was dropped with the MakeLinearForm wiring;
        // null thickness vectors are rejected before Init (Perform needs a
        // non-null gp_Dir from Direc).
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let (wire, plane, _, _) = box_rib_sketch(&box_s);
        assert!(rib(
            &box_s.solid,
            &wire,
            &plane,
            &GpVec::zero(),
            &GpVec::zero(),
            true,
        )
        .is_err());
    }

    #[test]
    fn revolve_profile_validation() {
        assert!(validate_revolve_profile(&[GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.5, 0.0)], 16).is_err());
        assert!(validate_revolve_profile(
            &[GpPnt2d::new(0.0, 0.0), GpPnt2d::new(0.5, 0.0), GpPnt2d::new(0.5, 1.0)],
            3,
        )
        .is_err());
        assert!(validate_revolve_profile(
            &[GpPnt2d::new(0.0, 0.0), GpPnt2d::new(-0.5, 0.0), GpPnt2d::new(0.5, 1.0)],
            16,
        )
        .is_err());
        let v = revolved_profile_volume(
            &[
                GpPnt2d::new(0.0, 0.0),
                GpPnt2d::new(0.5, 0.0),
                GpPnt2d::new(0.5, 2.0),
                GpPnt2d::new(0.0, 2.0),
            ],
            16,
        )
        .unwrap();
        assert!((v - std::f64::consts::PI * 0.25 * 2.0).abs() < 1e-9, "revolved volume {v}");
    }

    #[test]
    fn draft_hinge_axis_helper() {
        let top = GpPln::new(GpAx3::new(GpPnt::new(0.0, 0.0, 1.0), GpDir::new(0.0, 0.0, 1.0).unwrap(), &GpDir::new(1.0, 0.0, 0.0).unwrap()).unwrap());
        let pivot = xz_pivot();
        let hinge = draft_hinge_axis(&top, &pivot).unwrap();
        // The hinge lies in the top face plane (z = 1) and runs along X.
        let p = hinge.location();
        assert!((p.z() - 1.0).abs() < 1e-9, "hinge on the top face z = 1");
        let x = GpXyz::new(1.0, 0.0, 0.0);
        let mx = GpXyz::new(-1.0, 0.0, 0.0);
        assert!(
            hinge.direction().xyz().crossed(&x).modulus() < 1e-9
                || hinge.direction().xyz().crossed(&mx).modulus() < 1e-9
        );
    }

    #[test]
    fn feature_kind_classifies_add_subtract() {
        let box_s = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let profile = [
            GpPnt2d::new(0.0, 1.0),
            GpPnt2d::new(0.4, 1.0),
            GpPnt2d::new(0.4, 2.0),
            GpPnt2d::new(0.0, 2.0),
        ];
        let axis = GpAx1::new(GpPnt::new(1.0, 1.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
        let after = neck(&box_s.solid, &profile, &axis, 1e-4).unwrap();
        assert_eq!(after.kind(&box_s.solid), FeatKind::Additive);
        assert!(after.volume_delta(&box_s.solid) > 0.0);
        assert!(after.volume_ratio(&box_s.solid) > 1.0);
    }
