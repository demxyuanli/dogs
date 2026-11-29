//! `TopoDSToStep_MakeStepFace` (`TopoDSToStep_MakeStepFace.cxx`).

use std::f64::consts::PI;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

// Diagnostic only (DOGS_WRITE): aggregate MakeStepFace stage totals.
static FACE_N: AtomicU64 = AtomicU64::new(0);
static FACE_SURF: AtomicU64 = AtomicU64::new(0);
static FACE_WIRES: AtomicU64 = AtomicU64::new(0);
static FACE_PC: AtomicU64 = AtomicU64::new(0);
static FACE_TOTAL: AtomicU64 = AtomicU64::new(0);

use occt_core::gp::{GpAx2, GpCirc, GpPnt};
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{APPROXIMATION, PCONFUSION};
use occt_geom::{
    Curve, GeomCircle, GeomOffsetSurface, GeomSurfaceOfRevolution, Surface,
};
use occt_topo::abs::{Orientation, ShapeType};
use occt_topo::boptools_2d::curve_on_surface_oriented;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape, Wire};
use occt_topo::shhealing::ShapeAlgoAlgoContainer;
use occt_topo::topo_tools::{explorer_shapes, wires_of_face};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::step::geom_to_step::{
    make_pcurve, prepare_pcurve_for_step, radian_to_degree, MakeCurve2d, MakeSurface,
};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeFaceError;
use super::make_step_wire::MakeStepWire;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeStepFace`.
pub struct MakeStepFace {
    root: TopoDsToStepRoot,
    error: MakeFaceError,
    result: Option<Arc<StepGeomItem>>,
}

impl Default for MakeStepFace {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeStepFace {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: MakeFaceError::FaceOther,
            result: None,
        }
    }

    /// `Init` (`cxx:99-`).
    pub fn init(
        &mut self,
        a_face: &Face,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        let trace = std::env::var_os("DOGS_WRITE").is_some();
        let t_all = std::time::Instant::now();
        // Face given with relative orientation; work on FORWARD (`cxx:109-111`).
        let mut sh = a_face.0.clone();
        sh = sh.oriented(Orientation::Forward);
        let Some(forward_face) = Face::wrap(sh) else {
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };
        a_tool.set_current_face(forward_face.clone());

        // Non-manifold linking (`cxx:116-131`).
        if write_nonmanifold != 0 {
            if let Some(an_af) = find_typed_face(fp, &a_face.0) {
                let mut linking = StepGeomItem::new("ADVANCED_FACE");
                for r in &an_af.refs {
                    linking.push_ref(r.clone());
                }
                // Flip same_sense.
                let sense = an_af.reals.first().copied().unwrap_or(1.0);
                linking.reals.push(if sense > 0.5 { 0.0 } else { 1.0 });
                self.error = MakeFaceError::FaceDone;
                self.result = Some(Arc::new(linking));
                self.root.done = true;
                return;
            }
        }

        if a_tool.is_bound(&a_face.0) {
            self.error = MakeFaceError::FaceDone;
            self.root.done = true;
            self.result = a_tool.find(&a_face.0);
            return;
        }

        if matches!(
            a_face.0.orientation(),
            Orientation::Internal | Orientation::External
        ) {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face from Non Manifold Topology");
            }
            self.error = MakeFaceError::NonManifoldFace;
            self.root.done = false;
            return;
        }

        let wires = wires_of_face(&forward_face);
        if trace {
            eprintln!("DOGS_WRITE face begin wires={}", wires.len());
        }
        if wires.is_empty() {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without wire not mapped");
            }
            self.error = MakeFaceError::InfiniteFace;
            self.root.done = false;
            return;
        }

        // `MakeStepFace.cxx:167`: `BRep_Tool::Surface(ForwardFace)` — the
        // single-argument overload (`BRep_Tool.cxx:123-140`) transforms a copy
        // by `F.Location() * TF->Location()`, so a located face is written at
        // its placed coordinates.
        let Some(surf) = BRepTool::face_surface_world(&forward_face) else {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without geometry not mapped");
            }
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };
        // `MakeStepFace.cxx:176-184`: peel RectangularTrimmedSurface to basis —
        // a STEP face must not carry RECTANGULAR_TRIMMED_SURFACE.
        let surf = match surf.rectangular_trimmed_basis() {
            Some(b) => b,
            None => surf,
        };
        // `MakeStepFace.cxx:194-267`: degenerate torus (major < minor) is written
        // as a SurfaceOfRevolution so readers do not see a self-intersecting
        // TOROIDAL_SURFACE (TestRally r1001_ec / screw.step).
        let surf = degenerate_torus_to_revolution(&forward_face, surf);
        a_tool.set_surface_reversed(false);

        // GeomToStep_MakeSurface (`MakeStepFace.cxx` surface Init).
        let t_surf = std::time::Instant::now();
        let Some(surface_item) = emit_surface(surf.as_ref(), factors) else {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without Step surface not mapped");
            }
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };
        let d_surf = t_surf.elapsed().as_secs_f64();

        let mut bounds: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut mk_wire = MakeStepWire::new();
        // TopoDSToStep_MakeStepFace.cxx:297-327 — always FaceBound (not OuterBound).
        // Wires were explored on the FORWARD face above, so `w.Orientation()` is
        // the stored relative orientation. cxx:319-325:
        //   face FORWARD  -> (wire == FORWARD)
        //   face REVERSED -> (wire == REVERSED)
        // i.e. `wire_fwd == face_forward`. A further negation on the REVERSED
        // arm inverted FACE_BOUND vs OCCT / WriteCtx (Shape-1: 42/21 vs 32/31).
        let face_forward = a_face.0.orientation().is_forward();
        let t_wires = std::time::Instant::now();
        for w in wires.iter() {
            mk_wire.init(w, a_tool, fp, factors, write_nonmanifold);
            if !mk_wire.is_done() {
                continue;
            }
            let Some(loop_item) = mk_wire.value() else {
                continue;
            };
            let bound_forward = w.0.orientation().is_forward() == face_forward;
            let mut fb = StepGeomItem::new("FACE_BOUND");
            fb.push_ref(loop_item);
            fb.reals.push(if bound_forward { 1.0 } else { 0.0 });
            bounds.push(Arc::new(fb));
        }

        let d_wires = t_wires.elapsed().as_secs_f64();
        if bounds.is_empty() {
            self.error = MakeFaceError::NoWireMapped;
            self.root.done = false;
            return;
        }

        // `MakeStepFace.cxx:329-460`: attach PCURVEs to SURFACE_CURVE / SEAM_CURVE.
        let mut d_pc = 0.0f64;
        if !a_tool.faceted() && a_tool.pcurve_mode() != 0 {
            let t_pc = std::time::Instant::now();
            attach_pcurves(
                &forward_face,
                &surface_item,
                a_tool,
                factors,
            );
            d_pc = t_pc.elapsed().as_secs_f64();
        }

        let same_sense = a_face.0.orientation() == Orientation::Forward;
        let mut af = StepGeomItem::new("ADVANCED_FACE");
        for b in bounds {
            af.push_ref(b);
        }
        af.push_ref(surface_item);
        af.reals.push(if same_sense { 1.0 } else { 0.0 });

        let item = Arc::new(af);
        a_tool.bind(&a_face.0, item.clone());
        self.error = MakeFaceError::FaceDone;
        self.root.done = true;
        self.result = Some(item);
        if trace {
            let total = t_all.elapsed().as_secs_f64();
            FACE_N.fetch_add(1, Ordering::Relaxed);
            FACE_SURF.fetch_add((d_surf * 1e9) as u64, Ordering::Relaxed);
            FACE_WIRES.fetch_add((d_wires * 1e9) as u64, Ordering::Relaxed);
            FACE_PC.fetch_add((d_pc * 1e9) as u64, Ordering::Relaxed);
            FACE_TOTAL.fetch_add((total * 1e9) as u64, Ordering::Relaxed);
            let n = FACE_N.load(Ordering::Relaxed);
            let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
            if n % 200 == 0 {
                eprintln!(
                    "DOGS_WRITE MakeStepFace progress faces={} surf={:.2}s wires={:.2}s pcurves={:.2}s total={:.2}s",
                    n,
                    secs(&FACE_SURF),
                    secs(&FACE_WIRES),
                    secs(&FACE_PC),
                    secs(&FACE_TOTAL)
                );
            }
            if total > 1.0 {
                eprintln!(
                    "DOGS_WRITE MakeStepFace slow {:.3}s surf={:.3}s wires={:.3}s pc={:.3}s",
                    total, d_surf, d_wires, d_pc
                );
            }
        }
        let _ = (ShapeType::Face, TopoShape::new, Wire::new, factors);
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn error(&self) -> MakeFaceError {
        self.error
    }
}

fn emit_surface(
    surf: &dyn occt_geom::Surface,
    factors: &StepDataFactors,
) -> Option<Arc<StepGeomItem>> {
    MakeSurface::from_surface(surf, factors).value()
}

/// `TopoDSToStep_MakeStepFace.cxx:194-267`: when a torus (or offset-of-torus)
/// has `MajorRadius < MinorRadius`, replace it with a SurfaceOfRevolution of
/// the tube circle (trimmed to the face V-bounds when not a full turn).
pub(crate) fn degenerate_torus_to_revolution(
    face: &Face,
    surf: Arc<dyn Surface>,
) -> Arc<dyn Surface> {
    let (is_offset, basis, offset_dist) =
        if let (Some(b), Some(d)) = (surf.offset_basis_surface(), surf.offset_distance()) {
            (true, b, d)
        } else {
            (false, surf.clone(), 0.0)
        };
    let Some(tor) = basis.gp_torus() else {
        return surf;
    };
    let r_maj = tor.major_radius();
    let r_min = tor.minor_radius();
    if !(r_maj < r_min) {
        return surf;
    }

    let ax3 = *tor.position();
    let pos = ax3.location();
    let dir = ax3.direction();
    let x = *ax3.x_direction();
    let loc = GpPnt::from_xyz(&pos.xyz().added(&x.xyz().multiplied(r_maj)));
    let Ok(z_dir) = x.crossed(&dir) else {
        return surf;
    };
    let Ok(ax2) = GpAx2::new(loc, z_dir, x) else {
        return surf;
    };
    let circ = GpCirc::new(ax2, r_min);
    let mut basis_curve: Arc<dyn Curve> = Arc::new(GeomCircle::new(circ));

    let algo = ShapeAlgoAlgoContainer::new();
    let (_uf, _ul, vf, vl) = algo.get_face_uv_bounds(face);
    // Incomplete V span: convert the circle to a BSpline over [VF, VL]
    // (`cxx:230-242`) to avoid a self-intersecting revolution.
    if vl - vf - 2.0 * PI < -PCONFUSION {
        if let Some(mut bs) = algo.convert_curve_to_bspline(
            basis_curve.as_ref(),
            vf,
            vl,
            APPROXIMATION,
            GeomAbsShape::C1,
            100,
            9,
        ) {
            // `GeomConvert_ApproxCurve` on a trimmed circle keeps the trim
            // parameter domain in OCCT; the port approx may remap to [0,1].
            // Pcurves still live in torus V, so restore [VF, VL].
            let (a0, a1) = (bs.first_parameter(), bs.last_parameter());
            if (a0 - vf).abs() > PCONFUSION || (a1 - vl).abs() > PCONFUSION {
                let span = a1 - a0;
                if span.abs() > PCONFUSION {
                    let (old, _) = bs.distinct_knots_and_mults();
                    let mapped: Vec<f64> = old
                        .iter()
                        .map(|&k| vf + (k - a0) / span * (vl - vf))
                        .collect();
                    let _ = bs.set_knots(&mapped);
                }
            }
            basis_curve = Arc::new(bs);
        }
    }

    let mut axis = ax3.axis().clone();
    if !ax3.is_direct() {
        axis.reverse();
    }
    let rev: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(basis_curve, axis));
    if is_offset {
        Arc::new(GeomOffsetSurface::new(rev, offset_dist))
    } else {
        rev
    }
}

/// `MakeStepFace.cxx:329-460` — fill `associated_geometry` on surface/seam curves.
fn attach_pcurves(
    forward_face: &Face,
    surface_item: &Arc<StepGeomItem>,
    a_tool: &mut Tool,
    factors: &StepDataFactors,
) {
    for sh in explorer_shapes(&forward_face.0, ShapeType::Edge) {
        let Some(edge) = Edge::wrap(sh) else {
            continue;
        };
        if BRepTool::is_degenerated(&edge) {
            continue;
        }
        let Some((c2d, cf, cl)) = curve_on_surface_oriented(&edge, forward_face, false) else {
            continue;
        };
        if !a_tool.is_bound(&edge.0) {
            continue;
        }
        let Some(ec_arc) = a_tool.find(&edge.0) else {
            continue;
        };
        if ec_arc.type_name != "EDGE_CURVE" || ec_arc.refs.len() < 3 {
            continue;
        }
        let sc_arc = &ec_arc.refs[2];
        if sc_arc.type_name != "SURFACE_CURVE" && sc_arc.type_name != "SEAM_CURVE" {
            continue;
        }
        // `MakeStepFace.cxx:370-408`: trim/convert then `RadianToDegree`.
        // `MakeStepFace.cxx:167` obtained the emitted surface with the
        // location applied, so the pcurve is prepared against that surface.
        let Some(surf) = BRepTool::face_surface_world(forward_face) else {
            continue;
        };
        let c2d = prepare_pcurve_for_step(c2d, surf.as_ref(), cf, cl);
        let c2d = radian_to_degree(c2d.as_ref(), surf.as_ref(), factors);
        let mk = MakeCurve2d::from_curve2d(c2d.as_ref(), factors);
        let Some(c2d_item) = mk.value() else {
            continue;
        };
        let pc = make_pcurve(surface_item.clone(), c2d_item);
        // Mutate the same SURFACE_CURVE Arc EdgeCurve already references.
        let n = sc_arc.assoc_len();
        if n == 0 {
            sc_arc.push_assoc(pc.clone());
            if sc_arc.type_name == "SEAM_CURVE" {
                // `cxx:451-454`: seed both slots with the first pcurve.
                sc_arc.push_assoc(pc);
            }
        } else if n == 1 {
            sc_arc.push_assoc(pc);
        } else if sc_arc.type_name == "SEAM_CURVE" {
            // Second distinct pcurve on the seam (`cxx:455-458`).
            sc_arc.set_assoc(1, pc);
        }
    }
}

fn find_typed_face(fp: &FinderProcess, shape: &TopoShape) -> Option<StepGeomItem> {
    let binder = result_from_shape(fp, shape)?;
    let mut cur = Some(binder);
    while let Some(b) = cur {
        if let Some(simple) = b
            .as_any()
            .downcast_ref::<crate::transfer::binder::SimpleBinderOfTransient>()
        {
            if let Some(res) = simple.result() {
                if let Some(item) = res.downcast_ref::<StepGeomItem>() {
                    if item.type_name == "ADVANCED_FACE" {
                        return Some(item.clone());
                    }
                }
            }
        }
        cur = b.next_result();
    }
    None
}
