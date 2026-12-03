use super::*;

impl WriteCtx {
/// `MakeStepFace.cxx:329-460` — emit PCURVE and rewrite SURFACE_CURVE slots.
    pub(super) fn attach_pcurves(&mut self, forward_face: &Face, surface_id: usize) {
        let trace = std::env::var_os("DOGS_WRITE").is_some();
        let mut t_curve = 0.0f64;
        let mut t_prep = 0.0f64;
        let mut t_deg = 0.0f64;
        let mut t_emit2d = 0.0f64;
        let mut n_edges = 0usize;
        for sh in explorer_shapes(&forward_face.0, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(sh) else {
                continue;
            };
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
            let key = Arc::as_ptr(&edge.0.tshape) as usize;
            let Some(&sc_id) = self.surf_curve_ids.get(&key) else {
                continue;
            };
            let t0 = std::time::Instant::now();
            let got = curve_on_surface_oriented(&edge, forward_face, false);
            t_curve += t0.elapsed().as_secs_f64();
            let Some((c2d, cf, cl)) = got else {
                continue;
            };
            let Some(surf) = GeometryRegistry::global().face_surface(&forward_face.0) else {
                continue;
            };
            // `MakeStepFace.cxx:370-408`: trim/convert then `RadianToDegree`.
            // WriteCtx emits mm + radian (`SI_UNIT`); LengthFactor=1, FactorRD=1.
            let factors = StepDataFactors::default();
            let t1 = std::time::Instant::now();
            let c2d = prepare_pcurve_for_step(c2d, surf.as_ref(), cf, cl);
            t_prep += t1.elapsed().as_secs_f64();
            let t2 = std::time::Instant::now();
            let c2d = radian_to_degree(c2d.as_ref(), surf.as_ref(), &factors);
            t_deg += t2.elapsed().as_secs_f64();
            let t3 = std::time::Instant::now();
            let Some(c2d_id) = self.emit_curve2d(c2d.as_ref()) else {
                t_emit2d += t3.elapsed().as_secs_f64();
                continue;
            };
            t_emit2d += t3.elapsed().as_secs_f64();
            n_edges += 1;
            let pc_id = self.emit_pcurve(surface_id, c2d_id);
            let Some(state) = self.surf_curve_state.get_mut(&sc_id) else {
                continue;
            };
            let n = state.assoc.len();
            if n == 0 {
                state.assoc.push(pc_id);
                if state.is_seam {
                    // `cxx:451-454`: seed both slots with the first pcurve.
                    state.assoc.push(pc_id);
                }
            } else if n == 1 {
                state.assoc.push(pc_id);
            } else if state.is_seam {
                // Second distinct pcurve on the seam (`cxx:455-458`).
                state.assoc[1] = pc_id;
            }
            let curve3d = state.curve3d;
            let is_seam = state.is_seam;
            let assoc = state.assoc.clone();
            self.rewrite_surf_curve(sc_id, curve3d, is_seam, &assoc);
        }
        if trace {
            let total = t_curve + t_prep + t_deg + t_emit2d;
            if total > 0.1 {
                eprintln!(
                    "DOGS_WRITE pcurves edges={} curve={:.3}s prep={:.3}s deg={:.3}s emit2d={:.3}s total={:.3}s",
                    n_edges, t_curve, t_prep, t_deg, t_emit2d, total
                );
            }
        }
    }
}
