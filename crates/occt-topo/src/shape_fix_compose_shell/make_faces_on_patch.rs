//! ShapeFix_ComposeShell::MakeFacesOnPatch (ShapeFix_ComposeShell.cxx:2978-3271).

use std::sync::Arc;

use occt_core::gp::GpPnt2d;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::abs::{Orientation, ShapeType};
use crate::boptools_2d;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::fclass2d::{FaceState, FClass2d};
use crate::pcurve_full::surface_value_of_uv;
use crate::shape::{Edge, TopoShape, Vertex, Wire};
use crate::shhealing::transfer_params::copy_nm_vertex_face;
use crate::shhealing::ShapeFixFace;
use crate::topo_tools::edges_of_wire;

use super::reshape::ReShape;
use super::shell::ComposeShell;

fn is_fwd_or_rev(o: Orientation) -> bool {
    matches!(o, Orientation::Forward | Orientation::Reversed)
}

impl ComposeShell {
    /// `MakeFacesOnPatch(faces, surf, loops)` (`cxx:2978-3271`).
    pub fn make_faces_on_patch(
        &mut self,
        faces: &mut Vec<TopoShape>,
        surf: &Arc<dyn Surface>,
        loops: &mut Vec<TopoShape>,
    ) {
        let builder = TopoBuilder::new();
        let face_val = match self.face() {
            Some(f) => f.clone(),
            None => return,
        };
        if crate::debug_flags::record_phase() {
            let b = crate::brep_bnd_lib::shape_bnd_box(&face_val);
            eprintln!(
                "PHASE cshell-patch torus={} loops={} faces_in={} bbox={b:?}",
                surf.gp_torus().is_some() as u8,
                loops.len(),
                faces.len()
            );
        }

        // cxx:2984-3010: single loop.
        if loops.len() == 1 {
            if loops[0].shape_type() != ShapeType::Wire {
                return;
            }
            let wire = Wire(loops[0].clone());
            let mut new_face = builder.make_face(surf.clone(), &[wire]); // cxx:2987-2994
            self.apply_face_loc(&mut new_face);
            // cxx:2997-3006.
            if self.invert_edge_status() {
                // `occ::handle<ShapeFix_Face> sff = new ShapeFix_Face(newFace);`
                // (`cxx:2999`): a freshly constructed tool, so its
                // `ShapeFix_Root` context is NULL (`ShapeFix_Root.cxx:26-30`
                // sets no `myContext`; `ShapeFix_Face.cxx:120-128` does not
                // either). Both `Context()->Apply` (`ShapeFix_Face.cxx:1172`)
                // and `Context()->Replace` (`:1639-1641`) inside
                // `FixOrientation` are therefore skipped, and the rebuilt face
                // is taken straight back through `sff->Face()`
                // (`ShapeFix_Face.lxx:95-98`, `myFace`). The local
                // `SharedReShape::new()` below is that null context.
                let mut sff = ShapeFixFace::with_face(&new_face);
                // `cxx:3000`: `myFixFace->FixAddNaturalBoundMode() = 0;`
                sff.modes.fix_add_natural_bound_mode = crate::shhealing::NOT_FIX;
                sff.fix_orientation(); // cxx:3003 (MapWires is a local, unused map)
                if let Some(f) = sff.face {
                    new_face = f;
                }
            }
            faces.push(new_face.0); // cxx:3008
            return;
        }

        // cxx:3014-3016: pseudo-face.
        let mut pf = builder.make_face(surf.clone(), &[]);
        self.apply_face_loc(&mut pf);
        let surf_ref = BRepTool::face_surface(&pf).unwrap_or_else(|| surf.clone());
        let mut roots: Vec<TopoShape> = Vec::new();

        // cxx:3021-3143: find roots.
        for i in 0..loops.len() {
            let shape = loops[i].clone();
            if shape.shape_type() != ShapeType::Wire || !is_fwd_or_rev(shape.orientation()) {
                continue;
            }
            let wr = Wire(shape.clone());
            let ew = edges_of_wire(&wr);
            let mut k = 0usize;
            while k < ew.len() && !is_fwd_or_rev(ew[k].0.orientation()) {
                k += 1;
            }
            if k >= ew.len() {
                continue;
            }
            let (cw, cf, cl) = match boptools_2d::curve_on_surface_range(&ew[k], &pf) {
                Some(v) => v,
                None => continue,
            };
            let unp = cw.d0(0.5 * (cf + cl));
            // `TopoDS_Iterator ew(wr)` (`cxx:3034`): the iterator over wire `i`
            // is shared by every `j` iteration and is advanced by the
            // tangential walk at `cxx:3112-3128`, so its position persists.
            let mut eidx = k;

            let mut j = 0usize;
            while j < loops.len() {
                if i == j {
                    j += 1;
                    continue;
                }
                let shape2 = loops[j].clone();
                if shape2.shape_type() != ShapeType::Wire || !is_fwd_or_rev(shape2.orientation()) {
                    j += 1;
                    continue;
                }
                let w1 = Wire(shape2);
                let w1_edges: Vec<Edge> = edges_of_wire(&w1)
                    .into_iter()
                    .filter(|e| is_fwd_or_rev(e.0.orientation()))
                    .collect();
                if w1_edges.is_empty() {
                    j += 1;
                    continue;
                }
                let awtmp = builder.make_wire(&w1_edges);
                let mut fc = builder.make_face(surf.clone(), &[awtmp]);
                self.apply_face_loc(&mut fc);
                let clas = match FClass2d::new(&fc, PCONFUSION) {
                    Ok(c) => c,
                    Err(_) => {
                        j += 1;
                        continue;
                    }
                };
                // `clas.Perform(unp, false)` (`cxx:3100`).
                // `BRepTopAdaptor_FClass2d::Perform` (`BRepTopAdaptor_FClass2d.cxx:595-637`)
                // combines `SiDans` by `TabOrien`. `RecadreOnPeriodic` is false
                // at every such call in `MakeFacesOnPatch` (`cxx:3100`,
                // `cxx:3110`, `cxx:3223`), so the UV point is classified as-is.
                // The winding-independent `perform_recadre` reports the
                // geometric exterior as Out; a clockwise outer then absorbs an
                // On sample as a hole (`cxx:3228`) instead of leaving it for
                // the lost-wire promotion (`cxx:3252-3269`).
                let mut st_point = clas.perform_tab_orien(unp);
                if st_point == FaceState::On || st_point == FaceState::Unknown {
                    // cxx:3104-3130: walk along wire `i` while the classified
                    // point stays ON/UNKNOWN. The handle starts from the
                    // current `ew` child (`cxx:3106-3107`), and `aCL` travels
                    // with `aCW` (`cxx:3124-3128`).
                    if eidx < ew.len() {
                        if let Some((mut cw_val, _acf, mut cl_val)) =
                            boptools_2d::curve_on_surface_range(&ew[eidx], &pf)
                        {
                            while st_point == FaceState::On || st_point == FaceState::Unknown {
                                st_point = clas.perform_tab_orien(cw_val.d0(cl_val)); // cxx:3110
                                if eidx >= ew.len() {
                                    break; // cxx:3112 `if (!ew.More()) break;`
                                }
                                eidx += 1; // cxx:3113 `ew.Next();`
                                if eidx >= ew.len() {
                                    break; // cxx:3115 `if (!ew.More()) break;`
                                }
                                if !is_fwd_or_rev(ew[eidx].0.orientation()) {
                                    continue; // cxx:3120-3123
                                }
                                if let Some((c2d, _a, b)) =
                                    boptools_2d::curve_on_surface_range(&ew[eidx], &pf)
                                {
                                    cw_val = c2d; // cxx:3127
                                    cl_val = b; // cxx:3126 `aCL` out-param
                                }
                            }
                        }
                    }
                }
                // `PerformInfinitePoint` (`cxx:3132`) is `Perform(P, false)`
                // (`BRepTopAdaptor_FClass2d.cxx:515-522`), same TabOrien path.
                let st_infin = clas.perform_infinite_point_tab_orien();
                if crate::debug_flags::record_phase() {
                    eprintln!(
                        "PHASE cshell-root i={i} j={j} pt={} inf={}",
                        st_point as i32, st_infin as i32
                    );
                }
                if st_point != st_infin {
                    break;
                }
                j += 1;
            }
            if j >= loops.len() {
                roots.push(shape);
            }
            if crate::debug_flags::record_phase() {
                eprintln!("PHASE cshell-rootres i={i} root={}", (j >= loops.len()) as u8);
            }
        }

        // cxx:3146-3156: remove roots from loops.
        let mut i = 0usize;
        while i < loops.len() {
            let mut removed = false;
            for r in &roots {
                if crate::topo_tools::is_same(&loops[i], r) {
                    loops.remove(i);
                    removed = true;
                    break;
                }
            }
            if !removed {
                i += 1;
            }
        }

        // cxx:3159-3170: lost wires become roots.
        if roots.is_empty() && !loops.is_empty() {
            roots.extend(loops.drain(..));
        }

        // cxx:3173-3270: iterate on loops.
        let mut ri = 0usize;
        while ri < roots.len() {
            let reverse;
            let wire = Wire(roots[ri].clone());
            let mut fc = builder.make_face(surf.clone(), &[wire.clone()]);
            self.apply_face_loc(&mut fc);
            let clas = match FClass2d::new(&fc, PCONFUSION) {
                Ok(c) => c,
                Err(_) => {
                    ri += 1;
                    continue;
                }
            };
            reverse = clas.perform_infinite_point_tab_orien() == FaceState::In; // cxx:3181-3188

            // cxx:3190-3229: find holes.
            let mut holes: Vec<TopoShape> = Vec::new();
            let mut j = 0usize;
            while j < loops.len() {
                let unp: Option<GpPnt2d> = match loops[j].shape_type() {
                    ShapeType::Wire => {
                        // cxx:3197-3209: the FIRST child of the wire, with no
                        // orientation filter (`TopoDS_Iterator ew(bw);
                        // if (!ew.More()) continue; TopoDS_Edge ed =
                        // TopoDS::Edge(ew.Value());`).
                        let bw = Wire(loops[j].clone());
                        match edges_of_wire(&bw).first() {
                            Some(ed) => match boptools_2d::curve_on_surface_range(ed, &pf) {
                                Some((cw, cf, cl)) => Some(cw.d0(0.5 * (cf + cl))),
                                None => None,
                            },
                            None => None,
                        }
                    }
                    ShapeType::Vertex => {
                        let v_val = Vertex(loops[j].clone());
                        let p_val = BRepTool::vertex_point(&v_val);
                        Some(surface_value_of_uv(surf_ref.as_ref(), &p_val, CONFUSION))
                    }
                    _ => None,
                };
                let unp = match unp {
                    Some(p) => p,
                    None => {
                        j += 1;
                        continue;
                    }
                };
                let state = clas.perform_tab_orien(unp); // cxx:3223
                if (state == FaceState::Out) == reverse {
                    holes.push(loops[j].clone());
                    loops.remove(j);
                } else {
                    j += 1;
                }
            }

            // cxx:3232-3249.
            let mut new_face = builder.make_face(surf.clone(), &[wire]);
            self.apply_face_loc(&mut new_face);
            for h in &holes {
                if h.shape_type() == ShapeType::Vertex {
                    let v_val = Vertex(h.clone());
                    if let Some(new_v) = copy_nm_vertex_face(&v_val, &new_face, &face_val) {
                        self.context_mut().replace(&v_val.0, &new_v.0);
                        builder.add(&mut new_face.0, &new_v.0);
                    }
                } else {
                    builder.add(&mut new_face.0, h);
                }
            }
            faces.push(new_face.0);

            // cxx:3252-3269.
            if ri + 1 == roots.len() && !loops.is_empty() {
                let mut extra: Vec<TopoShape> = Vec::new();
                for s in loops.iter() {
                    if s.shape_type() == ShapeType::Wire && is_fwd_or_rev(s.orientation()) {
                        extra.push(s.clone());
                    }
                }
                roots.extend(extra);
                loops.clear();
            }
            ri += 1;
        }
    }
}
