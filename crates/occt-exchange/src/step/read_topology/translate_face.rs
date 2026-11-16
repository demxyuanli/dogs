//! `StepToTopoDS_TranslateFace`: `ADVANCED_FACE` resolution - surface, bounds, natural bound, vertex-loop detection. Source: `StepToTopoDS_TranslateFace.cxx`.
use super::*;

impl<'a> Resolver<'a> {
    pub(in crate::step) fn resolve_face(&self, rec: &'a Record) -> Result<TopoShape, String> {
        // Two argument layouts occur in the wild:
        //  * STEP-214 (ISO standard, written by OCCT/FreeCAD and by this port's
        //    writer since the cylinder-validation fix): surface is the third
        //    argument — `ADVANCED_FACE(name, bounds, surface, same_sense)`.
        //  * legacy files from this port's earlier writer: surface is the
        //    second argument — `ADVANCED_FACE('', #surface, (bounds), .T.)`.
        // Detect by checking which argument holds a surface reference.
        let surf_ref = if let Some(r) = parse_ref(&rec.args[2]) {
            r
        } else {
            parse_ref(&rec.args[1]).ok_or("ADVANCED_FACE: bad surface ref")?
        };
        let surface = self.resolve_surface(surf_ref)?;
        // StepToTopoDS_TranslateFace.cxx:557-567: a B-spline surface STEP face
        // is forced periodic when geometrically closed (ShapeCustom_Surface::
        // ConvertToPeriodic). Without it a pcurve running once around the closed
        // direction leaves the parameter window and is extrapolated.
        let is_bspline_surface_entity = self
            .record(surf_ref)
            .map(|r| {
                r.type_name == "B_SPLINE_SURFACE" || r.type_name == "B_SPLINE_SURFACE_WITH_KNOTS"
            })
            .unwrap_or(false);
        let surface = if is_bspline_surface_entity {
            occt_topo::shape_custom_surface::convert_to_periodic(&surface, self.precision)
                .unwrap_or(surface)
        } else {
            surface
        };
        // Bounds are the other of the two leading arguments.
        let bounds = if rec.args.get(2).map(|s| s.starts_with('(')).unwrap_or(false) {
            parse_ref_list(&rec.args[2])
        } else {
            parse_ref_list(&rec.args[1])
        };
        // `StepToTopoDS_TranslateFace.cxx:572-573` / `716-752`.
        let same_sense = parse_logical(rec.args.last().map(String::as_str), true);
        let same_sense_val = if self.step_surface_is_reversed(surf_ref) {
            !same_sense
        } else {
            same_sense
        };
        // `StepToTopoDS_TranslateFace.cxx:608-634` — a lone VertexLoop on a
        // sphere / BSpline / revolution is the whole closed surface; add
        // `BRepLib_MakeFace` natural bounds and skip the vertex loop itself.
        // `cxx:629` passes `Precision()`, the translator's `myPrecision`
        // (`STEPControl_ActorRead.cxx:2370-2384`) = file uncertainty x
        // `LengthFactor` (`step_precision`), not `Precision::Confusion()`.
        if bounds.len() == 1
            && self.bound_loop_is_vertex_loop(bounds[0])
            && (surface.gp_sphere().is_some()
                || surface.is_bspline_surface()
                || surface.is_surface_of_revolution())
        {
            let mut face =
                occt_topo::brep_lib_make_face::make_face_from_surface(surface, self.precision);
            face.0.set_orientation(if same_sense {
                Orientation::Forward
            } else {
                Orientation::Reversed
            });
            return Ok(face.0);
        }
        let mut wires = Vec::with_capacity(bounds.len());
        // `TranslateEdgeLoop.cxx:272`: `ForwardWire = FaceBound->Orientation()`
        // for SelectForwardSeam Compose — captured before sameSense reverse.
        let mut wire_bound_oris = Vec::with_capacity(bounds.len());
        // Provisional face for `TranslatePolyLoop` (`cxx:580` MakeFace then
        // `:669` orientation before Init).
        let mut poly_face = self
            .b
            .make_face_with_tolerance(surface.clone(), &[], occt_core::precision::CONFUSION);
        poly_face.0.set_orientation(if same_sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        for &b in &bounds {
            if let Some(loop_id) = self.bound_loop_poly_loop_id(b) {
                // `cxx:666-682`: PolyLoop arm — face orientation from SameSense
                // already on `poly_face`; wire orientation is FaceBound only.
                let loop_rec = self.record(loop_id)?;
                let mut s = self.resolve_poly_loop(loop_id, loop_rec, &surface, &poly_face)?;
                if !s.is_wire() {
                    return Err(format!("#{loop_id}: PolyLoop did not map to wire"));
                }
                let bound_ori = self.face_bound_orientation(b);
                if !bound_ori {
                    s.set_orientation(Orientation::Reversed);
                } else {
                    s.set_orientation(Orientation::Forward);
                }
                wire_bound_oris.push(s.orientation());
                // PolyLoop wire is NOT flipped again by sameSense (`cxx:681`).
                wires.push(Wire(s));
                continue;
            }
            // `StepToTopoDS_TranslateFace.cxx:608-662` VertexLoop arm (lone
            // sphere/BSpline/revolution natural-bound case already returned).
            if self.bound_loop_is_vertex_loop(b) {
                // `cxx:637-639`: torus — skip the vertex loop.
                if surface.gp_torus().is_some() {
                    continue;
                }
                // `cxx:644-647`: plane — ignore with warning (BUC60809).
                if occt_geom::surface_kind::is_plane_type(surface.as_ref()) {
                    self.warn("VertexLoop on plane is ignored".into());
                    continue;
                }
                // `cxx:650-660`: TranslateVertexLoop; Add on success, warn else.
                match self.resolve_shape(b) {
                    Ok(mut s) if s.is_wire() => {
                        wire_bound_oris.push(s.orientation());
                        // EdgeLoop/FaceBound sameSense reverse (`cxx:714-723`).
                        if !same_sense_val {
                            s.reverse();
                        }
                        wires.push(Wire(s));
                    }
                    Ok(_) | Err(_) => {
                        self.warn(" a VertexLoop not mapped to TopoDS".into());
                    }
                }
                continue;
            }
            // `cxx:692-742`: EdgeLoop arm — fail is AddFail + continue so the
            // face stays live for FixPeriodicDegenerated / FixMissingSeam
            // (sphere poles / cone apex after null-geometry edges were skipped).
            match self.resolve_shape(b) {
                Ok(mut s) if s.is_wire() => {
                    wire_bound_oris.push(s.orientation());
                    // Bound orientation is already on the wire from
                    // `resolve_outer_bound`. A reversed `Face_Surface` (or
                    // negative-major torus) flips it again so the stored wire
                    // matches CAS.CADE (`cxx:714-723`).
                    if !same_sense_val {
                        s.reverse();
                    }
                    wires.push(Wire(s));
                }
                Ok(_) | Err(_) => {
                    // `cxx:733`: AddFail; `cxx:741`: continue.
                    self.warn("FAIL: EdgeLoop not mapped to TopoDS".into());
                    // `cxx:737-740`: OuterBound missing is still only a warning.
                    if self.bound_is_face_outer_bound(b) {
                        self.warn("No Outer Bound : Face not done".into());
                    }
                    continue;
                }
            }
        }
        // Kept for `TranslateEdgeLoop` MakePCurve / mode arms (`cxx:261-267`,
        // `:576`) after `make_face` takes ownership of `surface`.
        let geom_surf = surface.clone();
        let mut face = self.b.make_face(surface, &wires);
        face.0.set_orientation(if same_sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        });
        let face_key = GeometryRegistry::shape_key(&face.0);
        // `TranslateEdgeLoop.cxx:233` / `:588-591`: mode 3 forces ComputePCurve
        // and skips file pcurves + EdgeProjAux (`cxx:844`).
        let modepcurve = self.read_surface_curve_mode();
        let compute_pcurve = modepcurve == 3;
        // `ShapeFix_Face::Perform` runs `ShapeFix_Wire::Perform` twice per face
        // (`ShapeFix_Face.cxx:365-480` and `:508-613`). The mode sets are the
        // `ShapeFix_Shape`/`ShapeProcess_OperLibrary::fixshape` values with the
        // per-round overrides of `WireFixModes::first_wire_round` /
        // `second_wire_round` applied.
        let mut wire_modes =
            occt_topo::shhealing::WireFixModes::from_parameters(&self.shape_fix_parameters);
        wire_modes.topo_mode = true;
        let first_round = wire_modes.first_wire_round();
        let second_round = wire_modes.second_wire_round();
        // `ShapeFix_Face::Perform`'s face mode set (`ShapeFix_Face.hxx:285-295`).
        let face_modes =
            occt_topo::shhealing::ShapeFixFaceModes::from_parameters(&self.shape_fix_parameters);
        // `aSavPreci = Precision()` (`ShapeFix_Face.cxx:363`) — Actor / file
        // uncertainty (`self.precision`), not the DE bag's default 1e-6.
        let mut wire_preci = self.precision;
        // Associate each wire edge's SURFACE_CURVE pcurve with this face's
        // surface (`BRep_Builder::UpdateEdge(edge, pcurve, face, tol)`).
        let face_ori = face.0.orientation();
        for (w, &wire_o) in wires.iter_mut().zip(wire_bound_oris.iter()) {
            // EdgeO is ORIENTED_EDGE storage (`cxx:700`), not wire-composed.
            // Iterate EDGE_LOOP order so last seam UpdateEdge matches cxx.
            let loop_edges = edges_stored_on_wire(w);
            // `StepToTopoDS_GeometricTool.cxx:104-116`: the seam test counts how
            // many oriented edges of the loop reference the same step edge.
            let loop_refs: Vec<usize> = loop_edges
                .iter()
                .map(|x| {
                    self.edge_curve_ref
                        .borrow()
                        .get(&(Arc::as_ptr(&x.0.tshape) as usize))
                        .copied()
                        .unwrap_or(0)
                })
                .collect();
            for e in &loop_edges {
                let key = Arc::as_ptr(&e.0.tshape) as usize;
                let curve_ref = self.edge_curve_ref.borrow().get(&key).copied().unwrap_or(0);
                let nb_oe = loop_refs.iter().filter(|&&r| r == curve_ref).count();
                self.associate_edge_pcurve(
                    e,
                    surf_ref,
                    face_key,
                    face_ori,
                    wire_o,
                    nb_oe,
                    &geom_surf,
                )?;
            }
            // `TranslateEdgeLoop.cxx:844-868` EdgeProjAux before CheckPCurves.
            // cxx:815 is only `B.Add(W,E)`; after CheckPCurves (cxx:875) the
            // function returns — no OrientEdgesOnWire / wire child reorder.
            // `TranslateEdgeLoop.cxx:236` `preci = Precision()`, set by
            // `STEPControl_ActorRead` from the file's
            // `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` uncertainty or from
            // `read.precision.val` (default 1.e-03); see `step_precision`.
            let preci = self.precision;
            // `StepToTopoDS_TranslateEdgeLoop.cxx:844-868`: `ShapeFix_EdgeProjAux`
            // + `B.Range(edge, Face, First, Last)` run *before* `CheckPCurves`
            // (`cxx:875`) when `!aTool.ComputePCurve()`. Mode 3 sets
            // `ComputePCurve(true)` (`cxx:588-591`), so EdgeProjAux is skipped.
            if !compute_pcurve {
                occt_topo::shhealing::project_wire_pcurve_ranges(w, &face, preci);
            }
            // `StepToTopoDS_TranslateEdgeLoop.cxx:875` -> `CheckPCurves`
            // (`:105-177`) -> `XSAlgo_ShapeProcessor::CheckPCurve`
            // (`XSAlgo_ShapeProcessor.cxx:344-401`): the reader's "advanced check"
            // drops a pcurve whose U/V span wraps the surface or whose end
            // points disagree with the 3D curve beyond the read precision; the
            // dropped pcurve is re-projected by `ShapeFix_Edge::FixAddPCurve`
            // in the `ShapeFix` pass below (OCCT's `XSAlgo` pipeline).
            // `CheckPCurves` (`cxx:105-177`): `sbwd->IsSeam(i)` per edge.
            for e in &loop_edges {
                let seam = loop_edges
                    .iter()
                    .filter(|o| o.0.shape_addr() == e.0.shape_addr())
                    .count()
                    >= 2;
                occt_topo::shhealing::xsalgo_check_pcurve_seam(e, &face, self.precision, seam);
            }
            // `ShapeFix_Face::Perform`'s first wire round
            // (`ShapeFix_Face.cxx:363-480`). `aSavPreci = Precision()`
            // (`cxx:363`) and the whole round is under `NeedFix(myFixWireMode)`
            // (`cxx:365`); `cxx:700-701` restores `aSavPreci` for the
            // second-part loop.
            let round = &first_round;
            // `S = myFace; if (!Context().IsNull()) S = Context()->Apply(myFace)`
            // (`ShapeFix_Face.cxx:379-380`): the wire round runs on the
            // substituted face, because the shared `ReShape` may have replaced
            // every edge a neighboring face's `ShapeFix_ComposeShell` recorded.
            // The `FixAddPCurve` therefore has to land on the *substituted* edge
            // (`ShapeFix_ComposeShell.cxx:3451`), otherwise the pcurve is
            // attached to the pre-substitution edge that `Replace` drops and
            // the seam face later reads a pcurve-less wire.
            let applied_face = match self.current_heal_context() {
                Some(mut ctx) => {
                    let applied = ctx.apply(&face.0);
                    if applied.is_face() {
                        Face(applied)
                    } else {
                        face.clone()
                    }
                }
                None => face.clone(),
            };
            wire_preci = first_round_precision(
                &face_modes,
                &applied_face,
                self.shape_fix_parameters.tolerance_3d,
            );
            if face_modes.need_fix_wire() {
                if self.current_heal_context().is_some() {
                    // `TopoDS_Iterator iter(S, false)` (`ShapeFix_Face.cxx:400`):
                    // the wire is handed to `ShapeFix_Wire::Load` with its stored
                    // orientation, not the one composed through the face.
                    for mut aw in wires_stored_on_face(&applied_face) {
                        occt_topo::shhealing::check_pcurves_and_shift(
                            &mut aw,
                            &applied_face,
                            wire_preci,
                            round,
                        );
                    }
                } else {
                    occt_topo::shhealing::check_pcurves_and_shift(w, &face, wire_preci, round);
                }
            }
        }
        // `BRepLib_MakeFace.cxx:860-866` forced SameParameter is already in
        // `make_face_uv` for natural-bound Offset faces. Wiring it on STEP
        // Offset faces (after EdgeProjAux) densifies Shape 6141 -> 6213 vs
        // occ 6150; TranslateFace.cxx has no equivalent call.
        //
        // `FromSTEP.FixShape` (`ShapeProcess_OperLibrary.cxx:830`) runs
        // `ShapeFix_Face::Perform`, whose `FixMissingSeam` step is
        // `ShapeFix_Face.cxx:492-498`. Measured this round on `data/occ/a3n00.stp`
        // by toggling the operator in the OCCT probe (`--faceids` counts
        // `TopExp_Explorer(face, TopAbs_WIRE)`): ShapeProcess ON gives
        // `{1:208, 2:9, 4:1, 6:4, 10:4}`, `--nofix` gives
        // `{1:163, 2:53, 4:2, 6:4, 10:4}` — the latter is the file's own
        // `FACE_BOUND` histogram and the port's, so the operator demonstrably
        // merges 45 two-bound faces into one seam-closed wire during import
        // (specs/_a3n00_gap_analysis.md §9.368.6). §9.219's link-map reading
        // ("`Perform` is not called on this read path") is superseded by that
        // measurement; see D27/§9.290.
        //
        // The seam construction and the `w2 != null` merge this needs are
        // `ShapeFix_Face.cxx:1899-2330`, ported in
        // `shhealing/shape_fix_face.rs::fix_missing_seam` (verified per face:
        // a3n00 f=192 turns 2 wires / 1 edge each into 1 wire / 5 edges, the same
        // structure the OCCT model has). The pcurves of the rebuilt wires are
        // `ShapeFix_ComposeShell`'s own; the post-seam round is the second
        // `ShapeFix_Wire::Perform` with `FixEdgeCurves` forced off
        // (`cxx:508-613`), so they are not re-projected.
        let mut sff = match self.current_heal_context() {
            Some(ctx) => occt_topo::shhealing::ShapeFixFace::with_face_and_context(&face, ctx),
            None => occt_topo::shhealing::ShapeFixFace::with_face(&face),
        };
        sff.result = Some(face.0.clone());
        // `ShapeFix_Face::Perform`'s tail (`ShapeFix_Face.cxx:482-498`):
        // `myResult = myFace`, then `FixPeriodicDegenerated` (`cxx:486-489`)
        // — the conic degenerate-apex edge — then `FixMissingSeam`
        // (`cxx:492-498`), which picks up the 2-wire cone face through
        // `Context()->Apply` (`cxx:1737-1741`).
        sff.fix_periodic_degenerated();
        let seam_ret = sff.fix_missing_seam();
        if seam_ret {
            if let Some(res) = sff.result.clone() {
                // `ShapeFix_Face::FixMissingSeam` returns `CompShell.Result()`
                // (`cxx:2266`), which is a face **or** a shell when
                // `MakeFacesOnPatch` splits the periodic face into several
                // patches (`ShapeFix_ComposeShell.cxx:2978-3271`). OCCT
                // stores it with `Context()->Replace(myFace, myResult)`
                // (`cxx:2268`) without a type test; `ShapeFix_Shape`
                // materialises it through `Context()->Apply(S)`
                // (`ShapeFix_Shape.cxx:257/294`), which re-adds a
                // replacement's children of the original type
                // (`ShapeBuild_ReShape.cxx:282-299`).
                let sub_faces = if res.shape_type() == occt_topo::abs::ShapeType::Face {
                    vec![occt_topo::shape::Face(res.clone())]
                } else if res.shape_type() == occt_topo::abs::ShapeType::Shell {
                    occt_topo::topo_tools::faces_of(&res)
                } else {
                    Vec::new()
                };
                if !sub_faces.is_empty() {
                    // `cxx:517` / `:587-590`: `NeedCheckSplitWire` when any
                    // wire's second round reports `StatusRemovedSegment`.
                    let mut need_check_split_wire = false;
                    for rf in &sub_faces {
                        for mut w in wires_stored_on_face(rf) {
                            let round = occt_topo::shhealing::perform_wire_second_round(
                                &mut w,
                                rf,
                                wire_preci,
                                &second_round,
                            );
                            need_check_split_wire |= round.removed_segment;
                        }
                    }
                    // `ShapeFix_Face::Perform`'s `FixLoopWire`
                    // (`ShapeFix_Face.cxx:583-598`): inside the second wire
                    // round's per-wire loop and under `NeedFix(myFixLoopWiresMode)`,
                    // it splits a boundary wire that revisits a vertex into one
                    // wire per loop.
                    if face_modes.need_fix_loop_wires() {
                        for rf in &sub_faces {
                            occt_topo::shhealing::split_loop_wires(rf);
                        }
                    }
                    // `ShapeFix_Face::Perform`'s second-part loop
                    // (`ShapeFix_Face.cxx:640-716`) runs on every face of
                    // `myResult`, substituting the rebuilt faces through the
                    // shared context (`cxx:1639-1641`, `cxx:917`, `cxx:1098`).
                    let mut healed: Vec<occt_topo::shape::TopoShape> =
                        Vec::with_capacity(sub_faces.len());
                    for rf in &sub_faces {
                        let h = fix_face_second_part(&mut sff, rf, need_check_split_wire);
                        healed.push(h);
                    }
                    let split_happened = healed
                        .iter()
                        .any(|s| s.shape_type() != occt_topo::abs::ShapeType::Face);
                    // `ShapeFix_Shape` is the one that materialises the
                    // substitution (`ShapeFix_Shape.cxx:257/294`), so the face
                    // this call hands back is the one the *transfer* binder
                    // keeps - the pre-fix face - whenever the pass'
                    // `ShapeBuild_ReShape` is live. `ShapeFix_Shape` closes by
                    // `ProcessShape`'s `RecordModification(sfs->Context(), msg)`
                    // (`ShapeProcess_OperLibrary.cxx:891-897`), which walks that
                    // pre-heal root and binds every recorded shape to
                    // `Status(shape, new, /*last=*/true)` - the fully
                    // substituted shape (`ShapeProcess_ShapeContext.cxx:
                    // 288-294`, `BRepTools_ReShape.cxx:359-370`) - and
                    // `MergeTransferInfo` replays the map onto the binders
                    // (`XSAlgo_ShapeProcessor.cxx:155-158`).
                    //
                    // Returning the patch shell here instead puts the binder on
                    // a shape that is neither a key of that map nor a node of
                    // the pre-heal root, so no `MergeTransferInfo` branch finds
                    // it and the styled `ADVANCED_FACE` keeps pointing at the
                    // pre-heal composite: `SearchUsingMap` misses, its `else`
                    // arm (`STEPCAFControl_Reader.cxx:1417-1437`) gets a shell
                    // whose faces the model does not contain, and the patch
                    // faces fall back to the node color (T0M: `mat_9` red
                    // painted as the solid's `mat_2` grey).
                    if !split_happened && self.current_heal_context().is_some() {
                        return Ok(face.0);
                    }
                    let res = if split_happened {
                        // `FixSplitFace` replaced a face by a compound
                        // (`ShapeFix_Face.cxx:2988-2999`).
                        self.b.make_compound_of(&healed).0
                    } else if res.shape_type() == occt_topo::abs::ShapeType::Shell {
                        let faces: Vec<occt_topo::shape::Face> = healed
                            .iter()
                            .map(|s| occt_topo::shape::Face(s.clone()))
                            .collect();
                        self.b.make_shell(&faces).0
                    } else {
                        healed.remove(0)
                    };
                    return Ok(res);
                }
            }
        }
        // `ShapeFix_Face::Perform`'s second wire round
        // (`ShapeFix_Face.cxx:508-613`). It runs on `myResult`'s wires for
        // **every** face, whether or not `FixMissingSeam` changed anything; the
        // `FixLacking` / `FixSelfIntersection` modes are the restored ones and
        // `FixSmall` / `FixConnected` / `FixEdgeCurves` / `FixDegenerated` are
        // forced off (`cxx:513-520`), which is
        // `WireFixModes::second_wire_round`.
        let second_face = sff
            .result
            .clone()
            .filter(|s| s.shape_type() == occt_topo::abs::ShapeType::Face)
            .map(occt_topo::shape::Face)
            .unwrap_or_else(|| face.clone());
        // `cxx:517` / `:587-590`: `NeedCheckSplitWire` when any wire reports
        // `StatusRemovedSegment`.
        let mut need_check_split_wire = false;
        for mut w in wires_stored_on_face(&second_face) {
            let round = occt_topo::shhealing::perform_wire_second_round(
                &mut w,
                &second_face,
                wire_preci,
                &second_round,
            );
            need_check_split_wire |= round.removed_segment;
        }
        if face_modes.need_fix_loop_wires() {
            occt_topo::shhealing::split_loop_wires(&second_face);
        }
        // `ShapeFix_Face::Perform`'s second-part loop (`ShapeFix_Face.cxx:640-716`):
        // `NeedCheckSplitWire` / `SplitWire` (`cxx:640-683`), wire steps
        // (`cxx:686-696`), `FixOrientation` (`cxx:698-708`),
        // `FixAddNaturalBound` (`cxx:713-719`) and `FixSplitFace` (`cxx:721-727`).
        let res = fix_face_second_part(&mut sff, &face, need_check_split_wire);
        // `ShapeFix_Face::Perform`'s tail (`ShapeFix_Face.cxx:722-736`):
        // `SetPrecision(aSavPreci)` (a no-op here — the port never mutated the
        // tool's precision, only the value passed to the wire rounds), then one
        // `FixSmallAreaWire` per face of `myResult`.
        if face_modes.need_fix_small_area_wire() {
            for f in occt_topo::topo_tools::faces_of(&res) {
                sff.face = Some(f); // cxx:726
                if sff.fix_small_area_wire(face_modes.is_remove_small_face()) {
                    sff.status |= 0x0008; // ShapeExtend_DONE4
                }
            }
        }
        Ok(res)
    }

    /// True when `bound_id` is a `FACE_BOUND` / `FACE_OUTER_BOUND` whose loop
    /// is a `VERTEX_LOOP` (`StepToTopoDS_TranslateFace.cxx:608`).
    pub(super) fn bound_loop_is_vertex_loop(&self, bound_id: usize) -> bool {
        let Ok(rec) = self.record(bound_id) else {
            return false;
        };
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => parse_ref(&rec.args[1])
                .and_then(|id| self.record(id).ok())
                .map(|r| r.type_name == "VERTEX_LOOP")
                .unwrap_or(false),
            "VERTEX_LOOP" => true,
            _ => false,
        }
    }

    /// `FACE_BOUND` / `FACE_OUTER_BOUND` whose loop is a `POLY_LOOP`, returning
    /// the loop entity id (`StepToTopoDS_TranslateFace.cxx:666`).
    pub(super) fn bound_loop_poly_loop_id(&self, bound_id: usize) -> Option<usize> {
        let rec = self.record(bound_id).ok()?;
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => {
                let loop_id = parse_ref(&rec.args[1])?;
                let loop_rec = self.record(loop_id).ok()?;
                if loop_rec.type_name == "POLY_LOOP" {
                    Some(loop_id)
                } else {
                    None
                }
            }
            "POLY_LOOP" => Some(bound_id),
            _ => None,
        }
    }

    /// `StepShape_FaceBound::Orientation` (`cxx:681`).
    pub(super) fn face_bound_orientation(&self, bound_id: usize) -> bool {
        let Ok(rec) = self.record(bound_id) else {
            return true;
        };
        match rec.type_name.as_str() {
            "FACE_BOUND" | "FACE_OUTER_BOUND" => {
                parse_logical(rec.args.get(2).map(String::as_str), true)
            }
            _ => true,
        }
    }

    /// `aFaceBound->IsKind(STANDARD_TYPE(StepShape_FaceOuterBound))` (`cxx:737`).
    fn bound_is_face_outer_bound(&self, bound_id: usize) -> bool {
        self.record(bound_id)
            .map(|r| r.type_name == "FACE_OUTER_BOUND")
            .unwrap_or(false)
    }
}

/// `ShapeFix_Face::Perform`'s precision for the first wire round.
///
/// `aSavPreci = Precision()` (`ShapeFix_Face.cxx:363`); the
/// `myAutoCorrectPrecisionMode` block (`cxx:386-397`) then lowers it to
/// `min(aSavPreci, LeastEdgeSize(S) / 2) * 1.00001`, but only when that is
/// both below `aSavPreci` and above `Precision::Confusion()`. The reduced value
/// is what `theAdvFixWire->SetPrecision(newpreci)` (`cxx:395`) hands to the
/// wire tool for this round; `cxx:700-701` restores `aSavPreci` afterwards.
fn first_round_precision(
    round: &occt_topo::shhealing::ShapeFixFaceModes,
    face: &Face,
    sav_preci: f64,
) -> f64 {
    if !round.auto_correct_precision() {
        return sav_preci;
    }
    let size = occt_topo::shhealing::least_edge_size(&face.0);
    let newpreci = sav_preci.min(size / 2.0) * 1.00001;
    if sav_preci > newpreci && newpreci > occt_core::precision::CONFUSION {
        newpreci
    } else {
        sav_preci
    }
}
