//! `StepToTopoDS_TranslateShell` / `TranslateSolid` with `StepToTopoDS_Builder`: `CLOSED_SHELL`, `OPEN_SHELL`, `SHELL_BASED_SURFACE_MODEL`, `MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS` and the oriented closed shell.
use super::*;

impl<'a> Resolver<'a> {
    pub(in crate::step) fn resolve_shell(&self, rec: &'a Record) -> Result<TopoShape, String> {
        // `FromSTEP.exec.op` = `FixShape`: one `ShapeFix_Shape` pass over the
        // root shape with one `ShapeBuild_ReShape` (`ShapeFix_Shape.cxx:75`),
        // closed by `Context()->Apply(S)` (`cxx:257`).
        let owned = self.open_heal_context();
        let out = self.resolve_shell_faces(rec);
        match out {
            Ok(shell) => {
                // `ShapeFix_Shape::Perform` SHELL arm (`ShapeFix_Shape.cxx:176-188`)
                // only when this shell is the transfer root. Nested under a
                // SOLID root, `ShapeFix_Solid::Perform` runs `ShapeFix_Shell`
                // (`ShapeFix_Solid.cxx:483-500`) and the CreateSolids arm.
                if owned.is_some() {
                    if let Some(ctx) = self.current_heal_context() {
                        // Mirror `ShapeFixSolid::with_parameters`: shell + face +
                        // wire modes all come from the DE bag, with the
                        // transferred representation's `myPrecision` as
                        // `Tolerance3d` (`ActorRead.cxx:1145`).
                        let params = self.heal_parameters();
                        let shell_modes =
                            occt_topo::shhealing::ShapeFixShellModes::from_parameters(&params);
                        if shell_modes.need_fix_face() || shell_modes.need_fix_orientation() {
                            let mut fixer = occt_topo::shhealing::ShapeFixShell::new();
                            fixer.modes = shell_modes;
                            fixer.fix_face.precision = params.tolerance_3d;
                            fixer.fix_face.max_tol = params.max_tolerance_3d;
                            fixer.fix_face.modes =
                                occt_topo::shhealing::ShapeFixFaceModes::from_parameters(&params);
                            fixer.fix_face.wire_modes =
                                occt_topo::shhealing::WireFixModes::from_parameters(&params);
                            fixer.init(&shell);
                            fixer.set_context(ctx);
                            let t_fix = std::time::Instant::now();
                            let _ = fixer.perform();
                            if phase_on() {
                                eprintln!(
                                    "PHASE fixshell item#{} {:.3}s",
                                    current_item(),
                                    t_fix.elapsed().as_secs_f64()
                                );
                            }
                        }
                    }
                }
                Ok(self.close_heal_context(&owned, shell))
            }
            Err(e) => {
                self.pop_heal_context(&owned);
                Err(e)
            }
        }
    }

    pub(super) fn resolve_shell_faces(&self, rec: &'a Record) -> Result<TopoShape, String> {
        let phase = phase_on();
        let t_shell = std::time::Instant::now();
        let face_snap = face_time_snapshot();
        let phase_snap = sample();
        let faces = parse_ref_list(&rec.args[1]);
        let mut fs = Vec::with_capacity(faces.len());
        // `StepToTopoDS_TranslateShell.cxx:80`:
        // `Message_ProgressScope PS(theProgress, "Face", NbFc)`.
        let a_ps = self.progress_scope(Some("Face"), faces.len() as f64);
        // `cxx:81`: `i <= NbFc && PS.More()`.
        let mut face_sum = 0.0f64;
        let mut slow: Vec<(usize, f64)> = Vec::new();
        for &it in &faces {
            if !a_ps.more() {
                break;
            }
            // `cxx:81`: `i++, PS.Next()`.
            let _a_range = a_ps.next_step();
            let t_face = phase.then(std::time::Instant::now);
            let s = self.resolve_shape(it)?;
            if let Some(t) = t_face {
                let dt = t.elapsed().as_secs_f64();
                face_sum += dt;
                if dt > 0.05 {
                    slow.push((it, dt));
                }
            }
            if s.is_face() {
                fs.push(Face(s));
            } else if s.is_shell() || s.is_compound() {
                // `ShapeBuild_ReShape::applyImpl` (`cxx:282-299`): when the
                // replacement has a different type than the original, its own
                // children of the original's type are added instead. A
                // `FixMissingSeam` shell and a `FixSplitFace` compound
                // (`ShapeFix_Face.cxx:2988-2999`) therefore contribute their
                // faces here, which is how OCCT's `Context()->Apply(S)`
                // (`ShapeFix_Shape.cxx:257`) turns 1772 imported faces into
                // 1778 (`FromSTEP.exec.op = FixShape`).
                let faces = occt_topo::topo_tools::faces_of(&s);
                if phase {
                    eprintln!(
                        "PHASE shell-split item#{} compound={} faces={}",
                        it,
                        s.is_compound() as u8,
                        faces.len()
                    );
                }
                if faces.is_empty() {
                    return Err(format!("#{it}: expected FACE in CLOSED_SHELL"));
                }
                fs.extend(faces);
            } else {
                return Err(format!("#{it}: expected FACE in CLOSED_SHELL"));
            }
        }
        let shell = self.b.make_shell(&fs).0;
        if phase {
            let shell_s = t_shell.elapsed().as_secs_f64();
            let (n_faces, f) = face_time_since(&face_snap);
            let p = since(&phase_snap);
            slow.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
            eprintln!(
                "PHASE shell item#{} faces={} resolved={} shell={:.3}s loop_faces={:.3}s make_shell={:.3}s | surf={:.3}s bounds={:.3}s make_face={:.3}s pcurve={:.3}s projaux={:.3}s check={:.3}s | bind={:.3}s ledges={:.3}s wire={:.3}s | ever={:.3}s ecurve={:.3}s eproj={:.3}s emake={:.3}s",
                current_item(),
                faces.len(),
                n_faces,
                shell_s,
                face_sum,
                shell_s - face_sum,
                f[0],
                f[1],
                f[2],
                f[3],
                f[4],
                f[5],
                p[0],
                p[1],
                p[2],
                p[3],
                p[4],
                p[5],
                p[6]
            );
            for (id, dt) in slow.iter().take(5) {
                eprintln!("PHASE face#{} {:.3}s", id, dt);
            }
        }
        Ok(shell)
    }

    pub(in crate::step) fn resolve_solid(&self, rec: &'a Record) -> Result<TopoShape, String> {
        // One `FixShape` pass per transferred root: every shell of the solid
        // shares the context (`ShapeFix_Shape.cxx:150-171` -> `ShapeFix_Solid`
        // -> `ShapeFix_Shell`, all with `Context()`).
        let owned = self.open_heal_context();
        let t_all = std::time::Instant::now();
        let out = self.resolve_solid_shells(rec);
        match out {
            Ok(solid) => {
                let t_heal = std::time::Instant::now();
                let healed = self.close_heal_context(&owned, solid);
                if phase_on() {
                    eprintln!(
                        "PHASE solid item#{} stage=heal heal={:.3}s total={:.3}s",
                        current_item(),
                        t_heal.elapsed().as_secs_f64(),
                        t_all.elapsed().as_secs_f64()
                    );
                }
                Ok(healed)
            }
            Err(e) => {
                self.pop_heal_context(&owned);
                if phase_on() {
                    eprintln!(
                        "PHASE solid item#{} stage=fail total={:.3}s",
                        current_item(),
                        t_all.elapsed().as_secs_f64()
                    );
                }
                Err(e)
            }
        }
    }

    pub(super) fn resolve_solid_shells(&self, rec: &'a Record) -> Result<TopoShape, String> {
        let t_all = std::time::Instant::now();
        let outer = parse_ref(&rec.args[1]).ok_or("MANIFOLD_SOLID_BREP: bad shell ref")?;
        let t_shell = std::time::Instant::now();
        let s = self.resolve_shape(outer)?;
        let shell_s = t_shell.elapsed().as_secs_f64();
        if !s.is_shell() {
            return Err("MANIFOLD_SOLID_BREP: outer is not a shell".into());
        }
        // `ShapeFix_Shape` SOLID arm (`ShapeFix_Shape.cxx:160-174`) ->
        // `ShapeFix_Solid::Perform` (`ShapeFix_Solid.cxx:460-643`): shell loop,
        // then `NbShells == 1` (`cxx:520-570`) or multi-shell `CreateSolids`
        // (`cxx:577-640`). `CreateOpenSolidMode` is 0 on STEP
        // (`STEPControl_Controller.cxx:214`).
        let t_make = std::time::Instant::now();
        let solid = self.b.make_solid(&[Shell(s)]).0;
        let make_s = t_make.elapsed().as_secs_f64();
        let t_fix = std::time::Instant::now();
        let fixed = self.perform_step_solid_fix(solid);
        if phase_on() {
            eprintln!(
                "PHASE solid item#{} stage=shells shell={:.3}s make={:.3}s solidfix={:.3}s total={:.3}s",
                current_item(),
                shell_s,
                make_s,
                t_fix.elapsed().as_secs_f64(),
                t_all.elapsed().as_secs_f64()
            );
        }
        Ok(fixed)
    }

    /// `ShapeFix_Solid::Init` / `SetContext` / `Perform` on the shared
    /// `FixShape` reshape (`ShapeFix_Shape.cxx:165-168`,
    /// `ShapeFix_Solid.cxx:460-643`).
    fn perform_step_solid_fix(&self, solid: TopoShape) -> TopoShape {
        let phase = phase_on();
        let t_total = std::time::Instant::now();
        let t_init = std::time::Instant::now();
        let in_pass = self.current_heal_context().is_some();
        let ctx = self
            .current_heal_context()
            .unwrap_or_else(occt_topo::shape_fix_compose_shell::SharedReShape::new);
        let mut fixer = occt_topo::shhealing::ShapeFixSolid::with_parameters(&self.heal_parameters());
        fixer.init(&solid);
        fixer.set_context(ctx.clone());
        if phase {
            let shells = occt_topo::topo_tools::explorer_shapes(
                &solid,
                occt_topo::abs::ShapeType::Shell,
            )
            .len();
            eprintln!(
                "PHASE solidfix-init item#{} shells={} {:.3}s",
                current_item(),
                shells,
                t_init.elapsed().as_secs_f64()
            );
        }
        let t_perf = std::time::Instant::now();
        let _ = fixer.perform();
        let perf_s = t_perf.elapsed().as_secs_f64();
        if phase {
            eprintln!(
                "PHASE solidfix-perform item#{} {:.3}s",
                current_item(),
                perf_s
            );
        }
        if in_pass {
            if phase {
                eprintln!(
                    "PHASE solidfix item#{} in_pass=1 perform={:.3}s total={:.3}s",
                    current_item(),
                    perf_s,
                    t_total.elapsed().as_secs_f64()
                );
            }
            return solid;
        }
        let t_val = std::time::Instant::now();
        // Outside a `FixShape` pass there is no shared context; materialise the
        // throwaway reshape the same way `BRepTools_ReShape::Value` would.
        let out = occt_topo::shape_fix_compose_shell::ReShape::value(&ctx, &solid).unwrap_or(solid);
        if phase {
            eprintln!(
                "PHASE solidfix item#{} in_pass=0 value={:.3}s total={:.3}s",
                current_item(),
                t_val.elapsed().as_secs_f64(),
                t_total.elapsed().as_secs_f64()
            );
        }
        out
    }

    /// `StepToTopoDS_Builder::Init(BrepWithVoids)` (`StepToTopoDS_Builder.cxx:
    /// 179-251`), reached from `STEPControl_ActorRead::TransferEntity`
    /// (`cxx:1827-1831`, checked before `MANIFOLD_SOLID_BREP` because
    /// `BREP_WITH_VOIDS` is a subtype). The outer `CLOSED_SHELL` becomes the
    /// solid's first shell; every `ORIENTED_CLOSED_SHELL` of the `voids` set
    /// becomes an inner shell, reversed when its `orientation` attribute is
    /// `.F.` (`cxx:237-241`).
    pub(in crate::step) fn resolve_brep_with_voids(
        &self,
        rec: &'a Record,
    ) -> Result<TopoShape, String> {
        // One `FixShape` pass for the whole solid, outer shell and voids alike
        // (`ShapeFix_Shape.cxx:158-160` -> `ShapeFix_Solid`).
        let owned = self.open_heal_context();
        let t_all = std::time::Instant::now();
        let out = self.resolve_brep_with_voids_shells(rec);
        match out {
            Ok(solid) => {
                let t_heal = std::time::Instant::now();
                let healed = self.close_heal_context(&owned, solid);
                if phase_on() {
                    eprintln!(
                        "PHASE bwv item#{} stage=heal heal={:.3}s total={:.3}s",
                        current_item(),
                        t_heal.elapsed().as_secs_f64(),
                        t_all.elapsed().as_secs_f64()
                    );
                }
                Ok(healed)
            }
            Err(e) => {
                self.pop_heal_context(&owned);
                if phase_on() {
                    eprintln!(
                        "PHASE bwv item#{} stage=fail total={:.3}s",
                        current_item(),
                        t_all.elapsed().as_secs_f64()
                    );
                }
                Err(e)
            }
        }
    }

    pub(super) fn resolve_brep_with_voids_shells(
        &self,
        rec: &'a Record,
    ) -> Result<TopoShape, String> {
        let t_all = std::time::Instant::now();
        let outer_ref = parse_ref(&rec.args[1]).ok_or("BREP_WITH_VOIDS: bad outer ref")?;
        let voids = parse_ref_list(&rec.args[2]);
        // `StepToTopoDS_Builder.cxx:196`:
        // `Message_ProgressScope aPS(theProgress, "Shell", theBRepWithVoids->NbVoids() + 1)`.
        let a_ps = self.progress_scope(Some("Shell"), (voids.len() + 1) as f64);
        let t_outer = std::time::Instant::now();
        // `cxx:208`: `aTranShell.Init(aCShell, ..., aPS.Next())`.
        self.set_progress(a_ps.next_step());
        let outer = self.resolve_shape(outer_ref)?;
        let outer_s = t_outer.elapsed().as_secs_f64();
        if !outer.is_shell() {
            // `cxx:210-214`: "OuterShell from BrepWithVoids not mapped to TopoDS".
            return Err("BREP_WITH_VOIDS: outer is not a shell".into());
        }
        let mut shells = vec![Shell(outer)];
        let t_voids = std::time::Instant::now();
        // `cxx:225-229`: `anIt.More() && aPS.More()`.
        for void in voids {
            if !a_ps.more() {
                break;
            }
            // `cxx:232`: `aTranShell.Init(anOCShell, ..., aPS.Next())`.
            self.set_progress(a_ps.next_step());
            match self.resolve_oriented_closed_shell(void) {
                Ok(s) => shells.push(Shell(s)),
                // `cxx:244-247`: "A Void from BrepWithVoids not mapped to
                // TopoDS" is a warning; the solid keeps the shells that mapped.
                Err(e) => self.warn(format!("void #{void}: {e}")),
            }
        }
        // Same `ShapeFix_Solid::Perform` as `MANIFOLD_SOLID_BREP`: multi-shell
        // solids take the `CreateSolids` arm (`cxx:577-640`) with STEP's
        // `CreateOpenSolidMode = 0`, not the IGES open-solid wrapper.
        let voids_s = t_voids.elapsed().as_secs_f64();
        let t_make = std::time::Instant::now();
        let solid = self.b.make_solid(&shells).0;
        let make_s = t_make.elapsed().as_secs_f64();
        let t_fix = std::time::Instant::now();
        let fixed = self.perform_step_solid_fix(solid);
        if phase_on() {
            eprintln!(
                "PHASE bwv item#{} stage=shells shells={} outer={:.3}s voids={:.3}s make={:.3}s solidfix={:.3}s total={:.3}s",
                current_item(),
                shells.len(),
                outer_s,
                voids_s,
                make_s,
                t_fix.elapsed().as_secs_f64(),
                t_all.elapsed().as_secs_f64()
            );
        }
        Ok(fixed)
    }

    /// `StepToTopoDS_Builder::Init(ShellBasedSurfaceModel)`
    /// (`StepToTopoDS_Builder.cxx:384-459`), reached from
    /// `STEPControl_ActorRead::TransferEntity` (`cxx:1837-1843`). Every entry of
    /// `sbsm_boundary` (a `shell` select) goes through
    /// `StepToTopoDS_TranslateShell::Init` (`StepToTopoDS_TranslateShell.cxx:
    /// 53-118`) and is added to a compound; an open shell is flagged
    /// `Closed(false)` (`StepToTopoDS_Builder.cxx:425`) and a closed one
    /// `Closed(true)` (`cxx:442`). The result is that compound when the boundary
    /// set holds more than one entry, else the last shell (`cxx:452-458`). A
    /// shell that does not map is a warning, not a failure (`cxx:431-433`,
    /// `:447-449`).
    pub(in crate::step) fn resolve_shell_based_surface_model(
        &self,
        rec: &'a Record,
    ) -> Result<TopoShape, String> {
        let t_all = std::time::Instant::now();
        let boundaries = parse_ref_list(&rec.args[1]);
        let mut shells: Vec<TopoShape> = Vec::with_capacity(boundaries.len());
        let mut last: Option<TopoShape> = None;
        // `StepToTopoDS_Builder.cxx:415`:
        // `Message_ProgressScope PS(theProgress, "Shell", Nb)`.
        let a_ps = self.progress_scope(Some("Shell"), boundaries.len() as f64);
        // `cxx:417`: `i <= Nb && PS.More()`.
        for &b in &boundaries {
            if !a_ps.more() {
                break;
            }
            // `cxx:418`: `Message_ProgressRange aRange = PS.Next()`.
            self.set_progress(a_ps.next_step());
            // `aShell.OpenShell()` / `aShell.ClosedShell()`: a `shell` select
            // that is neither (`VERTEX_SHELL` / `WIRE_SHELL`) takes no branch.
            let kind = match self.records.get(&b) {
                Some(r) => r.type_name.clone(),
                None => continue,
            };
            let closed = match kind.as_str() {
                "OPEN_SHELL" => false,
                "CLOSED_SHELL" => true,
                _ => continue,
            };
            match self.resolve_shape(b) {
                Ok(shell) if shell.is_shell() => {
                    shell.set_closed(closed);
                    last = Some(shell.clone());
                    shells.push(shell);
                }
                Ok(_) => self.warn(format!(
                    "#{b}: shell from SHELL_BASED_SURFACE_MODEL is not a shell"
                )),
                Err(e) => self.warn(format!(
                    "#{b}: shell from SHELL_BASED_SURFACE_MODEL not mapped to TopoDS: {e}"
                )),
            }
        }
        if phase_on() {
            eprintln!(
                "PHASE sbsm item#{} shells={} total={:.3}s",
                current_item(),
                shells.len(),
                t_all.elapsed().as_secs_f64()
            );
        }
        if boundaries.len() > 1 {
            // `cxx:452-456`: the compound, even when no boundary mapped.
            return Ok(self.b.make_compound_of(&shells).0);
        }
        last.ok_or_else(|| "SHELL_BASED_SURFACE_MODEL: no shell mapped".into())
    }

    /// One void of a `BREP_WITH_VOIDS`: `ORIENTED_CLOSED_SHELL(name, *,
    /// closed_shell, orientation)`. Its faces are the derived
    /// `SELF\connected_face_set.cfs_faces := closed_shell.cfs_faces`
    /// (`StepShape_OrientedClosedShell.cxx:81-87`), so the shell is translated
    /// through the referenced `CLOSED_SHELL`.
    pub(super) fn resolve_oriented_closed_shell(&self, id: usize) -> Result<TopoShape, String> {
        let rec = self.record(id)?;
        if rec.type_name != "ORIENTED_CLOSED_SHELL" {
            return Err(format!("expected ORIENTED_CLOSED_SHELL at #{id}"));
        }
        let shell_ref = parse_ref(&rec.args[2]).ok_or("ORIENTED_CLOSED_SHELL: bad shell ref")?;
        let mut s = self.resolve_shape(shell_ref)?;
        if !s.is_shell() {
            return Err(format!("#{shell_ref}: void is not a shell"));
        }
        // `StepToTopoDS_Builder.cxx:239-241`:
        // `if (!anOCShell->Orientation()) aShape.Reverse();`
        if !parse_logical(rec.args.get(3).map(String::as_str), true) {
            s.set_orientation(Orientation::Reversed);
        }
        Ok(s)
    }
}
