//! Resolver plumbing: caches, warnings, and the `ShapeFix_Shape` heal context (`ShapeFix_Shape::myContext` / `ShapeBuild_ReShape`). Source: `ShapeFix_Shape.cxx:75`, `:257`, `ShapeBuild_ReShape.cxx:191`.
use super::*;

impl<'a> Resolver<'a> {
    pub(in crate::step) fn new(records: &'a HashMap<usize, Record>) -> Self {
        // `ActorRead.cxx:2370-2384` / `ShapeFix_Shape` construction: FixShape
        // `Precision()` is the transfer precision, not the DE bag default
        // `1.e-6` (`DE_ShapeFixParameters.hxx:29`).
        let precision = step_precision(records);
        let mut shape_fix_parameters = occt_topo::shhealing::ShapeFixParameters::step_reader();
        shape_fix_parameters.tolerance_3d = precision;
        Self {
            records,
            file_precision: precision,
            // `ResetUnits` (`ActorRead.cxx:2397-2403`): factors start at 1; per-rep
            // `PrepareUnits` / `prepare_units_for_rep` switches ContextOfItems GUAC
            // (no invented file-wide GUAC bake-in).
            plane_angle_factor: 1.0,
            length_factor: 1.0,
            units_override: RefCell::new(None),
            b: TopoBuilder::new(),
            shape_cache: RefCell::new(HashMap::new()),
            vertex_bind: RefCell::new(HashMap::new()),
            poly_tool: RefCell::new(crate::step::step_to_topo_ds::Tool::new()),
            nm_tool: RefCell::new(crate::step::step_to_topo_ds::NmTool::new()),
            progress: RefCell::new(occt_core::message::ProgressRange::default()),
            point_cache: RefCell::new(HashMap::new()),
            dir_cache: RefCell::new(HashMap::new()),
            axis_cache: RefCell::new(HashMap::new()),
            curve_cache: RefCell::new(HashMap::new()),
            surface_cache: RefCell::new(HashMap::new()),
            curve2d_cache: RefCell::new(HashMap::new()),
            surface_curve_pcurves: RefCell::new(HashMap::new()),
            edge_curve_ref: RefCell::new(HashMap::new()),
            resolving: RefCell::new(HashSet::new()),
            warnings: RefCell::new(Vec::new()),
            shape_fix_parameters,
            heal_context: RefCell::new(Vec::new()),
            heal_baseline: RefCell::new(Vec::new()),
            shape_cache_order: RefCell::new(Vec::new()),
        }
    }

    pub(in crate::step) fn record(&self, id: usize) -> Result<&'a Record, String> {
        self.records
            .get(&id)
            .ok_or_else(|| format!("reference to undefined entity #{id}"))
    }

    pub(in crate::step) fn warn(&self, msg: String) {
        self.warnings.borrow_mut().push(msg);
    }

    /// Replace the range the next read-side translator consumes - the port's
    /// equivalent of handing `theProgress` (or a parent scope's `Next()`) to
    /// `StepToTopoDS_Translate{Shell,Solid}::Init` / `Builder::Init`.
    pub(in crate::step) fn set_progress(&self, range: occt_core::message::ProgressRange) {
        *self.progress.borrow_mut() = range;
    }

    /// Open a `Message_ProgressScope` over the current range.
    ///
    /// The scope is returned detached from the `RefCell` borrow, so nested
    /// resolves can still [`Self::set_progress`] a sub-range while the parent
    /// scope is alive - exactly the parent-then-child structure of the `.cxx`
    /// (`StepToTopoDS_Builder.cxx:355` `aPS(aPSRoot.Next(), ...)`).
    pub(in crate::step) fn progress_scope(
        &self,
        the_name: Option<&str>,
        the_max: f64,
    ) -> occt_core::message::ProgressScope {
        let range = self.progress.borrow();
        occt_core::message::ProgressScope::new(&range, the_name, the_max, false)
    }

    /// Effective length factor (`units_override` or file-wide).
    pub(in crate::step) fn length_factor_of(&self) -> f64 {
        self.units_override
            .borrow()
            .map(|(l, _, _)| l)
            .unwrap_or(self.length_factor)
    }

    /// Effective plane-angle factor (`units_override` or file-wide).
    pub(in crate::step) fn plane_angle_factor_of(&self) -> f64 {
        self.units_override
            .borrow()
            .map(|(_, a, _)| a)
            .unwrap_or(self.plane_angle_factor)
    }

    /// `STEPControl_ActorRead::myPrecision`: the representation being
    /// transferred's own `PrepareUnits` latch
    /// (`STEPControl_ActorRead.cxx:2370-2384`), else the file-wide seed.
    ///
    /// OCCT keeps one `myPrecision` member on the actor and rewrites it on
    /// every `PrepareUnits` (`cxx:2371-2384`), i.e. once per representation
    /// (`cxx:1014`). `TransferShape` reads it right after that
    /// (`cxx:1145`, `:1938`, `:2147`), so a part of an assembly is healed at
    /// *its* representation's uncertainty (end4.stp: `0.0508` on the part
    /// contexts vs `2.E-005` on the top-level assembly), not at the root's.
    pub(in crate::step) fn precision(&self) -> f64 {
        self.units_override
            .borrow()
            .map(|(_, _, p)| p)
            .unwrap_or(self.file_precision)
    }

    /// `ShapeFix_Shape` parameters for the representation being transferred:
    /// the DE bag seed with `Tolerance3d` / `MaxTolerance3d` replaced by what
    /// `XSAlgo_ShapeProcessor::SetParameter("FixShape.Tolerance3d", myPrecision)`
    /// (`ActorRead.cxx:1145`, `:1938`, `:2147`) hands `ProcessShape`, and
    /// `myMaxTol = max(myPrecision, read.maxprecision.val)` (`cxx:2384`).
    pub(in crate::step) fn heal_parameters(&self) -> occt_topo::shhealing::ShapeFixParameters {
        let mut p = self.shape_fix_parameters.clone();
        p.tolerance_3d = self.precision();
        p.max_tolerance_3d = self.shape_fix_parameters.max_tolerance_3d.max(p.tolerance_3d);
        if std::env::var_os("ZZ_HEAL").is_some() {
            eprintln!(
                "ZZ_HEAL tol3d={:.9e} maxtol3d={:.9e}",
                p.tolerance_3d, p.max_tolerance_3d
            );
        }
        p
    }

    /// `PrepareUnits` switch for one representation context
    /// (`STEPControl_ActorRead.cxx:2286-2384`, called at `cxx:1014`).
    pub(in crate::step) fn prepare_units_for_rep(&self, rep_id: usize) {
        use crate::step::construct::{context_has_guac, UnitContext};
        use crate::step::dim_tol::parse_util::opt_ref;
        let Some(rec) = self.records.get(&rep_id) else {
            return;
        };
        // ContextOfItems = third attribute (`name, items, context`).
        let Some(ctx_fid) = opt_ref(rec.args.get(2).map(String::as_str)) else {
            return;
        };
        let Some(ctx_rec) = self.records.get(&ctx_fid) else {
            return;
        };
        let mut my_unit = UnitContext::default();
        let mut factors: Option<(f64, f64)> = None;
        if context_has_guac(ctx_rec) {
            let cascade = 1.0_f64;
            if my_unit.compute_factors_context(self.records, ctx_fid, cascade) != 0 {
                return;
            }
            factors = Some((my_unit.length_factor(), my_unit.plane_angle_factor()));
        }
        // `cxx:2361-2384`: `myPrecision` is latched whether or not the context
        // carries a GUAC; without a length uncertainty the actor falls back to
        // `read.precision.val` (`cxx:2378-2383`).
        let _ = my_unit.compute_tolerance(self.records, ctx_fid);
        let precision = if crate::step::transfer::units::READ_PRECISION_MODE == 1 {
            crate::step::transfer::units::READ_PRECISION_VAL
        } else if my_unit.has_uncertainty() {
            my_unit.uncertainty() * my_unit.length_factor()
        } else {
            crate::step::transfer::units::READ_PRECISION_VAL
        };
        let (length_factor, plane_angle_factor) = factors
            .unwrap_or((self.length_factor, self.plane_angle_factor));
        *self.units_override.borrow_mut() =
            Some((length_factor, plane_angle_factor, precision));
    }

    pub(in crate::step) fn clear_units_override(&self) {
        *self.units_override.borrow_mut() = None;
    }

    /// The `ShapeBuild_ReShape` handle of the `FixShape` pass currently running
    /// (`ShapeFix_Shape::myContext`), or `None` when a face is resolved outside
    /// a shell/solid (no shared pass to take part in).
    ///
    /// `ShapeFix_Shape` hands one `ShapeBuild_ReShape` to every face of a pass
    /// (`ShapeFix_Shape.cxx:75`, `ShapeFix_Shell.cxx:108`,
    /// `ShapeFix_Face.cxx:379`) and closes it with `myResult = Context()->Apply(S)`
    /// (`ShapeFix_Shape.cxx:257`), so a face fix that splits/rebuilds an edge is
    /// substituted on the *neighboring* faces too. Sharing is therefore what
    /// keeps one `TopoDS_Edge` TShape per geometric edge: without it the seam
    /// rebuild of one face leaves a coincident duplicate edge beside the
    /// neighbor's, and BRepMesh discretizes the two independently (T-junctions).
    ///
    /// ALWAYS ON (2026-10-07). The pass used to sit behind an `OCCT_SHARED_HEAL`
    /// switch while it was unverified; it is now the only path, because OCCT has
    /// no such switch. Verified this round on the 23-model gate table plus the
    /// eight `data/occ` models:
    ///  * T0M open edges (edges used by one triangle, welded at 1e-6) 3643 -> 250
    ///    (OCCT reference 4); model edges 5005 -> 4437 with single-pcurve edges
    ///    1298 -> 78 (the remaining pairs are the genuinely unshared STEP edges).
    ///  * a3n00 open edges 571 -> 0 (OCCT 0); acs10 646 -> 4 (OCCT 0).
    ///  * All 15 `data/step` exports are byte-identical to the previous default.
    ///  * `step_obj_gates` 4 passed; mesh areas move toward OCCT (T0M 192654.648 ->
    ///    192654.622 vs OCCT 192658.641).
    pub(in crate::step) fn current_heal_context(
        &self,
    ) -> Option<occt_topo::shape_fix_compose_shell::SharedReShape> {
        self.heal_context.borrow().last().cloned()
    }

    /// `ShapeFix_Shape::Perform`'s shape scope: `FromSTEP.exec.op` = `FixShape`
    /// (`STEPControl_Controller.cxx:201`) runs `ShapeFix_Shape` once per
    /// transferred root with a single `ShapeBuild_ReShape`
    /// (`ShapeFix_Shape.cxx:75`), and the pass ends with
    /// `myResult = Context()->Apply(S)` (`cxx:257`) - the substitution of every
    /// sub-shape a face fix recorded, including on the faces it did not touch.
    /// Returns the owned context to `Apply` when this call opened the pass.
    pub(super) fn open_heal_context(
        &self,
    ) -> Option<occt_topo::shape_fix_compose_shell::SharedReShape> {
        // See `current_heal_context`: the shared `FixShape` context is the only
        // path (OCCT has no switch for it).
        if self.heal_context.borrow().is_empty() {
            let ctx = occt_topo::shape_fix_compose_shell::SharedReShape::new();
            // `ShapeFix_Shape::Init` (`ShapeFix_Shape.cxx:73-78`): the fixer's
            // own `ShapeBuild_ReShape` runs with `ModeConsiderLocation() = true`,
            // so a substitution recorded for a sub-shape at one location also
            // replaces the same `TShape` at every other location. The STEP
            // assembly reader hands the heal pass located instances of shared
            // part TShapes; without this flag a vertex copied for one instance
            // leaves the other instance's edges on the original vertex and the
            // read grows an extra vertex per touched junction (Honda: 14890 vs
            // OCCT 14889 on the written file).
            ctx.set_mode_consider_location(true);
            // `nbTPitems = TP->NbMapped()` is read before the root transfers
            // (`STEPControl_ActorRead.cxx:1785`, `:2106`); the heal's items are
            // whatever the pass adds to the binder map. The positional count
            // is O(1); the closing merge then walks only
            // `nbTPitems+1 .. NbMapped()` (`XSAlgo_ShapeProcessor.cxx:141`).
            let t_base = std::time::Instant::now();
            let baseline = self.shape_cache_order.borrow().len();
            if phase_on() {
                eprintln!(
                    "PHASE heal-open item#{} baseline={:.3}s cache={}",
                    current_item(),
                    t_base.elapsed().as_secs_f64(),
                    baseline
                );
            }
            self.heal_context.borrow_mut().push(ctx.clone());
            self.heal_baseline.borrow_mut().push(baseline);
            Some(ctx)
        } else {
            None
        }
    }

    /// Closes the pass opened by `open_heal_context`: pops the handle and
    /// materialises the substitutions on the shape (`ShapeFix_Shape.cxx:257`),
    /// then runs the rest of `ShapeFix_Shape::Perform`'s tail on the root -
    /// `SameParameter` (`cxx:259-261`) and `FixVertexTolerance` (`cxx:267-291`)
    /// - and the closing `Context()->Apply` (`cxx:294`).
    ///
    /// Both tails sit behind `NeedFix`; `ShapeFixShapeModes::step_reader()`
    /// carries the two STEP keys (`STEPControl_Controller.cxx:211`, `:259`),
    /// both `-1`, so each stage still runs.
    pub(super) fn close_heal_context(
        &self,
        owned: &Option<occt_topo::shape_fix_compose_shell::SharedReShape>,
        shape: TopoShape,
    ) -> TopoShape {
        let params = self.heal_parameters();
        let modes = occt_topo::shhealing::ShapeFixShapeModes::from_parameters(&params);
        let baseline = if owned.is_some() {
            self.heal_baseline.borrow().last().cloned()
        } else {
            None
        };
        match self.pop_heal_context(owned) {
            // cxx:257: myResult = Context()->Apply(S)
            Some(mut ctx) => {
                let phase = phase_on();
                let t_all = std::time::Instant::now();
                let mut result = ctx.apply(&shape);
                let d_apply1 = t_all.elapsed().as_secs_f64();
                let t_vpos = std::time::Instant::now();
                if modes.need_fix_vertex_position() {
                    occt_topo::shhealing::fix_vertex_position(
                        &mut result,
                        params.tolerance_3d,
                        &mut ctx,
                    );
                }
                let d_vpos = t_vpos.elapsed().as_secs_f64();
                // cxx:259-261 `NeedFix(myFixSameParameterMode)`:
                // `ShapeFix_Shape::SameParameter(shape, false, ...)`
                // (`cxx:307-311`) is `ShapeFix::SameParameter(sh, enforce, 0.0)`.
                let t_same = std::time::Instant::now();
                if modes.need_fix_same_parameter() {
                    occt_topo::shhealing::shape_fix_same_parameter(&result, false, 0.0);
                }
                let d_same = t_same.elapsed().as_secs_f64();
                // cxx:267-291 `NeedFix(myFixVertexTolMode)`.
                let t_vtol = std::time::Instant::now();
                if modes.need_fix_vertex_tol() {
                    occt_topo::shhealing::fix_vertex_tolerances_after_same_parameter(
                        &result, &mut ctx,
                    );
                }
                let d_vtol = t_vtol.elapsed().as_secs_f64();
                // cxx:294.
                let t_apply2 = std::time::Instant::now();
                result = ctx.apply(&result);
                let d_apply2 = t_apply2.elapsed().as_secs_f64();
                // `ShapeProcess_OperLibrary`'s `fixshape` arm ends with
                // `ctx->RecordModification(sfs->Context(), msg);
                // ctx->SetResult(result);` (`ShapeProcess_OperLibrary.cxx:891-897`),
                // and `STEPControl_ActorRead::TransferShape` follows the whole
                // `ProcessShape` with `aShapeProcessor.MergeTransferInfo(TP,
                // nbTPitems)` (`STEPControl_ActorRead.cxx:1941-1942`): the
                // heal's substitutions are replayed onto the transfer binders,
                // i.e. onto `shape_cache`.
                let t_record = std::time::Instant::now();
                let map = occt_topo::shape_process::record_modification(&shape, &result, &mut ctx);
                let d_record = t_record.elapsed().as_secs_f64();
                let t_merge = std::time::Instant::now();
                self.merge_transfer_info(&map, baseline.as_ref());
                if phase {
                    eprintln!(
                        "PHASE heal item#{} apply1={:.3}s vpos={:.3}s same={:.3}s vtol={:.3}s apply2={:.3}s record={:.3}s merge={:.3}s total={:.3}s map={} cache={}",
                        current_item(),
                        d_apply1,
                        d_vpos,
                        d_same,
                        d_vtol,
                        d_apply2,
                        d_record,
                        t_merge.elapsed().as_secs_f64(),
                        t_all.elapsed().as_secs_f64(),
                        map.len(),
                        self.shape_cache.borrow().len()
                    );
                }
                result
            }
            None => shape,
        }
    }

    /// `XSAlgo_ShapeProcessor::MergeTransferInfo` (`XSAlgo_ShapeProcessor.cxx:
    /// 200-214` -> `MergeShapeTransferInfo` `cxx:133-197`) against the port's
    /// binders: the entities this root bound are rebound to the shape the
    /// healing substituted for it, exactly as `aShapeBinder->SetResult(...)`
    /// does in OCCT. `step::read_colors` then resolves a styled item's
    /// `ADVANCED_FACE` to the face that is really inside the model.
    ///
    /// The walk is the `cxx:141` positional loop `nbTPitems+1 .. NbMapped()`,
    /// i.e. only the items mapped during this transfer: [`baseline`] is the
    /// `nbTPitems` count, so the cost is the size of one root's bindings
    /// rather than the whole file's.
    fn merge_transfer_info(
        &self,
        map: &occt_topo::shape_process::ShapeProcessMap,
        baseline: Option<&usize>,
    ) {
        if map.is_empty() {
            return; // `cxx:140-143`.
        }
        let start = baseline.copied().unwrap_or(0);
        let ids: Vec<usize> = self.shape_cache_order.borrow()[start..].to_vec();
        for id in ids {
            let original = match self.shape_cache.borrow().get(&id) {
                Some(s) => s.clone(),
                None => continue,
            };
            if let Some(rebound) = map.transferred(&original) {
                // `aShapeBinder->SetResult(...)` rebinds an already bound key:
                // `bind_shape` keeps its position in the bind log.
                self.bind_shape(id, rebound);
            }
        }
    }

    pub(super) fn pop_heal_context(
        &self,
        owned: &Option<occt_topo::shape_fix_compose_shell::SharedReShape>,
    ) -> Option<occt_topo::shape_fix_compose_shell::SharedReShape> {
        if owned.is_some() {
            self.heal_baseline.borrow_mut().pop();
            self.heal_context.borrow_mut().pop()
        } else {
            None
        }
    }
}
