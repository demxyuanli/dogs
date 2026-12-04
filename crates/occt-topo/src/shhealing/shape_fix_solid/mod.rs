//! `ShapeFix_Solid` (`ShapeFix_Solid.cxx`, ~749 lines).
//!
//! `Perform` (`cxx:460-643`) walks shells with `ShapeFix_Shell`, then the
//! single-shell `SolidFromShell` arm (`cxx:520-570`, `:655-702`) or the
//! multi-shell `CreateSolids` arm (`cxx:577-640` / [`create_solids`]).

mod create_solids;

pub use create_solids::{create_solids, replace_multi_shell};

use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::brep_class3d::SolidClassifier;
use crate::builder::TopoBuilder;
use crate::fclass2d::FaceState;
use crate::shape::{Shell, Solid, TopoShape};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_fix_shell::{
    fix_solid_from_one_shell, ShapeFixShell, SolidFromOneShellResult,
};
use crate::shhealing::shape_fix_shape_modes::ShapeFixSolidModes;
use crate::shhealing::ShapeFixParameters;
use crate::topo_tools::explorer_shapes;

// Diagnostic only (DOGS_FIX_TIME): `ShapeFix_Solid::Perform` (`cxx:460-643`)
// splits into the shell loop (`cxx:488-501`), the single-shell
// `SolidFromShell` arm (`cxx:520-570`) or the multi-shell `CreateSolids` arm
// (`cxx:577-640`), and the trailing `Context()->Apply` (`cxx:642-643`).
mod sfso_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(super) static N: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_SHELLS: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_ARM: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_TAIL: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_PRE: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_TOTAL: AtomicU64 = AtomicU64::new(0);

    pub(super) fn add(c: &AtomicU64, t: std::time::Instant) {
        c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }

    pub(super) fn dump() {
        if !crate::debug_flags::do_s_fix_time() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "DOGS_FIXSO ngon={} pre={:.2}s shells={:.2}s arm={:.2}s tail={:.2}s total={:.2}s",
            N.load(Ordering::Relaxed),
            s(&T_PRE),
            s(&T_SHELLS),
            s(&T_ARM),
            s(&T_TAIL),
            s(&T_TOTAL)
        );
    }
}

/// Print the `ShapeFix_Solid::Perform` stage totals.
pub fn dump_fix_solid_time() {
    sfso_time::dump();
}

/// `ShapeFix_Solid` (`ShapeFix_Solid.hxx`).
pub struct ShapeFixSolid {
    /// `myShape`.
    shape: Option<TopoShape>,
    /// `mySolid`.
    solid: Option<TopoShape>,
    /// `ShapeFix_Root::myContext`.
    context: SharedReShape,
    /// Aggregated `ShapeExtend` status bits.
    status: i32,
    /// Mode fields (`ShapeFix_Solid.hxx:109-111`).
    pub modes: ShapeFixSolidModes,
    /// `myFixShell`.
    pub fix_shell: ShapeFixShell,
    /// `ShapeFix_Root::Precision`.
    precision: f64,
    /// `ShapeFix_Root::MinTolerance`.
    min_tol: f64,
    /// `ShapeFix_Root::MaxTolerance`.
    max_tol: f64,
}

impl Default for ShapeFixSolid {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixSolid {
    /// `ShapeFix_Solid()` (`cxx:52-59`).
    pub fn new() -> Self {
        Self {
            shape: None,
            solid: None,
            context: SharedReShape::new(),
            status: SHAPEEXTEND_OK,
            modes: ShapeFixSolidModes::default(),
            fix_shell: ShapeFixShell::new(),
            precision: CONFUSION,
            min_tol: CONFUSION,
            max_tol: CONFUSION,
        }
    }

    /// Construct from a `DE_ShapeFixParameters` bag.
    pub fn with_parameters(parameters: &ShapeFixParameters) -> Self {
        let mut s = Self::new();
        s.modes = ShapeFixSolidModes::from_parameters(parameters);
        s.precision = parameters.tolerance_3d;
        s.min_tol = parameters.min_tolerance_3d;
        s.max_tol = parameters.max_tolerance_3d;
        s.fix_shell.modes =
            crate::shhealing::shape_fix_shape_modes::ShapeFixShellModes::from_parameters(
                parameters,
            );
        s.fix_shell.fix_face.precision = parameters.tolerance_3d;
        s.fix_shell.fix_face.max_tol = parameters.max_tolerance_3d;
        s.fix_shell.fix_face.modes =
            crate::shhealing::shape_fix_face::ShapeFixFaceModes::from_parameters(parameters);
        // `sfs->FixWireTool()` is the *same* `ShapeFix_Wire` the face tool uses:
        // `ShapeFix_Shape.lxx:45-48` walks
        // `myFixSolid->FixShellTool()->FixFaceTool()->FixWireTool()`, and
        // `ShapeFix_Face::FixWireTool()` returns `myFixWire`
        // (`ShapeFix_Face.lxx:116-119`), which `ShapeFix_Face::Perform` adopts as
        // `theAdvFixWire` (`ShapeFix_Face.cxx:349`). So
        // `ShapeProcess_OperLibrary.cxx:858` (`sfw->FixSameParameterMode() =
        // ctx->IntegerVal("FixEdgeSameParameterMode", -1)`) does reach the face's
        // wire rounds: with the `DE_ShapeFixParameters` default
        // `FixEdgeSameParameterMode = FixMode::NotFix` (`hxx:76`) the STEP/IGES
        // readers keep `FixEdgeCurves`' pcurve re-projection off, and the STEP
        // transfer's pcurve endpoints stay exactly coincident
        // (`ShapeAnalysis_Wire::CheckLacking` then finds no 2D gap). Leaving the
        // naked `ClearModes()` default `-1` here re-projects the pcurves and makes
        // `FixLacking` insert degenerated edges on BSpline faces.
        s.fix_shell.fix_face.wire_modes =
            crate::shhealing::WireFixModes::from_parameters(parameters);
        s
    }

    /// `Init(solid)` (`cxx:75-83`).
    pub fn init(&mut self, s: &TopoShape) {
        self.solid = Some(s.clone());
        self.shape = Some(s.clone());
        self.status = SHAPEEXTEND_OK;
    }

    /// `SetContext`.
    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.context = ctx;
    }

    /// Shared reshape context.
    pub fn context(&self) -> SharedReShape {
        self.context.clone()
    }

    /// `FixShellTool()` (`ShapeFix_Solid.lxx`).
    pub fn fix_shell_tool(&mut self) -> &mut ShapeFixShell {
        &mut self.fix_shell
    }

    pub fn set_fix_shell_mode(&mut self, m: i32) {
        self.modes.fix_shell_mode = m;
    }

    pub fn set_create_open_solid_mode(&mut self, m: bool) {
        self.modes.create_open_solid_mode = m;
    }

    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }

    /// `Shape()` (`cxx:648-651`).
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `Solid()` (`cxx:714-717`).
    pub fn solid(&self) -> Option<&TopoShape> {
        self.solid.as_ref()
    }

    /// `SetPrecision` (`cxx:729-733`).
    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
        if self.max_tol < preci {
            self.max_tol = preci;
        }
        if self.min_tol > preci {
            self.min_tol = preci;
        }
        self.fix_shell.fix_face.precision = preci;
    }

    /// `SetMinTolerance` (`cxx:737-741`).
    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.min_tol = mintol;
    }

    /// `SetMaxTolerance` (`cxx:745-749`).
    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.max_tol = maxtol;
        self.fix_shell.fix_face.max_tol = maxtol;
    }

    /// `Perform` (`cxx:460-643`).
    pub fn perform(&mut self) -> bool {
        let ft = crate::debug_flags::do_s_fix_time();
        let t_all = std::time::Instant::now();
        let Some(my_shape) = self.shape.clone() else {
            return false;
        };
        let mut status = false;
        self.status = SHAPEEXTEND_OK;

        // `cxx:464-468`.
        let t_pre = std::time::Instant::now();
        self.fix_shell.set_context(self.context.clone());

        let s = self.context.apply(&my_shape);

        // `cxx:474-478`.
        let a_nb_shells = explorer_shapes(&s, ShapeType::Shell).len() as i32;
        if ft {
            sfso_time::add(&sfso_time::T_PRE, t_pre);
        }

        let mut nb_shells = 0i32;
        let t_shells = std::time::Instant::now();
        if self.modes.need_fix_shell() {
            // `cxx:488-501`.
            for sh in explorer_shapes(&s, ShapeType::Shell) {
                let t_sh = std::time::Instant::now();
                self.fix_shell.init(&sh);
                if self.fix_shell.perform() {
                    status = true;
                    self.status |= SHAPEEXTEND_DONE1;
                }
                if crate::debug_flags::record_phase() {
                    eprintln!(
                        "PHASE solid-shellfix faces={} {:.3}s",
                        explorer_shapes(&sh, ShapeType::Face).len(),
                        t_sh.elapsed().as_secs_f64()
                    );
                }
                nb_shells += self.fix_shell.nb_shells();
            }
        } else {
            nb_shells = a_nb_shells;
        }
        if ft {
            sfso_time::add(&sfso_time::T_SHELLS, t_shells);
        }

        // `cxx:514-518`.
        if !self.modes.need_fix_shell_orientation() {
            let applied = self.context.apply(&my_shape);
            self.shape = Some(applied);
            if ft {
                let n = sfso_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                sfso_time::add(&sfso_time::T_TOTAL, t_all);
                if n % 50 == 0 {
                    sfso_time::dump();
                }
            }
            return status;
        }

        let t_arm = std::time::Instant::now();
        let _bs_arm = occt_geom2d::bspline_curve::bs_time::enter(
            occt_geom2d::bspline_curve::bs_time::CREATE_SOLIDS,
        );
        if nb_shells == 1 {
            if crate::debug_flags::record_phase() {
                eprintln!("PHASE solid-arm one-shell");
            }
            // `cxx:520-575` via [`fix_solid_from_one_shell`].
            let tmp_shape = self.context.apply(&my_shape);
            let shells = explorer_shapes(&tmp_shape, ShapeType::Shell);
            if let Some(shell) = shells.first() {
                match fix_solid_from_one_shell(
                    &tmp_shape,
                    shell,
                    &mut self.context,
                    self.modes.create_open_solid_mode,
                ) {
                    SolidFromOneShellResult::OrientationFixed => {
                        self.status |= SHAPEEXTEND_DONE2;
                    }
                    SolidFromOneShellResult::OpenShellReplaced => {
                        status = true;
                        self.status |= SHAPEEXTEND_DONE3;
                    }
                    SolidFromOneShellResult::Unchanged => {}
                }
            }
            self.solid = Some(self.context.apply(&tmp_shape));
        } else {
            // `cxx:577-640`: only set mySolid when CreateSolids succeeds.
            if crate::debug_flags::record_phase() {
                eprintln!("PHASE solid-arm multi-shell nb={nb_shells}");
            }
            let a_res_shape = self.context.apply(&my_shape);
            if replace_multi_shell(
                &a_res_shape,
                &mut self.context,
                self.modes.create_open_solid_mode,
            ) {
                self.solid = Some(self.context.apply(&a_res_shape));
            }
        }

        // `cxx:642-643`.
        let t_tail = std::time::Instant::now();
        drop(_bs_arm);
        let applied = self.context.apply(&my_shape);
        self.shape = Some(applied);
        if ft {
            sfso_time::add(&sfso_time::T_ARM, t_arm);
            sfso_time::add(&sfso_time::T_TAIL, t_tail);
            let n = sfso_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            sfso_time::add(&sfso_time::T_TOTAL, t_all);
            if n % 50 == 0 {
                sfso_time::dump();
            }
        }
        status
    }

    /// `SolidFromShell` (`cxx:655-702`).
    pub fn solid_from_shell(&mut self, shell: &Shell) -> Solid {
        let sh = shell.0.clone();
        if !sh.free() {
            sh.set_free(true);
        }
        let builder = TopoBuilder::new();
        let mut solid = builder.make_solid(&[Shell(sh)]);
        let mut sc = SolidClassifier::new();
        sc.load(solid.0.clone());
        sc.perform_infinite_point(CONFUSION);
        if sc.state() == FaceState::In {
            let mut rev = shell.0.clone();
            if !rev.free() {
                rev.set_free(true);
            }
            rev.reverse();
            solid = builder.make_solid(&[Shell(rev)]);
            self.status |= SHAPEEXTEND_DONE2;
        }
        solid
    }
}
