//! Single entry point for the diagnostic switches that live in the environment.
//!
//! The probes are compiled in unconditionally and some are consulted from hot
//! paths: every mesh node registration, every STEP entity translated.
//! `std::env::var` reaches the process environment on every call (on Windows
//! that is `GetEnvironmentVariableW`), so a probe check inside a per-edge or
//! per-node loop costs more than the code it guards. Boolean switches are
//! resolved once, on their first query, and reused afterwards.
//!
//! Diagnostics are enabled through the process environment before the run
//! starts; no library code sets these names at run time. Value-carrying probes
//! (a face index, an output path) use [`value`], which is not cached because
//! the value, not just its presence, is the input.

use std::sync::OnceLock;

/// Presence check for a value-carrying diagnostic (`None` when unset).
pub fn value(name: &str) -> Option<String> {
    std::env::var(name).ok()
}

/// Current face / stage tag for the `POSTDUMP` lines. Set by the mesh
/// pipeline (base pass, then each deflection-control insertion round) so the
/// interleaved per-vertex verdicts can be attributed to one stage.
pub static POST_STAGE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub fn set_post_stage(v: usize) {
    POST_STAGE.store(v, std::sync::atomic::Ordering::Relaxed);
}

pub fn post_stage() -> usize {
    POST_STAGE.load(std::sync::atomic::Ordering::Relaxed)
}

/// Current face index for the `POSTDUMP` lines (see [`set_post_stage`]).
pub static POST_FACE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

pub fn set_post_face(v: usize) {
    POST_FACE.store(v, std::sync::atomic::Ordering::Relaxed);
}

pub fn post_face() -> usize {
    POST_FACE.load(std::sync::atomic::Ordering::Relaxed)
}

macro_rules! flag {
    ($(#[$meta:meta])* $name:ident => $env:literal) => {
        $(#[$meta])*
        pub fn $name() -> bool {
            static ON: OnceLock<bool> = OnceLock::new();
            *ON.get_or_init(|| std::env::var($env).is_ok())
        }
    };
}

flag! {
    /// `DELREGSKEL` — mesh link registration skeleton dump
    /// (`NodeInsertionMeshAlgo::initDataStructure`).
    del_reg_skel => "DELREGSKEL"
}

flag! {
    /// `PREDCDUMP` — the triangulation the deflection control starts from
    /// (probe counterpart: `OCCTDC POST_INSERT`).
    pre_dc_dump => "PREDCDUMP"
}

flag! {
    /// `POSTDUMP` — one line per face with the final mesh size the export
    /// pipeline commits (`collectTriangles`: poly nodes / domain triangles).
    /// Counterpart of the probe's `FSTAT_OCC face= nodes= triangles=`.
    post_dump => "POSTDUMP"
}

flag! {
    /// `ZZSTEP_DBG` — STEP read node/record dump (`step/read_geometry.rs`).
    zzstep_dbg => "ZZSTEP_DBG"
}

flag! {
    /// `IGES_TRACE` — IGES read/write trace channel.
    iges_trace => "IGES_TRACE"
}

flag! {
    /// `IGES_TRACE_FACE` — IGES face-level trace channel.
    iges_trace_face => "IGES_TRACE_FACE"
}

flag! {
    /// `IGES_TRACE_WIRE` — IGES wire-level trace channel.
    iges_trace_wire => "IGES_TRACE_WIRE"
}

flag! {
    /// `IGES_TRACE_GROUP` — IGES group-level trace channel.
    iges_trace_group => "IGES_TRACE_GROUP"
}

flag! {
    /// `MBDIAG` — mesh builder diagnostics (`incremental_mesh/discret_root.rs`).
    mbdiag => "MBDIAG"
}

flag! {
    /// `DCDBG` — deflection-control diagnostics.
    dc_dbg => "DCDBG"
}

flag! {
    /// `DCDBGCTRL` — deflection-control post-process diagnostics.
    dc_dbg_ctrl => "DCDBGCTRL"
}

flag! {
    /// `SWEEP_DBG` — sweep diagnostics.
    sweep_dbg => "SWEEP_DBG"
}

flag! {
    /// `SHELLDBG` — shell check diagnostics.
    shell_dbg => "SHELLDBG"
}

flag! {
    /// `WDBGNEW` — wire building diagnostics.
    wire_dbg_new => "WDBGNEW"
}

flag! {
    /// `CONE_DBG` — cone fillet surface diagnostics.
    cone_dbg => "CONE_DBG"
}

flag! {
    /// `CLSWIRE` — 2D classifier wire registration dump.
    cls_wire => "CLSWIRE"
}

flag! {
    /// `CLSNODE` — 2D classifier node verdict dump.
    cls_node => "CLSNODE"
}

flag! {
    /// `BPUV` — boundary pcurve UV dump.
    bpuv => "BPUV"
}

flag! {
    /// `DELADDT` — Delaun vertex insertion dump.
    del_addt => "DELADDT"
}

flag! {
    /// `LENSDBG` — splitter edge-length dump.
    lens_dbg => "LENSDBG"
}

flag! {
    /// `SWEEP_FACE` — per-face sweep diagnostics.
    sweep_face => "SWEEP_FACE"
}

flag! {
    /// `PC2D` — pcurve discretization dump.
    pc2d => "PC2D"
}

flag! {
    /// `PCDEF` — pcurve deflection dump.
    pc_def => "PCDEF"
}

flag! {
    /// `PCW` — pcurve walk dump.
    pcw => "PCW"
}

flag! {
    /// `NURBSGRID` — NURBS splitter interval grid dump.
    nurbs_grid => "NURBSGRID"
}

flag! {
    /// `SPLITDBG` — splitter parameter interval dump.
    split_dbg => "SPLITDBG"
}

flag! {
    /// `PCSET` — pcurve registration dump.
    pc_set => "PCSET"
}

flag! {
    /// `PCS2DBG` — seam pcurve pair registration dump.
    pc_s2d => "PCS2DBG"
}

flag! {
    /// `ZZ_SIWIRE` — `ShapeFix_Wire` second-round self-intersection trace.
    zz_siwire => "ZZ_SIWIRE"
}

flag! {
    /// `ZZ_SI` — single-edge self-intersection trace.
    zz_si => "ZZ_SI"
}

flag! {
    /// `ZZ_SITR` — `FixIntersectingEdges` per-intersection trace.
    zz_sitr => "ZZ_SITR"
}

flag! {
    /// `ZZ_IE_CTX` — enable the `FixIntersectingEdges` context copy arm.
    zz_ie_ctx => "ZZ_IE_CTX"
}

flag! {
    /// `ZZ_IE_COPY` — `FixIntersectingEdges` context copy trace.
    zz_ie_copy => "ZZ_IE_COPY"
}

flag! {
    /// `ZZ_VOU` — `ShapeAnalysis_Surface` UV-from-extrema / UVFromIso trace.
    zz_vou => "ZZ_VOU"
}

/// `ZZ_VOU_P` — the point filter of the `ZZ_VOU` trace lines, parsed once.
///
/// Outer `None`: the variable is unset, so every line is traced. `Some(None)`:
/// set but not three comma-separated numbers, so no line matches.
/// `Some(Some(_))`: the point a line must be within `1e-6` of.
pub fn zz_vou_p() -> Option<Option<[f64; 3]>> {
    static P: OnceLock<Option<Option<[f64; 3]>>> = OnceLock::new();
    *P.get_or_init(|| {
        let raw = std::env::var("ZZ_VOU_P").ok()?;
        let mut it = raw.split(',').filter_map(|s| s.trim().parse::<f64>().ok());
        Some(match (it.next(), it.next(), it.next()) {
            (Some(x), Some(y), Some(z)) => Some([x, y, z]),
            _ => None,
        })
    })
}

/// `ZZ_VOU` enabled *and* this point passing its `ZZ_VOU_P` filter. Both
/// halves are cached: the probes are consulted per projector sample.
pub fn zz_vou_hit(x: f64, y: f64, z: f64) -> bool {
    if !zz_vou() {
        return false;
    }
    match zz_vou_p() {
        None => true,
        Some(None) => false,
        Some(Some([px, py, pz])) => {
            (x - px).abs() < 1e-6 && (y - py).abs() < 1e-6 && (z - pz).abs() < 1e-6
        }
    }
}

flag! {
    /// `DOGS_FIX_TIME` — `ShapeFix_Face` / `ShapeFix_Wire` stage timers.
    do_s_fix_time => "DOGS_FIX_TIME"
}

flag! {
    /// `DOGS_PCCHECK_TIME` — pcurve projection stage timers.
    do_s_pccheck_time => "DOGS_PCCHECK_TIME"
}

flag! {
    /// `DOGS_PCCHK_TRACE` — CheckPCurves trace channel.
    do_s_pcchk_trace => "DOGS_PCCHK_TRACE"
}

flag! {
    /// `DOGS_LACKING_TRACE` — `ShapeFix_Wire::FixLacking` trace channel.
    do_s_lacking_trace => "DOGS_LACKING_TRACE"
}

flag! {
    /// `DOGS_DEGEN_TRACE` — `ShapeFix_Wire::FixDegenerated` trace channel.
    do_s_degen_trace => "DOGS_DEGEN_TRACE"
}

flag! {
    /// `DOGS_SHIFT_TRACE` — `ShapeFix_Wire` shifted-wire trace channel.
    do_s_shift_trace => "DOGS_SHIFT_TRACE"
}

flag! {
    /// `DOGS_CHECKSP_TRACE` — `ShapeFix_Wire::CheckSameParameter` trace.
    do_s_checksp_trace => "DOGS_CHECKSP_TRACE"
}

flag! {
    /// `DOGS_SPLIT_TRACE` — `ShapeFix_Face` split-face trace channel.
    do_s_split_trace => "DOGS_SPLIT_TRACE"
}

flag! {
    /// `DOGS_IGES_MERGE_TRACE` — `ShapeFix_Edge` IGES merge trace channel.
    do_s_iges_merge_trace => "DOGS_IGES_MERGE_TRACE"
}

flag! {
    /// `DBGSEAM_V` — `ShapeFix_Face::FixMissingSeam` vertex trace.
    dbg_seam_v => "DBGSEAM_V"
}

flag! {
    /// `OCC_PCRANGE_TAG` — pcurve range replacement trace.
    occ_pcrange_tag => "OCC_PCRANGE_TAG"
}

flag! {
    /// `OCC_EDGE_CTX_DEBUG` — `BRepCheck` edge context trace.
    occ_edge_ctx_debug => "OCC_EDGE_CTX_DEBUG"
}

flag! {
    /// `OCC_STEP_DBG` — STEP custom-surface trace.
    occ_step_dbg => "OCC_STEP_DBG"
}

flag! {
    /// `CLS_TRACE` — 3D classifier segment trace.
    cls_trace => "CLS_TRACE"
}

flag! {
    /// `MAT2D_DEBUG` — 2D mat (mini path) trace.
    mat2d_debug => "MAT2D_DEBUG"
}

flag! {
    /// `ICF_TRACE` — `IntCurvesFace` solver trace.
    icf_trace => "ICF_TRACE"
}

flag! {
    /// `ZZ_WIRECHK` — `BRepCheck_Wire` / `BRepCheck_Face` wire trace.
    zz_wirechk => "ZZ_WIRECHK"
}

flag! {
    /// `ZZ_SB` — `BRepBuilderAPI_Sewing` splitter trace.
    zz_sb => "ZZ_SB"
}

flag! {
    /// `ZZ_FL` — `BOPAlgo_BuilderFace` fill trace.
    zz_fl => "ZZ_FL"
}

flag! {
    /// `ZZ_DEGEN` — degenerated-edge trace.
    zz_degen => "ZZ_DEGEN"
}

flag! {
    /// `DOVR` — `BRepMesh` range splitter trace.
    dovr => "DOVR"
}

flag! {
    /// `RECORD_PHASE` — per-stage timers of the shape-fix / record pipeline.
    record_phase => "RECORD_PHASE"
}

flag! {
    /// `PCSET_BT` — pcurve registration backtrace dump. Presence-only: the
    /// registry setters below check it once per registered vertex / edge / face.
    pcset_bt => "PCSET_BT"
}

flag! {
    /// `PCINIT` — pcurve range initialisation dump.
    pcinit => "PCINIT"
}

flag! {
    /// `PCREV` — reversed-pcurve skip trace.
    pcrev => "PCREV"
}

flag! {
    /// `PCREV_SKIP` — suppresses the reversed-pcurve skip trace.
    pcrev_skip => "PCREV_SKIP"
}

flag! {
    /// `PCPROJ_DBG` — `ProjectorCache` / line-pcurve trace.
    pcproj_dbg => "PCPROJ_DBG"
}

flag! {
    /// `UVISO` — `UVFromIso` candidate trace.
    uviso => "UVISO"
}

flag! {
    /// `CHKDBG` — `BRepCheck` face/edge verdict trace.
    chkdbg => "CHKDBG"
}

flag! {
    /// `UVEDGE` — `BRepTools::UVBounds` edge trace.
    uvedge => "UVEDGE"
}

flag! {
    /// `EDGEBOX` — edge bounding-box trace (`BRepBndLib`).
    edgebox => "EDGEBOX"
}

flag! {
    /// `FACEBOX` — face bounding-box trace (`BRepBndLib`).
    facebox => "FACEBOX"
}

flag! {
    /// `FG` — `GProp` face-group trace.
    fg => "FG"
}

flag! {
    /// `POSTFACE` — mesh post-face dump gate.
    postface => "POSTFACE"
}

flag! {
    /// `PREDCFACE` — deflection-control face filter.
    predcface => "PREDCFACE"
}

flag! {
    /// `PREDCSTEP` — deflection-control step filter.
    predcstep => "PREDCSTEP"
}
