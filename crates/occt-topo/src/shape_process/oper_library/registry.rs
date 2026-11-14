use super::prelude::*;
use super::operators_convert::{
    bsplinerestriction, converttobspline, directfaces, sameparam, settol, shapetobezier, splitangle,
    swepttoelem, torevol,
};
use super::operators_fix::{
    dropsmallsolids, fixfacesize, fixshape, fixwgaps, mergesmalledges, splitclosedfaces,
    splitcommonvertex, splitcontinuity, spltclosededges,
};

/// Operator function pointer matching `ShapeProcess_UOperator`.
pub type ShapeProcessOperator = fn(&mut ShapeProcessShapeContext) -> bool;

static OPERATORS: OnceLock<Mutex<HashMap<String, ShapeProcessOperator>>> = OnceLock::new();
static INIT_DONE: OnceLock<()> = OnceLock::new();

fn registry() -> &'static Mutex<HashMap<String, ShapeProcessOperator>> {
    OPERATORS.get_or_init(|| Mutex::new(HashMap::new()))
}

/// `ShapeProcess::RegisterOperator` (`ShapeProcess.cxx`).
pub fn register_operator(name: &str, op: ShapeProcessOperator) {
    if let Ok(mut map) = registry().lock() {
        map.insert(name.to_string(), op);
    }
}

/// Look up a registered operator by name.
pub fn find_operator(name: &str) -> Option<ShapeProcessOperator> {
    registry().lock().ok()?.get(name).copied()
}

/// Registered operator names (for diagnostics).
pub fn operator_names() -> Vec<String> {
    registry()
        .lock()
        .map(|m| {
            let mut names: Vec<_> = m.keys().cloned().collect();
            names.sort();
            names
        })
        .unwrap_or_default()
}

/// Run a registered operator by name.
pub fn run_operator(name: &str, ctx: &mut ShapeProcessShapeContext) -> bool {
    match find_operator(name) {
        Some(op) => op(ctx),
        None => false,
    }
}

/// `ShapeProcess_OperLibrary::Init` (`cxx:986-1013`).
pub fn init() {
    if INIT_DONE.get().is_some() {
        return;
    }
    let _ = INIT_DONE.set(());
    // `ShapeExtend::Init()` — status codec is const data; nothing to init.
    register_operator("DirectFaces", directfaces);
    register_operator("SameParameter", sameparam);
    register_operator("SetTolerance", settol);
    register_operator("SplitAngle", splitangle);
    register_operator("BSplineRestriction", bsplinerestriction);
    register_operator("ElementaryToRevolution", torevol);
    register_operator("SweptToElementary", swepttoelem);
    register_operator("SurfaceToBSpline", converttobspline);
    register_operator("ToBezier", shapetobezier);
    register_operator("SplitContinuity", splitcontinuity);
    register_operator("SplitClosedFaces", splitclosedfaces);
    register_operator("FixWireGaps", fixwgaps);
    register_operator("FixFaceSize", fixfacesize);
    register_operator("DropSmallSolids", dropsmallsolids);
    register_operator("DropSmallEdges", mergesmalledges);
    register_operator("FixShape", fixshape);
    register_operator("SplitClosedEdges", spltclosededges);
    register_operator("SplitCommonVertex", splitcommonvertex);
}
