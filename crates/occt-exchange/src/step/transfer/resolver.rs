use super::super::prelude::*;
use super::super::*;

/// Reference resolver with memoization; unknown/unsupported entities are
/// recorded as warnings and skipped.
pub(in crate::step) struct Resolver<'a> {
    pub(in crate::step) records: &'a HashMap<usize, Record>,
    /// File-wide fallback for `STEPControl_ActorRead::myPrecision`
    /// (`STEPControl_ActorRead.cxx:2370-2384`). Reaches the pcurve post-pass as
    /// `StepToTopoDS_TranslateEdgeLoop::Precision()` (`cxx:236`, `cxx:875`).
    /// While a representation is being transferred, [`Self::precision`] answers
    /// that representation's own latch from `PrepareUnits` instead; this field
    /// is what `TransferShape` seeds (`ActorRead.cxx:1934-1942`).
    pub(in crate::step) file_precision: f64,
    /// `StepData_Factors::PlaneAngleFactor()` (`StepControl_ActorRead.cxx:2347-2355`,
    /// `StepConstruct_UnitContext.cxx:439-444`): the file's plane angle unit
    /// expressed in radians. Reaches `StepToGeom::MakeConicalSurface`
    /// (`StepToGeom.cxx:1316`) and `GeomConvert_Units::DegreeToRadian`
    /// (`StepToTopoDS_TranslateEdge.cxx:579`).
    pub(in crate::step) plane_angle_factor: f64,
    /// `StepData_Factors::LengthFactor()` (`StepControl_ActorRead.cxx:2347-2355`,
    /// `StepConstruct_UnitContext.cxx:424-428`): the file's length unit expressed
    /// in the cascade unit (millimetres). `1.` for a millimetre file. Reaches
    /// every `StepToGeom::Make*` that turns a STEP coordinate, vector magnitude,
    /// radius or distance into geometry (`StepToGeom.cxx:1179`, `:1222`, `:1315`,
    /// `:1452`, `:1549`, `:1616`, `:1706`, `:1899`, `:1947`, `:2111`, `:2577`) and
    /// `GeomConvert_Units::DegreeToRadian` (`StepToTopoDS_TranslateEdge.cxx:573-580`).
    pub(in crate::step) length_factor: f64,
    /// Temporary `PrepareUnits` override
    /// (`ActorRead.cxx:2286-2384`): `(length factor, plane angle factor,
    /// myPrecision)` latched for the representation currently being
    /// transferred. When set, [`Self::length_factor_of`] /
    /// [`Self::plane_angle_factor_of`] / [`Self::precision`] answer the
    /// override instead of the file-wide values. `myPrecision` is latched on
    /// every `PrepareUnits` call (`cxx:2371-2384`), which is what
    /// `TransferShape` passes to `ProcessShape` (`cxx:1145`, `:1938`, `:2147`).
    pub(in crate::step) units_override: RefCell<Option<(f64, f64, f64)>>,
    pub(in crate::step) b: TopoBuilder,
    pub(in crate::step) shape_cache: RefCell<HashMap<usize, TopoShape>>,
    /// `StepToTopoDS_TranslateTool::Bind` for vertices: a `VERTEX_POINT` record
    /// that another record was bound onto resolves to the bound `TopoDS_Vertex`
    /// (`StepToTopoDS_TranslateEdgeLoop.cxx:384-396`, `:466-477`).
    pub(in crate::step) vertex_bind: RefCell<HashMap<usize, TopoShape>>,
    /// `StepToTopoDS_Tool` cartesian-point / PointPair maps for
    /// `TranslatePolyLoop` (`StepToTopoDS_Tool.cxx:115-171`).
    pub(in crate::step) poly_tool: RefCell<crate::step::step_to_topo_ds::Tool>,
    /// `StepToTopoDS_NMTool` (`StepToTopoDS_NMTool.cxx`) for non-manifold /
    /// I-DEAS vertex reuse in `TranslateVertex`.
    pub(in crate::step) nm_tool: RefCell<crate::step::step_to_topo_ds::NmTool>,
    /// `Message_ProgressRange theProgress` of the read-side translators.
    ///
    /// OCCT passes the range by value into `StepToTopoDS_TranslateShell::Init`
    /// (`StepToTopoDS_TranslateShell.cxx:55`, scope at `cxx:80`),
    /// `StepToTopoDS_TranslateSolid::Init` (`cxx:52`, scope at `cxx:65`),
    /// `StepToTopoDS_Builder::Init(BrepWithVoids)` (`cxx:179`, scope at
    /// `cxx:196`), `Init(FacetedBrepAndBrepWithVoids)` (`cxx:318`, scopes at
    /// `cxx:334` / `:355`), `Init(ShellBasedSurfaceModel)` (`cxx:384`, scope at
    /// `cxx:415`) and `Init(GeometricSet)` (`cxx:702`, scope at `cxx:718`).
    /// The port resolves topology through one shared [`Resolver`], so the range
    /// lives here and a parent scope hands its `Next()` down by replacing the
    /// cell before the nested resolve - the same hand-off the `.cxx` performs
    /// through the by-value parameter.
    pub(in crate::step) progress: RefCell<occt_core::message::ProgressRange>,
    pub(in crate::step) point_cache: RefCell<HashMap<usize, GpPnt>>,
    pub(in crate::step) dir_cache: RefCell<HashMap<usize, GpDir>>,
    pub(in crate::step) axis_cache: RefCell<HashMap<usize, GpAx2>>,
    pub(in crate::step) curve_cache: RefCell<HashMap<usize, Arc<dyn Curve>>>,
    pub(in crate::step) surface_cache: RefCell<HashMap<usize, Arc<dyn Surface>>>,
    pub(in crate::step) curve2d_cache: RefCell<HashMap<usize, (Arc<dyn Curve2d>, (f64, f64))>>,
    /// SURFACE_CURVE / SEAM_CURVE id → its `associated_geometry` (pcurve_or_surface)
    /// reference list, carried for the face-level pcurve association.
    pub(in crate::step) surface_curve_pcurves: RefCell<HashMap<usize, Vec<usize>>>,
    /// Edge TShape pointer → the curve entity id of its geometry (an EDGE_CURVE's
    /// `curve` attribute, which may be a SURFACE_CURVE carrying pcurves).
    pub(in crate::step) edge_curve_ref: RefCell<HashMap<usize, usize>>,
    pub(in crate::step) resolving: RefCell<HashSet<usize>>,
    pub(in crate::step) warnings: RefCell<Vec<String>>,
    pub(in crate::step) shape_fix_parameters: occt_topo::shhealing::ShapeFixParameters,
    /// `ShapeFix_Shape::myContext` (`ShapeFix_Shape.cxx:75`): the
    /// `ShapeBuild_ReShape` handle shared by every fix tool of one `FixShape`
    /// pass. `FromSTEP.exec.op` is exactly `FixShape`
    /// (`STEPControl_Controller.cxx:201`) and
    /// `ShapeProcess_OperLibrary.cxx:830` runs it once per transferred root,
    /// so one context covers a whole root shape. `ShapeFix_Shape::Perform`
    /// materialises it with `myResult = Context()->Apply(S)`
    /// (`ShapeFix_Shape.cxx:257`, `ShapeFix_Shell.cxx:139`), which is what
    /// rewrites a face whose *neighbor* was split (T0M face 1693 vs 1695).
    /// The stack is pushed per root in `resolve_shell` / `resolve_solid` and
    /// popped together with that `Apply`.
    pub(in crate::step) heal_context:
        RefCell<Vec<occt_topo::shape_fix_compose_shell::SharedReShape>>,
    /// `nbTPitems` (`STEPControl_ActorRead.cxx:1785`, `:2106`): the
    /// `TP->NbMapped()` count captured before a root is transferred. The
    /// closing `MergeTransferInfo(TP, nbTPitems)` (`cxx:1943`) walks only the
    /// items mapped *after* that point, i.e. the entities this root bound, so
    /// the stack keeps the `shape_cache` bind-order length of each open pass.
    ///
    /// The positional walk is the `cxx:141` loop `nbTPitems+1 .. NbMapped()`:
    /// [`Self::shape_cache_order`] is the append-only bind log that makes that
    /// index range addressable, so the cost is one root's bindings instead of
    /// the whole file's key set.
    pub(in crate::step) heal_baseline: RefCell<Vec<usize>>,
    /// Append-only bind order of [`Self::shape_cache`], parallel to
    /// `TP->myMap` in `MergeShapeTransferInfo` (`XSAlgo_ShapeProcessor.cxx:
    /// 133-197`): position `i` is the entity bound by the `i`-th `Bind`, so
    /// `heal_baseline .. len()` is exactly the `nbTPitems+1 .. NbMapped()`
    /// range the closing merge walks. Keys are never removed from
    /// `shape_cache`, and a re-`Bind` of an already bound key keeps its
    /// original position (`aTool.Bind` on a bound entity is a no-op).
    pub(in crate::step) shape_cache_order: RefCell<Vec<usize>>,
}
