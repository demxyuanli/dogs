//! `STEPControl_ActorWrite` (`STEPControl_ActorWrite.cxx` / `.hxx`).
//!
//! FinderProcess actor: ShapeMapper -> STEP ShapeDefinitionRepresentation /
//! ShapeRepresentation graph. TopoDSToStep tessellated makers are wired;
//! remaining write niches (code pages / FinderProcess styles) stay residual; control
//! flow, mode/group/tolerance, Recognize, IsAssembly, Transfer /
//! TransferShape / TransferCompound / TransferSubShape branch structure
//! follow the cxx.

pub(crate) mod helpers;
mod transfer_compound;
mod transfer_shape;

pub use helpers::StepGeomItem;

use std::sync::{Arc, Mutex, OnceLock, RwLock};

use occt_core::message::ProgressRange;
use occt_geom::surface_kind::is_plane_type;
use occt_topo::abs::ShapeType;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape};
use occt_topo::topo_tools::explorer_shapes;

use crate::shape_fix_parameters::{ShapeFixParameterMap, ShapeFixParameters};
use crate::step::construct::{ContextTool, Part};
use crate::transfer::actor::ActorOfFinderProcess;
use crate::transfer::binder::BinderHandle;
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;
use crate::xs_algo::ShapeProcessor;

use super::step_model_type::StepModelType;
use super::write_params::{StepDataFactors, StepModelHandle, StepWriteParams};
use helpers::{
    collect_by_type, collect_by_type_avoiding, direct_children, transient_result,
    StepGeomItem as GeomItem,
};

/// `STEPControl_ActorWrite`.
pub struct ActorWrite {
    mode_trans: Mutex<i32>,
    group_mode: Mutex<i32>,
    toler: Mutex<f64>,
    context: RwLock<ContextTool>,
    /// Write params / unit state normally held on StepData_StepModel.
    model: RwLock<StepModelHandle>,
    /// Default AXIS2_PLACEMENT_3D draft for assembly origins.
    default_axis: RwLock<Option<Arc<GeomItem>>>,
    /// SDR entity drafts produced during Transfer (GetRootsForPart stand-in).
    part_roots: RwLock<Vec<Arc<dyn std::any::Any + Send + Sync>>>,
    /// The root `PRODUCT_DEFINITION` of the transfer: `SDRTool.SDRValue()`'s
    /// `Definition().PropertyDefinition().Definition().ProductDefinition()`
    /// (`STEPControl_ActorWrite.cxx:634-640`, `STEPConstruct_Assembly.cxx:88-92`).
    /// Root-level components relate their NAUO to it; nested ones use
    /// [`ActorWrite::parent_pd_stack`]. The PD (not the SDR) is kept so the SDR
    /// item stays uniquely owned and its used representation can be bound in
    /// place after the transfer (`SDR0->SetUsedRepresentation`, `cxx:1823`).
    root_pd: RwLock<Option<Arc<GeomItem>>>,
    /// `myShapeProcParams` (`Transfer_ActorOfFinderProcess.hxx:105`).
    shape_proc_params: RwLock<ShapeFixParameterMap>,
    /// `myShapeProcFlags` — operation names + set flag.
    shape_proc_flags: RwLock<(Vec<String>, bool)>,
    /// `STEPConstruct_Assembly::MakeRelationship` (`cxx:86-143`): the NAUO of a
    /// component relates `SDR0->Definition().PropertyDefinition()->Definition()
    /// ->ProductDefinition()` (the parent product) to the component's own PD.
    /// `TransferSubShape` threads `SDR0` through the recursion, so the writer
    /// keeps the parent PD of each nesting level on a stack: the entry pushed
    /// while a component is transferred is the PD its own children relate to.
    parent_pd_stack: RwLock<Vec<Arc<GeomItem>>>,
    /// `SDR0->UsedRepresentation()` (`ActorWrite.cxx:1817-1823`): the
    /// representation of the compound currently being transferred. It is
    /// created once per level, before the component loop, so every component's
    /// `CDSR` names the *same* entity (`STEPConstruct_Assembly::Init` sets
    /// `thesr0` from `SDR0`). Synthesising a fresh representation per
    /// component instead adds one `SHAPE_REPRESENTATION` per NAUO (Honda:
    /// 193 instead of OCCT's 7 on a 186-link assembly).
    parent_sr_stack: RwLock<Vec<Arc<GeomItem>>>,
}

impl Default for ActorWrite {
    fn default() -> Self {
        Self::new()
    }
}

impl ActorWrite {
    /// Controller adaptor and `STEPControl_Writer` share one ActorWrite
    /// (`STEPControl_Controller` holds the write actor; Writer mutates it).
    pub fn shared() -> Arc<Self> {
        static SHARED: OnceLock<Arc<ActorWrite>> = OnceLock::new();
        SHARED
            .get_or_init(|| Arc::new(ActorWrite::new()))
            .clone()
    }

    /// `STEPControl_ActorWrite()` (`cxx:279-284`) — Mode = ShellBasedSurfaceModel.
    ///
    /// Controller init also calls `SetShapeFixParameters(DESTEP defaults)`
    /// (`STEPControl_Controller.cxx:348-349`); that injection is applied here.
    pub fn new() -> Self {
        let a = Self {
            mode_trans: Mutex::new(StepModelType::ShellBasedSurfaceModel.to_mode_trans()),
            group_mode: Mutex::new(0),
            toler: Mutex::new(-1.0),
            context: RwLock::new(ContextTool::new()),
            model: RwLock::new(StepModelHandle::new()),
            default_axis: RwLock::new(None),
            part_roots: RwLock::new(Vec::new()),
            root_pd: RwLock::new(None),
            shape_proc_params: RwLock::new(ShapeFixParameterMap::new()),
            shape_proc_flags: RwLock::new((Vec::new(), false)),
            parent_pd_stack: RwLock::new(Vec::new()),
            parent_sr_stack: RwLock::new(Vec::new()),
        };
        a.set_shape_fix_parameters_de(
            &ShapeFixParameters::step_reader(),
            &ShapeFixParameterMap::new(),
        );
        a.set_shape_process_flags(vec![
            "SplitCommonVertex".to_string(),
            "DirectFaces".to_string(),
        ]);
        a
    }

    /// `GetShapeFixParameters` (`Transfer_ActorOfFinderProcess.hxx:80-84`).
    pub fn get_shape_fix_parameters(&self) -> ShapeFixParameterMap {
        self.shape_proc_params
            .read()
            .map(|m| m.clone())
            .unwrap_or_default()
    }

    /// Push the PD a component's children relate to (`SDR0`'s product
    /// definition, see [`ActorWrite::parent_pd_stack`]).
    pub(crate) fn push_parent_pd(&self, pd: Arc<GeomItem>) {
        if let Ok(mut stack) = self.parent_pd_stack.write() {
            stack.push(pd);
        }
    }

    pub(crate) fn pop_parent_pd(&self) {
        if let Ok(mut stack) = self.parent_pd_stack.write() {
            stack.pop();
        }
    }

    /// The `PRODUCT_DEFINITION` of the SDR0 currently being transferred, i.e.
    /// the NAUO's `relating_product_definition` (`STEPConstruct_Assembly.cxx:88-92`).
    pub(crate) fn current_parent_pd(&self) -> Option<Arc<GeomItem>> {
        self.parent_pd_stack
            .read()
            .ok()
            .and_then(|s| s.last().cloned())
    }

    /// Root product of the transfer, the parent of every level-1 component.
    pub(crate) fn root_pd(&self) -> Option<Arc<GeomItem>> {
        self.root_pd.read().ok().and_then(|s| s.clone())
    }

    /// `SDR0->UsedRepresentation()` of the compound being transferred. The
    /// entry is created before that compound's component loop and filled with
    /// its item list after it (`ActorWrite.cxx:1817-1823`, `:1878-1879`).
    pub(crate) fn push_parent_sr(&self, sr: Arc<GeomItem>) {
        if let Ok(mut stack) = self.parent_sr_stack.write() {
            stack.push(sr);
        }
    }

    pub(crate) fn pop_parent_sr(&self) {
        if let Ok(mut stack) = self.parent_sr_stack.write() {
            stack.pop();
        }
    }

    pub(crate) fn current_parent_sr(&self) -> Option<Arc<GeomItem>> {
        self.parent_sr_stack
            .read()
            .ok()
            .and_then(|s| s.last().cloned())
    }

    /// `SetShapeFixParameters(ParameterMap)` (`Transfer_ActorOfFinderProcess.cxx:83-87`).
    pub fn set_shape_fix_parameters_map(&self, parameters: ShapeFixParameterMap) {
        if let Ok(mut m) = self.shape_proc_params.write() {
            *m = parameters;
        }
    }

    /// `SetShapeFixParameters(DE, additional)` (`cxx:99-106` via
    /// `XSAlgo_ShapeProcessor::SetShapeFixParameters`).
    pub fn set_shape_fix_parameters_de(
        &self,
        parameters: &ShapeFixParameters,
        additional: &ShapeFixParameterMap,
    ) {
        if let Ok(mut m) = self.shape_proc_params.write() {
            ShapeProcessor::set_shape_fix_parameters(parameters, additional, &mut m);
        }
    }

    /// `GetShapeProcessFlags`.
    pub fn get_shape_process_flags(&self) -> (Vec<String>, bool) {
        self.shape_proc_flags
            .read()
            .map(|f| f.clone())
            .unwrap_or_else(|_| (Vec::new(), false))
    }

    /// `SetShapeProcessFlags`.
    pub fn set_shape_process_flags(&self, flags: Vec<String>) {
        if let Ok(mut f) = self.shape_proc_flags.write() {
            *f = (flags, true);
        }
    }

    pub fn as_arc(self) -> Arc<dyn ActorOfFinderProcess> {
        Arc::new(self)
    }

    pub fn set_mode(&self, m: StepModelType) {
        *self.mode_trans.lock().unwrap() = m.to_mode_trans();
    }

    pub fn mode(&self) -> StepModelType {
        StepModelType::from_mode_trans(*self.mode_trans.lock().unwrap())
    }

    pub fn set_group_mode(&self, mode: i32) {
        if mode >= 0 {
            *self.group_mode.lock().unwrap() = mode;
        }
    }

    pub fn group_mode(&self) -> i32 {
        *self.group_mode.lock().unwrap()
    }

    pub fn set_tolerance(&self, tol: f64) {
        *self.toler.lock().unwrap() = tol;
    }

    pub fn tolerance(&self) -> f64 {
        *self.toler.lock().unwrap()
    }

    pub fn write_params(&self) -> StepWriteParams {
        self.model.read().unwrap().params.clone()
    }

    pub fn set_write_params(&self, params: StepWriteParams) {
        if let Ok(mut m) = self.model.write() {
            m.params = params;
        }
    }

    /// `IsAssembly` (`cxx:698-743`).
    pub fn is_assembly(&self, shape: &mut TopoShape) -> bool {
        let params = self.write_params();
        self.is_assembly_with_params(&params, shape)
    }

    pub(crate) fn is_assembly_with_params(
        &self,
        params: &StepWriteParams,
        shape: &mut TopoShape,
    ) -> bool {
        if self.group_mode() == 0 || shape.shape_type() != ShapeType::Compound {
            return false;
        }
        // WriteVertexMode == 0: compound of only vertices is not an assembly.
        if params.write_vertex_mode == 0 {
            let mut only_vertices = true;
            for child in direct_children(shape) {
                if child.shape_type() != ShapeType::Vertex {
                    only_vertices = false;
                    break;
                }
            }
            if only_vertices {
                return false;
            }
        }
        if self.group_mode() == 1 {
            return true;
        }
        let mut it = direct_children(shape).into_iter();
        let Some(first) = it.next() else {
            return false;
        };
        if it.next().is_some() {
            return true;
        }
        *shape = first;
        self.is_assembly_with_params(params, shape)
    }

    pub(crate) fn default_axis(&self) -> Arc<GeomItem> {
        let mut slot = self.default_axis.write().unwrap();
        if slot.is_none() {
            let factors = self.local_factors();
            *slot = Some(
                crate::step::geom_to_step::MakeAxis2Placement3d::default_origin(&factors)
                    .value()
                    .unwrap_or_else(|| Arc::new(GeomItem::new("AXIS2_PLACEMENT_3D"))),
            );
        }
        slot.clone().unwrap()
    }

    /// Geometric representation context with SI units (`WriteCtx` emit_si_units +
    /// ShapeRepresentation.ContextOfItems complex).
    ///
    /// `STEPConstruct_UnitContext::Init(Tol, ...)` writes the tolerance handed in
    /// by `UsedTolerance(aStepModel, mytoler, theShape)` (`ActorWrite.cxx:1110`),
    /// so the context depends on the shape's tolerance, not on
    /// `write.precision.val`.
    ///
    /// One fresh context per call, never a shared one: OCCT constructs the maker
    /// on the stack at every `SetContextOfItems` site
    /// (`STEPConstruct_UnitContext mk; mk.Init(Tol, aStepModel, theLocalFactors);`
    /// at `ActorWrite.cxx:1686-1688` in `TransferCompound`, `:1880-1882` in
    /// `TransferShape`, `:1610`/`:1655` in the tessellated arms), and `Init`
    /// allocates a brand new
    /// `StepGeom_GeomRepContextAndGlobUnitAssCtxAndGlobUncertaintyAssCtx` with a
    /// new unit triple each time (`STEPConstruct_UnitContext.cxx:66-190`). Every
    /// `SHAPE_REPRESENTATION` therefore names its own `GLOBAL_UNIT_ASSIGNED_CONTEXT`
    /// and its own `UNCERTAINTY_MEASURE_WITH_UNIT`; reusing one instance by
    /// tolerance collapses them (Honda rt-step: 59 contexts vs OCCT's 158, one
    /// per representation).
    pub(crate) fn geom_rep_context(&self, tol: f64) -> Arc<GeomItem> {
        let params = self.model.read().unwrap().params.clone();
        helpers::make_geom_rep_context_with_units(&params, tol)
    }

    pub(crate) fn ensure_units(&self) {
        let mut model = self.model.write().unwrap();
        if !model.is_initialized_unit() {
            crate::xs_algo::ShapeProcessor::prepare_for_transfer();
            let cascade = crate::xs_algo::get_cascade_length_unit();
            model.set_local_length_unit(if cascade > 0.0 { cascade } else { 1.0 });
        }
    }

    pub(crate) fn local_factors(&self) -> StepDataFactors {
        self.ensure_units();
        let model = self.model.read().unwrap();
        let mut a_l = model.write_length_unit();
        let local = model.local_length_unit();
        if local != 0.0 {
            a_l /= local;
        }
        let anglemode = model.params.angle_unit;
        let plane = if anglemode <= 1 {
            1.0
        } else {
            std::f64::consts::PI / 180.0
        };
        StepDataFactors::initialize(a_l, plane, 1.0)
    }

    /// `Recognize` (`cxx:497-596`).
    pub fn recognize_shape(&self, start: &dyn crate::transfer::finder::Finder) -> bool {
        let mymode = self.mode();
        let Some(mapper) = start.as_any().downcast_ref::<ShapeMapper>() else {
            return false;
        };
        if mymode == StepModelType::AsIs {
            return true;
        }

        let the_shape = mapper.value();
        let mut yasolid = false;
        let mut yashell = false;
        let mut yaface = false;

        match the_shape.shape_type() {
            ShapeType::Compound => {
                yasolid = !collect_by_type(the_shape, ShapeType::Solid).is_empty();
                yashell =
                    !collect_by_type_avoiding(the_shape, ShapeType::Shell, ShapeType::Solid)
                        .is_empty();
                yaface =
                    !collect_by_type_avoiding(the_shape, ShapeType::Face, ShapeType::Shell)
                        .is_empty();
            }
            // `Recognize` (`cxx:516-549`) only special-cases COMPOUND / SOLID /
            // SHELL / FACE. COMPSOLID falls through to `return false` when
            // mode != GeometricCurveSet (`cxx:546-549`) — do not invent a
            // yasolid arm here even though TransferShape can emit SOLIDs.
            ShapeType::Solid => yasolid = true,
            ShapeType::Shell => yashell = true,
            ShapeType::Face => yaface = true,
            _ if mymode != StepModelType::GeometricCurveSet => return false,
            _ => {}
        }

        if matches!(
            mymode,
            StepModelType::FacetedBrep | StepModelType::FacetedBrepAndBrepWithVoids
        ) {
            for fsh in explorer_shapes(the_shape, ShapeType::Face) {
                let Some(face) = Face::wrap(fsh) else {
                    return false;
                };
                let Some(surf) = BRepTool::face_surface(&face) else {
                    return false;
                };
                if !is_plane_type(surf.as_ref()) {
                    return false;
                }
            }
            for esh in explorer_shapes(the_shape, ShapeType::Edge) {
                let Some(edge) = Edge::wrap(esh) else {
                    return false;
                };
                let Some(curv) = BRepTool::edge_curve(&edge) else {
                    return false;
                };
                if !curv.is_line() {
                    return false;
                }
            }
        }

        match mymode {
            StepModelType::ManifoldSolidBrep => yasolid || yashell,
            StepModelType::BrepWithVoids
            | StepModelType::FacetedBrep
            | StepModelType::FacetedBrepAndBrepWithVoids => yasolid,
            StepModelType::ShellBasedSurfaceModel => yasolid || yashell || yaface,
            StepModelType::GeometricCurveSet => true,
            _ => false,
        }
    }

    /// `Transfer` (`cxx:602-660`).
    ///
    /// `theProgress` is forwarded into `TransferShape` (`cxx:651`), which owns the
    /// `Message_ProgressScope aPSRoot` and the inner `aPS`/`aPS1` scopes
    /// (`STEPControl_ActorWrite.cxx:833`, `:964`, `:1122`, `:1146`).
    pub fn transfer_shape_root(
        &self,
        start: FinderHandle,
        fp: &FinderProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        let mapper = start.as_any().downcast_ref::<ShapeMapper>()?;
        let _shape = mapper.value().clone();
        let params = self.write_params();

        {
            let mut ctx = self.context.write().unwrap();
            ctx.schema = params.write_schema;
            ctx.add_apd(false);
            ctx.set_level(1);
            if ctx.product_name.is_empty() {
                let name = params.write_product_name.clone();
                if !name.is_empty() {
                    ctx.product_name = name;
                }
            }
        }
        let factors = self.local_factors();

        // ContextTool pending: APPLICATION_CONTEXT + APD (`AddAPD` cxx:122-135).
        let apd_items = {
            let ctx = self.context.read().unwrap();
            helpers::draft_pairs_to_geom_items(&ctx.pending, &std::collections::HashMap::new())
        };
        let ac_item = apd_items.first().cloned();
        let apd_item = apd_items.get(1).cloned().or_else(|| apd_items.last().cloned());

        // `MakeSDR` runs *before* the transfer (`cxx:634-640`), so the assembly
        // links built inside `TransferCompound` have the root product definition
        // to relate to (`SDR0` in `MakeRelationship`, `cxx:86-143`). The used
        // representation is bound afterwards, like `SDR0->SetUsedRepresentation`
        // in `TransferCompound` (`cxx:1823`).
        // `app_ctx=1` / `shape_repr=0` are the external remap keys.
        let mut part = Part::new();
        let product_name = self.context.read().unwrap().get_product_name();
        part.make_sdr(0, &product_name, 1, params.write_schema);
        let mut external = std::collections::HashMap::new();
        if let Some(ac) = &ac_item {
            external.insert(1usize, ac.clone());
        }
        let mut part_items = helpers::part_drafts_to_geom_items(&part.drafts, &external);
        let sdr_index = part.sdr_value();
        let root_pd = sdr_index
            .and_then(|i| part_items.get(i - 1))
            .and_then(helpers::product_definition_of_sdr);
        if let Ok(mut slot) = self.root_pd.write() {
            *slot = root_pd;
        }

        let resbind = self.transfer_shape(start.clone(), 0, fp, &factors, None, true, the_progress);
        let shape_rep = resbind
            .as_ref()
            .and_then(|b| helpers::shape_representation_from_binder(b));

        // `SDR0->SetUsedRepresentation(shapeRep)` (`cxx:1823`): args are
        // `(definition, used_representation)`, so the second ref is the SR.
        if let (Some(sr), Some(i)) = (&shape_rep, sdr_index) {
            if let Some(item) = part_items.get_mut(i - 1) {
                if let Some(patch) = Arc::get_mut(item) {
                    if patch.refs.len() > 1 {
                        patch.refs[1] = sr.clone();
                    }
                }
            }
        }
        let sdr_item = sdr_index
            .and_then(|i| part_items.get(i - 1).cloned())
            .unwrap_or_else(|| Arc::new(GeomItem::new("SHAPE_DEFINITION_REPRESENTATION")));
        let prpc_item = part
            .prpc
            .and_then(|i| part_items.get(i - 1).cloned());

        // GetAPD + GetRootsForPart: APD, SDR, PRPC, then shape binder.
        let resprod = transient_result(sdr_item);
        if let Some(apd) = apd_item {
            resprod.add_next_result(transient_result(apd));
        }
        if let Some(prpc) = prpc_item {
            resprod.add_next_result(transient_result(prpc));
        }
        if let Some(rb) = resbind {
            resprod.add_next_result(rb);
        }
        if let Ok(mut roots) = self.part_roots.write() {
            roots.clear();
            for item in apd_items.iter().chain(part_items.iter()) {
                roots.push(item.clone() as Arc<dyn std::any::Any + Send + Sync>);
            }
        }
        // `Model()->AddWithRefs` (`ActorWrite.cxx` Transfer).
        if let Some(model) = fp.model() {
            if let Some(table) = model
                .as_any()
                .downcast_ref::<crate::if_select::interface::SharedModelTable>()
            {
                helpers::commit_binder_chain_to_model(table, &resprod);
            }
        }
        {
            let mut ctx = self.context.write().unwrap();
            ctx.next_index();
        }
        Some(resprod)
    }
}

impl ActorOfFinderProcess for ActorWrite {
    fn mode_trans(&self) -> i32 {
        *self.mode_trans.lock().unwrap()
    }

    fn set_mode_trans(&self, mode: i32) {
        *self.mode_trans.lock().unwrap() = mode;
    }

    fn recognize(&self, start: &dyn crate::transfer::finder::Finder) -> bool {
        self.recognize_shape(start)
    }

    /// `STEPControl_ActorWrite::SetGroupMode`
    /// (`STEPControl_Controller.cxx:466-470`).
    fn set_group_mode(&self, mode: i32) {
        ActorWrite::set_group_mode(self, mode);
    }

    fn transfer(
        &self,
        start: FinderHandle,
        fp: &FinderProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        self.transfer_shape_root(start, fp, the_progress)
    }

    fn shape_fix_parameters(&self) -> std::collections::HashMap<String, String> {
        self.get_shape_fix_parameters()
    }

    fn set_shape_fix_parameters(&self, params: std::collections::HashMap<String, String>) {
        self.set_shape_fix_parameters_map(params);
    }

    fn set_shape_fix_parameters_de(
        &self,
        parameters: &ShapeFixParameters,
        additional: &std::collections::HashMap<String, String>,
    ) {
        ActorWrite::set_shape_fix_parameters_de(self, parameters, additional);
    }
}

// Methods implemented in sibling modules.
impl ActorWrite {
    pub(crate) fn transfer_shape(
        &self,
        start: FinderHandle,
        sdr0: usize,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        shape_group: Option<&[TopoShape]>,
        is_manifold: bool,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        transfer_shape::transfer_shape(
            self,
            start,
            sdr0,
            fp,
            factors,
            shape_group,
            is_manifold,
            the_progress,
        )
    }

    pub(crate) fn transfer_compound(
        &self,
        start: FinderHandle,
        sdr0: usize,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        transfer_compound::transfer_compound(self, start, sdr0, fp, factors, the_progress)
    }

    pub(crate) fn transfer_sub_shape(
        &self,
        start: FinderHandle,
        sdr0: usize,
        ax1: &mut Option<Arc<GeomItem>>,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        shape_group: Option<&[TopoShape]>,
        is_manifold: bool,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        transfer_compound::transfer_sub_shape(
            self,
            start,
            sdr0,
            ax1,
            fp,
            factors,
            shape_group,
            is_manifold,
            the_progress,
        )
    }
}
