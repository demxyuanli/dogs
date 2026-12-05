//! `XSAlgo_ShapeProcessor` (`XSAlgo_ShapeProcessor.cxx` / `.hxx`).

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::shape_process::{run_operator, ShapeProcessMap, ShapeProcessShapeContext};
use occt_topo::topo_tools::children_keep_orientation;

use crate::shape_fix_parameters::{
    fill_parameter_map, set_parameter, set_shape_fix_parameters, ShapeFixParameterMap,
    ShapeFixParameters,
};
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::{FinderProcess, TransientProcess};
use crate::transfer_brep::{shape_result_from_binder, BinderOfShape, ShapeBinder};

use super::units_methods::{cascade_unit_code_from_static, set_cascade_length_unit};

/// Parameter map used by ShapeFix / ShapeProcess (`ParameterMap`).
pub type ParameterMap = ShapeFixParameterMap;

/// `ProcessingFlags` — operation names + whether flags were set.
pub type ProcessingFlags = (Vec<String>, bool);

/// `XSAlgo_ShapeProcessor`.
pub struct ShapeProcessor {
    parameters: ParameterMap,
    context: Option<ShapeProcessShapeContext>,
}

impl ShapeProcessor {
    /// `XSAlgo_ShapeProcessor(theParameters, theShapeFixParameters = {})`
    /// (`cxx:44-50`): seed map then `FillParameterMap(..., false, ...)`.
    pub fn new(parameters: ParameterMap) -> Self {
        Self::with_shape_fix(parameters, &ShapeFixParameters::default())
    }

    /// `XSAlgo_ShapeProcessor(theParameters, theShapeFixParameters)` (`cxx:44-50`).
    pub fn with_shape_fix(
        mut parameters: ParameterMap,
        shape_fix: &ShapeFixParameters,
    ) -> Self {
        fill_parameter_map(shape_fix, false, &mut parameters);
        Self {
            parameters,
            context: None,
        }
    }

    /// `XSAlgo_ShapeProcessor(theParameters)` DE-only ctor (`cxx:54-59`).
    pub fn from_shape_fix(shape_fix: &ShapeFixParameters) -> Self {
        let mut map = ParameterMap::new();
        fill_parameter_map(shape_fix, false, &mut map);
        Self {
            parameters: map,
            context: None,
        }
    }

    /// `FillParameterMap` (`cxx:573-712`).
    pub fn fill_parameter_map(
        parameters: &ShapeFixParameters,
        replace: bool,
        map: &mut ParameterMap,
    ) {
        fill_parameter_map(parameters, replace, map);
    }

    /// `SetShapeFixParameters` (`cxx:716-728`).
    pub fn set_shape_fix_parameters(
        parameters: &ShapeFixParameters,
        additional: &ParameterMap,
        target: &mut ParameterMap,
    ) {
        set_shape_fix_parameters(parameters, additional, target);
    }

    /// `SetParameter(key, value, replace, map)`.
    pub fn set_parameter(key: &str, value: impl Into<String>, replace: bool, map: &mut ParameterMap) {
        set_parameter(map, key, value.into(), replace);
    }

    /// `PrepareForTransfer` (`cxx:775-778`).
    pub fn prepare_for_transfer() {
        set_cascade_length_unit(cascade_unit_code_from_static());
    }

    /// `GetContext` (`hxx:69`).
    pub fn get_context(&self) -> Option<&ShapeProcessShapeContext> {
        self.context.as_ref()
    }

    /// Parameters currently held by this processor.
    pub fn parameters(&self) -> &ParameterMap {
        &self.parameters
    }

    /// `ProcessShape` (`cxx:63-75`) — runs registered operators; defaults to FixShape.
    ///
    /// Each operator runs under `ShapeProcess::ScopeLock(name)` so
    /// `FixShape.*` keys from [`Self::fill_parameter_map`] resolve
    /// (`ShapeProcess.cxx:214`).
    pub fn process_shape(
        &mut self,
        the_shape: &TopoShape,
        operations: &[String],
    ) -> TopoShape {
        if the_shape.is_null() {
            return the_shape.clone();
        }
        self.initialize_context(the_shape);
        let Some(ctx) = self.context.as_mut() else {
            return the_shape.clone();
        };
        occt_topo::shape_process::oper_library_init();
        let ops: Vec<String> = if operations.is_empty() {
            vec!["FixShape".to_string()]
        } else {
            operations.to_vec()
        };
        let mut ok = true;
        for name in &ops {
            ctx.set_scope(name);
            if !run_operator(name, ctx) {
                ok = false;
            }
            ctx.unset_scope();
        }
        if ok {
            ctx.result().cloned().unwrap_or_else(|| the_shape.clone())
        } else {
            the_shape.clone()
        }
    }

    fn initialize_context(&mut self, the_shape: &TopoShape) {
        let mut ctx = ShapeProcessShapeContext::with_shape(the_shape);
        for (k, v) in &self.parameters {
            ctx.set_resource(k, v);
        }
        if let Some(level) = self
            .parameters
            .get("DetalizationLevel")
            .and_then(|s| s.parse::<i32>().ok())
        {
            // TopAbs_ShapeEnum ordinal; FACE=4 is the ctor default.
            let until = match level {
                0 => ShapeType::Compound,
                1 => ShapeType::CompSolid,
                2 => ShapeType::Solid,
                3 => ShapeType::Shell,
                4 => ShapeType::Face,
                5 => ShapeType::Wire,
                6 => ShapeType::Edge,
                7 => ShapeType::Vertex,
                _ => ShapeType::Face,
            };
            ctx.set_until(until);
        }
        // `XSAlgo_ShapeProcessor.cxx:98-102`: bare `NonManifold` from
        // `FillParameterMap` (`cxx:584-587`).
        if let Some(nm) = self
            .parameters
            .get("NonManifold")
            .and_then(|s| s.parse::<i32>().ok())
        {
            ctx.set_non_manifold(nm != 0);
        }
        // `STEPControl_ActorRead.cxx:1147` writes `FixShape.NonManifold` on the
        // NM ProcessShape path. initializeContext only Seek()s `NonManifold`,
        // so that key would never reach `IsNonManifold` / OperLibrary
        // `SetNonManifoldFlag`. Accept the ActorRead key so the multi-conn TRUE
        // path is reachable end-to-end.
        if let Some(nm) = self
            .parameters
            .get("FixShape.NonManifold")
            .and_then(|s| s.parse::<i32>().ok())
        {
            ctx.set_non_manifold(nm != 0);
        }
        self.context = Some(ctx);
    }

    /// `MergeTransferInfo(TP, firstIndex)` (`cxx:202-214`).
    pub fn merge_transfer_info_tp(&self, tp: &TransientProcess, first_tp_item_index: i32) {
        let Some(ctx) = &self.context else {
            return;
        };
        merge_shape_transfer_info_tp(tp, ctx.map(), first_tp_item_index);
    }

    /// `MergeTransferInfo(FP)` (`cxx` FinderProcess overload).
    pub fn merge_transfer_info_fp(&self, fp: &FinderProcess) {
        let Some(ctx) = &self.context else {
            return;
        };
        merge_shape_transfer_info_fp(fp, ctx.map());
    }

    /// Static `MergeShapeTransferInfo` for FinderProcess (`cxx:218-`).
    pub fn merge_shape_transfer_info_fp(fp: &FinderProcess, map: &ShapeProcessMap) {
        merge_shape_transfer_info_fp(fp, map);
    }

    /// Static `MergeShapeTransferInfo` for TransientProcess (`cxx:133-198`).
    pub fn merge_shape_transfer_info_tp(
        tp: &TransientProcess,
        map: &ShapeProcessMap,
        first_tp_item_index: i32,
    ) {
        merge_shape_transfer_info_tp(tp, map, first_tp_item_index);
    }
}

fn merge_shape_transfer_info_tp(
    tp: &TransientProcess,
    map: &ShapeProcessMap,
    first_tp_item_index: i32,
) {
    if map.is_empty() {
        return;
    }
    let start = first_tp_item_index.max(1);
    for i in start..=tp.nb_mapped() {
        let Some(binder) = tp.map_item(i) else {
            continue;
        };
        let Some(original) = shape_result_from_binder(Some(binder.as_ref())) else {
            continue;
        };
        if let Some(modified) = map.transferred(&original) {
            if let Some(bs) = binder.as_any().downcast_ref::<BinderOfShape>() {
                bs.set_result(modified);
            }
        }
    }
}

fn merge_shape_transfer_info_fp(fp: &FinderProcess, map: &ShapeProcessMap) {
    if map.is_empty() {
        return;
    }
    merge_shape_transfer_info_fp_pairs(fp, map.pairs());
}

/// `MergeShapeTransferInfo(FP, theModifiedShapesMap, theMessages)`
/// (`XSAlgo_ShapeProcessor.cxx:218-...`) over an explicit `(original, result)`
/// list. `STEPControl_Controller::TransferWriteShape`
/// (`STEPControl_Controller.cxx:472-483`) feeds it
/// `ShapeUpgrade_RemoveLocations::GetModifiedShapesMap`, which is not a
/// `ShapeProcessMap` but has exactly this shape.
pub fn merge_shape_transfer_info_fp_pairs<'a, I>(fp: &FinderProcess, pairs: I)
where
    I: IntoIterator<Item = (&'a TopoShape, &'a TopoShape)>,
{
    for (orig, res) in pairs {
        let result_mapper = crate::step::control::actor_write::helpers::shape_mapper(res.clone());
        let mut result_binder = fp.find(result_mapper.as_ref());
        if result_binder.is_none() {
            let mut rb: BinderHandle = ShapeBinder::with_shape(res.clone()).as_binder_handle();
            // Split case (`cxx:247-279`): original type > result type.
            if (orig.shape_type() as u8) > (res.shape_type() as u8) {
                let mut sub_shapes = children_keep_orientation(res);
                if sub_shapes.len() == 1 {
                    rb = ShapeBinder::with_shape(sub_shapes.pop().unwrap()).as_binder_handle();
                } else if sub_shapes.len() > 1 {
                    // TransientListBinder residual — bind result shape only.
                    let _ = sub_shapes;
                }
            }
            result_binder = Some(rb);
        }
        let Some(result_binder) = result_binder else {
            continue;
        };
        let orig_mapper = crate::step::control::actor_write::helpers::shape_mapper(orig.clone());
        if let Some(orig_binder) = fp.find(orig_mapper.as_ref()) {
            orig_binder.add_next_result(result_binder);
        } else {
            fp.bind(orig_mapper, result_binder);
        }
    }
}
