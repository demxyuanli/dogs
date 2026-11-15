//! `ShapeProcess_Context` / `ShapeProcess_ShapeContext`.
//!
//! Sources:
//! * `ShapeProcess_Context.cxx` — in-memory resource map used by
//!   `ShapeProcess_OperLibrary` operators (`Get*` / `*Val` / `SetScope`).
//! * `ShapeProcess_ShapeContext.cxx` — result shape + modification map.

use std::collections::HashMap;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::CONFUSION;

use crate::abs::ShapeType;
use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::{is_equal, shape_map_key, ShapeMapKey};

use super::{record_modification, ShapeProcessMap};

/// `ShapeProcess_Context` parameter store (`ShapeProcess_Context.cxx`).
///
/// UNPORTED: `LoadResourceManager` / filesystem `Resource_Manager` reload
/// (`cxx:79-149`) and `Message_Messenger` wiring (`cxx:413-423`). The
/// in-memory key/value map below covers `Get*` / `*Val` / `SetScope` used
/// by `ShapeProcess_OperLibrary::fixshape`.
#[derive(Clone, Debug, Default)]
pub struct ShapeProcessContext {
    resources: HashMap<String, String>,
    scope: Vec<String>,
    trace_lev: i32,
}

impl ShapeProcessContext {
    /// `ShapeProcess_Context()` (`cxx:42-46`).
    pub fn new() -> Self {
        Self {
            resources: HashMap::new(),
            scope: Vec::new(),
            trace_lev: 1,
        }
    }

    /// `Init` without file load (`cxx:59-75`): empty resource map + optional scope.
    pub fn init(&mut self, _file: Option<&str>, scope: Option<&str>) -> bool {
        self.scope.clear();
        if let Some(s) = scope {
            if !s.is_empty() {
                self.set_scope(s);
            }
        }
        true
    }

    /// `SetScope` (`cxx:160-178`).
    pub fn set_scope(&mut self, scope: &str) {
        if let Some(prev) = self.scope.last() {
            self.scope.push(format!("{prev}.{scope}"));
        } else {
            self.scope.push(scope.to_string());
        }
    }

    /// `UnSetScope` (`cxx:182-188`).
    pub fn unset_scope(&mut self) {
        let _ = self.scope.pop();
    }

    fn make_name(&self, param: &str) -> String {
        if let Some(s) = self.scope.last() {
            format!("{s}.{param}")
        } else {
            param.to_string()
        }
    }

    /// Direct resource bind (stand-in for `Resource_Manager::SetResource`).
    pub fn set_resource(&mut self, param: &str, value: &str) {
        let name = self.make_name(param);
        self.resources.insert(name, value.to_string());
    }

    /// `IsParamSet` (`cxx:210-213`).
    pub fn is_param_set(&self, param: &str) -> bool {
        self.resources.contains_key(&self.make_name(param))
    }

    /// `GetString` (`cxx:217-234`).
    pub fn get_string(&self, param: &str) -> Option<String> {
        self.resources.get(&self.make_name(param)).cloned()
    }

    /// `GetReal` (`cxx:238-284`).
    pub fn get_real(&self, param: &str) -> Option<f64> {
        let mut strv = self.get_string(param)?;
        if let Ok(v) = strv.parse::<f64>() {
            return Some(v);
        }
        let trimmed = strv.trim_start();
        if let Some(rest) = trimmed.strip_prefix('&') {
            let refn = rest.trim();
            strv = self.resources.get(refn)?.clone();
            return strv.parse::<f64>().ok();
        }
        None
    }

    /// `GetInteger` (`cxx:288-334`).
    pub fn get_integer(&self, param: &str) -> Option<i32> {
        let mut strv = self.get_string(param)?;
        if let Ok(v) = strv.parse::<i32>() {
            return Some(v);
        }
        let trimmed = strv.trim_start();
        if let Some(rest) = trimmed.strip_prefix('&') {
            let refn = rest.trim();
            strv = self.resources.get(refn)?.clone();
            return strv.parse::<i32>().ok();
        }
        None
    }

    /// `GetBoolean` (`cxx:338-360`).
    pub fn get_boolean(&self, param: &str) -> Option<bool> {
        self.get_integer(param).map(|v| v != 0)
    }

    pub fn real_val(&self, param: &str, def: f64) -> f64 {
        self.get_real(param).unwrap_or(def)
    }
    pub fn boolean_val(&self, param: &str, def: bool) -> bool {
        self.get_boolean(param).unwrap_or(def)
    }
    pub fn integer_val(&self, param: &str, def: i32) -> i32 {
        self.get_integer(param).unwrap_or(def)
    }

    /// `StringVal` (`cxx:364-372`): returns owned string because the resource
    /// map owns the storage (unlike OCCT's `const char*` into Resource_Manager).
    pub fn string_val(&self, param: &str, def: &str) -> String {
        self.get_string(param).unwrap_or_else(|| def.to_string())
    }

    /// `ContinuityVal` (`cxx:376-409`): parse GeomAbs_Shape name, else default.
    pub fn continuity_val(&self, param: &str, def: GeomAbsShape) -> GeomAbsShape {
        let Some(s) = self.get_string(param) else {
            return def;
        };
        match s.as_str() {
            "C0" | "GeomAbs_C0" => GeomAbsShape::C0,
            "G1" | "GeomAbs_G1" => GeomAbsShape::G1,
            "C1" | "GeomAbs_C1" => GeomAbsShape::C1,
            "G2" | "GeomAbs_G2" => GeomAbsShape::G2,
            "C2" | "GeomAbs_C2" => GeomAbsShape::C2,
            "C3" | "GeomAbs_C3" => GeomAbsShape::C3,
            "CN" | "GeomAbs_CN" => GeomAbsShape::CN,
            _ => def,
        }
    }

    pub fn set_trace_level(&mut self, tracelev: i32) {
        self.trace_lev = tracelev;
    }
    pub fn trace_level(&self) -> i32 {
        self.trace_lev
    }
}

/// `ShapeProcess_ShapeContext` (`ShapeProcess_ShapeContext.cxx` / `.hxx`).
///
/// Holds the shape being processed, the result, and the modification map that
/// `OperLibrary` operators update after each step.
#[derive(Clone)]
pub struct ShapeProcessShapeContext {
    /// Shared parameter store (`ShapeProcess_Context` base).
    pub context: ShapeProcessContext,
    /// `myShape` — original input.
    shape: Option<TopoShape>,
    /// `myResult` — current result after the last operator.
    result: Option<TopoShape>,
    /// `myUntil` — detalization stop type (`TopAbs_FACE` default).
    until: ShapeType,
    /// `myMap` — modification history.
    map: ShapeProcessMap,
    /// Shared reshape used when an operator records via `ShapeBuild_ReShape`.
    reshape: SharedReShape,
    /// `myNonManifold` (`ShapeProcess_ShapeContext.hxx`).
    non_manifold: bool,
}

impl Default for ShapeProcessShapeContext {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeProcessShapeContext {
    /// `ShapeProcess_ShapeContext()` (`cxx:29-37`): until = FACE.
    pub fn new() -> Self {
        Self {
            context: ShapeProcessContext::new(),
            shape: None,
            result: None,
            until: ShapeType::Face,
            map: ShapeProcessMap::new(),
            reshape: SharedReShape::new(),
            non_manifold: false,
        }
    }

    /// `ShapeProcess_ShapeContext(S)` then `Init(S)`.
    pub fn with_shape(shape: &TopoShape) -> Self {
        let mut ctx = Self::new();
        ctx.init_shape(shape);
        ctx
    }

    /// `Init(S)` (`cxx:41-55`).
    pub fn init_shape(&mut self, shape: &TopoShape) {
        self.shape = Some(shape.clone());
        self.result = Some(shape.clone());
        self.map = ShapeProcessMap::new();
        self.reshape = SharedReShape::new();
        let _ = self.reshape.apply(shape);
    }

    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `Result()` (`cxx:108-111`).
    pub fn result(&self) -> Option<&TopoShape> {
        self.result.as_ref()
    }

    /// `SetResult` (`cxx:113-117`).
    pub fn set_result(&mut self, result: TopoShape) {
        if let Some(root) = self.result.clone().or_else(|| self.shape.clone()) {
            self.map.bind(&root, &result);
        }
        self.result = Some(result);
    }

    pub fn until(&self) -> ShapeType {
        self.until
    }

    pub fn set_until(&mut self, until: ShapeType) {
        self.until = until;
    }

    pub fn is_non_manifold(&self) -> bool {
        self.non_manifold
    }

    pub fn set_non_manifold(&mut self, v: bool) {
        self.non_manifold = v;
    }

    pub fn map(&self) -> &ShapeProcessMap {
        &self.map
    }

    pub fn reshape(&self) -> &SharedReShape {
        &self.reshape
    }

    pub fn reshape_mut(&mut self) -> &mut SharedReShape {
        &mut self.reshape
    }

    /// `RecordModification(ShapeBuild_ReShape)` then keep `myMap`
    /// (`cxx:341-357`).
    pub fn record_modification_reshape(&mut self, reshape: &mut SharedReShape) {
        let Some(root) = self.result.clone().or_else(|| self.shape.clone()) else {
            return;
        };
        let healed = reshape.apply(&root);
        self.map = record_modification(&root, &healed, reshape);
        self.result = Some(healed);
    }

    /// `RecordModification(map)` (`cxx` overload that merges a DataMap of
    /// replacements produced by `ApplyModifier`).
    pub fn record_modification_map(
        &mut self,
        replacements: &HashMap<ShapeMapKey, TopoShape>,
    ) {
        for (k, new_s) in replacements {
            let _ = k;
            if let Some(root) = self.result.as_ref() {
                for edge in crate::topo_tools::explorer_shapes(root, ShapeType::Shape) {
                    if shape_map_key(&edge) == *k {
                        self.map.bind(&edge, new_s);
                        break;
                    }
                }
            }
            let _ = CONFUSION;
        }
    }

    /// Convenience: bind a flat old→new map used by `ApplyModifier`.
    pub fn record_modification_pairs(&mut self, pairs: &[(TopoShape, TopoShape)]) {
        for (old, new_s) in pairs {
            self.map.bind(old, new_s);
        }
    }

    /// Merge a shared reshape into the context map without changing result.
    pub fn merge_reshape_history(&mut self, reshape: &mut SharedReShape) {
        let Some(root) = self.result.clone().or_else(|| self.shape.clone()) else {
            return;
        };
        let healed = reshape.apply(&root);
        if !is_equal(&healed, &root) {
            let map = record_modification(&root, &healed, reshape);
            for edge in crate::topo_tools::edges_of(&root) {
                if let Some(m) = map.find(&edge.0) {
                    self.map.bind(&edge.0, &m);
                }
            }
            for face in crate::topo_tools::faces_of(&root) {
                if let Some(m) = map.find(&face.0) {
                    self.map.bind(&face.0, &m);
                }
            }
            self.map.bind(&root, &healed);
            self.result = Some(healed);
        }
    }

    /// Forward resource accessors onto the embedded context.
    pub fn real_val(&self, param: &str, def: f64) -> f64 {
        self.context.real_val(param, def)
    }
    pub fn boolean_val(&self, param: &str, def: bool) -> bool {
        self.context.boolean_val(param, def)
    }
    pub fn integer_val(&self, param: &str, def: i32) -> i32 {
        self.context.integer_val(param, def)
    }
    pub fn get_real(&self, param: &str) -> Option<f64> {
        self.context.get_real(param)
    }
    pub fn get_integer(&self, param: &str) -> Option<i32> {
        self.context.get_integer(param)
    }
    pub fn get_boolean(&self, param: &str) -> Option<bool> {
        self.context.get_boolean(param)
    }
    pub fn continuity_val(&self, param: &str, def: GeomAbsShape) -> GeomAbsShape {
        self.context.continuity_val(param, def)
    }
    pub fn set_resource(&mut self, param: &str, value: &str) {
        self.context.set_resource(param, value);
    }

    /// `ShapeProcess_Context::SetScope` (`ShapeProcess.cxx` ScopeLock).
    pub fn set_scope(&mut self, scope: &str) {
        self.context.set_scope(scope);
    }

    /// `ShapeProcess_Context::UnSetScope`.
    pub fn unset_scope(&mut self) {
        self.context.unset_scope();
    }
}
