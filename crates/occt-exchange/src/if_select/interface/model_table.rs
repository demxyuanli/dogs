//! Concrete `Interface_InterfaceModel` table (`Interface_InterfaceModel.cxx`).
//!
//! Entity store + syntactic/semantic report maps + category + templates.
//! Protocol / GTool hooks stay optional; `fill_shared` reads per-entity lists
//! filled by callers (GeneralModule FillSharedCase equivalent).

use std::any::Any;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use crate::if_select::graph::{EntityId, EntityIterator};
use crate::if_select::model::{InterfaceModel, Protocol};

use super::check::Check;
use super::check_iterator::CheckIterator;
use super::entity_cluster::EntityHandle;
use super::g_tool::GTool;
use super::report_entity::ReportEntity;

/// `Interface_DataState` (`Interface_DataState.hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataState {
    StateOK,
    LoadWarning,
    LoadFail,
    DataWarning,
    DataFail,
    StateUnloaded,
    StateUnknown,
}

/// One numbered entity slot (1-based externally).
#[derive(Clone)]
pub struct ModelEntity {
    pub type_name: String,
    pub label: String,
    pub handle: EntityHandle,
    /// Shared entity numbers for Graph Evaluate (`FillSharedCase` result).
    pub shared: Vec<EntityId>,
    pub category: i32,
}

impl ModelEntity {
    pub fn new(type_name: impl Into<String>, handle: EntityHandle) -> Self {
        Self {
            type_name: type_name.into(),
            label: String::new(),
            handle,
            shared: Vec::new(),
            category: 0,
        }
    }

    pub fn with_label(mut self, label: impl Into<String>) -> Self {
        self.label = label.into();
        self
    }

    pub fn with_shared(mut self, shared: Vec<EntityId>) -> Self {
        self.shared = shared;
        self
    }
}

fn templates() -> &'static Mutex<HashMap<String, Arc<ModelTable>>> {
    static T: OnceLock<Mutex<HashMap<String, Arc<ModelTable>>>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(HashMap::new()))
}

/// Concrete model table (`Interface_InterfaceModel` fields).
#[derive(Clone)]
pub struct ModelTable {
    entities: Vec<ModelEntity>,
    /// Syntactic reports (`thereports`).
    reports: HashMap<i32, ReportEntity>,
    /// Semantic reports (`therepch`).
    reports_sem: HashMap<i32, ReportEntity>,
    check_stx: Check,
    check_sem: Check,
    has_check_sem: bool,
    is_dispatch: bool,
    protocol_name: Option<String>,
    gtool: Option<GTool>,
    /// Category char codes (`thecategory`, value = code - 32).
    category: Vec<u8>,
}

impl Default for ModelTable {
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Debug for ModelTable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ModelTable")
            .field("nb_entities", &self.entities.len())
            .field("nb_reports", &self.reports.len())
            .field("has_check_sem", &self.has_check_sem)
            .finish()
    }
}

impl ModelTable {
    /// `Interface_InterfaceModel()` (`cxx:59-65`).
    pub fn new() -> Self {
        Self {
            entities: Vec::new(),
            reports: HashMap::new(),
            reports_sem: HashMap::new(),
            check_stx: Check::new(),
            check_sem: Check::new(),
            has_check_sem: false,
            is_dispatch: false,
            protocol_name: None,
            gtool: None,
            category: Vec::new(),
        }
    }

    /// `Destroy` / `Clear` without ClearHeader/ClearLabels virtuals (`cxx:69-76`, `113-121`).
    pub fn clear(&mut self) {
        self.clear_entities();
        self.check_stx.clear();
        self.check_sem.clear();
        self.category.clear();
    }

    /// `ClearEntities` (`cxx:132-152`).
    pub fn clear_entities(&mut self) {
        self.reports.clear();
        self.reports_sem.clear();
        self.has_check_sem = false;
        if let Some(g) = self.gtool.as_mut() {
            g.clear_entities();
        }
        self.is_dispatch = false;
        self.entities.clear();
    }

    pub fn dispatch_status(&self) -> bool {
        self.is_dispatch
    }

    pub fn set_dispatch_status(&mut self, v: bool) {
        self.is_dispatch = v;
    }

    /// `SetProtocol` (`cxx:80-83`) — stores name + fresh GTool.
    pub fn set_protocol(&mut self, protocol: &dyn Protocol) {
        let mut g = GTool::new();
        g.set_protocol(protocol, true);
        self.protocol_name = Some(protocol.type_name().to_string());
        self.gtool = Some(g);
    }

    pub fn protocol_name(&self) -> Option<&str> {
        self.protocol_name.as_deref()
    }

    pub fn set_gtool(&mut self, gtool: GTool) {
        self.gtool = Some(gtool);
    }

    pub fn gtool(&self) -> Option<&GTool> {
        self.gtool.as_ref()
    }

    pub fn gtool_mut(&mut self) -> Option<&mut GTool> {
        self.gtool.as_mut()
    }

    /// `NbEntities` (`cxx:158-161`).
    pub fn nb_entities(&self) -> i32 {
        self.entities.len() as i32
    }

    /// `Contains` by pointer equality on handle (`cxx:165-177`).
    pub fn contains(&self, handle: &EntityHandle) -> bool {
        self.entities
            .iter()
            .any(|e| Arc::ptr_eq(&e.handle, handle))
    }

    /// `Number` (`cxx:181-200`) — 1-based; 0 if absent.
    pub fn number(&self, handle: &EntityHandle) -> i32 {
        for (i, e) in self.entities.iter().enumerate() {
            if Arc::ptr_eq(&e.handle, handle) {
                return (i + 1) as i32;
            }
        }
        0
    }

    /// `Value` (`cxx:223-226`) — 1-based.
    pub fn value(&self, num: i32) -> Option<&ModelEntity> {
        if num <= 0 {
            return None;
        }
        self.entities.get((num as usize) - 1)
    }

    pub fn value_mut(&mut self, num: i32) -> Option<&mut ModelEntity> {
        if num <= 0 {
            return None;
        }
        self.entities.get_mut((num as usize) - 1)
    }

    /// `TypeName` residual (`cxx:254-267`) — stored type or GTool sign.
    pub fn type_name_of(&self, num: i32, complet: bool) -> &str {
        let Some(e) = self.value(num) else {
            return "";
        };
        if let Some(g) = self.gtool.as_ref() {
            let _ = g.sign_value(&e.type_name);
        }
        if complet {
            return e.type_name.as_str();
        }
        Self::class_name(&e.type_name)
    }

    /// `ClassName` (`cxx:271-274`) — strip package prefix after last `_`.
    pub fn class_name(typnam: &str) -> &str {
        typnam.rsplit('_').next().unwrap_or(typnam)
    }

    /// `EntityState` (`cxx:278-322`).
    pub fn entity_state(&self, num: i32) -> DataState {
        if !self.reports.contains_key(&num) {
            if !self.reports_sem.contains_key(&num) {
                return DataState::StateOK;
            }
            let rep = &self.reports_sem[&num];
            if rep.is_error() {
                return DataState::DataFail;
            }
            return DataState::DataWarning;
        }
        let rep = &self.reports[&num];
        if rep.is_unknown() {
            return DataState::StateUnknown;
        }
        if rep.has_new_content() {
            return DataState::StateUnloaded;
        }
        if rep.is_error() {
            return DataState::LoadFail;
        }
        if !self.reports_sem.contains_key(&num) {
            return DataState::LoadWarning;
        }
        let rep2 = &self.reports_sem[&num];
        if rep2.is_error() {
            DataState::DataFail
        } else {
            DataState::DataWarning
        }
    }

    /// `IsReportEntity` (`cxx:326-329`).
    pub fn is_report_entity(&self, num: i32, semantic: bool) -> bool {
        if semantic {
            self.reports_sem.contains_key(&num)
        } else {
            self.reports.contains_key(&num)
        }
    }

    /// `ReportEntity` (`cxx:333-351`).
    pub fn report_entity(&self, num: i32, semantic: bool) -> Option<&ReportEntity> {
        if semantic {
            self.reports_sem.get(&num)
        } else {
            self.reports.get(&num)
        }
    }

    pub fn is_error_entity(&self, num: i32) -> bool {
        self.report_entity(num, false)
            .map(|r| r.is_error())
            .unwrap_or(false)
    }

    pub fn is_redefined_content(&self, num: i32) -> bool {
        self.report_entity(num, false)
            .map(|r| r.has_new_content())
            .unwrap_or(false)
    }

    pub fn is_unknown_entity(&self, num: i32) -> bool {
        self.report_entity(num, false)
            .map(|r| r.is_unknown())
            .unwrap_or(false)
    }

    /// `ClearReportEntity` (`cxx:379-387`).
    pub fn clear_report_entity(&mut self, num: i32) -> bool {
        self.reports.remove(&num).is_some()
    }

    /// `SetReportEntity` (`cxx:391-435`) — `num > 0` binds at num; `num < 0` same;
    /// `num == 0` looks up Concerned.
    pub fn set_report_entity(&mut self, num: i32, rep: ReportEntity) -> Result<bool, String> {
        let nm = if num > 0 {
            let ent = self
                .value(num)
                .ok_or_else(|| "InterfaceModel : SetReportEntity".to_string())?;
            if let Some(c) = rep.concerned() {
                if !Arc::ptr_eq(&ent.handle, c) {
                    return Err("InterfaceModel : SetReportEntity".into());
                }
            }
            num
        } else if num < 0 {
            let nm = -num;
            let ent = self
                .value(nm)
                .ok_or_else(|| "InterfaceModel : SetReportEntity".to_string())?;
            if let Some(c) = rep.concerned() {
                if !Arc::ptr_eq(&ent.handle, c) {
                    return Err("InterfaceModel : SetReportEntity".into());
                }
            }
            nm
        } else {
            let c = rep
                .concerned()
                .ok_or_else(|| "InterfaceModel : SetReportEntity".to_string())?;
            let nm = self.number(c);
            if nm == 0 {
                return Err("InterfaceModel : SetReportEntity".into());
            }
            nm
        };
        if nm <= 0 {
            return Ok(false);
        }
        self.reports.insert(nm, rep);
        Ok(true)
    }

    /// `AddReportEntity` (`cxx:439-464`).
    ///
    /// Note: OCCT binds semantic=`true` into `thereports` and `false` into
    /// `therepch` (inverted naming vs typical usage).
    pub fn add_report_entity(&mut self, rep: ReportEntity, semantic: bool) -> bool {
        let Some(ent) = rep.concerned() else {
            return false;
        };
        let num = self.number(ent);
        if num == 0 {
            return false;
        }
        if semantic {
            self.reports.insert(num, rep);
        } else {
            self.reports_sem.insert(num, rep);
        }
        true
    }

    /// `FillSemanticChecks` (`cxx:482-522`).
    pub fn fill_semantic_checks(&mut self, checks: &CheckIterator, clear: bool) {
        if clear {
            self.reports_sem.clear();
            self.check_sem.clear();
        }
        let mut cursor = checks.clone();
        cursor.start();
        while cursor.more() {
            let num = cursor.number();
            let ach = cursor.value().cloned().unwrap_or_default();
            if num == 0 {
                self.check_sem.get_messages(&ach);
            } else if let Some(ent) = self.value(num) {
                let rep = ReportEntity::with_check(ach, ent.handle.clone());
                self.reports_sem.insert(num, rep);
            }
            cursor.next();
        }
        self.has_check_sem = true;
    }

    pub fn has_semantic_checks(&self) -> bool {
        self.has_check_sem
    }

    /// `Check(num, syntactic)` (`cxx:533-566`).
    pub fn check(&self, num: i32, syntactic: bool) -> Check {
        if num == 0 {
            return if syntactic {
                self.check_stx.clone()
            } else {
                self.check_sem.clone()
            };
        }
        let map = if syntactic {
            &self.reports
        } else {
            &self.reports_sem
        };
        map.get(&num)
            .map(|r| r.check().clone())
            .unwrap_or_default()
    }

    pub fn global_check(&self, syntactic: bool) -> &Check {
        if syntactic {
            &self.check_stx
        } else {
            &self.check_sem
        }
    }

    pub fn global_check_mut(&mut self, syntactic: bool) -> &mut Check {
        if syntactic {
            &mut self.check_stx
        } else {
            &mut self.check_sem
        }
    }

    pub fn set_global_check(&mut self, ach: Check) {
        self.check_stx = ach;
    }

    /// `Reservate` (`cxx:572-582`).
    pub fn reservate(&mut self, nbent: i32) {
        if nbent > 0 {
            self.entities.reserve(nbent as usize);
        }
    }

    /// `AddEntity` (`cxx:586-605`) — ReportEntity unwraps Concerned then binds report.
    pub fn add_entity(&mut self, ent: ModelEntity) -> i32 {
        self.entities.push(ent);
        self.entities.len() as i32
    }

    pub fn add_handle(&mut self, type_name: impl Into<String>, handle: EntityHandle) -> i32 {
        self.add_entity(ModelEntity::new(type_name, handle))
    }

    /// `AddWithRefs` level walk (`cxx:652-692`) using stored shared lists.
    pub fn add_with_refs(&mut self, ent: ModelEntity, level: i32, listall: bool) {
        let handle = ent.handle.clone();
        let existing = self.number(&handle);
        if existing != 0 {
            if !listall {
                return;
            }
        } else {
            self.add_entity(ent.clone());
        }
        let lev1 = level - 1;
        if lev1 == 0 {
            return;
        }
        let shared = ent.shared.clone();
        for sid in shared {
            if let Some(child) = self.value(sid).cloned() {
                self.add_with_refs(child, lev1, listall);
            }
        }
    }

    /// `ReplaceEntity` (`cxx:696-700`).
    pub fn replace_entity(&mut self, nument: i32, ent: ModelEntity) {
        if let Some(slot) = self.value_mut(nument) {
            *slot = ent;
        }
    }

    /// `ReverseOrders` (`cxx:708-763`).
    pub fn reverse_orders(&mut self, after: i32) {
        let nb = self.nb_entities();
        if nb < 2 || after >= nb {
            return;
        }
        let ents: Vec<ModelEntity> = self.entities.clone();
        let mut reports = self.reports.clone();
        self.entities.clear();
        self.reservate(nb);
        for i in 0..(after as usize) {
            self.entities.push(ents[i].clone());
        }
        for i in (after as usize..nb as usize).rev() {
            self.entities.push(ents[i].clone());
        }
        // Swap report bindings in the reversed zone (`cxx:734-762`).
        for i in ((after as i32) + 1)..=nb {
            let i2 = nb + after - i;
            let r1 = reports.remove(&i);
            let r2 = reports.remove(&i2);
            if let Some(r) = r1 {
                reports.insert(i2, r);
            }
            if let Some(r) = r2 {
                reports.insert(i, r);
            }
        }
        self.reports = reports;
    }

    /// `ChangeOrder` (`cxx:767-840`) — move `cnt` entities from `oldnum` to `newnum`.
    pub fn change_order(&mut self, oldnum: i32, newnum: i32, cnt: i32) -> Result<(), String> {
        let nb = self.nb_entities();
        if nb < 2 || newnum >= nb || cnt <= 0 {
            return Ok(());
        }
        let minum = if oldnum > newnum { newnum } else { oldnum };
        let mxnum = if oldnum < newnum { newnum } else { oldnum };
        if cnt > mxnum - minum {
            return Err("InterfaceModel : ChangeOrder, Overlap".into());
        }
        let mut ents = self.entities.clone();
        // Build permutation mirroring cxx temp array then rebuild.
        let mut ordered = vec![None; nb as usize];
        for i in 0..(minum as usize - 1).max(0) {
            if i < ents.len() {
                ordered[i] = Some(ents[i].clone());
            }
        }
        for i in ((mxnum + cnt - 1) as usize)..(nb as usize) {
            ordered[i] = Some(ents[i].clone());
        }
        let kount = if oldnum > newnum { cnt } else { -cnt };
        for i in (minum as usize - 1)..(mxnum as usize - 1) {
            let dest = (i as i32 + kount) as usize;
            if dest < ordered.len() {
                ordered[dest] = Some(ents[i].clone());
            }
        }
        for i in 0..(cnt as usize) {
            let src = (oldnum as usize - 1) + i;
            let dest = (src as i32 + (newnum - oldnum)) as usize;
            if src < ents.len() && dest < ordered.len() {
                ordered[dest] = Some(ents[src].clone());
            }
        }
        self.entities = ordered.into_iter().flatten().collect();
        Ok(())
    }

    /// `GetFromTransfer` (`cxx:847-856`).
    pub fn get_from_transfer(&mut self, iter: &EntityIterator) {
        // Rebuild from selected numbers already in this model.
        let mut ents = Vec::new();
        for &id in iter.items() {
            if let Some(e) = self.value(id) {
                ents.push(e.clone());
            }
        }
        self.entities = ents;
        self.reports.clear();
        self.reports_sem.clear();
    }

    /// `SetCategoryNumber` (`cxx:862-885`).
    pub fn set_category_number(&mut self, num: i32, val: i32) -> bool {
        let nb = self.nb_entities();
        if num < 1 || num > nb {
            return false;
        }
        if self.category.len() < nb as usize {
            self.category.resize(nb as usize, b' ');
        }
        let cval = (val + 32) as u8;
        self.category[(num as usize) - 1] = cval;
        if let Some(e) = self.value_mut(num) {
            e.category = val;
        }
        true
    }

    /// `CategoryNumber` (`cxx:889-901`).
    pub fn category_number(&self, num: i32) -> i32 {
        if let Some(e) = self.value(num) {
            if e.category != 0 {
                return e.category;
            }
        }
        if num < 1 || num as usize > self.category.len() {
            return 0;
        }
        self.category[(num as usize) - 1] as i32 - 32
    }

    /// `Entities` / `FillIterator` (`cxx:905-921`).
    pub fn entities(&self) -> EntityIterator {
        EntityIterator::from_ids(1..=self.nb_entities())
    }

    /// `Reports` (`cxx:925-945`).
    pub fn reports(&self, semantic: bool) -> Vec<i32> {
        let map = if semantic {
            &self.reports_sem
        } else {
            &self.reports
        };
        let mut keys: Vec<i32> = map.keys().copied().collect();
        keys.sort_unstable();
        keys
    }

    /// `Redefineds` (`cxx:949-967`).
    pub fn redefineds(&self) -> Vec<i32> {
        let mut out = Vec::new();
        for (&num, rep) in &self.reports {
            if rep.has_new_content() {
                out.push(num);
            }
        }
        out.sort_unstable();
        out
    }

    /// `StringLabel` residual — stored label.
    pub fn string_label(&self, num: i32) -> String {
        self.value(num)
            .map(|e| e.label.clone())
            .unwrap_or_default()
    }

    /// `NextNumberForLabel` (`cxx:1044-1097`).
    pub fn next_number_for_label(&self, label: &str, fromnum: i32, exact: bool) -> i32 {
        let labs = label.to_ascii_lowercase();
        let lnb = labs.len();
        let n = self.nb_entities();
        for i in (fromnum + 1)..=n {
            let lab = self.string_label(i);
            if lab.is_empty() {
                continue;
            }
            if exact {
                if lab.eq_ignore_ascii_case(label) {
                    return i;
                }
            } else {
                if lab.len() < lnb {
                    continue;
                }
                let low = lab.to_ascii_lowercase();
                if low.ends_with(&labs) {
                    return i;
                }
            }
        }
        if exact {
            return 0;
        }
        if let Ok(i) = labs.parse::<i32>() {
            if i > 0 && i <= n {
                return i;
            }
        }
        0
    }

    /// `Print` residual (`cxx:1000-1030`).
    pub fn print_ent(&self, num: i32, mode: i32) -> String {
        if num <= 0 || self.value(num).is_none() {
            return "NULL".into();
        }
        let mut s = String::new();
        if mode <= 0 {
            s.push_str(&num.to_string());
        }
        if mode == 0 {
            s.push(':');
        }
        if mode >= 0 {
            let lab = self.string_label(num);
            if lab.is_empty() {
                s.push_str("??");
            } else {
                s.push_str(&lab);
            }
        }
        s
    }

    /// `NewEmptyModel` stand-in — empty clone of protocol/gtool.
    pub fn new_empty_model(&self) -> Self {
        let mut m = Self::new();
        m.protocol_name = self.protocol_name.clone();
        m.gtool = self.gtool.clone();
        m
    }

    /// `GetFromAnother` residual — copy entities/labels (not reports).
    pub fn get_from_another(&mut self, other: &ModelTable) {
        self.entities = other.entities.clone();
        self.category = other.category.clone();
        self.protocol_name = other.protocol_name.clone();
    }

    // ---- Templates (`cxx:1100-1147`) ----

    pub fn has_template(name: &str) -> bool {
        templates().lock().unwrap().contains_key(name)
    }

    pub fn set_template(name: &str, model: Arc<ModelTable>) -> bool {
        templates()
            .lock()
            .unwrap()
            .insert(name.to_string(), model)
            .is_none()
            || true
    }

    pub fn template_model(name: &str) -> Option<ModelTable> {
        let guard = templates().lock().unwrap();
        let model = guard.get(name)?;
        let mut newmod = model.new_empty_model();
        newmod.get_from_another(model);
        Some(newmod)
    }

    pub fn list_templates() -> Vec<String> {
        templates().lock().unwrap().keys().cloned().collect()
    }

    pub fn load_fail_count(&self, num: i32) -> i32 {
        self.check(num, true).nb_fails() as i32
    }

    pub fn load_warn_count(&self, num: i32) -> i32 {
        self.check(num, true).nb_warnings() as i32
    }

    pub fn data_fail_count(&self, num: i32) -> i32 {
        self.check(num, false).nb_fails() as i32
    }

    pub fn data_warn_count(&self, num: i32) -> i32 {
        self.check(num, false).nb_warnings() as i32
    }
}

impl InterfaceModel for ModelTable {
    fn nb_entities(&self) -> i32 {
        ModelTable::nb_entities(self)
    }

    fn type_name(&self, num: i32) -> &str {
        self.value(num)
            .map(|e| e.type_name.as_str())
            .unwrap_or("")
    }

    fn is_error_entity(&self, num: i32) -> bool {
        ModelTable::is_error_entity(self, num)
    }

    fn is_unknown_entity(&self, num: i32) -> bool {
        ModelTable::is_unknown_entity(self, num)
    }

    fn is_redefined_content(&self, num: i32) -> bool {
        ModelTable::is_redefined_content(self, num)
    }

    fn fill_shared(&self, num: i32) -> Vec<i32> {
        self.value(num)
            .map(|e| e.shared.clone())
            .unwrap_or_default()
    }

    fn category_number(&self, num: i32) -> i32 {
        ModelTable::category_number(self, num)
    }

    fn load_fail_count(&self, num: i32) -> i32 {
        ModelTable::load_fail_count(self, num)
    }

    fn load_warn_count(&self, num: i32) -> i32 {
        ModelTable::load_warn_count(self, num)
    }

    fn data_fail_count(&self, num: i32) -> i32 {
        ModelTable::data_fail_count(self, num)
    }

    fn data_warn_count(&self, num: i32) -> i32 {
        ModelTable::data_warn_count(self, num)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

fn intern_type_name(s: &str) -> &'static str {
    Box::leak(s.to_owned().into_boxed_str())
}

/// Growable model behind `Arc<dyn InterfaceModel>` for write-session
/// `AddWithRefs` (`Interface_InterfaceModel::AddWithRefs`). Interior
/// mutability so `FinderProcess` can hold the same handle ActorWrite fills.
#[derive(Default)]
pub struct SharedModelTable {
    inner: Mutex<ModelTable>,
    /// Interned type names (`&'static`) so `InterfaceModel::type_name` can
    /// return `&str` without holding the entity lock (IGES + STEP write).
    type_names: Mutex<Vec<&'static str>>,
}

impl std::fmt::Debug for SharedModelTable {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let nb = self
            .inner
            .lock()
            .map(|m| m.nb_entities())
            .unwrap_or(0);
        f.debug_struct("SharedModelTable")
            .field("nb_entities", &nb)
            .finish()
    }
}

impl SharedModelTable {
    pub fn new() -> Self {
        Self {
            inner: Mutex::new(ModelTable::new()),
            type_names: Mutex::new(Vec::new()),
        }
    }

    pub fn as_arc(self) -> Arc<dyn InterfaceModel> {
        Arc::new(self)
    }

    fn record_type_name(&self, num: i32, name: &'static str) {
        if num <= 0 {
            return;
        }
        if let Ok(mut names) = self.type_names.lock() {
            let idx = (num as usize) - 1;
            if names.len() <= idx {
                names.resize(idx + 1, "");
            }
            names[idx] = name;
        }
    }

    /// `AddEntity` (`cxx:586-605`).
    pub fn add_entity(&self, ent: ModelEntity) -> i32 {
        let name = intern_type_name(&ent.type_name);
        let num = self
            .inner
            .lock()
            .map(|mut m| m.add_entity(ent))
            .unwrap_or(0);
        self.record_type_name(num, name);
        num
    }

    /// `AddWithRefs` (`cxx:652-692`).
    pub fn add_with_refs(&self, ent: ModelEntity, level: i32, listall: bool) {
        let Ok(mut m) = self.inner.lock() else {
            return;
        };
        let before = m.nb_entities();
        m.add_with_refs(ent, level, listall);
        let after = m.nb_entities();
        let mut added = Vec::new();
        for n in (before + 1)..=after {
            if let Some(e) = m.value(n) {
                added.push((n, intern_type_name(&e.type_name)));
            }
        }
        drop(m);
        for (n, name) in added {
            self.record_type_name(n, name);
        }
    }

    pub fn nb_entities(&self) -> i32 {
        self.inner
            .lock()
            .map(|m| m.nb_entities())
            .unwrap_or(0)
    }

    /// Snapshot of entity `num` (1-based) for WriteFile / dump.
    pub fn entity_snapshot(&self, num: i32) -> Option<(String, Vec<i32>, EntityHandle)> {
        let m = self.inner.lock().ok()?;
        let e = m.value(num)?;
        Some((e.type_name.clone(), e.shared.clone(), e.handle.clone()))
    }
}

impl InterfaceModel for SharedModelTable {
    fn nb_entities(&self) -> i32 {
        SharedModelTable::nb_entities(self)
    }

    fn type_name(&self, num: i32) -> &str {
        self.type_names
            .lock()
            .ok()
            .and_then(|v| v.get((num as usize).checked_sub(1)?).copied())
            .unwrap_or("")
    }

    fn fill_shared(&self, num: i32) -> Vec<i32> {
        self.inner
            .lock()
            .ok()
            .and_then(|m| m.value(num).map(|e| e.shared.clone()))
            .unwrap_or_default()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}
