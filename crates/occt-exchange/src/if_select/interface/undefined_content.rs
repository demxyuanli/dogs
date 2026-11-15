//! `Interface_UndefinedContent` (`Interface_UndefinedContent.cxx`).

use super::entity_cluster::EntityHandle;
use super::file_parameter::{FileParameter, ParamType};

/// Content of an undefined entity: params + entity refs (`hxx` / `cxx`).
#[derive(Clone, Default)]
pub struct UndefinedContent {
    params: Vec<FileParameter>,
    entities: Vec<Option<EntityHandle>>,
}

impl std::fmt::Debug for UndefinedContent {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("UndefinedContent")
            .field("nb_params", &self.nb_params())
            .field("nb_literals", &self.nb_literals())
            .finish()
    }
}

impl UndefinedContent {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn nb_params(&self) -> i32 {
        self.params.len() as i32
    }

    pub fn nb_literals(&self) -> i32 {
        self.params
            .iter()
            .filter(|p| p.param_type != ParamType::Ident)
            .count() as i32
    }

    pub fn nb_entities(&self) -> i32 {
        self.entities.iter().filter(|e| e.is_some()).count() as i32
    }

    pub fn param_data(&self, num: i32) -> Option<(ParamType, &str)> {
        let p = self.params.get((num as usize).checked_sub(1)?)?;
        Some((p.param_type, p.c_value()))
    }

    pub fn param_type(&self, num: i32) -> ParamType {
        self.params
            .get((num as usize).checked_sub(1).unwrap_or(usize::MAX))
            .map(|p| p.param_type)
            .unwrap_or_default()
    }

    pub fn is_param_entity(&self, num: i32) -> bool {
        self.param_type(num) == ParamType::Ident
    }

    pub fn param_entity(&self, num: i32) -> Option<&EntityHandle> {
        self.entities
            .get((num as usize).checked_sub(1)?)
            .and_then(|e| e.as_ref())
    }

    pub fn param_value(&self, num: i32) -> Option<&str> {
        self.params
            .get((num as usize).checked_sub(1)?)
            .map(|p| p.c_value())
    }

    pub fn reservate(&mut self, nb: i32) {
        if nb > 0 {
            self.params.reserve(nb as usize);
            self.entities.reserve(nb as usize);
        }
    }

    pub fn add_literal(&mut self, val: &str, typ: ParamType) {
        let mut fp = FileParameter::new();
        fp.init(val, typ);
        self.params.push(fp);
        self.entities.push(None);
    }

    pub fn add_entity(&mut self, ent: EntityHandle) {
        let mut fp = FileParameter::new();
        fp.init("", ParamType::Ident);
        self.params.push(fp);
        self.entities.push(Some(ent));
    }

    pub fn remove_param(&mut self, num: i32) -> bool {
        let i = match (num as usize).checked_sub(1) {
            Some(i) if i < self.params.len() => i,
            _ => return false,
        };
        self.params.remove(i);
        if i < self.entities.len() {
            self.entities.remove(i);
        }
        true
    }

    pub fn set_literal(&mut self, num: i32, val: &str, typ: ParamType) -> bool {
        let i = match (num as usize).checked_sub(1) {
            Some(i) if i < self.params.len() => i,
            _ => return false,
        };
        self.params[i].init(val, typ);
        if i < self.entities.len() {
            self.entities[i] = None;
        }
        true
    }

    pub fn set_entity_param(&mut self, num: i32, ent: EntityHandle) -> bool {
        let i = match (num as usize).checked_sub(1) {
            Some(i) if i < self.params.len() => i,
            _ => return false,
        };
        self.params[i].init("", ParamType::Ident);
        if i >= self.entities.len() {
            self.entities.resize(i + 1, None);
        }
        self.entities[i] = Some(ent);
        true
    }

    /// Copy from another content (`GetFromAnother` residual).
    pub fn get_from_another(&mut self, other: &UndefinedContent) {
        self.params = other.params.clone();
        self.entities = other.entities.clone();
    }
}
