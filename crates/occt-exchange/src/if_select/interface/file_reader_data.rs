//! `Interface_FileReaderData` (`Interface_FileReaderData.cxx`).
//!
//! Literal parameter lists bound to file records; entity binding for
//! FileReaderTool LoadModel.

use super::entity_cluster::EntityHandle;
use super::file_parameter::{FileParameter, ParamType};
use super::param_set::ParamSet;

/// `Interface_FileReaderData`.
#[derive(Clone)]
pub struct FileReaderData {
    /// `thenumpar` — cumulative param end index per record (0-based vec, index 0 unused).
    numpar: Vec<i32>,
    /// Bound entities per record number (1-based).
    ents: Vec<Option<EntityHandle>>,
    params: ParamSet,
    /// `therrload`: 0 clear, 1 error, -1 flagged false.
    err_load: i32,
    /// Cache for Param access (`thenm0` / `thenp0`).
    cache_num: i32,
    cache_base: i32,
}

impl Default for FileReaderData {
    fn default() -> Self {
        Self::new(0, 0)
    }
}

impl std::fmt::Debug for FileReaderData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FileReaderData")
            .field("nb_records", &self.nb_records())
            .field("nb_params_total", &self.params.nb_params())
            .finish()
    }
}

impl FileReaderData {
    /// `Interface_FileReaderData(nbr, npar)` (`cxx:42-51`).
    pub fn new(nbr: i32, npar: i32) -> Self {
        let n = nbr.max(0) as usize;
        Self {
            numpar: vec![0; n + 1],
            ents: vec![None; n + 1],
            params: ParamSet::new(npar.max(0), 1),
            err_load: 0,
            cache_num: -1,
            cache_base: 0,
        }
    }

    /// `NbRecords` (`cxx:53-56`).
    pub fn nb_records(&self) -> i32 {
        (self.numpar.len().saturating_sub(1)) as i32
    }

    /// `NbEntities` (`cxx:58-67`) — count via FindNextRecord.
    pub fn nb_entities(&self) -> i32 {
        let mut nb = 0;
        let mut num = 0;
        while {
            num = self.find_next_record(num);
            num > 0
        } {
            nb += 1;
        }
        nb
    }

    /// Default `FindNextRecord` — next record with params or bound entity.
    pub fn find_next_record(&self, num: i32) -> i32 {
        let nbe = self.nb_records();
        let mut n = num + 1;
        while n <= nbe {
            if self.nb_params(n) > 0 || self.bound_entity(n).is_some() {
                return n;
            }
            n += 1;
        }
        0
    }

    /// `InitParams` (`cxx:71-74`).
    pub fn init_params(&mut self, num: i32) {
        if num > 0 && (num as usize) < self.numpar.len() {
            self.numpar[num as usize] = self.params.nb_params();
        }
    }

    /// `AddParam` string (`cxx:76-82`).
    pub fn add_param(&mut self, _num: i32, aval: &str, atype: ParamType, nument: i32) {
        self.params.append_raw(aval, -1, atype, nument);
    }

    pub fn add_param_fp(&mut self, _num: i32, fp: FileParameter) {
        self.params.append(fp);
    }

    /// `SetParam` (`cxx:97-102`).
    pub fn set_param(&mut self, num: i32, nump: i32, fp: FileParameter) {
        let idx = self.param_absolute(num, nump);
        self.params.set_param(idx, fp);
    }

    /// `NbParams` (`cxx:104-118`).
    pub fn nb_params(&self, num: i32) -> i32 {
        if num > 1 {
            self.numpar.get(num as usize).copied().unwrap_or(0)
                - self.numpar.get((num - 1) as usize).copied().unwrap_or(0)
        } else if num == 1 {
            self.numpar.get(1).copied().unwrap_or(0)
        } else {
            self.params.nb_params()
        }
    }

    fn param_absolute(&self, num: i32, nump: i32) -> i32 {
        if num <= 1 {
            nump
        } else {
            self.numpar.get((num - 1) as usize).copied().unwrap_or(0) + nump
        }
    }

    /// `Param` (`cxx:136-148`) with cache.
    pub fn param(&mut self, num: i32, nump: i32) -> Option<&FileParameter> {
        let abs = if self.cache_num != num {
            let base = if num <= 1 {
                0
            } else {
                self.numpar.get((num - 1) as usize).copied().unwrap_or(0)
            };
            self.cache_base = base;
            self.cache_num = num;
            base + nump
        } else {
            self.cache_base + nump
        };
        self.params.param(abs)
    }

    pub fn param_type(&mut self, num: i32, nump: i32) -> ParamType {
        self.param(num, nump)
            .map(|p| p.param_type)
            .unwrap_or_default()
    }

    pub fn param_c_value(&mut self, num: i32, nump: i32) -> String {
        self.param(num, nump)
            .map(|p| p.c_value().to_string())
            .unwrap_or_default()
    }

    pub fn is_param_defined(&mut self, num: i32, nump: i32) -> bool {
        self.param_type(num, nump) != ParamType::Void
    }

    pub fn param_number(&mut self, num: i32, nump: i32) -> i32 {
        self.param(num, nump)
            .map(|p| p.entity_number())
            .unwrap_or(0)
    }

    /// `ParamEntity` (`cxx:184-188`).
    pub fn param_entity(&mut self, num: i32, nump: i32) -> Option<&EntityHandle> {
        let n = self.param_number(num, nump);
        self.bound_entity(n)
    }

    /// `ParamPosition` (`cxx:195-214`).
    pub fn param_position(&self, numpar: i32) -> (i32, i32) {
        if numpar <= 0 {
            return (0, 0);
        }
        let nbe = self.nb_records();
        for i in 1..=nbe {
            if self.numpar.get(i as usize).copied().unwrap_or(0) > numpar {
                let prev = self.numpar.get((i - 1) as usize).copied().unwrap_or(0);
                return (i, numpar - prev);
            }
        }
        let nump = numpar - self.numpar.get(nbe as usize).copied().unwrap_or(0) + 1;
        (nbe, nump)
    }

    pub fn param_first_rank(&self, num: i32) -> i32 {
        self.numpar.get(num as usize).copied().unwrap_or(0)
    }

    pub fn set_error_load(&mut self, val: bool) {
        self.err_load = if val { 1 } else { -1 };
    }

    pub fn is_error_load(&self) -> bool {
        self.err_load != 0
    }

    pub fn reset_error_load(&mut self) -> bool {
        let res = self.err_load > 0;
        self.err_load = 0;
        res
    }

    /// `BoundEntity` (`cxx:240-252`).
    pub fn bound_entity(&self, num: i32) -> Option<&EntityHandle> {
        self.ents.get(num as usize).and_then(|e| e.as_ref())
    }

    /// `BindEntity` (`cxx:281-289`).
    pub fn bind_entity(&mut self, num: i32, ent: EntityHandle) {
        if num > 0 {
            if num as usize >= self.ents.len() {
                self.ents.resize(num as usize + 1, None);
            }
            self.ents[num as usize] = Some(ent);
        }
    }

    /// `Fastof` (`cxx:293-296`).
    pub fn fastof(ligne: &str) -> f64 {
        ligne.trim().parse().unwrap_or(0.0)
    }

    pub fn params_set(&self) -> &ParamSet {
        &self.params
    }

    pub fn params_set_mut(&mut self) -> &mut ParamSet {
        &mut self.params
    }

    /// Ensure capacity for `nbr` records.
    pub fn reservate_records(&mut self, nbr: i32) {
        let n = nbr.max(0) as usize + 1;
        if self.numpar.len() < n {
            self.numpar.resize(n, 0);
            self.ents.resize(n, None);
        }
    }
}
