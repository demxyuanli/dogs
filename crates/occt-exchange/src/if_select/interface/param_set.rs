//! `Interface_ParamSet` (`Interface_ParamSet.cxx`).

use super::file_parameter::{FileParameter, ParamType};

/// Ordered FileParameter set with page of characters (`hxx` / `cxx`).
#[derive(Debug, Clone)]
pub struct ParamSet {
    /// Local character page (owned params copied here).
    page: String,
    nb_par: i32,
    mx_par: i32,
    start: i32,
    list: Vec<FileParameter>,
    next: Option<Box<ParamSet>>,
}

impl ParamSet {
    /// `Interface_ParamSet(nres, nst)` (`cxx` ctor).
    pub fn new(nres: i32, nst: i32) -> Self {
        Self {
            page: String::new(),
            nb_par: 0,
            mx_par: nres.max(0),
            start: nst.max(1),
            list: Vec::with_capacity(nres.max(0) as usize),
            next: None,
        }
    }

    /// `Append(val, lnval, typ, nument)` (`hxx:50-53`).
    pub fn append_raw(&mut self, val: &str, lnval: i32, typ: ParamType, nument: i32) -> i32 {
        let stored = if lnval < 0 {
            val.to_string()
        } else {
            let take = if lnval == 0 {
                val.len()
            } else {
                (lnval as usize).min(val.len())
            };
            let s = val[..take].to_string();
            self.page.push_str(&s);
            s
        };
        let mut fp = FileParameter::new();
        fp.init(&stored, typ);
        fp.set_entity_number(nument);
        self.append(fp)
    }

    /// `Append(FP)` (`hxx:58`).
    pub fn append(&mut self, fp: FileParameter) -> i32 {
        if self.mx_par > 0 && self.nb_par >= self.mx_par {
            if self.next.is_none() {
                self.next = Some(Box::new(ParamSet::new(self.mx_par, self.start + self.nb_par)));
            }
            return self.next.as_mut().unwrap().append(fp);
        }
        self.list.push(fp);
        self.nb_par += 1;
        self.nb_params()
    }

    pub fn nb_params(&self) -> i32 {
        let mut n = self.nb_par;
        if let Some(nx) = &self.next {
            n += nx.nb_params();
        }
        n
    }

    /// 1-based `Param`.
    pub fn param(&self, num: i32) -> Option<&FileParameter> {
        if num < self.start {
            return None;
        }
        let local = num - self.start + 1;
        if local <= self.nb_par {
            return self.list.get((local - 1) as usize);
        }
        self.next.as_ref().and_then(|n| n.param(num))
    }

    pub fn change_param(&mut self, num: i32) -> Option<&mut FileParameter> {
        if num < self.start {
            return None;
        }
        let local = num - self.start + 1;
        if local <= self.nb_par {
            return self.list.get_mut((local - 1) as usize);
        }
        self.next.as_mut().and_then(|n| n.change_param(num))
    }

    pub fn set_param(&mut self, num: i32, fp: FileParameter) {
        if let Some(p) = self.change_param(num) {
            *p = fp;
        }
    }

    /// Sub-list from `num` with count `nb` (0,0 = whole).
    pub fn params(&self, num: i32, nb: i32) -> Vec<FileParameter> {
        if num == 0 && nb == 0 {
            return self.all_params();
        }
        let mut out = Vec::new();
        for i in 0..nb {
            if let Some(p) = self.param(num + i) {
                out.push(p.clone());
            }
        }
        out
    }

    fn all_params(&self) -> Vec<FileParameter> {
        let mut out = self.list.clone();
        if let Some(n) = &self.next {
            out.extend(n.all_params());
        }
        out
    }

    pub fn destroy(&mut self) {
        self.page.clear();
        self.list.clear();
        self.nb_par = 0;
        self.next = None;
    }
}
