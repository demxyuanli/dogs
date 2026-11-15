//! `Interface_IntList` (`Interface_IntList.cxx`).

/// Compact per-entity integer reference lists (`Interface_IntList`).
#[derive(Debug, Clone)]
pub struct IntList {
    nb_e: i32,
    nb_r: i32,
    num: i32,
    count: i32,
    rank: i32,
    ents: Vec<i32>,
    refs: Vec<i32>,
}

impl Default for IntList {
    fn default() -> Self {
        Self::new()
    }
}

impl IntList {
    /// Empty (`cxx:32-35`).
    pub fn new() -> Self {
        Self {
            nb_e: 0,
            nb_r: 0,
            num: 0,
            count: 0,
            rank: 0,
            ents: Vec::new(),
            refs: Vec::new(),
        }
    }

    /// `Interface_IntList(nbe)` (`cxx:37-40`).
    pub fn with_entities(nbe: i32) -> Self {
        let mut s = Self::new();
        s.initialize(nbe);
        s
    }

    /// Copy ctor (`cxx:42-68`).
    pub fn from_other(other: &IntList, copied: bool) -> Self {
        let mut s = Self {
            nb_e: other.nb_e,
            nb_r: other.nb_r,
            num: 0,
            count: 0,
            rank: 0,
            ents: if copied {
                other.ents.clone()
            } else {
                other.ents.clone()
            },
            refs: if copied {
                other.refs.clone()
            } else {
                other.refs.clone()
            },
        };
        s.set_number(other.num);
        s
    }

    /// `Initialize` (`cxx:70-76`).
    pub fn initialize(&mut self, nbe: i32) {
        self.nb_e = nbe;
        self.nb_r = 0;
        self.num = 0;
        self.count = 0;
        self.rank = 0;
        self.ents = vec![0; (nbe + 1).max(1) as usize];
        self.refs.clear();
    }

    pub fn nb_references(&self) -> i32 {
        self.nb_r
    }

    pub fn nb_entities(&self) -> i32 {
        self.nb_e
    }

    pub fn set_nb_entities(&mut self, nbe: i32) {
        if nbe as usize <= self.ents.len().saturating_sub(1) {
            return;
        }
        let mut ents = vec![0i32; (nbe + 1) as usize];
        for i in 1..=self.nb_e as usize {
            if i < self.ents.len() {
                ents[i] = self.ents[i];
            }
        }
        self.ents = ents;
        self.nb_e = nbe;
    }

    /// `SetNumber` (`cxx:124-216`) — positive current entity.
    pub fn set_number(&mut self, number: i32) {
        if number <= 0 || number > self.nb_e {
            return;
        }
        if self.num == number {
            return;
        }
        self.num = number;
        let val = self.ents.get(number as usize).copied().unwrap_or(0);
        if val == 0 {
            self.count = 0;
            self.rank = 0;
        } else if val > 0 {
            self.count = 1;
            self.rank = -1;
        } else if val < -1 {
            self.rank = -val;
            self.count = 0;
            if self.refs.get((self.rank + 1) as usize).copied().unwrap_or(0) == 0 {
                self.count = -self.refs.get(self.rank as usize).copied().unwrap_or(0);
            } else {
                let mut j = 1;
                loop {
                    let v = self.refs.get((self.rank + j) as usize).copied().unwrap_or(0);
                    if v >= 0 {
                        if v > 0 {
                            self.count += 1;
                        }
                        break;
                    }
                    self.count += 1;
                    j += 1;
                }
            }
        } else {
            self.count = 0;
            self.rank = -1;
        }
    }

    pub fn number(&self) -> i32 {
        self.num
    }

    /// `Reservate` (`cxx:273-323`) — positive count only path.
    pub fn reservate(&mut self, count: i32) {
        let count = if count < 0 { -count } else { count };
        if self.nb_r == 0 {
            let mut up = self.nb_e / 2 + 1;
            if up < 2 {
                up = 2;
            }
            if up < count {
                up = count * 3 / 2;
            }
            self.refs = vec![0; (up + 1) as usize];
            self.nb_r = 2;
        }
        let old_up = self.refs.len() as i32 - 1;
        if self.nb_r + count < old_up {
            return;
        }
        let mut up = old_up * 3 / 2 + count;
        if up < 2 {
            up = 2;
        }
        let mut refs = vec![0i32; (up + 1) as usize];
        for i in 1..=old_up as usize {
            if i < self.refs.len() {
                refs[i] = self.refs[i];
            }
        }
        self.refs = refs;
    }

    /// `Add` (`cxx:325-397`) — positive ref.
    pub fn add(&mut self, r: i32) {
        if self.num == 0 {
            return;
        }
        let refr = if r < 0 { -r } else { r };
        if self.rank == 0 {
            if let Some(e) = self.ents.get_mut(self.num as usize) {
                *e = refr;
            }
            self.count = 1;
            self.rank = -1;
        } else if self.rank < 0 {
            self.reservate(2);
            self.rank = self.nb_r;
            let val = self.ents.get(self.num as usize).copied().unwrap_or(0);
            if let Some(e) = self.ents.get_mut(self.num as usize) {
                *e = -self.nb_r;
            }
            if self.count == 1 {
                self.ensure_refs((self.nb_r + 1) as usize);
                self.refs[(self.nb_r + 1) as usize] = -val;
                self.nb_r += 1;
            }
            self.ensure_refs((self.nb_r + 1) as usize);
            self.refs[(self.nb_r + 1) as usize] = refr;
            self.nb_r += 1;
            self.count += 1;
        } else if self.nb_r == self.rank + self.count {
            self.ensure_refs((self.nb_r + 1) as usize);
            let cur = self.refs[self.nb_r as usize];
            self.refs[self.nb_r as usize] = -cur;
            self.refs[(self.nb_r + 1) as usize] = refr;
            self.nb_r += 1;
            self.count += 1;
        } else if self
            .refs
            .get((self.rank + self.count + 1) as usize)
            .copied()
            .unwrap_or(-1)
            == 0
        {
            let idx = (self.rank + self.count) as usize;
            self.ensure_refs(idx + 1);
            let cur = self.refs[idx];
            self.refs[idx] = -cur;
            self.refs[idx + 1] = refr;
            self.count += 1;
        } else {
            self.reservate(self.count + 2);
            let rank = self.rank;
            self.rank = self.nb_r;
            if let Some(e) = self.ents.get_mut(self.num as usize) {
                *e = -self.rank;
            }
            for i in 1..self.count {
                self.ensure_refs((self.rank + i) as usize);
                self.refs[(self.rank + i) as usize] =
                    self.refs.get((rank + i) as usize).copied().unwrap_or(0);
                if let Some(r) = self.refs.get_mut((rank + i) as usize) {
                    *r = 0;
                }
            }
            let last = (self.rank + self.count) as usize;
            self.ensure_refs(last + 1);
            let old = self.refs.get((rank + self.count) as usize).copied().unwrap_or(0);
            self.refs[last] = -old;
            if let Some(r) = self.refs.get_mut((rank + self.count) as usize) {
                *r = 0;
            }
            self.refs[last + 1] = refr;
            self.count += 1;
            self.nb_r = self.rank + self.count + 1;
        }
    }

    pub fn length(&self) -> i32 {
        self.count
    }

    /// `Value` (`cxx:418-442`).
    pub fn value(&self, num: i32) -> i32 {
        if self.num == 0 || num <= 0 || num > self.count || self.count == 0 {
            return 0;
        }
        if self.rank <= 0 {
            return self.ents.get(self.num as usize).copied().unwrap_or(0);
        }
        let val = self
            .refs
            .get((self.rank + num) as usize)
            .copied()
            .unwrap_or(0);
        if val < 0 {
            -val
        } else {
            val
        }
    }

    pub fn clear(&mut self) {
        if self.nb_r == 0 {
            return;
        }
        for e in &mut self.ents {
            *e = 0;
        }
        self.nb_r = 0;
        for r in &mut self.refs {
            *r = 0;
        }
    }

    fn ensure_refs(&mut self, idx: usize) {
        if idx >= self.refs.len() {
            self.refs.resize(idx + 1, 0);
        }
    }
}
