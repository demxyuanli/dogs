//! `Interface_BitMap` (`Interface_BitMap.cxx`).

/// `Interface_BitMap` — packed boolean flags per 1-based item.
#[derive(Debug, Clone)]
pub struct BitMap {
    nb_items: i32,
    nb_words: i32,
    nb_flags: i32,
    /// Packed words; layout `word = nb_words * flag + (item >> 5)`.
    flags: Vec<i32>,
    names: Vec<String>,
}

impl Default for BitMap {
    fn default() -> Self {
        Self::new()
    }
}

impl BitMap {
    /// Empty bitmap (`cxx:17-20`).
    pub fn new() -> Self {
        let mut b = Self {
            nb_items: 0,
            nb_words: 0,
            nb_flags: 0,
            flags: Vec::new(),
            names: Vec::new(),
        };
        b.initialize(0, 0);
        b
    }

    /// `Interface_BitMap(nbitems, resflags)` (`cxx:22-25`).
    pub fn with_items(nb_items: i32, res_flags: i32) -> Self {
        let mut b = Self::new();
        b.initialize(nb_items, res_flags);
        b
    }

    /// `Initialize(nbitems, resflags)` (`cxx:27-33`).
    pub fn initialize(&mut self, nb_items: i32, res_flags: i32) {
        self.nb_items = nb_items;
        self.nb_words = nb_items / 32 + 1;
        self.nb_flags = 0;
        let len = (self.nb_words * (res_flags + 1)) as usize;
        self.flags = vec![0; len.max(1)];
        self.names.clear();
    }

    /// `Initialize(other, copied)` (`cxx:41-59`).
    pub fn initialize_from(&mut self, other: &BitMap, copied: bool) {
        self.nb_items = other.nb_items;
        self.nb_words = other.nb_words;
        self.nb_flags = other.nb_flags;
        if copied {
            self.flags = other.flags.clone();
            self.names = other.names.clone();
        } else {
            self.flags = other.flags.clone();
            self.names = other.names.clone();
        }
    }

    /// `Reservate` (`cxx:61-81`).
    pub fn reservate(&mut self, more_flags: i32) {
        if self.nb_words <= 0 {
            self.nb_words = 1;
        }
        let nb = self.flags.len() as i32 - 1;
        let nb_flags = if self.nb_words > 0 {
            nb / self.nb_words - 1
        } else {
            0
        };
        if nb_flags >= self.nb_flags + more_flags {
            return;
        }
        let nbw = self.nb_words * (self.nb_flags + more_flags + 2);
        let mut flags = vec![0i32; (nbw + 1) as usize];
        let copy_to = (nb + 1).min(nbw + 1) as usize;
        flags[..copy_to.min(self.flags.len())]
            .copy_from_slice(&self.flags[..copy_to.min(self.flags.len())]);
        self.flags = flags;
    }

    /// `AddFlag` (`cxx:112-138`).
    pub fn add_flag(&mut self, name: &str) -> i32 {
        self.reservate(1);
        let mut deja = 0i32;
        for (i, n) in self.names.iter_mut().enumerate() {
            if n == "." {
                *n = name.to_string();
                deja = (i + 1) as i32;
                break;
            }
        }
        if deja == 0 {
            self.names.push(name.to_string());
        }
        self.nb_flags += 1;
        if deja != 0 {
            deja
        } else {
            self.nb_flags
        }
    }

    pub fn nb_flags(&self) -> i32 {
        self.nb_flags
    }

    pub fn length(&self) -> i32 {
        self.nb_items
    }

    /// `Value` (`cxx:234-248`).
    pub fn value(&self, item: i32, flag: i32) -> bool {
        if self.flags.is_empty() || self.nb_words <= 0 {
            return false;
        }
        let numw = (self.nb_words * flag + (item >> 5)) as usize;
        if numw >= self.flags.len() {
            return false;
        }
        let val = self.flags[numw];
        if val == 0 {
            return false;
        }
        if val == !0 {
            return true;
        }
        let numb = item & 31;
        ((1 << numb) & val) != 0
    }

    pub fn set_value(&mut self, item: i32, val: bool, flag: i32) {
        if val {
            self.set_true(item, flag);
        } else {
            self.set_false(item, flag);
        }
    }

    /// `SetTrue` (`cxx:262-267`).
    pub fn set_true(&mut self, item: i32, flag: i32) {
        if self.nb_words <= 0 {
            return;
        }
        let numw = (self.nb_words * flag + (item >> 5)) as usize;
        if numw >= self.flags.len() {
            return;
        }
        let numb = item & 31;
        self.flags[numw] |= 1 << numb;
    }

    /// `SetFalse` (`cxx:269-279`).
    pub fn set_false(&mut self, item: i32, flag: i32) {
        if self.nb_words <= 0 {
            return;
        }
        let numw = (self.nb_words * flag + (item >> 5)) as usize;
        if numw >= self.flags.len() {
            return;
        }
        let val = self.flags[numw];
        if val == 0 {
            return;
        }
        let numb = item & 31;
        self.flags[numw] &= !(1 << numb);
    }

    /// `CTrue` — set true; returns previous value (`cxx:281-299`).
    pub fn c_true(&mut self, item: i32, flag: i32) -> bool {
        if self.nb_words <= 0 {
            return false;
        }
        let numw = (self.nb_words * flag + (item >> 5)) as usize;
        if numw >= self.flags.len() {
            return false;
        }
        let numb = item & 31;
        let mot = 1 << numb;
        let val = &mut self.flags[numw];
        if *val == 0 {
            *val = mot;
            return false;
        }
        let res = *val & mot;
        *val |= mot;
        res != 0
    }

    /// `Init` (`cxx:321-343`).
    pub fn init(&mut self, val: bool, flag: i32) {
        if self.nb_words <= 0 {
            return;
        }
        let (i1, ii) = if flag < 0 {
            (0, self.nb_words * (self.nb_flags + 1))
        } else {
            (self.nb_words * flag, self.nb_words)
        };
        let fill = if val { !0i32 } else { 0 };
        for i in 0..ii {
            let idx = (i1 + i) as usize;
            if idx < self.flags.len() {
                self.flags[idx] = fill;
            }
        }
    }

    pub fn clear(&mut self) {
        self.flags.clear();
        self.initialize(0, 0);
    }
}
