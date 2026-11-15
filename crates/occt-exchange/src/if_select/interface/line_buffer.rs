//! `Interface_LineBuffer` (`Interface_LineBuffer.cxx`).

/// Simple line buffer for Interface file writers (`hxx` / `cxx:19-208`).
#[derive(Debug, Clone)]
pub struct LineBuffer {
    line: Vec<u8>,
    max: i32,
    init: i32,
    keep: i32,
    get: i32,
    len: i32,
    friz: i32,
    kept: u8,
}

impl LineBuffer {
    /// `Interface_LineBuffer(size)` (`cxx:19-25`).
    pub fn new(size: i32) -> Self {
        let size = size.max(1);
        let mut line = vec![0u8; (size + 1) as usize];
        line[0] = 0;
        Self {
            line,
            max: size,
            init: 0,
            keep: 0,
            get: 0,
            len: 0,
            friz: 0,
            kept: 0,
        }
    }

    pub fn set_max(&mut self, the_max: i32) {
        if the_max > self.line.len() as i32 - 1 {
            return; // Standard_OutOfRange in cxx
        }
        if the_max <= 0 {
            self.max = self.line.len() as i32 - 1;
        } else {
            self.max = the_max;
        }
    }

    pub fn set_initial(&mut self, the_initial: i32) {
        if self.friz > 0 {
            return;
        }
        if the_initial >= self.max {
            return;
        }
        self.init = if the_initial <= 0 { 0 } else { the_initial };
    }

    pub fn set_keep(&mut self) {
        self.keep = -self.len;
    }

    pub fn can_get(&mut self, the_more: i32) -> bool {
        self.get = the_more;
        if (self.len + self.init + the_more) <= self.max {
            return true;
        }
        if self.keep < 0 {
            self.keep = -self.keep;
        }
        false
    }

    pub fn freeze_initial(&mut self) {
        self.friz = self.init + 1;
        self.init = 0;
    }

    pub fn clear(&mut self) {
        self.get = 0;
        self.keep = 0;
        self.len = 0;
        self.friz = 0;
        if !self.line.is_empty() {
            self.line[0] = 0;
        }
    }

    pub fn content(&self) -> &str {
        let end = self
            .line
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(self.line.len());
        std::str::from_utf8(&self.line[..end]).unwrap_or("")
    }

    pub fn length(&self) -> i32 {
        self.len + self.init
    }

    fn prepare(&mut self) {
        if self.init > 0 {
            if (self.len + self.init) > self.max {
                return;
            }
            let init = self.init as usize;
            let len = self.len as usize;
            // Shift content right by init blanks (`cxx:106-113`).
            for i in (1..=len + 1).rev() {
                self.line[i + init] = self.line[i];
            }
            for i in 1..=init {
                self.line[i] = b' ';
            }
            // Index 0 holds first char in OCCT Array1(1..); we keep 0-based with
            // content starting at 0 after prepare for Move. Rebuild: OCCT uses
            // 1-based; after blank insert content starts at index 1+init.
            // Mirror: store content starting at index 0 always; blanks prepended.
            let mut rebuilt = vec![0u8; self.line.len()];
            for i in 0..init {
                rebuilt[i] = b' ';
            }
            for i in 0..=len {
                rebuilt[init + i] = self.line[i];
            }
            self.line = rebuilt;
        }
        if self.keep > 0 {
            self.keep += self.init + 1;
        }
        if self.keep > 0 && (self.len + self.get + self.init - self.keep) >= self.max {
            self.keep = 0;
        }
        if self.keep > 0 {
            let k = self.keep as usize;
            self.kept = self.line[k.saturating_sub(1).min(self.line.len().saturating_sub(1))];
            if k > 0 && k <= self.line.len() {
                self.line[k - 1] = 0;
            }
        }
    }

    fn keep_apply(&mut self) {
        if self.keep > 0 {
            let keep = self.keep as usize;
            self.line[0] = self.kept;
            let upper = (self.len + self.init + 1) as usize;
            for i in keep + 1..=upper.min(self.line.len()) {
                let dest = i - keep + 1;
                if dest < self.line.len() && i < self.line.len() {
                    self.line[dest.saturating_sub(1)] = self.line[i.saturating_sub(1)];
                }
            }
            self.len = self.len + self.init - self.keep + 1;
        } else {
            self.clear();
            return;
        }
        self.get = 0;
        self.keep = 0;
        if self.friz > 0 {
            self.init = self.friz - 1;
            self.friz = 0;
        }
    }

    /// `Move` into a String (`cxx:158-163`).
    pub fn move_to(&mut self) -> String {
        self.prepare();
        let s = self.content().to_string();
        self.keep_apply();
        s
    }

    pub fn add_str(&mut self, text: &str) {
        self.add_bytes(text.as_bytes());
    }

    pub fn add_bytes(&mut self, text: &[u8]) {
        let lntext = text.len() as i32;
        let lnt = if lntext > (self.max - self.len - self.init) {
            self.max - self.len - self.init
        } else {
            lntext
        };
        if lnt <= 0 {
            return;
        }
        let lnt_u = lnt as usize;
        let start = self.len as usize;
        // Ensure capacity (1-based OCCT stores at myLen+i with null at end).
        let need = start + lnt_u + 1;
        if self.line.len() < need {
            self.line.resize(need, 0);
        }
        for i in 0..lnt_u {
            self.line[start + i] = text[i];
        }
        self.len += lnt;
        self.line[self.len as usize] = 0;
    }

    pub fn add_char(&mut self, c: char) {
        let b = c as u8;
        let need = self.len as usize + 2;
        if self.line.len() < need {
            self.line.resize(need, 0);
        }
        self.line[self.len as usize] = b;
        self.len += 1;
        self.line[self.len as usize] = 0;
    }
}

impl Default for LineBuffer {
    fn default() -> Self {
        Self::new(10)
    }
}
