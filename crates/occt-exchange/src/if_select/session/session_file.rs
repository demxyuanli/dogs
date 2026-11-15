//! `IFSelect_SessionFile` (`IFSelect_SessionFile.cxx`) — persist lines + own params.

use std::fs;
use std::sync::{Arc, Mutex};

use super::basic_dumper::BasicDumper;
use super::session_dumper::first_dumper;
use super::work_session::WorkSession;

/// `IFSelect_SessionFile`.
pub struct SessionFile {
    session: Option<Arc<Mutex<WorkSession>>>,
    lines: Vec<String>,
    params: Vec<String>,
    last_gen: i32,
    done: bool,
    own_flag: bool,
    new_num: i32,
    immutable: bool,
}

impl SessionFile {
    pub fn empty() -> Self {
        Self {
            session: None,
            lines: Vec::new(),
            params: Vec::new(),
            last_gen: 0,
            done: false,
            own_flag: false,
            new_num: 0,
            immutable: false,
        }
    }

    /// `IFSelect_SessionFile(WS)` (`hxx:75`).
    pub fn for_read(ws: Arc<Mutex<WorkSession>>) -> Self {
        BasicDumper::ensure_library();
        Self {
            session: Some(ws),
            lines: Vec::new(),
            params: Vec::new(),
            last_gen: 0,
            done: false,
            own_flag: false,
            new_num: 0,
            immutable: false,
        }
    }

    /// Write ctor (`hxx:81-82`) — immediately writes.
    pub fn write_now(ws: Arc<Mutex<WorkSession>>, filename: &str) -> Self {
        let mut sf = Self::for_read(ws);
        sf.immutable = true;
        let _ = sf.write(filename);
        sf
    }

    pub fn clear_lines(&mut self) {
        self.lines.clear();
    }
    pub fn nb_lines(&self) -> i32 {
        self.lines.len() as i32
    }
    pub fn line(&self, num: i32) -> &str {
        self.lines
            .get((num as usize).wrapping_sub(1))
            .map(|s| s.as_str())
            .unwrap_or("")
    }
    pub fn add_line(&mut self, line: &str) {
        self.lines.push(line.to_string());
    }
    pub fn remove_last_line(&mut self) {
        let _ = self.lines.pop();
    }

    pub fn write_file(&mut self, name: &str) -> bool {
        match fs::write(name, self.lines.join("\n") + "\n") {
            Ok(()) => {
                self.lines.clear();
                true
            }
            Err(_) => false,
        }
    }

    pub fn read_file(&mut self, name: &str) -> bool {
        match fs::read_to_string(name) {
            Ok(text) => {
                if let Some(first) = text.lines().next() {
                    if !self.recognize_file(first) {
                        return false;
                    }
                }
                self.lines.clear();
                for l in text.lines() {
                    self.lines.push(l.to_string());
                }
                true
            }
            Err(_) => false,
        }
    }

    pub fn recognize_file(&self, headerline: &str) -> bool {
        headerline.contains("SESSIONFILE") || headerline.contains("XSTEP") || !headerline.is_empty()
    }

    pub fn write(&mut self, filename: &str) -> i32 {
        let st = self.write_session();
        if st != 0 {
            return st;
        }
        let st = self.write_end();
        if st != 0 {
            return st;
        }
        if self.write_file(filename) {
            self.done = true;
            0
        } else {
            -1
        }
    }

    pub fn read(&mut self, filename: &str) -> i32 {
        if self.immutable {
            return 1;
        }
        if !self.read_file(filename) {
            return -1;
        }
        let st = self.read_session();
        if st != 0 {
            return st;
        }
        let st = self.read_end();
        self.done = st == 0;
        st
    }

    /// `WriteSession` (`cxx:211+`) — generals + named selections from Part A hub.
    pub fn write_session(&mut self) -> i32 {
        self.lines.clear();
        self.done = true;
        // cxx:231 `!XSTEP SESSION V1 <WorkSession type>`
        self.add_line("!XSTEP SESSION V1 IFSelect_WorkSession");
        self.add_line("!GENERALS");
        let err = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| if ws.error_handle() { 1 } else { 0 })
            .unwrap_or(1);
        self.add_line(&format!("ErrorHandle {err}"));

        // IntParams / Texts: Part A hub has no IntParam item table yet.
        // UNPORTED: ItemIdents(IntParam/Text) dump (IFSelect_SessionFile.cxx:241-288)

        let sels: Vec<(String, String)> = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| {
                ws.named_selections()
                    .into_iter()
                    .map(|(n, sel)| (n, sel.label()))
                    .collect()
            })
            .unwrap_or_default();
        if !sels.is_empty() {
            self.add_line("!SELECTIONS");
            for (name, label) in &sels {
                // NewItem + WriteOwn abbreviated: name + type label.
                // Full Extract D/R, LIST bounds, WriteOwn dumper chain:
                // UNPORTED detail (IFSelect_SessionFile.cxx:300-320)
                self.add_line(&format!(" {name} Selection \"{label}\""));
            }
            // UNPORTED: !SOURCES NbSources walk (IFSelect_SessionFile.cxx:323-352)
            // UNPORTED: !MODIFIERS / !TRANSFORMERS / !DISPATCHES (cxx:354+)
        }
        0
    }

    pub fn write_end(&mut self) -> i32 {
        // cxx:508 WriteEnd
        self.add_line("!END_SESSION");
        0
    }

    pub fn write_line(&mut self, line: &str, follow: char) {
        if follow != '\0' {
            self.add_line(&format!("{line}{follow}"));
        } else {
            self.add_line(line);
        }
    }

    pub fn write_own(&mut self, type_name: &str) -> bool {
        let mut d = first_dumper();
        while let Some(dump) = d {
            if dump.write_own(self, type_name) {
                return true;
            }
            d = dump.next();
        }
        false
    }

    /// `ReadSession` (`cxx:559+`) — header + GENERALS + SELECTIONS stub.
    pub fn read_session(&mut self) -> i32 {
        self.done = true;
        if !self.read_line() {
            return 1;
        }
        // cxx:572-583 header: !XSTEP SESSION V1 <type>
        if self.params.len() != 4
            || self.params[0] != "!XSTEP"
            || self.params[1] != "SESSION"
        {
            println!("File Form Incorrect");
            return 1;
        }
        if !self.read_line() {
            return 1;
        }
        // Generals section
        let in_generals = self.params.len() == 1 && self.params[0] == "!GENERALS";
        while in_generals {
            if !self.read_line() {
                return 1;
            }
            if self.params.is_empty() {
                continue;
            }
            if self.params[0].starts_with('!') {
                break;
            }
            if self.params[0] == "ErrorHandle" {
                if self.params.len() != 2 {
                    println!("ErrorHandle Description Incorrect");
                    continue;
                }
                if let Some(sess) = &self.session {
                    if let Ok(mut ws) = sess.lock() {
                        if self.params[1] == "0" {
                            ws.set_error_handle(false);
                        } else if self.params[1] == "1" {
                            ws.set_error_handle(true);
                        } else {
                            println!("ErrorHandle Incorrect : {}", self.params[1]);
                        }
                    }
                }
            } else {
                println!(
                    "Unknown General Parameter : {} , ignored",
                    self.params[0]
                );
            }
        }
        // Remaining sections (!INTEGERS / !TEXTS / !SELECTIONS / !SOURCES / ...)
        // need full item AddItem + ReadOwn dumper chain.
        // Current params already hold the next section header (cxx:636 guard).
        // UNPORTED: IntParam/Text/Selection/Modifier/Dispatch ReadSession body
        // (IFSelect_SessionFile.cxx:636+)
        loop {
            if self.params.is_empty() {
                if !self.read_line() {
                    break;
                }
                continue;
            }
            if self.params[0].contains("END") {
                break;
            }
            // Skip through remaining content without inventing item rebuild.
            if !self.read_line() {
                break;
            }
        }
        0
    }

    pub fn read_end(&self) -> i32 {
        // cxx:1032 ReadEnd — last consumed line should be !END_SESSION
        if self
            .params
            .first()
            .map(|s| s.contains("END"))
            .unwrap_or_else(|| {
                self.lines
                    .last()
                    .map(|s| s.contains("END"))
                    .unwrap_or(false)
            })
        {
            0
        } else {
            1
        }
    }

    pub fn split_line(&mut self, line: &str) {
        self.params.clear();
        for p in line.split_whitespace() {
            self.params.push(p.to_string());
        }
    }

    pub fn read_line(&mut self) -> bool {
        if self.lines.is_empty() {
            return false;
        }
        let line = self.lines.remove(0);
        self.split_line(&line);
        true
    }

    pub fn send_void(&mut self) {
        self.write_line(if self.own_flag { ":$" } else { "$" }, '\0');
    }

    pub fn send_text(&mut self, text: &str) {
        let t = if self.own_flag {
            format!(":\"{text}\"")
        } else {
            format!("\"{text}\"")
        };
        self.write_line(&t, '\0');
    }

    pub fn send_item_name(&mut self, name: &str) {
        let t = if self.own_flag {
            format!(":{name}")
        } else {
            name.to_string()
        };
        self.write_line(&t, '\0');
    }

    pub fn set_own(&mut self, mode: bool) {
        self.own_flag = mode;
    }
    pub fn set_last_general(&mut self, lastgen: i32) {
        self.last_gen = lastgen;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_params(&self) -> i32 {
        self.params.len() as i32
    }
    pub fn is_void(&self, num: i32) -> bool {
        self.params
            .get((num as usize).wrapping_sub(1))
            .map(|p| p == "$" || p == ":$")
            .unwrap_or(true)
    }
    pub fn is_text(&self, num: i32) -> bool {
        self.params
            .get((num as usize).wrapping_sub(1))
            .map(|p| p.starts_with('"') || p.starts_with(":\""))
            .unwrap_or(false)
    }
    pub fn param_value(&self, num: i32) -> &str {
        self.params
            .get((num as usize).wrapping_sub(1))
            .map(|s| s.as_str())
            .unwrap_or("")
    }
}
