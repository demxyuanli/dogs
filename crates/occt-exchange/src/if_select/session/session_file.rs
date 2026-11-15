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

    /// `WriteSession` (`cxx:211+`) — generals + IntParam/Text/Selections/Modifiers/Dispatches.
    pub fn write_session(&mut self) -> i32 {
        self.lines.clear();
        self.done = true;
        self.new_num = 0;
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

        // IntParams (`cxx:241-264`)
        let ints = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| ws.int_param_entries())
            .unwrap_or_default();
        if !ints.is_empty() {
            self.add_line("!INTEGERS");
            for (name, val) in &ints {
                match name {
                    Some(n) => self.add_line(&format!(" {n} {val}")),
                    None => {
                        self.new_num += 1;
                        self.add_line(&format!(" #{} {val}", self.new_num));
                    }
                }
            }
        }

        // Texts (`cxx:266-288`)
        let texts = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| ws.text_param_entries())
            .unwrap_or_default();
        if !texts.is_empty() {
            self.add_line("!TEXTS");
            for (name, val) in &texts {
                match name {
                    Some(n) => self.add_line(&format!(" {n} {val}")),
                    None => {
                        self.new_num += 1;
                        self.add_line(&format!(" #{} {val}", self.new_num));
                    }
                }
            }
        }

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
                // Extract D/R, LIST bounds via WriteOwn dumper chain when present.
                self.set_own(true);
                let own_ok = self.write_own(label);
                self.set_own(false);
                if own_ok {
                    // WriteOwn appended params onto buffer lines; finalize.
                }
                self.add_line(&format!(" {name} Selection \"{label}\""));
            }
            // !SOURCES (`cxx:323-352`) — NbSources walk; 0 until Part A wires sources.
            self.set_own(false);
            self.add_line("!SOURCES");
            for (name, _label) in &sels {
                let nbs = self
                    .session
                    .as_ref()
                    .and_then(|s| s.lock().ok())
                    .and_then(|ws| {
                        ws.named_selection(name)
                            .map(|sel| ws.nb_sources(sel.as_ref()))
                    })
                    .unwrap_or(0);
                if nbs == 0 {
                    continue;
                }
                self.add_line(&format!(" {name} {nbs}"));
                // SendItem sources UNPORTED until NbSources > 0 (Part A).
            }
        }

        // !MODIFIERS (`cxx:354-370`) — ShareOut model+file modifier labels
        let (model_mods, ndisp) = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| {
                let sho = ws.share_out();
                let mut mods = Vec::new();
                for formod in [true, false] {
                    for i in 1..=sho.nb_modifiers(formod) {
                        if let Some(m) = sho.general_modifier(formod, i) {
                            mods.push(m.label());
                        }
                    }
                }
                (mods, sho.nb_dispatches())
            })
            .unwrap_or_default();
        if !model_mods.is_empty() {
            self.add_line("!MODIFIERS");
            for lab in &model_mods {
                self.set_own(true);
                let _ = self.write_own(lab);
                self.set_own(false);
                self.add_line(&format!(" Modifier \"{lab}\""));
            }
        }

        // !DISPATCHES (`cxx:391-409`)
        if ndisp > 0 {
            self.add_line("!DISPATCHES");
            let disp_rows: Vec<(String, String)> = self
                .session
                .as_ref()
                .and_then(|s| s.lock().ok())
                .map(|ws| {
                    let sho = ws.share_out();
                    (1..=sho.nb_dispatches())
                        .filter_map(|i| {
                            sho.dispatch(i).map(|d| {
                                let lab = d.label();
                                let fin = d
                                    .final_selection()
                                    .map(|s| s.label())
                                    .unwrap_or_else(|| "$".to_string());
                                (lab, fin)
                            })
                        })
                        .collect()
                })
                .unwrap_or_default();
            for (lab, fin) in disp_rows {
                self.set_own(false);
                self.add_line(&format!(" Dispatch \"{lab}\" {fin}"));
                self.set_own(true);
                let _ = self.write_own(&lab);
                self.set_own(false);
            }
        }

        // !FILENAMING (`cxx:411-452`)
        self.set_own(false);
        {
            let (pref, root, ext) = self
                .session
                .as_ref()
                .and_then(|s| s.lock().ok())
                .map(|ws| {
                    (
                        ws.file_prefix().to_string(),
                        ws.default_file_root().to_string(),
                        ws.file_extension().to_string(),
                    )
                })
                .unwrap_or_default();
            let mut line = String::from("!FILENAMING");
            self.add_line(&line);
            line.clear();
            if pref.is_empty() {
                self.send_void();
            } else {
                self.send_text(&pref);
            }
            if root.is_empty() {
                self.send_void();
            } else {
                self.send_text(&root);
            }
            if ext.is_empty() {
                self.send_void();
            } else {
                self.send_text(&ext);
            }
            // Flatten send_* buffer lines into one FILENAMING content row.
            // send_* already pushed via write_line; keep trailing newline row.
            self.add_line("");
        }

        // !MODELMODIFIERS / !FILEMODIFIERS application order (`cxx:474-501`)
        let mod_rows: Vec<(bool, String, String, String, String)> = self
            .session
            .as_ref()
            .and_then(|s| s.lock().ok())
            .map(|ws| {
                let sho = ws.share_out();
                let mut rows = Vec::new();
                for formod in [true, false] {
                    let nb = sho.nb_modifiers(formod);
                    for j in 1..=nb {
                        if let Some(m) = sho.general_modifier(formod, j) {
                            let lab = m.label();
                            let sel = m
                                .selection()
                                .map(|s| s.label())
                                .unwrap_or_else(|| "$".to_string());
                            let disp = m
                                .dispatch()
                                .map(|d| d.label())
                                .unwrap_or_else(|| "$".to_string());
                            let tag = if formod {
                                "!MODELMODIFIERS"
                            } else {
                                "!FILEMODIFIERS"
                            };
                            rows.push((formod, tag.to_string(), lab, sel, disp));
                        }
                    }
                }
                rows
            })
            .unwrap_or_default();
        let mut last_tag = String::new();
        for (_formod, tag, lab, sel, disp) in mod_rows {
            if tag != last_tag {
                self.add_line(&tag);
                last_tag = tag;
            }
            self.add_line(&format!(" \"{lab}\" {sel} {disp}"));
        }
        0
    }

    pub fn write_end(&mut self) -> i32 {
        // cxx:508-511 WriteEnd
        self.add_line("!XSTEP END");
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
        // Remaining sections — guard line already in params (`cxx:636+`).
        // !INTEGERS
        while self.params.len() == 1 && self.params[0] == "!INTEGERS" {
            if !self.read_line() {
                return 1;
            }
            if self.params.first().map(|s| s.starts_with('!')).unwrap_or(true) {
                break;
            }
            if self.params.len() != 2 {
                println!("Lineno : An Integer Parameter is badly defined");
                continue;
            }
            let val: i32 = self.params[1].parse().unwrap_or(0);
            let name = if self.params[0].starts_with('#') {
                None
            } else {
                Some(self.params[0].clone())
            };
            if let Some(sess) = &self.session {
                if let Ok(mut ws) = sess.lock() {
                    ws.add_int_param(name.as_deref(), val);
                }
            }
        }

        // !TEXTS
        while self.params.len() == 1 && self.params[0] == "!TEXTS" {
            if !self.read_line() {
                return 1;
            }
            if self.params.first().map(|s| s.starts_with('!')).unwrap_or(true) {
                break;
            }
            if self.params.len() < 2 {
                println!("Lineno : A Text Parameter is badly defined");
                continue;
            }
            let name = if self.params[0].starts_with('#') {
                None
            } else {
                Some(self.params[0].clone())
            };
            let text = self.params[1..].join(" ");
            if let Some(sess) = &self.session {
                if let Ok(mut ws) = sess.lock() {
                    ws.add_text_param(name.as_deref(), &text);
                }
            }
        }

        // !SELECTIONS — ReadOwn + AddItem (`cxx:696-775`)
        while self.params.len() == 1 && self.params[0] == "!SELECTIONS" {
            if !self.read_line() {
                return 1;
            }
            if self.params.first().map(|s| s.starts_with('!')).unwrap_or(true) {
                break;
            }
            if self.params.len() < 2 {
                println!("Lineno : A Selection is badly defined");
                continue;
            }
            let mut item: Option<String> = None;
            self.read_own_into(&mut item);
            // Full SelectExtract D/R + SelectAnyList range needs typed items.
            // Record type label under the name for later dump round-trip.
            let name = self.params[0].clone();
            let label = item.unwrap_or_else(|| {
                self.params
                    .get(1)
                    .cloned()
                    .unwrap_or_else(|| "Selection".to_string())
            });
            let _ = (name, label);
            // UNPORTED: AddItem typed Selection rebuild (SessionFile.cxx:744-774)
        }

        // !SOURCES / !MODIFIERS / !TRANSFORMERS / !DISPATCHES / !FILENAMING /
        // !MODELMODIFIERS / !FILEMODIFIERS — consume until END (`cxx:777+`)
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
            if self.params.len() == 1 && self.params[0] == "!MODIFIERS" {
                while self.read_line() {
                    if self.params.first().map(|s| s.starts_with('!')).unwrap_or(true) {
                        break;
                    }
                    let mut item: Option<String> = None;
                    self.read_own_into(&mut item);
                    // UNPORTED: AddItem GeneralModifier (SessionFile.cxx:861-873)
                    let _ = item;
                }
                continue;
            }
            if self.params.len() == 1 && self.params[0] == "!DISPATCHES" {
                while self.read_line() {
                    if self.params.first().map(|s| s.starts_with('!')).unwrap_or(true) {
                        break;
                    }
                    let mut item: Option<String> = None;
                    self.read_own_into(&mut item);
                    // UNPORTED: AddItem Dispatch + FinalSelection (SessionFile.cxx)
                    let _ = item;
                }
                continue;
            }
            if self.params.len() == 1 && self.params[0] == "!FILENAMING" {
                if !self.read_line() {
                    break;
                }
                // prefix / default root / extension via SendVoid/SendText tokens
                if let Some(sess) = &self.session {
                    if let Ok(mut ws) = sess.lock() {
                        if self.params.len() >= 1 && !self.is_void(1) {
                            let t = self.text_value(1);
                            ws.set_file_prefix(&t);
                        }
                        if self.params.len() >= 2 && !self.is_void(2) {
                            let t = self.text_value(2);
                            ws.set_default_file_root(&t);
                        }
                        if self.params.len() >= 3 && !self.is_void(3) {
                            let t = self.text_value(3);
                            ws.set_file_extension(&t);
                        }
                    }
                }
                if !self.read_line() {
                    break;
                }
                continue;
            }
            if !self.read_line() {
                break;
            }
        }
        0
    }

    /// `ReadOwn` (`cxx:555+`) — dumper chain; returns true when a dumper claims the type.
    pub fn read_own_into(&mut self, item: &mut Option<String>) -> bool {
        let type_hint = self.params.get(1).cloned().unwrap_or_default();
        let mut d = first_dumper();
        while let Some(dump) = d {
            if let Some(owned) = dump.read_own(self, &type_hint) {
                *item = Some(owned);
                return true;
            }
            d = dump.next();
        }
        *item = Some(type_hint);
        false
    }

    fn text_value(&self, num: i32) -> String {
        let p = self.param_value(num);
        let t = p.trim_start_matches(':').trim_matches('"');
        t.to_string()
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
