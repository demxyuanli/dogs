//! `IGESData_IGESWriter::SendModel` path for InterfaceModel (`IGESData_IGESWriter.cxx:124+`).

use std::io::Write;

use crate::if_select::model::InterfaceModel;

use super::iges_entity_info::as_iges_info;

fn sec_line(section: char, seq: usize, content: &str, width: usize) -> String {
    let mut s = String::with_capacity(80);
    for ch in content.chars().take(width) {
        s.push(ch);
    }
    s.push_str(&" ".repeat(width.saturating_sub(s.len())));
    s.push(section);
    s.push_str(&format!("{seq:07}"));
    s
}

fn param_line(content: &str, de_pointer: usize, seq: usize) -> String {
    let mut s = String::with_capacity(80);
    for ch in content.chars().take(64) {
        s.push(ch);
    }
    s.push_str(&" ".repeat(64usize.saturating_sub(s.len())));
    s.push_str(&format!(" {de_pointer:07}P{seq:07}"));
    s
}

/// Minimal IGES writer driven by InterfaceModel / IgesEntityInfo.
///
/// Full ReadWriteModule::WriteOwnParams is UNPORTED; directory + type/form
/// parameter stub follow SendModel section order (S/G/D+P/T).
pub struct IgesModelWriter<'a> {
    model: &'a dyn InterfaceModel,
    write_mode: i32,
    start: Vec<String>,
    global: Vec<String>,
    dirs: Vec<String>,
    params: Vec<String>,
}

impl<'a> IgesModelWriter<'a> {
    pub fn new(model: &'a dyn InterfaceModel) -> Self {
        Self {
            model,
            write_mode: 0,
            start: Vec::new(),
            global: Vec::new(),
            dirs: Vec::new(),
            params: Vec::new(),
        }
    }

    pub fn set_write_mode(&mut self, mode: i32) {
        self.write_mode = mode;
    }

    /// `SendModel` (`cxx:124-194`) — SectionS / G / DP / T.
    pub fn send_model(&mut self) {
        let _ = self.write_mode;
        self.section_g();
        self.sections_dp();
    }

    fn section_g(&mut self) {
        let nb = self.model.nb_entities();
        let g = format!(
            "1H,,1H;,4HIGES,8HPORT-RUST,16HIGESSelect Writer,32,38,6,308,15,,1.0,1,2HMM,1,0.01,15H00000000.000000,0.0001,{nb},,,,;"
        );
        self.global.push(sec_line('G', 1, &g, 72));
    }

    fn sections_dp(&mut self) {
        let nb = self.model.nb_entities();
        let info = as_iges_info(self.model);
        let mut pseq = 1usize;
        for i in 1..=nb {
            let ty = info
                .and_then(|inf| inf.iges_type_number(i))
                .unwrap_or(0);
            let form = info
                .and_then(|inf| inf.iges_form_number(i))
                .unwrap_or(0);
            let blank = info.and_then(|inf| inf.blank_status(i)).unwrap_or(0);
            let sub = info
                .and_then(|inf| inf.subordinate_status(i))
                .unwrap_or(0);
            let use_fl = info.and_then(|inf| inf.use_flag(i)).unwrap_or(0);
            let hier = info
                .and_then(|inf| inf.hierarchy_status(i))
                .unwrap_or(0);
            let status = blank * 1000 + sub * 100 + use_fl * 10 + hier;

            let own = format!("{ty};");
            let de = (2 * i - 1) as usize;
            let p_start = pseq;
            self.params.push(param_line(&own, de, pseq));
            pseq += 1;
            let n_param_lines = 1usize;

            let d1 = format!("{ty:>8}{p_start:>8}{0:>8}{0:>8}{status:>8}{0:>8}{0:>8}{0:>8}", 0);
            let d2 = format!(
                "{ty:>8}{0:>8}{form:>8}{n_param_lines:>8}{0:>8}{0:>8}{0:>8}{i:>8}",
                0
            );
            self.dirs.push(sec_line('D', (2 * i - 1) as usize, &d1, 72));
            self.dirs.push(sec_line('D', (2 * i) as usize, &d2, 72));
        }
    }

    /// `Print` — assemble S/G/D/P/T sections.
    pub fn print<W: Write>(&self, out: &mut W) -> bool {
        let mut ok = true;
        if self.start.is_empty() {
            ok = writeln!(out, "{}", sec_line('S', 1, " ", 72)).is_ok() && ok;
        } else {
            for line in &self.start {
                ok = writeln!(out, "{line}").is_ok() && ok;
            }
        }
        for line in &self.global {
            ok = writeln!(out, "{line}").is_ok() && ok;
        }
        for line in &self.dirs {
            ok = writeln!(out, "{line}").is_ok() && ok;
        }
        for line in &self.params {
            ok = writeln!(out, "{line}").is_ok() && ok;
        }
        let t = format!(
            "S{:7}G{:7}D{:7}P{:7}",
            if self.start.is_empty() {
                1
            } else {
                self.start.len()
            },
            self.global.len().max(1),
            self.dirs.len(),
            self.params.len()
        );
        ok = writeln!(out, "{}", sec_line('T', 1, &t, 72)).is_ok() && ok;
        ok
    }
}
