//! `IFSelect_SessionPilot` (`IFSelect_SessionPilot.cxx`).

use std::fs::File;
use std::io::{BufRead, BufReader, Write};
use std::sync::{Arc, Mutex, OnceLock};

use crate::if_select::enums::ReturnStatus;

use super::activator::{
    add_command, command_mode, commands, select_command, Activator, ActivatorBase, SessionPilotRef,
};
use super::pilot_registry::{bind_pilot, unbind_pilot, with_pilot};
use super::work_session::WorkSession;

const MAXWORDS: usize = 200;
const MAXCARS: usize = 1000;
const MAXCOMPERLINE: i32 = 5;
const LENGTHFORCOM: usize = 15;

static INIT_ACTOR: OnceLock<()> = OnceLock::new();

/// `IFSelect_SessionPilot`.
pub struct SessionPilot {
    pub base: ActivatorBase,
    session: Option<Arc<Mutex<WorkSession>>>,
    prompt: String,
    command: String,
    nb_words: i32,
    words: Vec<String>,
    word_eb: Vec<i32>,
    record: bool,
    obj_rec: Option<Arc<dyn std::any::Any + Send + Sync>>,
    com_list: Vec<String>,
}

struct BuiltinActor;

impl Activator for BuiltinActor {
    fn do_command(&self, number: i32, pilot: SessionPilotRef) -> ReturnStatus {
        with_pilot(pilot, |p| p.do_builtin(number)).unwrap_or(ReturnStatus::RetError)
    }

    fn help(&self, number: i32) -> &str {
        match number {
            1 => "exit or x : End of session",
            2 => "Lists the commands. ? <title> : commands starting with <title>",
            3 => "command control. command alone for complete help",
            4 => "reads commands from a file",
            5 => "neutral prefix for xstep-draw",
            6 => "item creation : give item_name then command args",
            _ => "",
        }
    }

    fn group(&self) -> &str {
        "XSTEP"
    }

    fn file(&self) -> &str {
        ""
    }
}

impl SessionPilot {
    /// `IFSelect_SessionPilot(prompt)` (`cxx:44-69`).
    pub fn new(prompt: &str) -> Self {
        let mut prompt_s = prompt.to_string();
        if prompt_s.is_empty() {
            prompt_s = "Test-XSTEP>".to_string();
        }
        INIT_ACTOR.get_or_init(|| {
            let actor: Arc<dyn Activator> = Arc::new(BuiltinActor);
            add_command(Arc::clone(&actor), 1, "x");
            add_command(Arc::clone(&actor), 1, "exit");
            add_command(Arc::clone(&actor), 2, "?");
            add_command(Arc::clone(&actor), 2, "xhelp");
            add_command(Arc::clone(&actor), 3, "xcommand");
            add_command(Arc::clone(&actor), 4, "xsource");
            add_command(Arc::clone(&actor), 5, "xstep");
            add_command(Arc::clone(&actor), 6, "xnew");
        });
        Self {
            base: ActivatorBase::default(),
            session: None,
            prompt: prompt_s,
            command: String::new(),
            nb_words: 0,
            words: vec![String::new(); MAXWORDS],
            word_eb: vec![0; MAXWORDS],
            record: false,
            obj_rec: None,
            com_list: Vec::new(),
        }
    }

    pub fn session(&self) -> Option<&Arc<Mutex<WorkSession>>> {
        self.session.as_ref()
    }

    pub fn set_session(&mut self, ws: Arc<Mutex<WorkSession>>) {
        self.session = Some(ws);
    }

    pub fn set_library(&self, wl: Arc<dyn crate::if_select::io::WorkLibrary>) {
        if let Some(ref sess) = self.session {
            if let Ok(mut s) = sess.lock() {
                s.set_library(wl);
            }
        }
    }

    pub fn record_mode(&self) -> bool {
        self.record
    }

    pub fn set_record_mode(&mut self, mode: bool) {
        self.record = mode;
    }

    /// `SetCommandLine` (`cxx:104-206`).
    pub fn set_command_line(&mut self, command: &str) {
        let lc = command.len();
        if lc > 200 {
            println!(" VERY LONG Command : {lc} characters :\n{command}");
        }
        let mut cmd = command.to_string();
        if !cmd.is_empty() && cmd.as_bytes()[cmd.len() - 1] <= b' ' {
            cmd.pop();
        }
        self.command = cmd;
        self.nb_words = 0;
        let mut nc = 0usize;
        let mut unarg = vec![0u8; MAXCARS + 1];
        for (idx, &val) in command.as_bytes().iter().enumerate() {
            let i = (idx + 1) as i32;
            if val <= b' ' {
                if nc == 0 {
                    continue;
                }
                if self.nb_words as usize >= MAXWORDS {
                    if nc < MAXCARS {
                        unarg[nc] = val;
                        nc += 1;
                    }
                    continue;
                }
                self.words[self.nb_words as usize] =
                    String::from_utf8_lossy(&unarg[..nc]).into_owned();
                self.nb_words += 1;
                nc = 0;
                continue;
            }
            if nc == 0 {
                self.word_eb[self.nb_words as usize] = i;
            }
            if nc > MAXCARS {
                println!("Arg.{} > {MAXCARS} car.s, tronque", self.nb_words);
                continue;
            }
            unarg[nc] = val;
            nc += 1;
        }
        if nc > 0 && (self.nb_words as usize) < MAXWORDS {
            self.words[self.nb_words as usize] =
                String::from_utf8_lossy(&unarg[..nc]).into_owned();
            self.nb_words += 1;
        }
        self.obj_rec = None;
    }

    pub fn command_line(&self) -> &str {
        &self.command
    }

    pub fn command_part(&self, numarg: i32) -> &str {
        if numarg <= 0 {
            return &self.command;
        }
        if numarg >= self.nb_words {
            return "";
        }
        let start = (self.word_eb[numarg as usize] - 1) as usize;
        self.command.get(start..).unwrap_or("")
    }

    pub fn nb_words(&self) -> i32 {
        self.nb_words
    }

    pub fn word(&self, num: i32) -> &str {
        if num >= 0 && num < self.nb_words {
            &self.words[num as usize]
        } else {
            ""
        }
    }

    pub fn arg(&self, num: i32) -> &str {
        self.word(num)
    }

    pub fn remove_word(&mut self, num: i32) -> bool {
        if num < 0 || num > self.nb_words {
            return false;
        }
        let num_u = num as usize;
        for i in num_u..(self.nb_words as usize) {
            if i + 1 < MAXWORDS {
                self.words[i] = self.words[i + 1].clone();
            }
        }
        if (self.nb_words as usize) < MAXWORDS {
            self.words[self.nb_words as usize].clear();
        }
        self.nb_words -= 1;
        if num == 0 {
            let cut = self.word_eb.get(1).copied().unwrap_or(1).max(1) as usize;
            if cut <= self.command.len() {
                self.command = self.command[cut.min(self.command.len())..].to_string();
            }
        } else {
            self.command.clear();
            for i in 0..self.nb_words as usize {
                if i > 0 {
                    self.command.push(' ');
                }
                self.command.push_str(&self.words[i]);
            }
        }
        true
    }

    pub fn nb_commands(&self) -> i32 {
        self.com_list.len() as i32
    }

    pub fn command(&self, num: i32) -> &str {
        self.com_list
            .get((num as usize).wrapping_sub(1))
            .map(|s| s.as_str())
            .unwrap_or("")
    }

    pub fn record_item(
        &mut self,
        item: Option<Arc<dyn std::any::Any + Send + Sync>>,
    ) -> ReturnStatus {
        self.obj_rec = item.clone();
        if item.is_none() {
            ReturnStatus::RetFail
        } else {
            ReturnStatus::RetDone
        }
    }

    pub fn recorded_item(&self) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        self.obj_rec.clone()
    }

    pub fn clear(&mut self) {
        self.com_list.clear();
    }

    pub fn read_script(&mut self, file: &str) -> ReturnStatus {
        if file.is_empty() {
            return ReturnStatus::RetStop;
        }
        let lines: Vec<String> = match File::open(file) {
            Ok(f) => {
                println!(" ...   Reading Script File {file}");
                BufReader::new(f).lines().map_while(Result::ok).collect()
            }
            Err(_) => {
                println!(" ...   Script File {file} not found");
                return ReturnStatus::RetFail;
            }
        };
        let mut stat = ReturnStatus::RetVoid;
        for ligne in lines {
            if ligne.is_empty() {
                continue;
            }
            println!("{file}:{ligne}");
            stat = self.execute(&ligne);
            if stat == ReturnStatus::RetStop {
                break;
            }
            if matches!(stat, ReturnStatus::RetError | ReturnStatus::RetFail) {
                println!(" ...   Error in Script File, abandon");
                break;
            }
        }
        println!("End of Reading Script File {file}");
        if matches!(stat, ReturnStatus::RetError | ReturnStatus::RetFail) {
            return stat;
        }
        ReturnStatus::RetVoid
    }

    /// `Perform` (`cxx:382-435`).
    pub fn perform(&mut self) -> ReturnStatus {
        if self.nb_words == 0 {
            return ReturnStatus::RetVoid;
        }
        if self.words[0].starts_with('#') {
            return ReturnStatus::RetVoid;
        }
        self.obj_rec = None;
        let cmd0 = self.words[0].clone();
        let Some((num, actor)) = select_command(&cmd0) else {
            println!(" Command : {cmd0} unknown");
            return ReturnStatus::RetError;
        };
        let id = bind_pilot(self);
        let stat = actor.do_command(num, id);
        unbind_pilot(id);
        if self.obj_rec.is_some() {
            if let Some(ref sess) = self.session.clone() {
                if let Some(obj) = self.obj_rec.clone() {
                    if let Ok(mut s) = sess.lock() {
                        s.remove_item(&obj);
                        if s.add_item(obj) == 0 {
                            println!("Could not add item to session, sorry");
                            return ReturnStatus::RetFail;
                        }
                    }
                }
            }
        }
        if matches!(stat, ReturnStatus::RetVoid | ReturnStatus::RetDone) {
            if self.record {
                self.com_list.push(self.command.clone());
            }
        } else if stat == ReturnStatus::RetError {
            println!("Error in Command : {}", self.command);
        } else if stat == ReturnStatus::RetFail {
            println!("Execution Failure for : {}", self.command);
        }
        stat
    }

    pub fn execute_alias(&mut self, alias: &str) -> ReturnStatus {
        if !alias.is_empty() {
            self.words[0] = alias.to_string();
        }
        self.perform()
    }

    pub fn execute(&mut self, command: &str) -> ReturnStatus {
        self.set_command_line(command);
        self.perform()
    }

    pub fn number(&self, val: &str) -> i32 {
        let Some(ref sess) = self.session else {
            return 0;
        };
        let Ok(s) = sess.lock() else {
            return 0;
        };
        let num = s.number_from_label(val);
        if num < 0 {
            println!(" Label:{val} ->{} ent.s, refus", -num);
        }
        num
    }

    /// Built-in `Do` (`cxx:499-749`).
    pub fn do_builtin(&mut self, number: i32) -> ReturnStatus {
        let argc = self.nb_words();
        let arg1 = self.word(1).to_string();
        match number {
            -1 => {
                println!("  --  Commands candidate for  xsnew  --");
                self.do_help(1)
            }
            0 => self.do_help(-1),
            1 => ReturnStatus::RetStop,
            2 => self.do_builtin(0),
            3 => self.do_command_ctrl(argc, &arg1),
            4 => {
                if argc < 2 {
                    println!("Give file name");
                    return ReturnStatus::RetError;
                }
                let name = self.word(1).to_string();
                self.read_script(&name)
            }
            5 => {
                if argc < 2 {
                    println!(
                        "xstep : neutral prefix for any xstep-draw command\nxstep command args  equivalent to  command args"
                    );
                    return self.do_builtin(2);
                }
                self.remove_word(0);
                self.perform()
            }
            6 => self.do_xsnew(argc),
            _ => ReturnStatus::RetError,
        }
    }

    fn do_help(&self, modhelp: i32) -> ReturnStatus {
        if self.nb_words <= 1 {
            let list = commands(modhelp, "");
            let mut nbcom = 0i32;
            println!(" -- List of Available Commands --");
            for uncom in &list {
                let loncom = uncom.len();
                nbcom += 1;
                if nbcom > MAXCOMPERLINE {
                    println!();
                    nbcom = 1;
                }
                print!(" {uncom}");
                if nbcom != MAXCOMPERLINE {
                    for _ in loncom..LENGTHFORCOM {
                        print!(" ");
                    }
                }
            }
            if nbcom > 0 {
                println!();
            }
            println!(
                "\nhelp *  lists all commands with help on each\nhelp <com> lists the command(s) starting with <com> with help on each"
            );
        } else {
            let list = if self.word(1) == "*" {
                commands(modhelp, "")
            } else {
                commands(modhelp, self.word(1))
            };
            for uncom in &list {
                if let Some((num, actor)) = select_command(uncom) {
                    if command_mode(uncom) == 1 {
                        print!("[xsnew name] ");
                    }
                    println!("{uncom}\t: {}", actor.help(num));
                }
            }
            if list.is_empty() && self.nb_words > 1 {
                println!(
                    " Command {} unknown.  help (without command) lists all the commands",
                    self.word(1)
                );
            }
        }
        ReturnStatus::RetVoid
    }

    fn do_command_ctrl(&mut self, argc: i32, arg1: &str) -> ReturnStatus {
        if argc < 2 {
            println!(
                "Give an option :\na : analyze a line  r : toggle record mode\nl : list recorded  c : clear  f name : save in file of name"
            );
            return ReturnStatus::RetVoid;
        }
        match arg1.chars().next().unwrap_or('\0') {
            'a' => {
                println!("Command n0 analyze : {}", self.command_line());
                println!("Nb Words : {} :", argc - 2);
                for i in 2..argc {
                    println!(" Word.{} : {}", i - 1, self.word(i));
                }
            }
            'c' => self.clear(),
            'f' => {
                if argc < 3 {
                    println!("Give file name");
                    return ReturnStatus::RetError;
                }
                let nb = self.nb_commands();
                if nb == 0 {
                    println!("No command recorded");
                } else {
                    println!("Nb Recorded Commands : {nb}");
                    if let Ok(mut fout) = File::create(self.word(2)) {
                        for i in 1..=nb {
                            let _ = writeln!(fout, "{}", self.command(i));
                        }
                    }
                }
            }
            'l' => {
                if self.record_mode() {
                    println!("  -- Record Mode Active");
                } else {
                    println!("  -- Record Mode Inactive");
                }
                let nb = self.nb_commands();
                println!("Nb Recorded Commands : {nb} :");
                for i in 1..=nb {
                    println!("  {i}\t{}", self.command(i));
                }
            }
            'r' => {
                let mode = self.record_mode();
                if mode {
                    println!(" -- Record Mode now Inactive");
                } else {
                    println!(" -- Record Mode now Active");
                }
                self.set_record_mode(!mode);
            }
            _ => println!("Command control option not understood"),
        }
        ReturnStatus::RetVoid
    }

    fn do_xsnew(&mut self, argc: i32) -> ReturnStatus {
        if argc < 3 {
            println!("xsnew varname command [args]   creates an item");
            println!("  varname : name of item (must be a new name) in the session");
            return self.do_builtin(-1);
        }
        self.obj_rec = None;
        let name = self.word(1).to_string();
        if self.session.is_none() {
            println!("Command with a Name and no Session defined !");
            return ReturnStatus::RetFail;
        }
        self.remove_word(0);
        self.remove_word(0);
        let cmd0 = self.word(0).to_string();
        let Some((num, actor)) = select_command(&cmd0) else {
            println!(" Command : {cmd0} unknown");
            return ReturnStatus::RetError;
        };
        self.obj_rec = None;
        let id = bind_pilot(self);
        let stat = actor.do_command(num, id);
        unbind_pilot(id);
        if let Some(obj) = self.obj_rec.clone() {
            if let Some(ref sess) = self.session.clone() {
                if let Ok(mut s) = sess.lock() {
                    s.remove_item(&obj);
                    let addws = s.add_named_item(&name, obj);
                    self.obj_rec = None;
                    if addws == 0 {
                        println!("Could not add named item:{name}, sorry");
                        return ReturnStatus::RetFail;
                    }
                }
            }
        } else {
            println!("Remark : xsnew with name:{name} and no result");
        }
        stat
    }
}
