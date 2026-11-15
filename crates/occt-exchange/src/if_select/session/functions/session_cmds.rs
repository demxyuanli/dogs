//! Session item / file / param ActFuncs (`IFSelect_Functions.cxx` fun12..fun38).

use std::sync::Arc;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::selection::SelectPointed;

use super::super::activator::SessionPilotRef;
use super::super::int_param::IntParam;
use super::super::session_file::SessionFile;
use super::super::typed_value::TypedValue;
use super::give::give_list;
use super::util::{unported, with_pilot_status, with_session};

/// Holder so `AddItem` can keep IntParam (pilot record path).
pub struct IntParamHolder(pub Arc<std::sync::Mutex<IntParam>>);

/// Holder for text param stand-in (`TCollection_HAsciiString` / TextParam).
pub struct TextParamHolder(pub Arc<std::sync::Mutex<TypedValue>>);

/// `fun12` dumpshare (`cxx`).
pub fn fun_dump_share(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let so = ws.share_out();
        println!("ShareOut dump (partial Part A hub)");
        let _ = so;
        // UNPORTED: full DumpShare dispatches/IntParams walk
        println!("UNPORTED: full DumpShare (IFSelect_Functions.cxx fun12)");
        ReturnStatus::RetVoid
    })
}

/// `fun13` listitems (`cxx`).
pub fn fun_list_items(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let filter = if p.nb_words() >= 2 {
            p.arg(1).to_string()
        } else {
            String::new()
        };
        // Part A hub: named selections only.
        println!("List Items [label else all] ->Type,Label[,Name]");
        let _filter = filter;
        drop(ws);
        println!("UNPORTED: full WorkSession item table list (IFSelect_Functions.cxx fun13)");
        ReturnStatus::RetVoid
    })
}

/// `fun14` integer AddFSet (`cxx`).
pub fn fun_integer(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("Give integer value");
            return ReturnStatus::RetError;
        }
        let val: i32 = p.arg(1).parse().unwrap_or(0);
        let mut ip = IntParam::new();
        ip.set_value(val);
        p.record_item(Some(Arc::new(IntParamHolder(Arc::new(
            std::sync::Mutex::new(ip),
        )))))
    })
}

/// `fun15` setint (`cxx`).
pub fn fun_set_int(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("Donner nom IntParam et Valeur entiere");
            return ReturnStatus::RetError;
        }
        // UNPORTED: NamedItem IntParam + SetIntValue (IFSelect_Functions.cxx fun15)
        unported("NamedItem IntParam SetIntValue", "IFSelect_Functions.cxx fun15")
    })
}

/// `fun16` text AddFSet (`cxx`).
pub fn fun_text(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("Give text value");
            return ReturnStatus::RetError;
        }
        let val = p.arg(1).to_string();
        let mut tv = TypedValue::new("text");
        tv.set_c_string_value(val);
        p.record_item(Some(Arc::new(TextParamHolder(Arc::new(
            std::sync::Mutex::new(tv),
        )))))
    })
}

/// `fun17` settext (`cxx`).
pub fn fun_set_text(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("Donner 2 arguments : nom Parametre et Valeur");
            return ReturnStatus::RetError;
        }
        unported(
            "NamedItem TextParam SetTextValue",
            "IFSelect_Functions.cxx fun17",
        )
    })
}

/// `fun19` dumpsel (`cxx:893-907`).
pub fn fun_dump_sel(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give 1 argument : Selection Name");
            return ReturnStatus::RetError;
        }
        let name = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        match ws.named_selection(&name) {
            Some(sel) => {
                println!("Selection {name} : {}", sel.label());
                ReturnStatus::RetVoid
            }
            None => {
                println!("Selection not found: {name}");
                // UNPORTED: full DumpSelection tree (IFSelect_Functions.cxx:905)
                ReturnStatus::RetVoid
            }
        }
    })
}

/// `fun20` evalsel / givelist / giveshort / givepointed / makelist (`cxx:909-987`).
pub fn fun_give_list(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!(
                "Give Entity ID, or Selection Name [+ optional other selection or entity]"
            );
            return ReturnStatus::RetError;
        }
        let cmd0 = p.arg(0).to_string();
        let mut mode = cmd0.chars().next().unwrap_or('g');
        if mode == 'g' {
            mode = cmd0.chars().nth(4).unwrap_or('l');
        }
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };

        if mode == 'm' {
            let arg1 = p.arg(1).to_string();
            if let Some(sel) = ws.named_selection(&arg1) {
                let _ = sel;
                println!(
                    "{arg1}:Already existing Selection for List, cleared then filled"
                );
                // Cannot mutate Arc Selection as SelectPointed without typed store.
                // UNPORTED: clear existing SelectPointed by name then refill
                println!(
                    "UNPORTED: mutate named SelectPointed (IFSelect_Functions.cxx:938-939)"
                );
            }
            let start = 2;
            let part = p.command_part(start).to_string();
            let result = give_list(&ws, &part, "");
            println!("{part} : ");
            println!("{} Entities (short)", result.len());
            for id in &result {
                print!(" +{id}");
            }
            println!();
            let mut pnt = SelectPointed::new();
            pnt.set_list(&result);
            ws.add_named_selection(&arg1, Arc::new(pnt));
            println!("List set to a SelectPointed : {arg1}");
            println!("Later editable by command setlist");
            return ReturnStatus::RetVoid;
        }

        let part = p.command_part(1).to_string();
        let result = give_list(&ws, &part, "");
        print!("{part} : ");
        match mode {
            'l' => {
                println!("{} Entities", result.len());
                for id in &result {
                    println!("  #{id}");
                }
            }
            's' => {
                println!("{} Entities (short)", result.len());
                for id in &result {
                    print!(" +{id}");
                }
                println!();
            }
            'p' => {
                print!("{} Entities : ", result.len());
                for id in &result {
                    print!(" +{id}");
                }
                println!();
            }
            _ => {
                // evalsel default list
                println!("{} Entities", result.len());
                for id in &result {
                    println!("  #{id}");
                }
            }
        }
        ReturnStatus::RetVoid
    })
}

/// `fun20c` givecount (`cxx:989-1009`).
pub fn fun_give_count(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!(
                "Give Entity ID, or Selection Name [+ optional other selection or entity]"
            );
            return ReturnStatus::RetError;
        }
        let part = p.command_part(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let result = give_list(&ws, &part, "");
        println!("{part} : List of {} Entities", result.len());
        ReturnStatus::RetVoid
    })
}

/// `funselsuite` (`cxx:1011-1036`).
pub fn fun_sel_suite(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!(
                "Give Entity ID, or Selection Name [+ optional other selection or entity]"
            );
            return ReturnStatus::RetError;
        }
        // UNPORTED: IFSelect_SelectSuite type (IFSelect_Functions.cxx:1023)
        let _ = p;
        unported("IFSelect_SelectSuite", "IFSelect_Functions.cxx:1023")
    })
}

/// `fun21` clearitems (`cxx:1038-1046`).
pub fn fun_clear_items(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, _sess| {
        // UNPORTED: ClearItems / ClearFinalModifiers / ClearShareOut
        unported(
            "WorkSession::ClearItems/ClearFinalModifiers/ClearShareOut",
            "IFSelect_Functions.cxx:1042-1044",
        )
    })
}

/// `fun22` cleardata (`cxx:1048+`).
pub fn fun_clear_data(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        let mode = if p.nb_words() >= 2 {
            match p.arg(1).chars().next().unwrap_or('?') {
                'a' => 1,
                'g' => 2,
                'c' => 3,
                'p' => 4,
                '?' => -1,
                _ => -1,
            }
        } else {
            -1
        };
        if mode < 0 {
            println!("cleardata mode:a-g-c-p  : Clears all or some data (model, check...)");
            return ReturnStatus::RetVoid;
        }
        // UNPORTED: WorkSession::ClearData(mode)
        unported("WorkSession::ClearData", "IFSelect_Functions.cxx fun22")
    })
}

/// `fun24` itemlabel (`cxx`).
pub fn fun_item_label(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("xxx xxx : liste items having this label");
            return ReturnStatus::RetError;
        }
        unported("WorkSession item label search", "IFSelect_Functions.cxx fun24")
    })
}

/// `fun25` xsave (`cxx`).
pub fn fun_save_session(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give file name");
            return ReturnStatus::RetError;
        }
        let name = p.word(1).to_string();
        let sf = SessionFile::write_now(Arc::clone(sess), &name);
        if sf.is_done() {
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetFail
        }
    })
}

/// `fun26` xrestore (`cxx`).
pub fn fun_restore_session(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give file name");
            return ReturnStatus::RetError;
        }
        let name = p.word(1).to_string();
        let mut sf = SessionFile::for_read(Arc::clone(sess));
        let st = sf.read(&name);
        if st == 0 {
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetFail
        }
    })
}

/// `fun27` param (`cxx`).
pub fn fun_param(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        let _ = p;
        // UNPORTED: Interface_Static parameter table
        unported("Interface_Static param", "IFSelect_Functions.cxx fun27")
    })
}

/// `fun29` sentfiles (`cxx`).
pub fn fun_sent_files(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, _sess| {
        unported("WorkSession::SentFiles", "IFSelect_Functions.cxx fun29")
    })
}

/// `fun30` fileprefix (`cxx`).
pub fn fun_file_prefix(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if p.nb_words() < 2 {
            println!("file prefix (current ShareOut)");
            return ReturnStatus::RetVoid;
        }
        // ShareOut may expose prefix - set if available else UNPORTED
        let _arg = p.arg(1);
        drop(ws);
        unported("ShareOut::SetPrefix", "IFSelect_Functions.cxx fun30")
    })
}

/// `fun31` fileext (`cxx`).
pub fn fun_file_ext(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, _sess| {
        if p.nb_words() < 2 {
            println!("file extension");
            return ReturnStatus::RetVoid;
        }
        unported("ShareOut::SetExtension", "IFSelect_Functions.cxx fun31")
    })
}

/// `fun32` fileroot (`cxx`).
pub fn fun_file_root(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("disp:Dispatch  root:string");
            return ReturnStatus::RetError;
        }
        unported("ShareOut SetRootName", "IFSelect_Functions.cxx fun32")
    })
}

/// `fun33` filedef (`cxx`).
pub fn fun_file_def(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("defroot:string");
            return ReturnStatus::RetError;
        }
        unported("ShareOut::SetDefaultRoot", "IFSelect_Functions.cxx fun33")
    })
}

/// `fun34` evalfile (`cxx`).
pub fn fun_eval_file(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        ws.evaluate_file();
        ReturnStatus::RetDone
    })
}

/// `fun35` clearfile (`cxx`).
pub fn fun_clear_file(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        ws.clear_file();
        ReturnStatus::RetDone
    })
}

/// `fun36` xsplit (`cxx`).
pub fn fun_xsplit(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if ws.send_split() {
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetFail
        }
    })
}

/// `fun37` remaining (`cxx`).
pub fn fun_remaining(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 || p.arg(1) == "?" {
            println!("remaining options... : Remaining Entities, help complet par  remaining ?");
            return ReturnStatus::RetVoid;
        }
        unported(
            "WorkSession remaining entities",
            "IFSelect_Functions.cxx fun37",
        )
    })
}

/// `fun38` setcontent (`cxx`).
pub fn fun_set_content(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("sel:Selection mode:k ou r  : Restreint contenu du modele");
            return ReturnStatus::RetError;
        }
        unported(
            "WorkSession::SetModelContent",
            "IFSelect_Functions.cxx fun38",
        )
    })
}
