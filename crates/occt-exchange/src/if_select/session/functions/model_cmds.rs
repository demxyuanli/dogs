//! Model load / write / dump ActFuncs (`IFSelect_Functions.cxx` funstatus..funqp).

use std::path::Path;

use crate::if_select::enums::ReturnStatus;

use super::super::activator::SessionPilotRef;
use super::give::{give_entity_number, give_list};
use super::util::{unported, with_pilot_status, with_session};

/// `funstatus` (`cxx:115-125`).
pub fn fun_status(_pilot: SessionPilotRef) -> ReturnStatus {
    println!("Processor Version : (occt-exchange IFSelect)");
    println!("OL Version        : (occt-exchange)");
    println!("Configuration     : occt-exchange");
    println!("UL Names          : IFSelect");
    ReturnStatus::RetVoid
}

/// `fun1` / handler (`cxx:127-143`).
pub fn fun_handler(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let hand = !ws.error_handle();
        if hand {
            println!(" --  Mode Catch Error now Active");
        } else {
            println!(" --  Mode Catch Error now Inactive");
        }
        ws.set_error_handle(hand);
        ReturnStatus::RetDone
    })
}

/// `fun3` / xload / xread (`cxx:145-199`).
pub fn fun_xread(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Read/Load : give file name !");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if ws.protocol().is_none() {
            println!("Protocol not defined");
            return ReturnStatus::RetError;
        }
        if ws.work_library().is_none() {
            println!("WorkLibrary not defined");
            return ReturnStatus::RetError;
        }
        let status = ws.read_file(Path::new(&arg1));
        match status {
            ReturnStatus::RetVoid => println!("file:{arg1} gives empty result"),
            ReturnStatus::RetError => println!("file:{arg1} could not be opened"),
            ReturnStatus::RetDone => println!("file:{arg1} read"),
            ReturnStatus::RetFail => println!("file:{arg1} : error while reading"),
            ReturnStatus::RetStop => println!("file:{arg1} : EXCEPTION while reading"),
        }
        if status != ReturnStatus::RetDone {
            return status;
        }
        ws.begin_sent_files(true);
        status
    })
}

/// `fun4` writeall (`cxx:201-214`).
pub fn fun_write_all(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Write All : give file name !");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        ws.write_file(&arg1)
    })
}

/// `fun5` writesel (`cxx:216-243`).
pub fn fun_write_sel(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 3 {
            println!("Write Selected : give file name + givelist !");
            return ReturnStatus::RetError;
        }
        let _arg1 = p.arg(1).to_string();
        let part = p.command_part(2).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let result = give_list(&ws, &part, "");
        if result.is_empty() {
            println!("No entity selected");
            return ReturnStatus::RetError;
        }
        println!("Nb Entities selected : {}", result.len());
        drop(ws);
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let mut sp = crate::if_select::selection::SelectPointed::new();
        sp.set_list(&result);
        let arg1 = p.arg(1).to_string();
        ws.send_selected(&arg1, &sp, true)
    })
}

/// `fun6` writeent / writent (`cxx:245-287`).
pub fn fun_write_ent(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 3 {
            println!("Write Entitie(s) : give file name + n0s entitie(s)!");
            return ReturnStatus::RetError;
        }
        let _arg1 = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let mut ko = 0i32;
        let mut ids = Vec::new();
        for ia in 2..p.nb_words() {
            let id = p.number(p.arg(ia));
            if id > 0 {
                ids.push(id);
                println!("Added:no.{id}");
            } else {
                println!("Not an entity number:{}", p.arg(ia));
                ko += 1;
            }
        }
        drop(ws);
        if ko > 0 {
            println!("{ko} bad arguments, abandon");
            return ReturnStatus::RetError;
        }
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let mut sp = crate::if_select::selection::SelectPointed::new();
        sp.set_list(&ids);
        let arg1 = p.arg(1).to_string();
        ws.send_selected(&arg1, &sp, true)
    })
}

/// `fun7` elabel (`cxx:289-316`).
pub fn fun_elabel(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give entity number");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if !ws.has_model() {
            println!("No loaded model, abandon");
            return ReturnStatus::RetError;
        }
        let nument = give_entity_number(&ws, &arg1);
        if nument <= 0 || nument > ws.nb_starting_entities() {
            println!("Not a suitable number: {arg1}");
            return ReturnStatus::RetError;
        }
        print!("N0.{nument} ->Label in Model : ");
        // UNPORTED: InterfaceModel::PrintLabel (IFSelect_Functions.cxx:313)
        println!();
        println!("UNPORTED: InterfaceModel::PrintLabel (IFSelect_Functions.cxx:313)");
        drop(ws);
        ReturnStatus::RetVoid
    })
}

/// `fun8` enum (`cxx:318-361`).
pub fn fun_enum(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give label to search");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if !ws.has_model() {
            println!("No loaded model, abandon");
            return ReturnStatus::RetError;
        }
        println!(" **  Search Entity Number for Label : {arg1}");
        // UNPORTED: InterfaceModel::NextNumberForLabel walk
        // (IFSelect_Functions.cxx:339-346)
        drop(ws);
        println!(" **  No Match");
        println!("UNPORTED: InterfaceModel::NextNumberForLabel (IFSelect_Functions.cxx:339)");
        ReturnStatus::RetVoid
    })
}

/// `fun9` listtypes (`cxx:363-374`).
pub fn fun_list_types(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, sess| {
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let _sig = ws.sign_type();
        // UNPORTED: SessionPilot::ExecuteCounter + SignCounter
        // (IFSelect_Functions.cxx:372-373)
        unported(
            "SessionPilot::ExecuteCounter",
            "IFSelect_Functions.cxx:373",
        )
    })
}

/// `funcount` count/listcount/sumcount (`cxx:376+`).
pub fn fun_count(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!(
                "Designer signature ou compteur, + facultatif selection + facultatif entite"
            );
            println!(" signature/compteur seul -> tout le modele");
            println!(" sign/compteur + selection -> cette selection, evaluation normale");
            println!(
                " sign/compteur + sel + num -> cette selection evaluee sur entite n0 num"
            );
            return ReturnStatus::RetError;
        }
        // UNPORTED: NamedItem SignCounter / GraphCounter / ExecuteCounter
        // (IFSelect_Functions.cxx:376+)
        unported(
            "SignCounter/GraphCounter ExecuteCounter",
            "IFSelect_Functions.cxx:376",
        )
    })
}

/// `funsigntype` (`cxx` SignType command).
pub fn fun_sign_type(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let Ok(mut ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if p.nb_words() < 2 {
            match ws.sign_type() {
                Some(s) => println!("SignType : {}", s.name()),
                None => println!("SignType : (none)"),
            }
            return ReturnStatus::RetVoid;
        }
        let name = p.arg(1).to_string();
        if name == "." || name.is_empty() {
            ws.set_sign_type(None);
            println!("SignType cleared");
            return ReturnStatus::RetDone;
        }
        // UNPORTED: NamedItem Signature lookup to SetSignType
        // (IFSelect_Functions.cxx funsigntype)
        let _ = name;
        unported(
            "NamedItem Signature for signtype",
            "IFSelect_Functions.cxx funsigntype",
        )
    })
}

/// `funsigncase` (`cxx`).
pub fn fun_sign_case(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("Give signature name");
            return ReturnStatus::RetError;
        }
        // UNPORTED: Signature::IntValue / case dump
        unported("Signature case dump", "IFSelect_Functions.cxx funsigncase")
    })
}

/// `fun10` estatus (`cxx`).
pub fn fun_estatus(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give entity number or id");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let num = give_entity_number(&ws, &arg1);
        if num <= 0 {
            println!("Not a suitable entity: {arg1}");
            return ReturnStatus::RetError;
        }
        // UNPORTED: full entity status dump via Graph / Category
        // (IFSelect_Functions.cxx fun10)
        println!("Entity n0.{num}");
        if let Some(m) = ws.model() {
            println!("  type: {}", m.type_name(num));
        }
        println!("UNPORTED: full estatus Graph/Category (IFSelect_Functions.cxx fun10)");
        ReturnStatus::RetVoid
    })
}

/// `fun11` data DumpModel (`cxx`).
pub fn fun_data(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if p.nb_words() < 2 {
            println!("data : DumpModel help - give level or option");
            println!("UNPORTED: WorkSession::DumpModel full (IFSelect_Functions.cxx fun11)");
            drop(ws);
            return ReturnStatus::RetVoid;
        }
        drop(ws);
        unported("WorkSession::DumpModel", "IFSelect_Functions.cxx fun11")
    })
}

/// `fundumpent` entity (`cxx`).
pub fn fun_dump_ent(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("give n0 ou id of entity [+ level]");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let num = give_entity_number(&ws, &arg1);
        if num <= 0 {
            println!("Not a suitable entity: {arg1}");
            return ReturnStatus::RetError;
        }
        // UNPORTED: WorkLibrary::DumpEntity (IFSelect_Functions.cxx fundumpent)
        if let Some(m) = ws.model() {
            println!("Entity {num} type={}", m.type_name(num));
        }
        println!("UNPORTED: WorkLibrary::DumpEntity (IFSelect_Functions.cxx fundumpent)");
        ReturnStatus::RetVoid
    })
}

/// `funsign` signature (`cxx`).
pub fn fun_sign(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("signature name + n0/ident entity");
            return ReturnStatus::RetError;
        }
        unported(
            "NamedItem Signature::Value",
            "IFSelect_Functions.cxx funsign",
        )
    })
}

/// `funqp` queryparent (`cxx`).
pub fn fun_query_parent(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!(" give 2 n0s/labels of entities : dad son");
            return ReturnStatus::RetError;
        }
        // UNPORTED: Interface_Graph sharing QueryParent
        unported(
            "Interface_Graph QueryParent",
            "IFSelect_Functions.cxx funqp",
        )
    })
}
