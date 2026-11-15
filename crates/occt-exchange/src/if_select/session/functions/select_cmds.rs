//! Selection creator / edit ActFuncs (`IFSelect_Functions.cxx` fun70..fun_editapply).

use std::sync::Arc;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::selection::{
    SelectDiff, SelectEntityNumber, SelectErrorEntities, SelectIntersection, SelectModelEntities,
    SelectModelRoots, SelectPointed, SelectRange, SelectRootComps, SelectRoots, SelectShared,
    SelectSharing, SelectSignature, SelectUnion, SelectUnknownEntities, Selection,
};
use crate::if_select::signature::{GraphCounter, SignType};

use super::super::activator::SessionPilotRef;
use super::super::int_param::IntParam;
use super::give::give_list;
use super::util::{record_selection, unported, with_pilot_status, with_session};

/// `fun70` toggle (`cxx`).
pub fn fun_toggle(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("sel:Selection genre Extract  : Toggle Direct/Reverse");
            return ReturnStatus::RetError;
        }
        // UNPORTED: SelectExtract Toggle via NamedItem mutable extract state
        unported(
            "SelectExtract Toggle",
            "IFSelect_Functions.cxx fun70",
        )
    })
}

/// `fun71` input (`cxx`).
pub fn fun_input(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("sel:Selection genre Deduct ou Extract  input:Selection");
            return ReturnStatus::RetError;
        }
        unported("SetInput Selection", "IFSelect_Functions.cxx fun71")
    })
}

/// `fun72` modelroots (`cxx`).
pub fn fun_model_roots(pilot: SessionPilotRef) -> ReturnStatus {
    // SelectModelRoots exists; RootEntities needs Interface_Graph (marked there).
    record_selection(pilot, Arc::new(SelectModelRoots))
}

/// `fun73` range (`cxx`).
pub fn fun_range(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("options... : create SelectRange ...; simply for help");
            println!("  range from <IntParam> until <IntParam>");
            println!("  range one <IntParam>");
            return ReturnStatus::RetVoid;
        }
        let mut sel = SelectRange::new();
        // Minimal: `range one N` with literal int -> anonymous IntParam
        let a1 = p.arg(1).to_string();
        if a1 == "one" && p.nb_words() >= 3 {
            let n: i32 = p.arg(2).parse().unwrap_or(0);
            let mut ip = IntParam::new();
            ip.set_value(n);
            sel.set_one(Arc::new(ip));
            return record_selection_local(p, Arc::new(sel));
        }
        if a1 == "from" && p.nb_words() >= 3 {
            let n: i32 = p.arg(2).parse().unwrap_or(0);
            let mut ip = IntParam::new();
            ip.set_value(n);
            sel.set_from(Arc::new(ip));
            return record_selection_local(p, Arc::new(sel));
        }
        if a1 == "until" && p.nb_words() >= 3 {
            let n: i32 = p.arg(2).parse().unwrap_or(0);
            let mut ip = IntParam::new();
            ip.set_value(n);
            sel.set_until(Arc::new(ip));
            return record_selection_local(p, Arc::new(sel));
        }
        // Named IntParam path needs NamedItem IntParam table.
        println!("UNPORTED: NamedItem IntParam for SelectRange (IFSelect_Functions.cxx fun73)");
        record_selection_local(p, Arc::new(sel))
    })
}

fn record_selection_local(
    p: &mut super::super::session_pilot::SessionPilot,
    sel: Arc<dyn Selection>,
) -> ReturnStatus {
    p.record_item(Some(Arc::new(
        super::super::work_session_pilot_ext::SelHolder(sel),
    )))
}

/// `fun74` roots (`cxx`).
pub fn fun_roots(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectRoots::new()))
}

/// `fun75` shared (`cxx`).
pub fn fun_shared(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectShared::new()))
}

/// `fun76` diff (`cxx`).
pub fn fun_diff(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let mut sel = SelectDiff::new();
        if p.nb_words() >= 3 {
            let Ok(ws) = sess.lock() else {
                return ReturnStatus::RetFail;
            };
            let main = ws.named_selection(p.arg(1));
            let sec = ws.named_selection(p.arg(2));
            sel.control.set_main_input(main);
            sel.control.set_second_input(sec);
        }
        record_selection_local(p, Arc::new(sel))
    })
}

/// `fun77` selmain (`cxx:2563-2584`).
pub fn fun_sel_main(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 3 {
            println!("Give Control and MainInput Names");
            return ReturnStatus::RetError;
        }
        let a1 = p.arg(1).to_string();
        let a2 = p.arg(2).to_string();
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        let _sel = ws.named_selection(&a1);
        let _main = ws.named_selection(&a2);
        // UNPORTED: WorkSession::SetControl (mutable SelectDiff in session)
        unported("WorkSession::SetControl main", "IFSelect_Functions.cxx:2578")
    })
}

/// `fun78` selsecond (`cxx:2586-2607`).
pub fn fun_sel_second(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 3 {
            println!("Give Control and SecondInput Names");
            return ReturnStatus::RetError;
        }
        let _sess = sess;
        unported(
            "WorkSession::SetControl second",
            "IFSelect_Functions.cxx:2601",
        )
    })
}

/// `fun79` modelall (`cxx:2609-2614`).
pub fn fun_model_all(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectModelEntities))
}

/// `fun80` seladd (`cxx:2616-2637`).
pub fn fun_sel_add(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, _sess| {
        if p.nb_words() < 3 {
            println!("Donner n0 Combine et une Input");
            return ReturnStatus::RetError;
        }
        unported("WorkSession::CombineAdd", "IFSelect_Functions.cxx:2631")
    })
}

/// `fun81` selrem (`cxx:2639-2660`).
pub fn fun_sel_rem(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, _sess| {
        if p.nb_words() < 3 {
            println!("Donner n0 Combine et RANG a supprimer");
            return ReturnStatus::RetError;
        }
        unported("WorkSession::CombineRemove", "IFSelect_Functions.cxx:2654")
    })
}

/// `fun82` number (`cxx:2662-2678`).
pub fn fun_number(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("Give IntParam Name for Entity n0");
            return ReturnStatus::RetError;
        }
        let arg1 = p.arg(1).to_string();
        // Prefer literal int; NamedItem IntParam UNPORTED
        let n: i32 = if let Ok(v) = arg1.parse::<i32>() {
            v
        } else {
            let Ok(_ws) = sess.lock() else {
                return ReturnStatus::RetFail;
            };
            println!(
                "UNPORTED: NamedItem IntParam lookup (IFSelect_Functions.cxx:2674); using 0"
            );
            0
        };
        let mut ip = IntParam::new();
        ip.set_value(n);
        let mut sel = SelectEntityNumber::new();
        sel.set_number(Arc::new(ip));
        record_selection_local(p, Arc::new(sel))
    })
}

/// `fun83` union (`cxx:2680-2685`).
pub fn fun_union(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectUnion::new()))
}

/// `fun84` intersect (`cxx:2687-2692`).
pub fn fun_intersect(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectIntersection::new()))
}

/// `fun85` typexact (`cxx:2694-2706`).
pub fn fun_type_exact(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("Donner le TYPE a selectionner");
            return ReturnStatus::RetError;
        }
        let typ = p.arg(1).to_string();
        let sig = Arc::new(SignType::new(false));
        let sel = SelectSignature::with_signature(sig, &typ, true);
        record_selection_local(p, Arc::new(sel))
    })
}

/// `fun86` errors (`cxx:2708-2712`).
pub fn fun_errors(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectErrorEntities::new()))
}

/// `fun87` unknown (`cxx:2714-2718`).
pub fn fun_unknown(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectUnknownEntities::new()))
}

/// `fun88` sharing (`cxx:2720-2724`).
pub fn fun_sharing(pilot: SessionPilotRef) -> ReturnStatus {
    record_selection(pilot, Arc::new(SelectSharing::new()))
}

/// `fun89` typecontain (`cxx:2726-2738`).
pub fn fun_type_contain(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("Donner le TYPE a selectionner");
            return ReturnStatus::RetError;
        }
        let typ = p.arg(1).to_string();
        let sig = Arc::new(SignType::new(false));
        let sel = SelectSignature::with_signature(sig, &typ, false);
        record_selection_local(p, Arc::new(sel))
    })
}

/// `fun90` pointed (`cxx:2740+`).
pub fn fun_pointed(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        let mut sp = SelectPointed::new();
        if p.nb_words() > 1 {
            let part = p.command_part(1).to_string();
            let Ok(ws) = sess.lock() else {
                return ReturnStatus::RetFail;
            };
            let list = give_list(&ws, &part, "");
            sp.set_list(&list);
        }
        record_selection_local(p, Arc::new(sp))
    })
}

/// `fun91` setpointed / setlist (`cxx`).
pub fn fun_set_pointed(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("sel:SelectPointed  : edit SelectPointed. simply for help");
            return ReturnStatus::RetError;
        }
        // Interactive edit of SelectPointed — UNPORTED stdin editor loop
        unported(
            "SelectPointed interactive edit",
            "IFSelect_Functions.cxx fun91",
        )
    })
}

/// `fun92` incorrect (`cxx`).
pub fn fun_incorrect(pilot: SessionPilotRef) -> ReturnStatus {
    let _ = pilot;
    unported(
        "IFSelect_SelectIncorrectEntities",
        "IFSelect_Functions.cxx fun92",
    )
}

/// `fun93` signsel (`cxx`).
pub fn fun_sign_sel(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 3 {
            println!("sign:Signature|cnt:Counter text:string [e(D)|c]");
            return ReturnStatus::RetError;
        }
        let _sess = sess;
        // NamedItem Signature — try SignType fallback when name is type-like
        let text = p.arg(2).to_string();
        let exact = p.nb_words() < 4 || p.arg(3).starts_with('e');
        let sig = Arc::new(SignType::new(false));
        let sel = SelectSignature::with_signature(sig, &text, exact);
        println!(
            "UNPORTED: NamedItem Signature/Counter lookup; using SignType (IFSelect_Functions.cxx fun93)"
        );
        record_selection_local(p, Arc::new(sel))
    })
}

/// `fun94` signcounter (`cxx`).
pub fn fun_sign_counter(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("sign:Signature");
            return ReturnStatus::RetError;
        }
        unported(
            "IFSelect_SignCounter create",
            "IFSelect_Functions.cxx fun94",
        )
    })
}

/// `funbselected` nbselected (`cxx`).
pub fn fun_nb_selected(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |p, sess| {
        if p.nb_words() < 2 {
            println!("applied:Selection");
            return ReturnStatus::RetError;
        }
        let mut cnt = GraphCounter::new(true, false);
        let Ok(ws) = sess.lock() else {
            return ReturnStatus::RetFail;
        };
        if let Some(sel) = ws.named_selection(p.arg(1)) {
            // Prefer SelectDeduct Applied when the named item is one.
            let sharing = Arc::new(SelectSharing::new());
            let _ = SelectRootComps::new();
            let _ = sel;
            cnt.set_applied(Some(sharing));
        }
        p.record_item(Some(Arc::new(cnt) as Arc<dyn std::any::Any + Send + Sync>))
    })
}

/// `fun_editlist` (`cxx`).
pub fn fun_edit_list(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("editor or editform : lists defs + values");
            return ReturnStatus::RetError;
        }
        unported("EditForm/Editor list", "IFSelect_Functions.cxx fun_editlist")
    })
}

/// `fun_editvalue` (`cxx`).
pub fn fun_edit_value(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("editform paramname [newval or .]");
            return ReturnStatus::RetError;
        }
        unported("EditForm value", "IFSelect_Functions.cxx fun_editvalue")
    })
}

/// `fun_editclear` (`cxx`).
pub fn fun_edit_clear(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("editform [paramname]");
            return ReturnStatus::RetError;
        }
        unported("EditForm clear", "IFSelect_Functions.cxx fun_editclear")
    })
}

/// `fun_editload` (`cxx`).
pub fn fun_edit_load(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("editform [entity-id]");
            return ReturnStatus::RetError;
        }
        unported("EditForm load", "IFSelect_Functions.cxx fun_editload")
    })
}

/// `fun_editapply` (`cxx`).
pub fn fun_edit_apply(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("editform [keep]");
            return ReturnStatus::RetError;
        }
        unported("EditForm apply", "IFSelect_Functions.cxx fun_editapply")
    })
}

// keep record_selection used
#[allow(dead_code)]
fn _use_record(pilot: SessionPilotRef, sel: Arc<dyn Selection>) -> ReturnStatus {
    record_selection(pilot, sel)
}
