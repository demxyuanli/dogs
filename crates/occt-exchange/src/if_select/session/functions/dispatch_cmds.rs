//! Modifier / Dispatch / Transformer ActFuncs (`IFSelect_Functions.cxx` fun40..fun66).

use std::sync::{Arc, Mutex};

use crate::if_select::enums::ReturnStatus;
use crate::if_select::io::{
    DispPerCount, DispPerFiles, DispPerOne, DispPerSignature, TransformStandard,
};
use crate::if_select::session::IntParam;

use super::super::activator::SessionPilotRef;
use super::util::{record_any, unported, with_pilot_status, with_session};

/// `fun40` listmodif (`cxx`).
pub fn fun_list_modif(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, _sess| {
        unported(
            "WorkSession final modifiers list",
            "IFSelect_Functions.cxx fun40",
        )
    })
}

/// `fun41` dumpmodif (`cxx`).
pub fn fun_dump_modif(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("modif:Modifier");
            return ReturnStatus::RetError;
        }
        unported("Dump Modifier status", "IFSelect_Functions.cxx fun41")
    })
}

/// `fun42` modifsel (`cxx`).
pub fn fun_modif_sel(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("modif:Modifier [sel:Selection]");
            return ReturnStatus::RetError;
        }
        unported("Modifier SetSelection", "IFSelect_Functions.cxx fun42")
    })
}

/// `fun43` setapplied (`cxx`).
pub fn fun_set_applied(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("modif:Modifier [name:un item sinon sortie fichier]");
            return ReturnStatus::RetError;
        }
        unported("SetAppliedModifier", "IFSelect_Functions.cxx fun43")
    })
}

/// `fun44` resetapplied (`cxx`).
pub fn fun_reset_applied(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("modif:Modifier");
            return ReturnStatus::RetError;
        }
        unported("ResetAppliedModifier", "IFSelect_Functions.cxx fun44")
    })
}

/// `fun45` modifmove (`cxx`).
pub fn fun_modif_move(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 4 {
            println!("modif:Modifier M(model)/F(file) avant,apres:integer");
            return ReturnStatus::RetError;
        }
        unported("ChangeModifierRank", "IFSelect_Functions.cxx fun45")
    })
}

/// `fun51` dispsel (`cxx`).
pub fn fun_disp_sel(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("disp:Dispatch sel:Selection");
            return ReturnStatus::RetError;
        }
        unported(
            "Dispatch SetFinalSelection",
            "IFSelect_Functions.cxx fun51",
        )
    })
}

/// `fun_dispone` (`cxx`).
pub fn fun_disp_one(pilot: SessionPilotRef) -> ReturnStatus {
    record_any(pilot, Arc::new(DispPerOne::new()))
}

/// `fun_dispglob` (`cxx`).
pub fn fun_disp_glob(pilot: SessionPilotRef) -> ReturnStatus {
    let _ = pilot;
    unported("IFSelect_DispGlobal", "IFSelect_Functions.cxx fun_dispglob")
}

/// `fun_dispcount` (`cxx`).
pub fn fun_disp_count(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("count:IntParam");
            return ReturnStatus::RetError;
        }
        let mut disp = DispPerCount::new();
        if let Ok(n) = p.arg(1).parse::<i32>() {
            let mut ip = IntParam::new();
            ip.set_value(n);
            disp.set_count(Some(Arc::new(Mutex::new(ip))));
        }
        p.record_item(Some(Arc::new(disp)))
    })
}

/// `fun_dispfiles` (`cxx`).
pub fn fun_disp_files(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("files:IntParam");
            return ReturnStatus::RetError;
        }
        let mut disp = DispPerFiles::new();
        if let Ok(n) = p.arg(1).parse::<i32>() {
            let mut ip = IntParam::new();
            ip.set_value(n);
            disp.set_count(Some(Arc::new(Mutex::new(ip))));
        }
        p.record_item(Some(Arc::new(disp)))
    })
}

/// `fun_dispsign` (`cxx`).
pub fn fun_disp_sign(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("sign:Signature");
            return ReturnStatus::RetError;
        }
        // Named Signature -> SignCounter UNPORTED; record empty DispPerSignature.
        let disp = DispPerSignature::new();
        let _ = p.arg(1);
        p.record_item(Some(Arc::new(disp)))
    })
}

/// `fun56` dumpdisp (`cxx`).
pub fn fun_dump_disp(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("disp:Dispatch");
            return ReturnStatus::RetError;
        }
        unported("Dump Dispatch status", "IFSelect_Functions.cxx fun56")
    })
}

/// `fun57` xremove (`cxx`).
pub fn fun_xremove(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("nom  : Remove a Control Item from the Session");
            return ReturnStatus::RetError;
        }
        unported("WorkSession::RemoveNamedItem", "IFSelect_Functions.cxx fun57")
    })
}

/// `fun58` evaldisp (`cxx`).
pub fn fun_eval_disp(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("mode=[0-3]  disp:Dispatch");
            return ReturnStatus::RetError;
        }
        unported(
            "EvaluateDispatch (needs Graph packets)",
            "IFSelect_Functions.cxx fun58",
        )
    })
}

/// `fun_evaladisp` (`cxx`).
pub fn fun_eval_a_disp(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("mode=[0-3]  disp:Dispatch [givelist]");
            return ReturnStatus::RetError;
        }
        unported(
            "EvaluateDispatch GiveList",
            "IFSelect_Functions.cxx fun_evaladisp",
        )
    })
}

/// `fun_writedisp` (`cxx`).
pub fn fun_write_disp(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 3 {
            println!("filepattern  disp:Dispatch [givelist]");
            return ReturnStatus::RetError;
        }
        // UNPORTED: SendModel via Dispatch split
        unported(
            "SendModel writedisp",
            "IFSelect_Functions.cxx fun_writedisp",
        )
    })
}

/// `fun59` evalcomplete (`cxx`).
pub fn fun_eval_complete(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, _sess| {
        unported(
            "Complete Evaluation of Distribution",
            "IFSelect_Functions.cxx fun59",
        )
    })
}

/// `fun60` runcheck (`cxx`).
pub fn fun_run_check(pilot: SessionPilotRef) -> ReturnStatus {
    with_session(pilot, |_p, _sess| {
        unported("LastRunCheckList", "IFSelect_Functions.cxx fun60")
    })
}

/// `fun61` runtranformer (`cxx`).
pub fn fun_run_transformer(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("transf:Transformer");
            return ReturnStatus::RetError;
        }
        unported("WorkSession::RunTransformer", "IFSelect_Functions.cxx fun61")
    })
}

/// `fun62` copy (`cxx`).
pub fn fun_copy(pilot: SessionPilotRef) -> ReturnStatus {
    let mut t = TransformStandard::new();
    t.set_copy_option(true);
    record_any(pilot, Arc::new(t))
}

/// `fun63` onthespot (`cxx`).
pub fn fun_on_the_spot(pilot: SessionPilotRef) -> ReturnStatus {
    let mut t = TransformStandard::new();
    t.set_copy_option(false);
    record_any(pilot, Arc::new(t))
}

/// `fun6465` runcopy / runonthespot (`cxx`).
pub fn fun_run_modif(pilot: SessionPilotRef) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        if p.nb_words() < 2 {
            println!("modif:ModelModifier [givelist]");
            return ReturnStatus::RetError;
        }
        unported(
            "TransformStandard run modifier",
            "IFSelect_Functions.cxx fun6465",
        )
    })
}

/// `fun66` reorder (`cxx`).
pub fn fun_reorder(pilot: SessionPilotRef) -> ReturnStatus {
    let _ = pilot;
    unported("IFSelect_ModifReorder", "IFSelect_Functions.cxx fun66")
}
