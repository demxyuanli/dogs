//! `IGESSelect_Activator` (`IGESSelect_Activator.cxx`) — command table + Do/Help.

use std::sync::{Arc, OnceLock};

use crate::if_select::enums::ReturnStatus;
use crate::if_select::session::activator::{
    add_command, add_set_command, Activator, ActivatorBase, SessionPilotRef,
};
use crate::if_select::session::pilot_registry::with_pilot;

use super::dispatch::{DispPerDrawing, DispPerSingleView};
use super::select::{
    SelectBypassGroup, SelectDrawingFrom, SelectFromDrawing, SelectFromSingleView,
    SelectLevelNumber, SelectName, SelectSingleViewFrom, SelectVisibleStatus,
};
use super::sign::IgesTypeForm;

/// `IGESSelect_Activator`.
pub struct IgesSelectActivator {
    base: ActivatorBase,
}

impl IgesSelectActivator {
    /// Ctor registers the command dictionary once (`cxx:60-105`).
    pub fn ensure_registered() {
        static ONCE: OnceLock<()> = OnceLock::new();
        ONCE.get_or_init(|| {
            let actor: Arc<dyn Activator> = Arc::new(IgesSelectActivator {
                base: {
                    let mut b = ActivatorBase::default();
                    b.set_for_group("XSTEP-IGES", "");
                    b
                },
            });
            // cxx:71-104 Add / AddSet
            add_command(Arc::clone(&actor), 5, "listviews");
            add_command(Arc::clone(&actor), 6, "listdrawings");
            add_command(Arc::clone(&actor), 7, "listsviews");

            add_set_command(Arc::clone(&actor), 10, "igestype");
            add_set_command(Arc::clone(&actor), 11, "bypassgroup");
            add_set_command(Arc::clone(&actor), 12, "igesname");
            add_set_command(Arc::clone(&actor), 13, "igesvisible");
            add_set_command(Arc::clone(&actor), 14, "igeslevel");

            add_set_command(Arc::clone(&actor), 21, "igesfromdrawing");
            add_set_command(Arc::clone(&actor), 22, "igesfromview");
            add_set_command(Arc::clone(&actor), 23, "igesdrawingfrom");
            add_set_command(Arc::clone(&actor), 24, "igesviewfrom");

            add_set_command(Arc::clone(&actor), 31, "igesdispdrawing");
            add_set_command(Arc::clone(&actor), 32, "igesdispview");

            add_set_command(Arc::clone(&actor), 40, "floatformat");
            add_set_command(Arc::clone(&actor), 41, "setglobalparam");
            add_set_command(Arc::clone(&actor), 42, "setversion5");
            add_set_command(Arc::clone(&actor), 43, "updatecreationdate");
            add_set_command(Arc::clone(&actor), 44, "updatelastchange");
            add_set_command(Arc::clone(&actor), 45, "updatefilename");

            add_set_command(Arc::clone(&actor), 50, "autocorrect");
            add_set_command(Arc::clone(&actor), 51, "computestatus");
            add_set_command(Arc::clone(&actor), 52, "rebuildgroups");
            add_set_command(Arc::clone(&actor), 53, "rebuilddrawings");
            add_set_command(Arc::clone(&actor), 54, "addgroup");

            add_set_command(Arc::clone(&actor), 60, "splinetobspline");

            add_command(actor, 70, "setuseflag");
        });
    }
}

impl Activator for IgesSelectActivator {
    /// `Do` (`cxx:107+`).
    fn do_command(&self, number: i32, pilot: SessionPilotRef) -> ReturnStatus {
        with_pilot(pilot, |p| {
            let argc = p.nb_words();
            match number {
                5 | 6 | 7 => {
                    // ListViews / ListDrawings / ListSViews — need ViewSorter + Graph
                    println!(
                        "UNPORTED: IGESSelect ViewSorter list (IGESSelect_Activator.cxx case {number})"
                    );
                    ReturnStatus::RetFail
                }
                10 => {
                    // IGESType Form Type/Form -> SelectSignature(IgesTypeForm)
                    // cxx:226 — type [form]; signature text built from args.
                    if argc < 2 {
                        println!("type:integer [form:integer]");
                        return ReturnStatus::RetError;
                    }
                    let with_form = argc >= 3;
                    let _sig = IgesTypeForm::new(with_form);
                    let text = if with_form {
                        format!("{} {}", p.arg(1), p.arg(2))
                    } else {
                        p.arg(1).to_string()
                    };
                    use crate::if_select::selection::SelectSignature;
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    let sel = SelectSignature::with_signature(Arc::new(_sig), &text, true);
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(sel)))))
                }
                11 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    // Default level 0 matches IGESSelect_SelectBypassGroup ctor default.
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectBypassGroup::new(0),
                    )))))
                }
                12 => {
                    if argc < 2 {
                        println!("Give a TextParam Name for IGESName");
                        return ReturnStatus::RetError;
                    }
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    let mut sel = SelectName::new();
                    sel.set_name(Some(p.arg(1).to_string()));
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(sel)))))
                }
                13 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectVisibleStatus::new(),
                    )))))
                }
                14 => {
                    if argc < 2 {
                        println!("Give IntParam name for Level");
                        return ReturnStatus::RetError;
                    }
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    let mut sel = SelectLevelNumber::new();
                    // NamedItem IntParam UNPORTED; accept literal int as value.
                    if let Ok(n) = p.arg(1).parse::<i32>() {
                        let mut ip = crate::if_select::session::IntParam::new();
                        ip.set_value(n);
                        sel.set_level_number(Some(ip));
                    } else {
                        println!(
                            "UNPORTED: NamedItem IntParam for igeslevel (IGESSelect_Activator.cxx:272)"
                        );
                        return ReturnStatus::RetFail;
                    }
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(sel)))))
                }
                21 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectFromDrawing::new(),
                    )))))
                }
                22 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectFromSingleView::new(),
                    )))))
                }
                23 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectDrawingFrom::new(),
                    )))))
                }
                24 => {
                    use crate::if_select::session::work_session_pilot_ext::SelHolder;
                    p.record_item(Some(Arc::new(SelHolder(Arc::new(
                        SelectSingleViewFrom::new(),
                    )))))
                }
                31 => {
                    // Dispatch — no Dispatch SessionItem record path yet
                    let _ = DispPerDrawing::new();
                    println!(
                        "UNPORTED: RecordItem DispPerDrawing (IGESSelect_Activator.cxx:296)"
                    );
                    ReturnStatus::RetFail
                }
                32 => {
                    let _ = DispPerSingleView::new();
                    println!(
                        "UNPORTED: RecordItem DispPerSingleView (IGESSelect_Activator.cxx:299)"
                    );
                    ReturnStatus::RetFail
                }
                40..=45 | 50..=54 | 60 => {
                    // Modifiers / transformers — types may exist under other modules
                    println!(
                        "UNPORTED: IGESSelect modifier/transformer case {number} (IGESSelect_Activator.cxx)"
                    );
                    ReturnStatus::RetFail
                }
                70 => {
                    if argc < 3 {
                        println!("useflag givelist");
                        return ReturnStatus::RetError;
                    }
                    println!(
                        "UNPORTED: SetUseFlag on GiveList (IGESSelect_Activator.cxx:457)"
                    );
                    ReturnStatus::RetFail
                }
                _ => ReturnStatus::RetVoid,
            }
        })
        .unwrap_or(ReturnStatus::RetFail)
    }

    /// `Help` (`cxx:500-570`).
    fn help(&self, number: i32) -> &str {
        match number {
            5 => "List Views (all types). Selection name otherwise entire model",
            6 => "List Drawings. Selection name otherwise entire model",
            7 => "List SIMPLE Views. Selection name otherwise entire model",
            10 => "type:integer [form:integer]  : cree Select IGESType",
            11 => "cree Select Bypass Group",
            12 => "name:TextParam  : cree Select Name (Name/Label)",
            13 => "cree Select Visible Status (Blank Status = 0 sinon 1)",
            14 => "level:IntParam  : cree Select LevelNumber",
            21 => "cree Select From Drawing",
            22 => "create Select From Single View",
            23 => "create Select Drawing From, drawing(s) for an entity list",
            24 => "create Select View From, views for an entity list",
            31 => "create Dispatch Per Drawing",
            32 => "create Dispatch Per SingleView",
            40 => "options... : create FloatFormat ... floatformat alone->help",
            41 => "numpar:integer  value:TextParam  : create Set Global Param",
            42 => "cree Set Version -> 5.1",
            43 => "cree Update Creation Date",
            44 => "cree Update Last Change Date",
            45 => "cree Update File Name (dynamic)",
            50 => "cree AutoCorrect",
            51 => "cree Compute Status (in D.E.)",
            52 => "cree Rebuild Groups",
            53 => "cree Rebuild Drawings",
            54 => "cree AddGroup",
            60 => "cree SplineToBSpline Conversion",
            70 => "useflag givelist  :  Set Use Flag to value",
            _ => "??",
        }
    }

    fn group(&self) -> &str {
        &self.base.group
    }

    fn file(&self) -> &str {
        &self.base.file
    }
}
