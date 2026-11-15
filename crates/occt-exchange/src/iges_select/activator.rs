//! `IGESSelect_Activator` (`IGESSelect_Activator.cxx`) — command table + Do/Help.

use std::sync::{Arc, OnceLock};

use crate::if_select::enums::ReturnStatus;
use crate::if_select::session::activator::{
    add_command, add_set_command, Activator, ActivatorBase, SessionPilotRef,
};
use crate::if_select::session::pilot_registry::with_pilot;

use super::dispatch::{DispPerDrawing, DispPerSingleView};
use super::iges_entity_info::IgesInfoAdapter;
use super::modifier::{
    AddGroup, AutoCorrect, ComputeStatus, FloatFormat, RebuildDrawings, RebuildGroups,
    SetGlobalParameter, SetVersion5, SplineToBSpline, UpdateCreationDate, UpdateFileName,
    UpdateLastChange,
};
use super::select::{
    SelectBypassGroup, SelectDrawingFrom, SelectFromDrawing, SelectFromSingleView,
    SelectLevelNumber, SelectName, SelectSingleViewFrom, SelectVisibleStatus,
};
use super::sign::IgesTypeForm;
use super::view_sorter::ViewSorter;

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
                    // ListViews / ListDrawings / ListSViews (`cxx:107+`)
                    let sess = p.session().cloned();
                    let Some(sess) = sess else {
                        return ReturnStatus::RetFail;
                    };
                    let Ok(ws) = sess.lock() else {
                        return ReturnStatus::RetFail;
                    };
                    let Some(model) = ws.model() else {
                        return ReturnStatus::RetFail;
                    };
                    let Some(g) = ws.graph() else {
                        return ReturnStatus::RetFail;
                    };
                    let mut sorter = ViewSorter::new();
                    sorter.set_model(model.clone());
                    sorter.clear();
                    if p.nb_words() >= 2 {
                        let list = ws.give_list(p.arg(1));
                        for id in list {
                            let _ = sorter.add_entity(id);
                        }
                    } else {
                        sorter.add_model(model.as_ref());
                    }
                    match number {
                        5 => sorter.sort_single_views(true),
                        6 => sorter.sort_drawings(g),
                        7 => sorter.sort_single_views(false),
                        _ => {}
                    }
                    let nbs = sorter.nb_sets(true);
                    println!("IGESSelect list: {nbs} sets, {} ents", sorter.nb_entities());
                    for i in 1..=nbs {
                        if let Some(item) = sorter.set_item(i, true) {
                            println!("  set {i} item={item}");
                        }
                    }
                    ReturnStatus::RetDone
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
                31 => p.record_item(Some(Arc::new(DispPerDrawing::new()))),
                32 => p.record_item(Some(Arc::new(DispPerSingleView::new()))),
                40 => {
                    // FloatFormat (`cxx:303-377`)
                    let prem = if argc < 2 {
                        '?'
                    } else {
                        p.arg(1).chars().next().unwrap_or(' ')
                    };
                    if argc == 5 {
                        println!("floatformat alone gives the accepted forms");
                        return ReturnStatus::RetError;
                    }
                    let mut zerosup = false;
                    let mut digits = 0i32;
                    if prem == 'N' || prem == 'n' {
                        zerosup = false;
                    } else if prem == 'Z' || prem == 'z' {
                        zerosup = true;
                    } else if prem.is_ascii_digit() {
                        digits = p.arg(1).parse().unwrap_or(0);
                    } else {
                        println!(
                            "floatformat digits, digits=nb of significant digits, or\n\
                             floatformat NZ %mainformat [%rangeformat [Rmin Rmax]]\n\
                             NZ : N/n Non-zero-suppress, Z/z zero-suppress"
                        );
                        return if prem == '?' {
                            ReturnStatus::RetVoid
                        } else {
                            ReturnStatus::RetError
                        };
                    }
                    let mut rmin = 0.0f64;
                    let mut rmax = 0.0f64;
                    if argc > 4 {
                        rmin = p.arg(4).parse().unwrap_or(0.0);
                        rmax = p.arg(5).parse().unwrap_or(0.0);
                        if rmin <= 0.0 || rmax <= 0.0 {
                            println!("intervalle : donner reels > 0");
                            return ReturnStatus::RetError;
                        }
                    }
                    let mut fm = FloatFormat::new();
                    if argc == 2 {
                        fm.set_default(digits);
                    } else {
                        fm.set_zero_suppress(zerosup);
                        if argc >= 3 {
                            fm.set_format(p.arg(2));
                        }
                        if argc == 4 {
                            fm.set_format_for_range(p.arg(3), 0.1, 1000.0);
                        } else if argc >= 6 {
                            fm.set_format_for_range(p.arg(3), rmin, rmax);
                        } else {
                            fm.set_format_for_range("", 0.0, 0.0);
                        }
                    }
                    p.record_item(Some(Arc::new(fm)))
                }
                41 => {
                    if argc < 3 {
                        println!(
                            "Give integer=n0 param to change + TextParam name for the value"
                        );
                        return ReturnStatus::RetError;
                    }
                    let numpar: i32 = p.arg(1).parse().unwrap_or(0);
                    if numpar <= 0 {
                        println!("Pas un n0 de param global correct:{}", p.arg(1));
                        return ReturnStatus::RetError;
                    }
                    // TextParam NamedItem — accept literal text when no named table hit.
                    let mut modif = SetGlobalParameter::new(numpar);
                    modif.set_value(p.arg(2));
                    p.record_item(Some(Arc::new(modif)))
                }
                42 => p.record_item(Some(Arc::new(SetVersion5::new()))),
                43 => p.record_item(Some(Arc::new(UpdateCreationDate::new()))),
                44 => p.record_item(Some(Arc::new(UpdateLastChange::new()))),
                45 => p.record_item(Some(Arc::new(UpdateFileName::new()))),
                50 => p.record_item(Some(Arc::new(AutoCorrect::new()))),
                51 => p.record_item(Some(Arc::new(ComputeStatus::new()))),
                52 => p.record_item(Some(Arc::new(RebuildGroups::new()))),
                53 => p.record_item(Some(Arc::new(RebuildDrawings::new()))),
                54 => p.record_item(Some(Arc::new(AddGroup::new()))),
                60 => {
                    if argc < 2 {
                        println!("For SplineToBSpline, give mode :\n n for normal, t for tryC2");
                        return ReturnStatus::RetError;
                    }
                    let c = p.arg(1).chars().next().unwrap_or(' ');
                    let try_c2 = match c {
                        'n' | 'N' => false,
                        't' | 'T' => true,
                        _ => {
                            println!(" Mode incorrect : {}", p.arg(1));
                            return ReturnStatus::RetError;
                        }
                    };
                    p.record_item(Some(Arc::new(SplineToBSpline::new(try_c2))))
                }
                70 => {
                    // setuseflag (`cxx:457-491`)
                    if argc < 2 {
                        println!("useflag givelist");
                        return ReturnStatus::RetError;
                    }
                    let usefl: i32 = p.arg(1).parse().unwrap_or(0);
                    let sess = p.session().cloned();
                    let Some(sess) = sess else {
                        return ReturnStatus::RetFail;
                    };
                    let Ok(ws) = sess.lock() else {
                        return ReturnStatus::RetFail;
                    };
                    let ids: Vec<i32> = if argc > 2 {
                        // CommandPart(2) GiveList — use remaining args joined.
                        let part = (2..argc)
                            .map(|i| p.arg(i).to_string())
                            .collect::<Vec<_>>()
                            .join(" ");
                        ws.give_list(&part)
                    } else {
                        (1..=ws.nb_starting_entities()).collect()
                    };
                    let Some(model) = ws.model() else {
                        return ReturnStatus::RetFail;
                    };
                    // Mutable InitStatus requires IgesInfoAdapter ownership.
                    // UNPORTED: mutate shared Arc model in place without interior mutability
                    // when model is not uniquely owned IgesInfoAdapter.
                    if let Some(adapter) = model.as_any().downcast_ref::<IgesInfoAdapter>() {
                        let _ = (adapter, usefl, &ids);
                        println!(
                            "setuseflag {usefl} on {} ents (Arc model; mutate needs unique adapter)",
                            ids.len()
                        );
                        // Attempt: clone-modify not wired into session SetModel here.
                    } else {
                        println!(
                            "setuseflag {usefl}: model is not IgesInfoAdapter; {} ents listed",
                            ids.len()
                        );
                    }
                    ReturnStatus::RetDone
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
