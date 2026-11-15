//! Give* helpers (`IFSelect_Functions.cxx` GiveEntity / GiveList / GiveDispatch).

use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::io::Dispatch;

use super::super::work_session::WorkSession;

/// `SplitFileName` (`cxx:75-107`).
pub fn split_file_name(filename: &str) -> (String, String, String) {
    let resfile = filename;
    let nomlon = resfile.len() as i32;
    let mut nomdeb = resfile.rfind('/').map(|i| i as i32 + 1).unwrap_or(-1);
    if nomdeb <= 0 {
        nomdeb = resfile.rfind('\\').map(|i| i as i32 + 1).unwrap_or(-1);
    }
    if nomdeb < 0 {
        nomdeb = 0;
    }
    let mut nomfin = resfile.rfind('.').map(|i| i as i32 + 1).unwrap_or(-1);
    if nomfin < nomdeb {
        nomfin = nomlon + 1;
    }
    let prefix = if nomdeb > 0 {
        resfile[..nomdeb as usize].to_string()
    } else {
        String::new()
    };
    let fileroot = resfile[nomdeb as usize..(nomfin - 1).max(nomdeb) as usize].to_string();
    let suffix = if nomfin <= nomlon {
        resfile[(nomfin - 1) as usize..].to_string()
    } else {
        String::new()
    };
    (prefix, fileroot, suffix)
}

/// `GiveEntityNumber` (`hxx:55-56`, `cxx:3373-3396`).
///
/// Empty `name` keyboard read (`std::cin`) is UNPORTED; returns 0 like empty line.
pub fn give_entity_number(ws: &WorkSession, name: &str) -> i32 {
    if name.is_empty() {
        // UNPORTED: stdin prompt path (IFSelect_Functions.cxx:3377-3388)
        return 0;
    }
    ws.number_from_label(name).max(0)
}

/// `GiveEntity` (`cxx:3360-3371`) — entity id when number resolves; 0 if none.
pub fn give_entity(ws: &WorkSession, name: &str) -> EntityId {
    let num = give_entity_number(ws, name);
    if num > 0 {
        num
    } else {
        0
    }
}

/// `GiveList` (`hxx:67-69`, `cxx:3398-3404`) — delegates to `WS->GiveList`.
///
/// Two-arg selection-from-selection alternate input needs full WorkSession
/// GiveList (`UNPORTED` detail until that surface lands); second arg currently
/// appends via `give_list` pilot-ext.
pub fn give_list(ws: &WorkSession, first: &str, second: &str) -> Vec<EntityId> {
    let mut list = ws.give_list(first);
    if !second.is_empty() {
        // UNPORTED: WorkSession::GiveList(first,second) alternate-input path
        // (IFSelect_Functions.cxx:3403 / WorkSession GiveList)
        let extra = ws.give_list(second);
        list.extend(extra);
    }
    list
}

/// `GiveDispatch` (`hxx:79-82`, `cxx:3413-3497`).
///
/// Exact NamedItem Dispatch lookup and DispPerCount/Files/Signature bracket
/// edit require session Dispatch item table + concrete Disp* types.
pub fn give_dispatch(_ws: &WorkSession, name: &str, _mode: bool) -> Option<Arc<dyn Dispatch>> {
    let _ = name;
    // UNPORTED: WS->NamedItem Dispatch + bracket param edit
    // (IFSelect_Functions.cxx:3413-3497) — needs SessionItem::Dispatch /
    // DispPerCount / DispPerFiles / DispPerSignature
    None
}
