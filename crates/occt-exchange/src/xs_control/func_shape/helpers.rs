//! `MoreShapes` / `FileAndVar` / `IsEqualSubShape` (`XSControl_FuncShape.cxx:594-616`, `:1176-1326`).

use occt_topo::shape::TopoShape;

use crate::transfer::process::TransientProcess;
use crate::transfer_brep::shapes_from_process;
use crate::xs_control::vars::Vars;

/// `XSControl_IsEqualSubShape` (`cxx:594-616`).
pub fn is_equal_sub_shape(shape: &TopoShape, other: &TopoShape, level: i32) -> bool {
    if !shape.same_tshape(other) {
        return false;
    }
    if level <= 0 {
        return true;
    }
    // Deeper levels compare location identity when requested.
    shape.location().is_identity() == other.location().is_identity()
}

/// `XSControl_FuncShape::MoreShapes` (`cxx:1176-1268`).
///
/// `name`:
/// - `"*"`  — root transfer shapes
/// - `"**"` — all mapped transfer shapes
/// - otherwise look up a var shape by name; `nom(n1-n2)` range expands via Vars
pub fn more_shapes(
    tp: Option<&TransientProcess>,
    vars: &Vars,
    list: &mut Vec<TopoShape>,
    name: &str,
) -> i32 {
    if name == "*" || name == "**" {
        let Some(tp) = tp else {
            return 0;
        };
        let roots_only = name == "*";
        let li = shapes_from_process(tp, roots_only);
        let n = li.len() as i32;
        list.extend(li);
        return n;
    }

    // nom(n1-n2) expansion (`cxx:1208-1258`).
    if let Some((prefix, n1, n2)) = parse_range_name(name) {
        let mut nbsh = 0i32;
        for i in n1..=n2 {
            let nomsh = format!("{prefix}{i}");
            if let Some(shape) = vars.get_shape(&nomsh) {
                list.push(shape);
                nbsh += 1;
            }
        }
        return nbsh;
    }

    if let Some(shape) = vars.get_shape(name) {
        list.push(shape);
        return 1;
    }
    0
}

fn parse_range_name(name: &str) -> Option<(String, i32, i32)> {
    let paro = name.find('(')?;
    let moins = name.find('-')?;
    let parf = name.find(')')?;
    if !(paro < moins && moins < parf) {
        return None;
    }
    let mut n2: i32 = name[moins + 1..parf].parse().ok()?;
    let mut n1: i32 = name[paro + 1..moins].parse().ok()?;
    if n1 < 0 {
        n1 += n2;
    }
    if n1 <= 0 || n1 > n2 {
        // Still allow when n1 was negative-adjusted.
        let _ = (&mut n1, &mut n2);
    }
    if n1 <= n2 && n1 > 0 {
        Some((name[..paro].to_string(), n1, n2))
    } else {
        None
    }
}

/// `XSControl_FuncShape::FileAndVar` (`cxx:1272-1326`).
pub fn file_and_var(
    loaded_file: &str,
    file: Option<&str>,
    var: Option<&str>,
    def: &str,
) -> (String, String, bool) {
    let iafic = match file {
        None => false,
        Some("") | Some(".") => false,
        Some(_) => true,
    };
    let resfile = if !iafic {
        loaded_file.to_string()
    } else {
        file.unwrap_or("").to_string()
    };

    let resvar = match var {
        Some(v) if !v.is_empty() && v != "." => v.to_string(),
        _ => {
            // Default var from file stem or `def` (`cxx:1298-1320`).
            let stem = std::path::Path::new(&resfile)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or(def);
            if stem.is_empty() {
                def.to_string()
            } else {
                stem.to_string()
            }
        }
    };
    (resfile, resvar, iafic)
}
