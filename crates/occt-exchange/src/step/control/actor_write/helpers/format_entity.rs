use super::*;

/// Remap `#N` in draft args to model entity numbers in `shared` order
/// (same order as [`extract_hash_refs`] walked when building refs).
pub fn remap_draft_args(args: &[String], shared: &[i32]) -> String {
    let mut si = 0usize;
    let mut out = Vec::with_capacity(args.len());
    for arg in args {
        out.push(remap_one_arg(arg, shared, &mut si));
    }
    out.join(",")
}

fn remap_one_arg(arg: &str, shared: &[i32], si: &mut usize) -> String {
    let bytes = arg.as_bytes();
    let mut i = 0;
    let mut s = String::with_capacity(arg.len());
    while i < bytes.len() {
        if bytes[i] == b'#' {
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i > start {
                if let Some(&n) = shared.get(*si) {
                    s.push('#');
                    s.push_str(&n.to_string());
                    *si += 1;
                } else {
                    s.push('#');
                    s.push_str(std::str::from_utf8(&bytes[start..i]).unwrap_or("0"));
                }
            } else {
                s.push('#');
            }
        } else {
            // Whole UTF-8 scalar, not one byte at a time: a STEP string may
            // carry a non-ASCII character verbatim.
            let ch = arg[i..].chars().next().unwrap_or('\u{fffd}');
            s.push(ch);
            i += ch.len_utf8();
        }
    }
    s
}

fn format_step_real(v: f64) -> String {
    // Same STEP real spelling as WriteCtx (`format::step_real`).
    crate::step::format::step_real(v)
}

/// Trailing attribute is STEP LOGICAL (same_sense / orientation / self_intersect).
fn trailing_logical_type(ty: &str) -> bool {
    matches!(
        ty,
        "EDGE_CURVE"
            | "ORIENTED_EDGE"
            | "ADVANCED_FACE"
            | "FACE_SURFACE"
            | "FACE_BOUND"
            | "FACE_OUTER_BOUND"
            | "EDGE_LOOP"
            | "POLY_LOOP"
            | "OFFSET_SURFACE"
            | "ORIENTED_CLOSED_SHELL"
    )
}

fn format_logical(r: f64) -> String {
    if r > 0.5 {
        ".T.".into()
    } else {
        ".F.".into()
    }
}

/// Physical-file DATA line for one model entity (`StepData` OwnParams stand-in).
///
/// Layouts mirror `WriteCtx` / `format.rs` emit strings (VERTEX_POINT, EDGE_*,
/// FACE_*, shells, ShapeRepresentation, analytic geom).
pub fn format_step_geom_entity(id: i32, item: &StepGeomItem, shared: &[i32]) -> String {
    let ty = item.type_name.as_str();
    // Complex SELECT / AND instances (rational B-spline surface, unit context).
    if ty == "COMPLEX_INSTANCE" {
        let body = remap_draft_args(&item.args, shared);
        return format!("#{id}={body};\n");
    }
    if !item.args.is_empty() {
        let body = remap_draft_args(&item.args, shared);
        return format!("#{id}={ty}({body});\n");
    }
    if shared.is_empty() && item.reals.is_empty() && item.name.is_empty() {
        return format!("#{id}={ty}(*);\n");
    }
    let name = if item.name.is_empty() {
        "''".to_string()
    } else {
        format!("'{}'", item.name.replace('\'', "''"))
    };
    let list_refs = |ids: &[i32]| {
        format!(
            "({})",
            ids.iter()
                .map(|s| format!("#{s}"))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let trailing = |reals: &[f64], as_logical: bool| -> Vec<String> {
        let n = reals.len();
        reals
            .iter()
            .enumerate()
            .map(|(i, &r)| {
                if as_logical && i + 1 == n {
                    format_logical(r)
                } else {
                    format_step_real(r)
                }
            })
            .collect()
    };
    let mut parts: Vec<String> = Vec::new();
    match ty {
        "CARTESIAN_POINT" | "DIRECTION" => {
            parts.push(name);
            if !item.reals.is_empty() {
                let coords = item
                    .reals
                    .iter()
                    .map(|r| format_step_real(*r))
                    .collect::<Vec<_>>()
                    .join(",");
                parts.push(format!("({coords})"));
            } else {
                parts.push("()".into());
            }
        }
        // RWOrientedEdge: name, *, *, edge_element, orientation
        "ORIENTED_EDGE" => {
            parts.push(name);
            parts.push("*".into());
            parts.push("*".into());
            if let Some(&e) = shared.first() {
                parts.push(format!("#{e}"));
            }
            parts.extend(trailing(&item.reals, true));
        }
        // `RWStepShape_RWOrientedClosedShell`: name, *, closed_shell, orientation
        // (`TopoDSToStep_MakeBrepWithVoids.cxx:197-203` voids use `.F.`).
        "ORIENTED_CLOSED_SHELL" => {
            parts.push(name);
            parts.push("*".into());
            if let Some(&e) = shared.first() {
                parts.push(format!("#{e}"));
            } else {
                parts.push("$".into());
            }
            parts.extend(trailing(&item.reals, true));
        }
        // EDGE_CURVE: name, vertex1, vertex2, edge_geometry, same_sense.
        // Degenerate apex edges omit geometry (`TopoDSToStep` null MkCurve) → `$`.
        "EDGE_CURVE" => {
            parts.push(name);
            match shared.len() {
                0 => {
                    parts.push("$".into());
                    parts.push("$".into());
                    parts.push("$".into());
                }
                1 => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push("$".into());
                    parts.push("$".into());
                }
                2 => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push(format!("#{}", shared[1]));
                    parts.push("$".into());
                }
                _ => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push(format!("#{}", shared[1]));
                    parts.push(format!("#{}", shared[2]));
                }
            }
            parts.extend(trailing(&item.reals, true));
        }
        // SURFACE_CURVE / SEAM_CURVE (`RWStepGeom_RWSurfaceCurve`):
        // name, curve_3d, associated_geometry LIST[1:2], master_representation.
        // MakeStepEdge seeds `($,$)`; MakeStepFace fills PCURVE slots later.
        "SURFACE_CURVE" | "SEAM_CURVE" => {
            parts.push(name);
            if let Some(&c) = shared.first() {
                parts.push(format!("#{c}"));
            } else {
                parts.push("$".into());
            }
            if shared.len() > 1 {
                let mut slots: Vec<String> = shared[1..]
                    .iter()
                    .map(|s| format!("#{s}"))
                    .collect();
                while slots.len() < 2 {
                    slots.push("$".into());
                }
                parts.push(format!("({})", slots.join(",")));
            } else {
                parts.push("($,$)".into());
            }
            parts.push(".PCURVE_S1.".into());
        }
        // name + SET/LIST of entities
        "EDGE_LOOP"
        | "POLY_LOOP"
        | "CLOSED_SHELL"
        | "OPEN_SHELL"
        | "SHELL_BASED_SURFACE_MODEL"
        | "GEOMETRIC_CURVE_SET"
        | "GEOMETRIC_SET"
        | "TESSELLATED_GEOMETRIC_SET"
        | "TESSELLATED_SHELL"
        | "TESSELLATED_STRUCTURED_ITEM_LIST" => {
            parts.push(name);
            parts.push(list_refs(shared));
            parts.extend(trailing(&item.reals, false));
        }
        // ADVANCED_FACE / FACE_SURFACE: name, (bounds), face_geometry, same_sense
        "ADVANCED_FACE" | "FACE_SURFACE" => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("()".into());
            } else if shared.len() == 1 {
                parts.push("()".into());
                parts.push(format!("#{}", shared[0]));
            } else {
                let (bounds, surf) = shared.split_at(shared.len() - 1);
                parts.push(list_refs(bounds));
                parts.push(format!("#{}", surf[0]));
            }
            parts.extend(trailing(&item.reals, true));
        }
        // BREP_WITH_VOIDS: name, outer, (voids)
        "BREP_WITH_VOIDS" | "FACETED_BREP_AND_BREP_WITH_VOIDS" => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("$".into());
                parts.push("()".into());
            } else {
                parts.push(format!("#{}", shared[0]));
                parts.push(list_refs(&shared[1..]));
            }
            parts.extend(trailing(&item.reals, false));
        }
        // ShapeRepresentationRelationship: name, description, rep_1, rep_2
        "SHAPE_REPRESENTATION_RELATIONSHIP" => {
            parts.push(name);
            parts.push("''".into());
            for &s in shared {
                parts.push(format!("#{s}"));
            }
        }
        // ShapeRepresentation*: name, (items), context_of_items
        _ if is_shape_representation_type(ty) => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("()".into());
            } else if shared.len() == 1 {
                parts.push("()".into());
                parts.push(format!("#{}", shared[0]));
            } else {
                let (items, ctx) = shared.split_at(shared.len() - 1);
                parts.push(list_refs(items));
                parts.push(format!("#{}", ctx[0]));
            }
            parts.extend(trailing(&item.reals, false));
        }
        _ => {
            parts.push(name);
            for &s in shared {
                parts.push(format!("#{s}"));
            }
            parts.extend(trailing(
                &item.reals,
                trailing_logical_type(ty),
            ));
        }
    }
    format!("#{id}={ty}({});\n", parts.join(","))
}
