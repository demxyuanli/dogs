//! Shared arg helpers for thin StepDimTol / AP242 / ShapeAspect tables.

use super::super::transfer::{parse_ref, parse_ref_list, parse_str, split_top};

/// Optional string arg (`$` / empty -> None).
pub fn opt_str(arg: Option<&str>) -> Option<String> {
    let s = arg?.trim();
    if s.is_empty() || s == "$" {
        None
    } else {
        Some(parse_str(s))
    }
}

pub fn req_str(arg: Option<&str>) -> String {
    opt_str(arg).unwrap_or_default()
}

pub fn opt_ref(arg: Option<&str>) -> Option<usize> {
    let s = arg?.trim();
    if s.is_empty() || s == "$" {
        None
    } else {
        parse_ref(s)
    }
}

pub fn ref_or_list(arg: Option<&str>) -> Vec<usize> {
    let Some(s) = arg.map(str::trim) else {
        return Vec::new();
    };
    if s.is_empty() || s == "$" {
        return Vec::new();
    }
    if s.starts_with('(') {
        parse_ref_list(s)
    } else if let Some(r) = parse_ref(s) {
        vec![r]
    } else {
        Vec::new()
    }
}

/// Collect every `#N` reference appearing in an argument list (top-level and nested).
pub fn collect_refs_in_args(args: &[String]) -> Vec<usize> {
    let mut out = Vec::new();
    for a in args {
        collect_refs_in_token(a, &mut out);
    }
    out
}

fn collect_refs_in_token(s: &str, out: &mut Vec<usize>) {
    let s = s.trim();
    if s.is_empty() || s == "$" {
        return;
    }
    if let Some(r) = parse_ref(s) {
        out.push(r);
        return;
    }
    if s.starts_with('(') && s.ends_with(')') {
        for part in split_top(&s[1..s.len() - 1]) {
            collect_refs_in_token(&part, out);
        }
    }
}

pub fn type_upper(type_name: &str) -> String {
    type_name.trim().to_ascii_uppercase()
}
