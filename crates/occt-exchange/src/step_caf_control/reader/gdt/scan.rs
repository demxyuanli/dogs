//! Lightweight STEP text scan for GDT entity type names
//! (feeds `ReadGDTs` when typed entity tables are absent).

use super::kind::{classify_gdt_type_name, GdtEntKind};

/// One GDT-relevant record located in STEP exchange text.
#[derive(Debug, Clone)]
pub struct ScannedGdtEnt {
    pub id: usize,
    pub type_name: String,
    pub kind: GdtEntKind,
}

/// Scan `#N=TYPE(` records and keep those classified as GDT (`cxx:5328-5351`).
pub fn scan_gdt_entities(content: &str) -> Vec<ScannedGdtEnt> {
    let bytes = content.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] != b'#' {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < bytes.len() && bytes[j].is_ascii_digit() {
            j += 1;
        }
        if j == i + 1 {
            i += 1;
            continue;
        }
        let Ok(id) = content[i + 1..j].parse::<usize>() else {
            i += 1;
            continue;
        };
        let mut k = j;
        while k < bytes.len() && bytes[k].is_ascii_whitespace() {
            k += 1;
        }
        if k >= bytes.len() || bytes[k] != b'=' {
            i += 1;
            continue;
        }
        k += 1;
        while k < bytes.len() && bytes[k].is_ascii_whitespace() {
            k += 1;
        }
        // Complex entity `#N=( A(...) B(...) )` — each member type participates
        // in the CAF GDT scan (OCCT typed complex entities).
        if k < bytes.len() && bytes[k] == b'(' {
            let mut depth = 0i32;
            let mut p = k;
            let mut name_start: Option<usize> = None;
            while p < bytes.len() {
                let c = bytes[p];
                if c == b'(' {
                    if depth == 1 {
                        if let Some(ns) = name_start {
                            let type_name = content[ns..p].trim().to_string();
                            if let Some(kind) = classify_gdt_type_name(&type_name) {
                                out.push(ScannedGdtEnt {
                                    id,
                                    type_name,
                                    kind,
                                });
                            }
                        }
                        name_start = None;
                    }
                    depth += 1;
                    p += 1;
                    continue;
                }
                if c == b')' {
                    depth -= 1;
                    p += 1;
                    if depth <= 0 {
                        break;
                    }
                    continue;
                }
                if depth == 1
                    && name_start.is_none()
                    && (c.is_ascii_alphanumeric() || c == b'_')
                {
                    name_start = Some(p);
                }
                p += 1;
            }
            i = p;
            continue;
        }
        let name_start = k;
        while k < bytes.len()
            && (bytes[k].is_ascii_alphanumeric() || bytes[k] == b'_')
        {
            k += 1;
        }
        if k == name_start {
            i += 1;
            continue;
        }
        let type_name = content[name_start..k].to_string();
        if let Some(kind) = classify_gdt_type_name(&type_name) {
            out.push(ScannedGdtEnt {
                id,
                type_name,
                kind,
            });
        }
        i = k;
    }
    out
}
