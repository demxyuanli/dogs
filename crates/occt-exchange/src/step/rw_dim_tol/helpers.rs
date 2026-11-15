//! Shared WriteStep formatting helpers (`StepData_StepWriter::Send` stand-ins).

pub(super) fn esc(s: &str) -> String {
    s.replace('\'', "''")
}

pub(super) fn quoted(s: &str) -> String {
    format!("'{}'", esc(s))
}

pub(super) fn opt_quoted(s: &Option<String>) -> String {
    match s {
        Some(v) => quoted(v),
        None => "$".to_string(),
    }
}

pub(super) fn opt_str_or_dollar(s: &Option<String>) -> String {
    match s {
        Some(v) if !v.is_empty() => v.clone(),
        _ => "$".to_string(),
    }
}

pub(super) fn ref_or_dollar(id: Option<usize>) -> String {
    match id {
        Some(n) => format!("#{n}"),
        None => "$".to_string(),
    }
}

pub(super) fn write_ref_list(ids: &[usize]) -> String {
    let inner = ids
        .iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",");
    format!("({inner})")
}

/// ShapeAspect four-field fragment used by Datum / Zone / System writers.
pub(super) fn write_sa_fields(
    name: &str,
    description: &Option<String>,
    of_shape: Option<usize>,
    product_definitional: &Option<String>,
) -> String {
    format!(
        "{},{},{},{}",
        quoted(name),
        opt_quoted(description),
        ref_or_dollar(of_shape),
        opt_str_or_dollar(product_definitional)
    )
}
