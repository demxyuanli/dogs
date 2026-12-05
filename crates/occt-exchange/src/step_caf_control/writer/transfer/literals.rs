//! STEP literal helpers and the shared `DATA;` insertion point used by every
//! attribute pass of `STEPCAFControl_Writer`.

/// Inserts an already built entity block right before the final `ENDSEC;`.
pub(super) fn insert_step_data(step: &str, data: &str) -> String {
    if data.is_empty() { return step.to_string(); }
    let Some(end) = step.rfind("ENDSEC;") else { return step.to_string() };
    format!("{}{}{}", &step[..end], data, &step[end..])
}

/// STEP real literal with trailing zeros trimmed.
pub(super) fn step_num(value: f64) -> String {
    let s = format!("{value:.15}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

pub(super) fn step_ref(raw: &String) -> Option<usize> {
    raw.trim().strip_prefix('#')?.trim().parse().ok()
}

pub(super) fn step_string(raw: &String) -> String {
    raw.trim()
        .strip_prefix('\'')
        .and_then(|value| value.strip_suffix('\''))
        .unwrap_or_default()
        .replace("''", "'")
}

pub(in crate::step_caf_control::writer) fn step_quote(value: &str) -> String {
    format!("'{}'", value.replace('\'', "''"))
}
