use super::*;

/// Remap `#N` placeholders in MakeCurve2d `args` to emitted writer ids.
pub(super) fn remap_args_to_ids(args: &[String], shared: &[usize]) -> String {
    let mut si = 0usize;
    let mut out = Vec::with_capacity(args.len());
    for arg in args {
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
                    if let Some(&n) = shared.get(si) {
                        s.push('#');
                        s.push_str(&n.to_string());
                        si += 1;
                    } else {
                        s.push('#');
                        s.push_str(&arg[start..i]);
                    }
                } else {
                    s.push('#');
                }
            } else {
                // Copy a whole UTF-8 scalar: a STEP string may carry a
                // non-ASCII character verbatim, and pushing `bytes[i] as char`
                // would re-spell each byte as its own Latin-1 character.
                let ch = arg[i..].chars().next().unwrap_or('\u{fffd}');
                s.push(ch);
                i += ch.len_utf8();
            }
        }
        out.push(s);
    }
    out.join(",")
}

/// `MakeStepEdge.cxx:119-146`: seam when the edge occurs ≥2 times on the face.
pub(super) fn edge_is_seam_on_face(edge: &Edge, face: &Face) -> bool {
    let mut count = 0usize;
    for e in explorer_shapes(&face.0, ShapeType::Edge) {
        if is_same(&edge.0, &e) {
            count += 1;
        }
    }
    count >= 2
}
