use super::prelude::*;
use super::*;

// ---------------------------------------------------------------------------
// Formatting helpers
// ---------------------------------------------------------------------------

/// Render an f64 the way `StepData_StepWriter` does.
///
/// The writer constructs `Interface_FloatWriter(12)`
/// (`StepData_StepWriter.cxx:72`) and every real parameter goes through
/// `Send(const double)` -> `thefloatw.Write` (`cxx:919-926`): `"%14.12E"`
/// outside `[0.1, 1000)`, `"%14.12f"` inside it, then the zero suppression of
/// `Interface_FloatWriter::Convert`.
pub(crate) fn step_real(x: f64) -> String {
    static WRITER: std::sync::OnceLock<crate::if_select::FloatWriter> =
        std::sync::OnceLock::new();
    // `Sprintf` of a non-finite value yields `inf`/`nan`, which is not a STEP
    // real; no OCCT transfer produces one, and the port keeps the file
    // well-formed by writing the zero both formats zero-suppress to.
    if !x.is_finite() {
        return "0.".into();
    }
    WRITER
        .get_or_init(|| crate::if_select::FloatWriter::with_chars(12))
        .write(x)
}

/// Escape a label for a STEP string literal (single quotes doubled).
pub(super) fn esc_str(s: &str) -> String {
    s.replace('\'', "''")
}

/// `#1,#2,#3` from a slice of ids.
pub(super) fn join_refs(ids: &[usize]) -> String {
    ids.iter().map(|i| format!("#{i}")).collect::<Vec<_>>().join(",")
}

pub(super) fn dir_x() -> GpDir {
    GpDir::new(1.0, 0.0, 0.0).unwrap()
}
pub(super) fn dir_y() -> GpDir {
    GpDir::new(0.0, 1.0, 0.0).unwrap()
}
pub(super) fn dir_z() -> GpDir {
    GpDir::new(0.0, 0.0, 1.0).unwrap()
}

/// 3×3 determinant.
pub(super) fn det3(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Circumcenter of three non-collinear 3D points (perpendicular-bisector
/// system solved by Cramer's rule).
pub(super) fn circle_center3(a: &GpPnt, b: &GpPnt, c: &GpPnt) -> Option<GpPnt> {
    let d1 = GpVec::from_pnts(a, b);
    let d2 = GpVec::from_pnts(a, c);
    let n = d1.xyz().crossed(d2.xyz());
    if n.square_modulus() < 1e-30 {
        return None;
    }
    let n2 = |p: &GpPnt| p.x() * p.x() + p.y() * p.y() + p.z() * p.z();
    let mat = [
        [d1.x(), d1.y(), d1.z()],
        [d2.x(), d2.y(), d2.z()],
        [n.x, n.y, n.z],
    ];
    let rhs = [
        0.5 * (n2(b) - n2(a)),
        0.5 * (n2(c) - n2(a)),
        a.x() * n.x + a.y() * n.y + a.z() * n.z,
    ];
    let d = det3(&mat);
    if d.abs() < 1e-30 {
        return None;
    }
    let mut o = [0.0; 3];
    for k in 0..3 {
        let mut m = mat;
        for i in 0..3 {
            m[i][k] = rhs[i];
        }
        o[k] = det3(&m) / d;
    }
    Some(GpPnt::new(o[0], o[1], o[2]))
}

// ---------------------------------------------------------------------------
// Geometry classification
// ---------------------------------------------------------------------------

/// Analytic surface family. Plane/sphere reuse `brep_surface`'s tested
/// classifiers; cylinder/cone/torus are detected from constant-v rings.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SurfKind {
    Plane,
    Sphere,
    Cylinder,
    Cone,
    Torus,
    Other,
}

pub(super) fn surf_bounds(s: &dyn Surface) -> (f64, f64, f64, f64) {
    let (u0, u1) = s.u_range();
    let (v0, v1) = s.v_range();
    let clamp = |a: f64, b: f64| {
        if a.is_finite() && b.is_finite() && b > a {
            (a, b)
        } else {
            (-1.0, 1.0)
        }
    };
    let (u0, u1) = clamp(u0, u1);
    let (v0, v1) = clamp(v0, v1);
    (u0, u1, v0, v1)
}

/// Center + radius of the ring obtained by sweeping `u` at fixed `v`.
pub(super) fn ring_center_radius(s: &dyn Surface, u0: f64, u1: f64, v: f64) -> Option<(GpPnt, f64)> {
    let span = u1 - u0;
    let p0 = s.d0(u0, v);
    let p1 = s.d0(u0 + 0.25 * span, v);
    let p2 = s.d0(u0 + 0.5 * span, v);
    let c = circle_center3(&p0, &p1, &p2)?;
    Some((c, c.distance(&p0)))
}

/// Axis direction of a ruled-of-revolution surface from a constant-v ring's
/// plane normal.
pub(super) fn ring_axis(s: &dyn Surface, u0: f64, u1: f64, v: f64) -> Option<GpDir> {
    let span = u1 - u0;
    let p0 = s.d0(u0, v);
    let p1 = s.d0(u0 + 0.25 * span, v);
    let p2 = s.d0(u0 + 0.5 * span, v);
    let n = GpVec::from_pnts(&p0, &p1)
        .xyz()
        .crossed(GpVec::from_pnts(&p0, &p2).xyz());
    GpDir::from_vec(&GpVec::from_xyz(&n)).ok()
}

/// Whether the v-lines (constant u) are straight — cone generators are,
/// torus minor circles are not.
pub(super) fn v_line_straight(s: &dyn Surface, u: f64, v0: f64, v1: f64) -> bool {
    let span = v1 - v0;
    let p0 = s.d0(u, v0);
    let p1 = s.d0(u, v0 + 0.25 * span);
    let p2 = s.d0(u, v0 + 0.5 * span);
    let a = GpVec::from_pnts(&p0, &p1);
    let b = GpVec::from_pnts(&p0, &p2);
    let cross = a.xyz().crossed(b.xyz()).modulus();
    cross < 1e-6 * (a.magnitude() * b.magnitude()).max(1e-12)
}

pub(super) fn surface_kind(s: &dyn Surface) -> SurfKind {
    match classify_surface(s) {
        SurfaceKind::Plane => return SurfKind::Plane,
        SurfaceKind::Sphere => return SurfKind::Sphere,
        _ => {}
    }
    let (u0, u1, v0, v1) = surf_bounds(s);
    let vm = 0.5 * (v0 + v1);
    let v2 = vm + 0.25 * (v1 - v0);
    if let (Some((c0, r0)), Some((c1, r1))) = (
        ring_center_radius(s, u0, u1, vm),
        ring_center_radius(s, u0, u1, v2),
    ) {
        if (r1 - r0).abs() <= 1e-6 * r0.abs().max(1.0) && c0.distance(&c1) > 1e-9 {
            return SurfKind::Cylinder;
        }
        if v_line_straight(s, u0, v0, v1) {
            return SurfKind::Cone;
        }
        return SurfKind::Torus;
    }
    SurfKind::Other
}

// ---------------------------------------------------------------------------
// Writer
// ---------------------------------------------------------------------------

/// STEP physical-file header fields (`FILE_DESCRIPTION` / `FILE_NAME` /
/// `FILE_SCHEMA`), used by [`StepWriter::set_header`].
#[derive(Debug, Clone)]
pub struct StepHeader {
    pub description: String,
    pub name: String,
    pub timestamp: String,
    pub author: String,
    pub organization: String,
    pub preprocessor: String,
    pub originator: String,
    pub schema: String,
}

impl Default for StepHeader {
    fn default() -> Self {
        Self {
            description: "BRep".into(),
            name: "model.step".into(),
            timestamp: "2026-07-31T00:00:00".into(),
            author: String::new(),
            organization: String::new(),
            preprocessor: "rust".into(),
            originator: String::new(),
            schema: "AUTOMOTIVE_DESIGN".into(),
        }
    }
}

/// `StepLong` (`StepData_StepWriter.hxx`): max characters per physical line.
pub(super) const STEP_LONG: usize = 72;

/// Largest prefix of `bytes[start..start+max]` that ends on a STEP-safe break
/// (after `,` / `(` / `)` / ASCII space). Returns 0 when no separator exists in
/// the window — the caller then flushes or force-cuts.
fn step_break_at(bytes: &[u8], start: usize, max: usize) -> usize {
    if max == 0 {
        return 0;
    }
    let slice = &bytes[start..start + max];
    // Track quote parity so we do not break inside a string on a comma that is
    // part of the literal (rare) — still allow break after a space inside a
    // long string, which Part 21 permits via ignorable LF.
    let mut in_str = false;
    let mut last_break = 0usize;
    for (i, &b) in slice.iter().enumerate() {
        if b == b'\'' {
            in_str = !in_str;
            last_break = i + 1;
            continue;
        }
        if in_str {
            if b == b' ' {
                last_break = i + 1;
            }
            continue;
        }
        if matches!(b, b',' | b'(' | b')' | b' ') {
            last_break = i + 1;
        }
    }
    last_break
}

/// Incremental STEP writer — emits `#N=...;` records with an internal counter.
pub struct StepWriter {
    pub(super) next_id: usize,
    pub(super) lines: Vec<String>,
    /// Entity id -> `lines` index for single-line records, so [`Self::rewrite`]
    /// is O(1). `MakeStepFace` rewrites every `SURFACE_CURVE` after its edges
    /// are emitted (`cxx:329-460`), and a scan per rewrite is quadratic in the
    /// physical file (a 39k-face STEP is 1.4M lines / ~95k rewrites).
    pub(super) line_index: HashMap<usize, usize>,
    pub(super) header: StepHeader,
    /// `thecurr` / `thelevel` / `theindent` / `theindval` for `AddString`.
    pub(super) curr: String,
    pub(super) level: usize,
    pub(super) indent: bool,
    pub(super) indval: usize,
}

impl StepWriter {
    pub fn new() -> Self {
        Self {
            next_id: 1,
            lines: Vec::new(),
            line_index: HashMap::new(),
            header: StepHeader::default(),
            curr: String::new(),
            level: 0,
            indent: true,
            indval: 0,
        }
    }

    /// `StepData_StepWriter::AddString` (`StepData_StepWriter.cxx:1229-1285`,
    /// OCCT 8.0.1 #1318): chunk an oversized string across physical lines.
    ///
    /// Part 21 treats LF as ignorable, so a mid-token wrap is formally legal —
    /// but many CAD viewers treat newlines as whitespace separators and reject
    /// splits inside keywords (`GLOBAL_UNIT_ASSIGNED_CONTE`/`XT`) or reals
    /// (`1.000000000`/`000069`). Prefer breaking after `,` / `(` / `)` / space;
    /// only force a mid-token cut when a single token exceeds [`STEP_LONG`].
    pub(super) fn add_string(&mut self, astr: &str, more: usize) {
        let lnstr = astr.len();
        let flush_line = |this: &mut Self, the_required: usize| {
            this.lines.push(std::mem::take(&mut this.curr));
            let mut indst = this.level * 2;
            if this.indent {
                indst += this.indval;
            }
            let initial = if indst < STEP_LONG && indst + the_required <= STEP_LONG {
                indst
            } else {
                0
            };
            this.curr = " ".repeat(initial);
        };

        if lnstr + more <= STEP_LONG {
            while self.curr.len() + lnstr + more > STEP_LONG {
                flush_line(self, lnstr + more);
            }
            self.curr.push_str(astr);
            return;
        }

        let bytes = astr.as_bytes();
        let mut a_start = 0usize;
        let mut a_rest = lnstr;
        while a_rest > 0 {
            if self.curr.len() + a_rest + more <= STEP_LONG {
                self.curr
                    .push_str(std::str::from_utf8(&bytes[a_start..a_start + a_rest]).unwrap_or(""));
                return;
            }
            let a_room = STEP_LONG.saturating_sub(self.curr.len());
            if a_room == 0 || (a_rest + more <= STEP_LONG && a_room < a_rest + more) {
                flush_line(self, if a_rest + more <= STEP_LONG { a_rest + more } else { 0 });
                continue;
            }
            let max = a_rest.min(a_room);
            let a_chunk = step_break_at(bytes, a_start, max);
            if a_chunk == 0 {
                // No separator in the window: flush and retry on a fresh line.
                // If the next token itself is longer than STEP_LONG, force a cut.
                if self.curr.chars().any(|c| !c.is_whitespace()) {
                    flush_line(self, if a_rest + more <= STEP_LONG { a_rest + more } else { 0 });
                    continue;
                }
                let forced = a_rest.min(a_room).max(1).min(a_rest);
                self.curr.push_str(
                    std::str::from_utf8(&bytes[a_start..a_start + forced]).unwrap_or(""),
                );
                a_start += forced;
                a_rest -= forced;
            } else {
                self.curr.push_str(
                    std::str::from_utf8(&bytes[a_start..a_start + a_chunk]).unwrap_or(""),
                );
                a_start += a_chunk;
                a_rest -= a_chunk;
            }
            if a_rest > 0 {
                flush_line(self, if a_rest + more <= STEP_LONG { a_rest + more } else { 0 });
            }
        }
    }

    /// Replace the physical-file header (FILE_DESCRIPTION / FILE_NAME /
    /// FILE_SCHEMA). By default a minimal header is emitted.
    pub fn set_header(&mut self, header: &StepHeader) {
        self.header = header.clone();
    }

    /// Append a STEP comment (`/* ... */`) to the DATA section. Comments are
    /// ignored by parsers but are useful for provenance and debugging.
    pub fn comment(&mut self, text: &str) {
        let clean = text.replace("*/", "* /");
        self.lines.push(format!("/* {clean} */"));
    }

    /// Emit one entity body (`TYPE(a,b,...)`) and return its record id.
    /// Oversized bodies are chunked via [`Self::add_string`] (OCCT 8.0.1 #1318).
    pub fn emit(&mut self, entity: String) -> usize {
        let id = self.next_id;
        self.next_id += 1;
        let record = format!("#{id}={entity};");
        if record.len() <= STEP_LONG {
            self.line_index.insert(id, self.lines.len());
            self.lines.push(record);
        } else {
            // Flush any pending current line, then chunk the record.
            if !self.curr.is_empty() {
                self.lines.push(std::mem::take(&mut self.curr));
            }
            self.add_string(&record, 0);
            if !self.curr.is_empty() {
                self.lines.push(std::mem::take(&mut self.curr));
            }
        }
        id
    }

    /// Replace an already-emitted entity body (`MakeStepFace` mutates
    /// `SURFACE_CURVE` associated_geometry after edges are written).
    /// Only single-line records produced by [`Self::emit`] are rewritten.
    pub fn rewrite(&mut self, id: usize, entity: String) {
        let prefix = format!("#{id}=");
        let record = format!("#{id}={entity};");
        if let Some(&idx) = self.line_index.get(&id) {
            if let Some(line) = self.lines.get_mut(idx) {
                if line.starts_with(&prefix) && !line.starts_with("/*") {
                    *line = record;
                    return;
                }
            }
        }
        // Records that `add_string` chunks across physical lines are not in the
        // index; keep the scan so their first line still resolves as before.
        if let Some(line) = self
            .lines
            .iter_mut()
            .find(|l| l.starts_with(&prefix) && !l.starts_with("/*"))
        {
            *line = record;
        }
    }

    pub fn add_cartesian_point(&mut self, p: &GpPnt) -> usize {
        self.emit(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            step_real(p.x()),
            step_real(p.y()),
            step_real(p.z())
        ))
    }

    pub fn add_direction(&mut self, d: &GpDir) -> usize {
        self.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(d.x()),
            step_real(d.y()),
            step_real(d.z())
        ))
    }

    /// VECTOR(name, direction, magnitude).
    pub fn add_vector(&mut self, d: &GpDir, magnitude: f64) -> usize {
        let did = self.add_direction(d);
        self.emit(format!("VECTOR('',#{did},{})", step_real(magnitude)))
    }

    /// AXIS2_PLACEMENT_3D(name, location, axis, ref_direction).
    pub fn add_axis2_placement_3d(&mut self, loc: &GpPnt, axis: &GpDir, ref_dir: &GpDir) -> usize {
        let lid = self.add_cartesian_point(loc);
        let aid = self.add_direction(axis);
        let rid = self.add_direction(ref_dir);
        self.emit(format!("AXIS2_PLACEMENT_3D('',#{lid},#{aid},#{rid})"))
    }

    /// Assemble the complete physical file.
    pub fn finish(self) -> String {
        let h = self.header;
        let desc = esc_str(&h.description);
        let name = esc_str(&h.name);
        let ts = esc_str(&h.timestamp);
        let author = esc_str(&h.author);
        let org = esc_str(&h.organization);
        let pre = esc_str(&h.preprocessor);
        let orig = esc_str(&h.originator);
        let schema = esc_str(&h.schema);
        let mut out = String::new();
        out.push_str("ISO-10303-21;\n");
        out.push_str("HEADER;\n");
        out.push_str(&format!("FILE_DESCRIPTION(('{desc}'),'2;1');\n"));
        out.push_str(&format!(
            "FILE_NAME('{name}','{ts}',('{author}'),('{org}'),'{pre}','{orig}','');\n"
        ));
        out.push_str(&format!("FILE_SCHEMA(('{schema}'));\n"));
        out.push_str("ENDSEC;\n");
        out.push_str("DATA;\n");
        for l in &self.lines {
            out.push_str(l);
            out.push('\n');
        }
        out.push_str("ENDSEC;\n");
        out.push_str("END-ISO-10303-21;\n");
        out
    }
}

/// Serialize a single shape with a custom physical-file header.
///
/// The shape representation and product scaffolding are written as in
/// [`write_step_with_name`], but the `HEADER` section (`FILE_DESCRIPTION`,
/// `FILE_NAME`, `FILE_SCHEMA`) comes from `header` instead of the defaults.
pub fn write_step_with_header(shape: &TopoShape, name: &str, header: &StepHeader) -> Result<String, String> {
    let mut ctx = WriteCtx::new();
    ctx.write_shape_named(name, shape)
        .ok_or_else(|| "write_step_with_header: nothing to write".to_string())?;
    ctx.w.set_header(header);
    Ok(ctx.finish())
}

// ---------------------------------------------------------------------------
// B-spline knot helpers
// ---------------------------------------------------------------------------

/// Split an expanded knot vector into its distinct values, in order.
///
/// STEP's `b_spline_curve_with_knots` / `b_spline_surface_with_knots` store
/// knots as a list of distinct values plus a parallel list of multiplicities;
/// this recovers the values half of that pair from the internal expanded form.
pub(super) fn unique_knots(knots: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::new();
    for &k in knots {
        if out.last() != Some(&k) {
            out.push(k);
        }
    }
    out
}

/// The multiplicity of each distinct knot in an expanded knot vector.
pub(super) fn knot_multiplicities(knots: &[f64]) -> Vec<usize> {
    let mut mults: Vec<usize> = Vec::new();
    let mut i = 0;
    while i < knots.len() {
        let mut j = i + 1;
        while j < knots.len() && knots[j] == knots[i] {
            j += 1;
        }
        mults.push(j - i);
        i = j;
    }
    mults
}

/// Reconstruct an expanded knot vector from STEP's mult/knot lists.
pub(super) fn expand_knots(mults: &[usize], knots: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    for (i, &m) in mults.iter().enumerate() {
        let k = knots.get(i).copied().unwrap_or(0.0);
        for _ in 0..m {
            out.push(k);
        }
    }
    out
}

/// Split a STEP trimming-select list into its `PARAMETER_VALUE` numbers and its
/// `CARTESIAN_POINT` references (`StepGeom_TrimmingSelect` is a select of
/// `parameter_value` / `cartesian_point`; consumed by
/// `StepToGeom::ExtractParameter`, `StepToGeom.cxx:2221-2317`).
pub(in crate::step) fn parse_trimming_select(s: &str) -> (Vec<f64>, Vec<usize>) {
    let mut params = Vec::new();
    let mut rest = s;
    while let Some(i) = rest.find("PARAMETER_VALUE") {
        rest = &rest[i + "PARAMETER_VALUE".len()..];
        let Some(open) = rest.find('(') else { break };
        let Some(close) = rest[open..].find(')') else { break };
        if let Ok(v) = rest[open + 1..open + close].trim().parse::<f64>() {
            params.push(v);
        }
        rest = &rest[open + close..];
    }
    (params, parse_ref_list(s))
}

/// A clamped uniform knot vector for `n` poles of `degree`. Both remaining
/// callers are the `POLYLINE` arms (`step_to_geom_curve.rs`, degree 1), which
/// `MakePolyline` / `MakePolyline2d` turn into the same interpolating B-spline
/// (`StepToGeom.cxx:1740-1830`); OCCT gives a knotless `b_spline_curve` /
/// `b_spline_surface` no constructed curve or surface at all, so no other reader
/// arm may use this helper.
pub(super) fn uniform_knots_for(n: usize, degree: usize) -> Vec<f64> {
    let len = n + degree + 1;
    let interior = if n >= degree + 1 { n - degree - 1 } else { 0 };
    let mut k = Vec::with_capacity(len);
    for _ in 0..=degree {
        k.push(0.0);
    }
    for i in 1..=interior {
        k.push(i as f64 / (interior + 1) as f64);
    }
    while k.len() < len {
        k.push(1.0);
    }
    k
}

/// `StepToGeom::MakeBSplineCurve`/`MakeBSplineSurface`, `BEZIER_CURVE` /
/// `BEZIER_SURFACE` arms (`StepToGeom.cxx:310-317`, `:537-548`): the STEP
/// Bezier entity is converted to a B-spline whose knots are `{0, 1}` with both
/// multiplicities `degree + 1`.
pub(super) fn bezier_knots(degree: usize) -> Vec<f64> {
    let mut k = vec![0.0; degree + 1];
    k.extend(std::iter::repeat(1.0).take(degree + 1));
    k
}

/// `UNIFORM_CURVE` / `UNIFORM_SURFACE` arms (`StepToGeom.cxx:338-347`,
/// `:570-593`): `n_poles + degree + 1` knots `i-1` (i = 1..), every multiplicity
/// `1` — OCCT does **not** clamp this vector.
pub(super) fn uniform_open_knots(n_poles: usize, degree: usize) -> Vec<f64> {
    (0..(n_poles + degree + 1)).map(|i| i as f64).collect()
}

/// `QUASI_UNIFORM_CURVE` / `QUASI_UNIFORM_SURFACE` arms
/// (`StepToGeom.cxx:362-384`, `:612-638`): `n_poles - degree + 1` knots `i-1`
/// with every multiplicity `1` except the first and last, which are
/// `degree + 1`.
pub(super) fn quasi_uniform_knots(n_poles: usize, degree: usize) -> Vec<f64> {
    let nb = n_poles.saturating_sub(degree) + 1;
    let mut k = vec![0.0; degree + 1];
    for i in 1..nb.saturating_sub(1) {
        k.push(i as f64);
    }
    k.extend(std::iter::repeat((nb.saturating_sub(1)) as f64).take(degree + 1));
    k
}


// ---------------------------------------------------------------------------
// B-spline entity writers
// ---------------------------------------------------------------------------

/// Emit a `B_SPLINE_CURVE_WITH_KNOTS` entity and return its record id.
///
/// Attribute order and values from
/// `GeomToStep_MakeBSplineCurveWithKnots_gen.pxx:29-93`: degree, control points,
/// `curve_form` (`bscfUnspecified`, `cxx:40`), `closed` = `BS->IsClosed()`
/// (`cxx:42-50`), `self_intersect` = `LFalse` (`cxx:52`), multiplicities, knots,
/// and `knot_spec` from `BS->KnotDistribution()` (`cxx:71-87`: `NonUniform` ->
/// `UNSPECIFIED`, `Uniform` -> `UNIFORM_KNOTS`, `QuasiUniform` ->
/// `QUASI_UNIFORM_KNOTS`, `PiecewiseBezier` -> `PIECEWISE_BEZIER_KNOTS`).
/// OCCT writes the same records, e.g. `data/occ/ATU01038.step` (245
/// `PIECEWISE_BEZIER_KNOTS` / 106 `QUASI_UNIFORM_KNOTS`).
pub fn write_bspline_curve(step: &mut StepWriter, curve: &GeomBSplineCurve) -> Result<usize, String> {
    let pole_refs: Vec<usize> = curve
        .poles
        .iter()
        .map(|p| step.add_cartesian_point(p))
        .collect();
    let mults = knot_multiplicities(&curve.knots);
    let knots = unique_knots(&curve.knots);
    let closed = if curve.is_closed() { ".T." } else { ".F." };
    let poles = join_refs(&pole_refs);
    let mults_s = mults
        .iter()
        .map(|m| m.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let knots_s = knots
        .iter()
        .map(|k| step_real(*k))
        .collect::<Vec<_>>()
        .join(",");
    let knot_spec = knot_spec_token(curve.knot_distribution());
    // ISO 10303-42 / OCCT (`data/Shape-2.step:204`):
    // name, degree, poles, curve_form, closed, self_intersect, mults, knots, knot_spec.
    // No `SELF` weights slot — rational curves use a complex instance.
    match &curve.weights {
        None => Ok(step.emit(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{},({}),.UNSPECIFIED.,{},.F.,({mults_s}),({knots_s}),{knot_spec})",
            curve.degree, poles, closed,
        ))),
        Some(w) => {
            let weights = w
                .iter()
                .map(|wi| step_real(*wi))
                .collect::<Vec<_>>()
                .join(",");
            Ok(step.emit(format!(
                "(BOUNDED_CURVE() B_SPLINE_CURVE({},({poles}),.UNSPECIFIED.,{closed},.F.) \
                 B_SPLINE_CURVE_WITH_KNOTS(({mults_s}),({knots_s}),{knot_spec}) \
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weights})) \
                 REPRESENTATION_ITEM('') CURVE())",
                curve.degree,
            )))
        }
    }
}

/// The STEP `knot_spec` token for a `GeomAbs_BSplKnotDistribution`
/// (`GeomToStep_MakeBSplineCurveWithKnots_gen.pxx:71-87`; surfaces use the same
/// mapping at `GeomToStep_MakeBSplineSurfaceWithKnots.cxx:127-150`).
fn knot_spec_token(d: occt_core::kernel::geomabs::BSplKnotDistribution) -> &'static str {
    use occt_core::kernel::geomabs::BSplKnotDistribution as D;
    match d {
        D::NonUniform => ".UNSPECIFIED.",
        D::Uniform => ".UNIFORM_KNOTS.",
        D::QuasiUniform => ".QUASI_UNIFORM_KNOTS.",
        D::PiecewiseBezier => ".PIECEWISE_BEZIER_KNOTS.",
    }
}

/// Emit a `B_SPLINE_SURFACE_WITH_KNOTS` entity and return its record id.
///
/// The attribute order is `GeomToStep_MakeBSplineSurfaceWithKnots.cxx:150-163`:
/// name, U/V degree, control points grid, surface form, U/V closed,
/// self-intersect, U/V multiplicities, U/V knots, knot spec — the same record
/// OCCT writes, e.g. `data/occ/T0M.stp:901`. The pole grid and the multiplicity
/// / knot lists are the surface's own data (no resampling), the closed flags
/// come from `IsUClosed` / `IsVClosed` (`cxx:76-93`), and the surface form /
/// self-intersect flags are OCCT's fixed `bssfUnspecified` / `LFalse` values
/// (`cxx:72`, `:92`).
///
/// A rational surface becomes the merged
/// `B_SPLINE_SURFACE_WITH_KNOTS_AND_RATIONAL_B_SPLINE_SURFACE`
/// (`GeomToStep_MakeBSplineSurfaceWithKnotsAndRationalBSplineSurface.cxx:170-176`),
/// which a STEP file carries as a complex instance: every member lists only the
/// attributes it introduces (the name comes from the final
/// `REPRESENTATION_ITEM`) and the weight grid closes the list — the layout of
/// `data/occ/ATU01038.step:22278`.
///
/// `UKnotDistribution` / `VKnotDistribution`) comes from
/// `MakeBSplineSurfaceWithKnots.cxx:127-150`: only a pair that agrees
/// (`NonUniform`/`NonUniform`, `Uniform`/`Uniform`, `QuasiUniform`/
/// `QuasiUniform`, `PiecewiseBezier`/`PiecewiseBezier`) names that spec, any
/// mixed pair is `.UNSPECIFIED.`.
pub fn write_bspline_surface(step: &mut StepWriter, s: &GeomBSplineSurface) -> Result<usize, String> {
    let mut rows = Vec::with_capacity(s.poles.len());
    for row in &s.poles {
        let refs: Vec<usize> = row.iter().map(|p| step.add_cartesian_point(p)).collect();
        rows.push(format!("({})", join_refs(&refs)));
    }
    let poles_grid = format!("({})", rows.join(","));
    // `Geom_BSplineSurface::UKnots()` / `UMultiplicities()`: the distinct knots
    // with their multiplicities, restricted to the surface's parameter window.
    let (u_knots, u_mult) = s.distinct_knots_and_mults_u();
    let (v_knots, v_mult) = s.distinct_knots_and_mults_v();
    let real_list = |v: &[f64]| v.iter().map(|k| step_real(*k)).collect::<Vec<_>>().join(",");
    let int_list = |v: &[i32]| v.iter().map(|m| m.to_string()).collect::<Vec<_>>().join(",");
    let flag = |on: bool| if on { ".T." } else { ".F." };
    let (closed_u, closed_v) = (flag(s.is_u_closed()), flag(s.is_v_closed()));
    let u_mults = format!("({})", int_list(&u_mult));
    let v_mults = format!("({})", int_list(&v_mult));
    let u_knots = format!("({})", real_list(&u_knots));
    let v_knots = format!("({})", real_list(&v_knots));
    // `cxx:127-150`: `NonUniform`/`NonUniform` -> `UNSPECIFIED`, and the three
    // other pairs only name the spec when the two directions agree; every mixed
    // pair falls into the final `else` and is `UNSPECIFIED` as well.
    let knot_spec = {
        let (du, dv) = (s.u_knot_distribution(), s.v_knot_distribution());
        if du == dv {
            knot_spec_token(du)
        } else {
            ".UNSPECIFIED."
        }
    };
    let body = match &s.weights {
        None => format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{},{},{},.UNSPECIFIED.,{closed_u},{closed_v},.F.,{u_mults},{v_mults},{u_knots},{v_knots},{knot_spec})",
            s.deg_u(), s.deg_v(), poles_grid
        ),
        Some(w) => {
            let weights = format!(
                "({})",
                w.iter()
                    .map(|row| format!(
                        "({})",
                        row.iter().map(|wi| step_real(*wi)).collect::<Vec<_>>().join(",")
                    ))
                    .collect::<Vec<_>>()
                    .join(",")
            );
            format!(
                "(BOUNDED_SURFACE() \
                 B_SPLINE_SURFACE({},{},{},.UNSPECIFIED.,{closed_u},{closed_v},.F.) \
                 B_SPLINE_SURFACE_WITH_KNOTS({u_mults},{v_mults},{u_knots},{v_knots},{knot_spec}) \
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({weights}) \
                 REPRESENTATION_ITEM('') SURFACE())",
                s.deg_u(), s.deg_v(), poles_grid
            )
        }
    };
    Ok(step.emit(body))
}

/// Emit a `TRIMMED_CURVE` entity restricting a basis curve to `[a, b]`.
///
/// `master_representation` is `PARAMETER`, so the trim bounds are parameter
/// values of the basis curve (rather than points lying on it). The two bounds
/// are normalised to ascending order.
pub fn write_trimmed_curve(step: &mut StepWriter, curve_ref: usize, a: f64, b: f64) -> Result<usize, String> {
    let (a, b) = (a.min(b), a.max(b));
    Ok(step.emit(format!(
        "TRIMMED_CURVE('',#{curve_ref},1,{},{},PARAMETER)",
        step_real(a),
        step_real(b)
    )))
}

/// Emit an `OFFSET_CURVE_3D` entity: `curve_ref` shifted by `offset` along the
/// constant direction `dir_ref`.
///
/// `self_intersect` and `curve_form` are left `.UNSPECIFIED.` (a caller that
/// knows the basis's analytic form may override them).
pub fn write_offset_curve(
    step: &mut StepWriter,
    curve_ref: usize,
    offset: f64,
    dir_ref: usize,
) -> Result<usize, String> {
    Ok(step.emit(format!(
        "OFFSET_CURVE_3D('',#{curve_ref},#{dir_ref},{},.UNSPECIFIED.,.UNSPECIFIED.)",
        step_real(offset)
    )))
}

/// Emit a `POLYLINE` entity through `points` and return its record id.
///
/// A STEP `POLYLINE` is a connected sequence of `CARTESIAN_POINT`s; the reader
/// reconstructs it as a degree-1 B-spline curve, so an edge built from a
/// polyline round-trips as a piecewise-linear curve.
pub fn write_polyline(step: &mut StepWriter, points: &[GpPnt]) -> Result<usize, String> {
    if points.len() < 2 {
        return Err("write_polyline: need at least 2 points".into());
    }
    let refs: Vec<usize> = points
        .iter()
        .map(|p| step.add_cartesian_point(p))
        .collect();
    Ok(step.emit(format!("POLYLINE('',({}))", join_refs(&refs))))
}

// ---------------------------------------------------------------------------
// Conic entity writers (exact `GeomToStep_Make*` transcriptions)
// ---------------------------------------------------------------------------

/// `GeomToStep_MakeCircle` (`GeomToStep_MakeCircle.cxx`): the
/// `AXIS2_PLACEMENT_3D` comes from `C.Position()` (Location / Direction /
/// XDirection) and the radius from `C.Radius()`. No sampling: the previous body
/// recovered the center from three curve samples and the radius from their
/// distance.
pub(super) fn emit_circle_entity(step: &mut StepWriter, c: &GpCirc) -> usize {
    let pos = c.position();
    let ax = step.add_axis2_placement_3d(&pos.location(), &pos.direction(), &pos.x_direction());
    step.emit(format!("CIRCLE('',#{ax},{})", step_real(c.radius())))
}

/// `GeomToStep_MakeEllipse`: placement from `E.Position()`, semi-axes from
/// `E.MajorRadius()` / `E.MinorRadius()`.
pub(super) fn emit_ellipse_entity(step: &mut StepWriter, e: &GpElips) -> usize {
    let pos = e.pos;
    let ax = step.add_axis2_placement_3d(&pos.location(), &pos.direction(), &pos.x_direction());
    step.emit(format!(
        "ELLIPSE('',#{ax},{},{})",
        step_real(e.major_radius),
        step_real(e.minor_radius)
    ))
}

/// `GeomToStep_MakeParabola`: placement from `P.Position()`, focal length from
/// `P.Focal()`.
pub(super) fn emit_parabola_entity(step: &mut StepWriter, p: &GpParab) -> usize {
    let pos = p.pos;
    let ax = step.add_axis2_placement_3d(&pos.location(), &pos.direction(), &pos.x_direction());
    step.emit(format!("PARABOLA('',#{ax},{})", step_real(p.focal)))
}

/// `GeomToStep_MakeHyperbola`: placement from `H.Position()`, semi-axes from
/// `H.MajorRadius()` / `H.MinorRadius()`.
pub(super) fn emit_hyperbola_entity(step: &mut StepWriter, h: &GpHypr) -> usize {
    let pos = h.pos;
    let ax = step.add_axis2_placement_3d(&pos.location(), &pos.direction(), &pos.x_direction());
    step.emit(format!(
        "HYPERBOLA('',#{ax},{},{})",
        step_real(h.major_radius),
        step_real(h.minor_radius)
    ))
}

/// Write the full analytic (conic) parameterisation of `curve` if it is a
/// circle, ellipse, hyperbola or parabola. Returns `Ok(None)` for non-conic
/// curves (lines, B-splines, generic trimmed/offset geometry).
///
/// Type dispatch follows `GeomToStep_MakeCurve.cxx:60-65` (`Geom_Conic` →
/// `GeomToStep_MakeConic`) and `GeomToStep_MakeConic.cxx`: `IsKind` order
/// Circle → Ellipse → Hyperbola → Parabola. `Geom_Line` and the bounded curves
/// are handled by the caller (`GeomToStep_MakeLine` / `MakeBoundedCurve`,
/// `MakeCurve.cxx:54-59` and `:94-99`), which is why a line yields `None` here.
pub fn write_conic_params(step: &mut StepWriter, curve: &dyn Curve) -> Result<Option<usize>, String> {
    Ok(if let Some(c) = curve.gp_circ() {
        Some(emit_circle_entity(step, &c))
    } else if let Some(e) = curve.gp_ellipse() {
        Some(emit_ellipse_entity(step, &e))
    } else if let Some(h) = curve.gp_hyperbola() {
        Some(emit_hyperbola_entity(step, &h))
    } else if let Some(p) = curve.gp_parabola() {
        Some(emit_parabola_entity(step, &p))
    } else {
        None
    })
}
