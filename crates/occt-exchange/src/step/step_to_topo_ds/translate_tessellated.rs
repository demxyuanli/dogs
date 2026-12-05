//! Tessellated Solid/Shell/Face/SurfaceSet translation
//! (`StepToTopoDS_TranslateSolid/Shell/Face.cxx`,
//! `StepToTopoDS_Builder.cxx:905-1054`, `CreatePolyTriangulation`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::poly::triangulation::Triangle;
use occt_core::poly::Triangulation;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Face, Shell, Solid, TopoShape};

use crate::step::control::write_params::StepDataFactors;
use crate::step::transfer::{parse_f64, parse_ref, parse_ref_list, Record};
use crate::step::{parse_nested_lists, parse_usize_list};

/// Decoded COORDINATES_LIST points (1-based STEP indices map to vec[i-1]).
#[derive(Debug, Clone, Default)]
pub struct CoordinatesList {
    pub points: Vec<GpPnt>,
}

impl CoordinatesList {
    pub fn from_record(rec: &Record) -> Option<Self> {
        if !rec.type_name.to_ascii_uppercase().contains("COORDINATES_LIST") {
            return None;
        }
        // COORDINATES_LIST(name, npoints, ((x,y,z),...))
        let items = parse_nested_lists(rec.args.get(2).map(|s| s.as_str()).unwrap_or("()"));
        let mut points = Vec::with_capacity(items.len());
        for row in items {
            let x = row.first().and_then(|s| parse_f64(s).ok()).unwrap_or(0.0);
            let y = row.get(1).and_then(|s| parse_f64(s).ok()).unwrap_or(0.0);
            let z = row.get(2).and_then(|s| parse_f64(s).ok()).unwrap_or(0.0);
            points.push(GpPnt::new(x, y, z));
        }
        if points.is_empty() {
            return None;
        }
        Some(Self { points })
    }
}

/// Triangulated / complex-triangulated face or surface-set mesh fields.
///
/// Simple entities fill [`Self::triangles`]; complex entities fill
/// [`Self::triangle_strips`] / [`Self::triangle_fans`]
/// (`StepToTopoDS_TranslateFace.cxx` `GetSimpleFaceElements` /
/// `GetComplexFaceElements`).
#[derive(Debug, Clone)]
pub struct TriangulatedMesh {
    pub coordinates: CoordinatesList,
    pub normals: Vec<[f64; 3]>,
    pub pnindex: Vec<usize>,
    pub triangles: Vec<[usize; 3]>,
    pub triangle_strips: Vec<Vec<usize>>,
    pub triangle_fans: Vec<Vec<usize>>,
    pub geometric_link: Option<usize>,
}

impl TriangulatedMesh {
    /// TRIANGULATED_FACE / TRIANGULATED_SURFACE_SET layout
    /// (name, coords, pnmax, normals, geometric_link|$, pnindex, triangles).
    pub fn from_record(
        rec: &Record,
        records: &HashMap<usize, Record>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if ty.contains("COMPLEX_TRIANGULATED_FACE") {
            return Self::from_complex_face_record(rec, records);
        }
        if ty.contains("COMPLEX_TRIANGULATED_SURFACE_SET") {
            return Self::from_complex_surface_set_record(rec, records);
        }
        if !ty.contains("TRIANGULATED_FACE") && !ty.contains("TRIANGULATED_SURFACE_SET") {
            return None;
        }
        if ty.contains("COMPLEX") {
            return None;
        }
        let coords_ref = parse_ref(rec.args.get(1)?)?;
        let coordinates = CoordinatesList::from_record(records.get(&coords_ref)?)?;
        let normals = parse_normal_rows(rec.args.get(3).map(|s| s.as_str()).unwrap_or("()"));
        let geometric_link = rec
            .args
            .get(4)
            .and_then(|s| {
                let t = s.trim();
                if t == "$" || t.is_empty() {
                    None
                } else {
                    parse_ref(t)
                }
            });
        let pnindex = parse_usize_list(rec.args.get(5).map(|s| s.as_str()).unwrap_or("()"));
        let tri_rows = parse_nested_lists(rec.args.get(6).map(|s| s.as_str()).unwrap_or("()"));
        let mut triangles = Vec::new();
        for row in tri_rows {
            if row.len() >= 3 {
                let a = row[0].trim().parse::<usize>().ok()?;
                let b = row[1].trim().parse::<usize>().ok()?;
                let c = row[2].trim().parse::<usize>().ok()?;
                triangles.push([a, b, c]);
            }
        }
        Some(Self {
            coordinates,
            normals,
            pnindex,
            triangles,
            triangle_strips: Vec::new(),
            triangle_fans: Vec::new(),
            geometric_link,
        })
    }

    /// COMPLEX_TRIANGULATED_FACE
    /// (name, coords, pnmax, normals, geometric_link, pnindex, strips, fans)
    /// (`RWStepVisual_RWComplexTriangulatedFace.cxx:108-186`).
    pub fn from_complex_face_record(
        rec: &Record,
        records: &HashMap<usize, Record>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if !ty.contains("COMPLEX_TRIANGULATED_FACE") {
            return None;
        }
        let coords_ref = parse_ref(rec.args.get(1)?)?;
        let coordinates = CoordinatesList::from_record(records.get(&coords_ref)?)?;
        let normals = parse_normal_rows(rec.args.get(3).map(|s| s.as_str()).unwrap_or("()"));
        let geometric_link = rec.args.get(4).and_then(|s| {
            let t = s.trim();
            if t == "$" || t.is_empty() {
                None
            } else {
                parse_ref(t)
            }
        });
        let pnindex = parse_usize_list(rec.args.get(5).map(|s| s.as_str()).unwrap_or("()"));
        let triangle_strips =
            parse_index_rows(rec.args.get(6).map(|s| s.as_str()).unwrap_or("()"));
        let triangle_fans =
            parse_index_rows(rec.args.get(7).map(|s| s.as_str()).unwrap_or("()"));
        if triangle_strips.is_empty() && triangle_fans.is_empty() {
            return None;
        }
        Some(Self {
            coordinates,
            normals,
            pnindex,
            triangles: Vec::new(),
            triangle_strips,
            triangle_fans,
            geometric_link,
        })
    }

    /// COMPLEX_TRIANGULATED_SURFACE_SET
    /// (name, coords, pnmax, normals, pnindex, strips, fans) — no geometric_link
    /// (`RWStepVisual_RWComplexTriangulatedSurfaceSet.cxx:101-175`).
    pub fn from_complex_surface_set_record(
        rec: &Record,
        records: &HashMap<usize, Record>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if !ty.contains("COMPLEX_TRIANGULATED_SURFACE_SET") {
            return None;
        }
        let coords_ref = parse_ref(rec.args.get(1)?)?;
        let coordinates = CoordinatesList::from_record(records.get(&coords_ref)?)?;
        let normals = parse_normal_rows(rec.args.get(3).map(|s| s.as_str()).unwrap_or("()"));
        let pnindex = parse_usize_list(rec.args.get(4).map(|s| s.as_str()).unwrap_or("()"));
        let triangle_strips =
            parse_index_rows(rec.args.get(5).map(|s| s.as_str()).unwrap_or("()"));
        let triangle_fans =
            parse_index_rows(rec.args.get(6).map(|s| s.as_str()).unwrap_or("()"));
        if triangle_strips.is_empty() && triangle_fans.is_empty() {
            return None;
        }
        Some(Self {
            coordinates,
            normals,
            pnindex,
            triangles: Vec::new(),
            triangle_strips,
            triangle_fans,
            geometric_link: None,
        })
    }

    fn is_complex(&self) -> bool {
        !self.triangle_strips.is_empty() || !self.triangle_fans.is_empty()
    }
}

fn parse_normal_rows(s: &str) -> Vec<[f64; 3]> {
    parse_nested_lists(s)
        .into_iter()
        .filter_map(|row| {
            let x = row.first().and_then(|v| parse_f64(v).ok())?;
            let y = row.get(1).and_then(|v| parse_f64(v).ok())?;
            let z = row.get(2).and_then(|v| parse_f64(v).ok())?;
            Some([x, y, z])
        })
        .collect()
}

/// Nested integer lists for triangle_strips / triangle_fans.
fn parse_index_rows(s: &str) -> Vec<Vec<usize>> {
    parse_nested_lists(s)
        .into_iter()
        .filter_map(|row| {
            let idxs: Vec<usize> = row
                .iter()
                .filter_map(|v| v.trim().parse::<usize>().ok())
                .collect();
            if idxs.is_empty() {
                None
            } else {
                Some(idxs)
            }
        })
        .collect()
}

/// `SetTriangles` strip/fan expansion (`TranslateFace.cxx:188-234`).
fn expand_strips_and_fans(
    strips: &[Vec<usize>],
    fans: &[Vec<usize>],
    nb_nodes: usize,
) -> Vec<Triangle> {
    let mut triangles = Vec::new();
    for strip in strips {
        // Odd-position triangles: indices 3,5,7,... (1-based) as (i-2, i, i-1).
        let mut an_index = 3usize;
        while an_index <= strip.len() {
            let a = strip[an_index - 1];
            let b = strip[an_index - 3];
            let c = strip[an_index - 2];
            if a != b && a != c {
                let n0 = b.saturating_sub(1);
                let n1 = a.saturating_sub(1);
                let n2 = c.saturating_sub(1);
                if n0 < nb_nodes && n1 < nb_nodes && n2 < nb_nodes {
                    triangles.push(Triangle::new(n0, n1, n2));
                }
            }
            an_index += 2;
        }
        // Even-position triangles: indices 4,6,8,... as (i-2, i-1, i).
        an_index = 4;
        while an_index <= strip.len() {
            let a = strip[an_index - 1];
            let b = strip[an_index - 3];
            let c = strip[an_index - 2];
            if a != b && a != c {
                let n0 = b.saturating_sub(1);
                let n1 = c.saturating_sub(1);
                let n2 = a.saturating_sub(1);
                if n0 < nb_nodes && n1 < nb_nodes && n2 < nb_nodes {
                    triangles.push(Triangle::new(n0, n1, n2));
                }
            }
            an_index += 2;
        }
    }
    for fan in fans {
        if fan.is_empty() {
            continue;
        }
        let apex = fan[0];
        // `cxx:222-231`: for anIndex = 3..Length, triangle (1, anIndex, anIndex-1).
        for an_index in 3..=fan.len() {
            let cur = fan[an_index - 1];
            let prev = fan[an_index - 2];
            let back2 = fan[an_index - 3];
            if cur != back2 && prev != back2 {
                let n0 = apex.saturating_sub(1);
                let n1 = cur.saturating_sub(1);
                let n2 = prev.saturating_sub(1);
                if n0 < nb_nodes && n1 < nb_nodes && n2 < nb_nodes {
                    triangles.push(Triangle::new(n0, n1, n2));
                }
            }
        }
    }
    triangles
}

/// `CreatePolyTriangulation` (`TranslateFace.cxx:300-421`) — simple triangles
/// or complex strips/fans.
pub fn create_poly_triangulation(
    mesh: &TriangulatedMesh,
    length_factor: f64,
) -> Option<Arc<Triangulation>> {
    let nodes_src = &mesh.coordinates.points;
    if nodes_src.is_empty() {
        return None;
    }
    let complex = mesh.is_complex();
    if !complex && mesh.triangles.is_empty() {
        return None;
    }
    if complex && mesh.triangle_strips.is_empty() && mesh.triangle_fans.is_empty() {
        return None;
    }
    let nb_nodes = if mesh.pnindex.is_empty() {
        nodes_src.len()
    } else {
        mesh.pnindex.len()
    };
    let mut nodes = Vec::with_capacity(nb_nodes);
    if mesh.pnindex.is_empty() {
        for p in nodes_src {
            nodes.push(GpPnt::new(
                p.x() * length_factor,
                p.y() * length_factor,
                p.z() * length_factor,
            ));
        }
    } else {
        for &idx in &mesh.pnindex {
            let p = nodes_src.get(idx.saturating_sub(1))?;
            nodes.push(GpPnt::new(
                p.x() * length_factor,
                p.y() * length_factor,
                p.z() * length_factor,
            ));
        }
    }
    let triangles = if complex {
        expand_strips_and_fans(&mesh.triangle_strips, &mesh.triangle_fans, nb_nodes)
    } else {
        let mut out = Vec::with_capacity(mesh.triangles.len());
        for t in &mesh.triangles {
            // STEP indices are 1-based into the (possibly pnindex-filtered) node list.
            let n0 = t[0].saturating_sub(1);
            let n1 = t[1].saturating_sub(1);
            let n2 = t[2].saturating_sub(1);
            if n0 >= nb_nodes || n1 >= nb_nodes || n2 >= nb_nodes {
                continue;
            }
            out.push(Triangle::new(n0, n1, n2));
        }
        out
    };
    if triangles.is_empty() {
        return None;
    }
    let mut tri = Triangulation::new(nodes, triangles);
    if !mesh.normals.is_empty() {
        let norm_num = mesh.normals.len();
        let mut normals = Vec::with_capacity(nb_nodes);
        if norm_num == 1 {
            let n = mesh.normals[0];
            let p = GpPnt::new(n[0], n[1], n[2]);
            for _ in 0..nb_nodes {
                normals.push(p);
            }
        } else if norm_num == nb_nodes {
            for n in &mesh.normals {
                normals.push(GpPnt::new(n[0], n[1], n[2]));
            }
        }
        if !normals.is_empty() {
            tri = tri.with_normals(normals);
        }
    }
    Some(Arc::new(tri))
}

/// `TranslateFace::Init(TessellatedFace)` (`cxx:771-843`) without TransientProcess
/// geometric-link cache (link resolve is optional via `resolve_face`).
pub fn translate_tessellated_face(
    file_id: usize,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
    read_tessellated_when_no_brep_only: bool,
    resolve_face: Option<&dyn Fn(usize) -> Option<Face>>,
) -> Option<(Face, bool)> {
    let rec = records.get(&file_id)?;
    let mesh = TriangulatedMesh::from_record(rec, records)?;
    let mut has_geom = false;
    let mut face: Option<Face> = None;
    if let Some(link) = mesh.geometric_link {
        if let Some(rf) = resolve_face {
            if let Some(f) = rf(link) {
                face = Some(f);
                has_geom = true;
            }
        }
        if face.is_some() && read_tessellated_when_no_brep_only {
            // Face has BRep but OnNoBRep param is specified (`cxx:797-801`).
            return None;
        }
    }
    let poly = create_poly_triangulation(&mesh, factors.length_factor)?;
    let b = TopoBuilder::new();
    let f = if let Some(existing) = face {
        b.update_face_triangulation(&existing, Some(poly), true);
        existing
    } else {
        has_geom = false;
        b.make_face_from_triangulation(poly)
    };
    Some((f, has_geom))
}

/// `TranslateFace::Init(TessellatedSurfaceSet)` (`cxx:850-893`).
pub fn translate_tessellated_surface_set(
    file_id: usize,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
) -> Option<Face> {
    let rec = records.get(&file_id)?;
    let mesh = TriangulatedMesh::from_record(rec, records)?;
    let poly = create_poly_triangulation(&mesh, factors.length_factor)?;
    Some(TopoBuilder::new().make_face_from_triangulation(poly))
}

/// `TranslateShell::Init(TessellatedShell)` (`cxx:126-209`).
pub fn translate_tessellated_shell(
    file_id: usize,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
    read_tessellated_when_no_brep_only: bool,
    resolve_shell: Option<&dyn Fn(usize) -> Option<Shell>>,
    resolve_face: Option<&dyn Fn(usize) -> Option<Face>>,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<(Shell, bool)> {
    let rec = records.get(&file_id)?;
    let items = rec
        .args
        .get(1)
        .map(|s| parse_ref_list(s))
        .unwrap_or_default();
    let topo_link = rec.args.get(2).and_then(|s| {
        let t = s.trim();
        if t == "$" || t.is_empty() {
            None
        } else {
            parse_ref(t)
        }
    });

    let mut has_geom = false;
    let mut shell: Option<Shell> = None;
    let mut new_shell = true;
    // `StepToTopoDS_TranslateShell.cxx:142-143`:
    // `Message_ProgressScope aPS(theProgress, "Face",
    //   theTSh->HasTopologicalLink() ? aNb + 1 : aNb)`.
    let a_nb = items.len();
    let a_ps = occt_core::message::ProgressScope::new(
        the_progress,
        Some("Face"),
        if topo_link.is_some() {
            (a_nb + 1) as f64
        } else {
            a_nb as f64
        },
        false,
    );
    if let Some(link) = topo_link {
        if let Some(rs) = resolve_shell {
            if let Some(s) = rs(link) {
                shell = Some(s);
                has_geom = true;
                new_shell = false;
            }
        }
    }
    let b = TopoBuilder::new();
    let mut faces: Vec<Face> = Vec::new();
    // `cxx:164`: `for (int i = 1; i <= aNb && aPS.More(); i++, aPS.Next())`.
    for &item in &items {
        if !a_ps.more() {
            break;
        }
        let _a_range = a_ps.next_step();
        let Some(item_rec) = records.get(&item) else {
            continue;
        };
        let ity = item_rec.type_name.to_ascii_uppercase();
        if !ity.contains("TESSELLATED_FACE") && !ity.contains("TRIANGULATED_FACE") {
            continue;
        }
        if let Some((f, fg)) = translate_tessellated_face(
            item,
            records,
            factors,
            read_tessellated_when_no_brep_only,
            resolve_face,
        ) {
            if new_shell {
                faces.push(f);
            }
            has_geom &= fg;
        }
    }
    if new_shell {
        if faces.is_empty() {
            return None;
        }
        shell = Some(b.make_shell(&faces));
        has_geom = false;
    }
    shell.map(|s| (s, has_geom))
}

/// `TranslateSolid::Init(TessellatedSolid)` (`cxx:46-136`).
pub fn translate_tessellated_solid(
    file_id: usize,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
    read_tessellated_when_no_brep_only: bool,
    resolve_solid: Option<&dyn Fn(usize) -> Option<Solid>>,
    resolve_face: Option<&dyn Fn(usize) -> Option<Face>>,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<(Solid, bool)> {
    let rec = records.get(&file_id)?;
    let items = rec
        .args
        .get(1)
        .map(|s| parse_ref_list(s))
        .unwrap_or_default();
    let geom_link = rec.args.get(2).and_then(|s| {
        let t = s.trim();
        if t == "$" || t.is_empty() {
            None
        } else {
            parse_ref(t)
        }
    });

    // `StepToTopoDS_TranslateSolid.cxx:64-65`:
    // `Message_ProgressScope aPS(theProgress, "Face", aNb)`.
    let a_ps = occt_core::message::ProgressScope::new(
        the_progress,
        Some("Face"),
        items.len() as f64,
        false,
    );
    let mut has_geom = true;
    let mut solid: Option<Solid> = None;
    let mut new_solid = true;
    if let Some(link) = geom_link {
        if let Some(rs) = resolve_solid {
            if let Some(s) = rs(link) {
                solid = Some(s);
                new_solid = false;
            }
        }
    }
    let b = TopoBuilder::new();
    let mut faces: Vec<Face> = Vec::new();
    // `cxx:92`: `for (int i = 1; i <= aNb && aPS.More(); i++, aPS.Next())`.
    for &item in &items {
        if !a_ps.more() {
            break;
        }
        let _a_range = a_ps.next_step();
        let Some(item_rec) = records.get(&item) else {
            continue;
        };
        let ity = item_rec.type_name.to_ascii_uppercase();
        if !ity.contains("TESSELLATED_FACE") && !ity.contains("TRIANGULATED_FACE") {
            continue;
        }
        if let Some((f, fg)) = translate_tessellated_face(
            item,
            records,
            factors,
            read_tessellated_when_no_brep_only,
            resolve_face,
        ) {
            if new_solid {
                faces.push(f);
            }
            has_geom &= fg;
        }
    }
    if new_solid {
        if faces.is_empty() {
            return None;
        }
        let shell = b.make_shell(&faces);
        solid = Some(b.make_solid(&[shell]));
        has_geom = false;
    }
    solid.map(|s| (s, has_geom))
}

/// Builder-facing Init result for tessellated entities.
pub fn init_tessellated_shape(
    file_id: usize,
    type_name: &str,
    records: &HashMap<usize, Record>,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Result<(TopoShape, Vec<String>), String> {
    let ty = type_name.to_ascii_uppercase();
    let read_no_brep_only = false;
    let mut warnings = Vec::new();

    if ty.contains("TESSELLATED_SOLID") {
        match translate_tessellated_solid(
            file_id,
            records,
            factors,
            read_no_brep_only,
            None,
            None,
            the_progress,
        ) {
            Some((s, _)) => Ok((s.0, warnings)),
            None => {
                warnings.push(" TessellatedSolid not mapped to TopoDS".into());
                Err("tessellated solid not mapped".into())
            }
        }
    } else if ty.contains("TESSELLATED_SHELL") {
        match translate_tessellated_shell(
            file_id,
            records,
            factors,
            read_no_brep_only,
            None,
            None,
            the_progress,
        ) {
            Some((s, _)) => Ok((s.0, warnings)),
            None => {
                warnings.push(" TessellatedShell not mapped to TopoDS".into());
                Err("tessellated shell not mapped".into())
            }
        }
    } else if ty.contains("TESSELLATED_SURFACE_SET")
        || ty.contains("TRIANGULATED_SURFACE_SET")
    {
        match translate_tessellated_surface_set(file_id, records, factors) {
            Some(f) => Ok((f.0, warnings)),
            None => {
                warnings.push(" TessellatedSurfaceSet not mapped to TopoDS".into());
                Err("tessellated surface set not mapped".into())
            }
        }
    } else if ty.contains("TESSELLATED_FACE") || ty.contains("TRIANGULATED_FACE") {
        match translate_tessellated_face(file_id, records, factors, read_no_brep_only, None)
        {
            Some((f, _)) => Ok((f.0, warnings)),
            None => {
                warnings.push(" TessellatedFace not mapped to TopoDS".into());
                Err("tessellated face not mapped".into())
            }
        }
    } else {
        warnings.push(" Tessellated entity not mapped to TopoDS".into());
        Err("unsupported tessellated type".into())
    }
}
