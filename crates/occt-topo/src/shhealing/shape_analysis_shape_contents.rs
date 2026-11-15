//! `ShapeAnalysis_ShapeContents` (`ShapeAnalysis_ShapeContents.cxx`).

use std::collections::HashSet;

use occt_core::toploc::TopLocLocation;

use crate::abs::ShapeType;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::shape::{Face, TopoShape};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{
    edges_of, explorer_shapes, explorer_shapes_avoiding, faces_of, vertices_of, wires_of,
};

/// `ShapeAnalysis_ShapeContents` (`ShapeAnalysis_ShapeContents.hxx`).
#[derive(Clone, Debug, Default)]
pub struct ShapeAnalysisShapeContents {
    pub nb_solids: i32,
    pub nb_shells: i32,
    pub nb_faces: i32,
    pub nb_wires: i32,
    pub nb_edges: i32,
    pub nb_vertices: i32,
    pub nb_solids_with_voids: i32,
    pub nb_big_splines: i32,
    pub nb_c0_surfaces: i32,
    pub nb_c0_curves: i32,
    pub nb_offset_surf: i32,
    pub nb_indirect_surf: i32,
    pub nb_offset_curves: i32,
    pub nb_trimmed_curve2d: i32,
    pub nb_trimmed_curve3d: i32,
    pub nb_bspline_surf: i32,
    pub nb_bezier_surf: i32,
    pub nb_trim_surf: i32,
    pub nb_wire_with_seam: i32,
    pub nb_wire_with_sev_seams: i32,
    pub nb_face_with_sev_wires: i32,
    pub nb_no_pcurve: i32,
    pub nb_free_faces: i32,
    pub nb_free_wires: i32,
    pub nb_free_edges: i32,
    pub nb_shared_solids: i32,
    pub nb_shared_shells: i32,
    pub nb_shared_faces: i32,
    pub nb_shared_wires: i32,
    pub nb_shared_free_wires: i32,
    pub nb_shared_free_edges: i32,
    pub nb_shared_edges: i32,
    pub nb_shared_vertices: i32,
    pub big_spline_mode: bool,
    pub indirect_mode: bool,
    pub offset_surface_mode: bool,
    pub trimmed3d_mode: bool,
    pub offset_curve_mode: bool,
    pub trimmed2d_mode: bool,
    pub big_spline_sec: Vec<Face>,
    pub indirect_sec: Vec<Face>,
    pub offset_surface_sec: Vec<Face>,
    pub trimmed3d_sec: Vec<Face>,
    pub offset_curve_sec: Vec<TopoShape>,
    pub trimmed2d_sec: Vec<Face>,
}

impl ShapeAnalysisShapeContents {
    pub fn new() -> Self {
        let mut s = Self::default();
        s.clear_flags();
        s
    }

    pub fn clear(&mut self) {
        let flags = (
            self.big_spline_mode,
            self.indirect_mode,
            self.offset_surface_mode,
            self.trimmed3d_mode,
            self.offset_curve_mode,
            self.trimmed2d_mode,
        );
        *self = Self::default();
        self.big_spline_mode = flags.0;
        self.indirect_mode = flags.1;
        self.offset_surface_mode = flags.2;
        self.trimmed3d_mode = flags.3;
        self.offset_curve_mode = flags.4;
        self.trimmed2d_mode = flags.5;
    }

    pub fn clear_flags(&mut self) {
        self.big_spline_mode = false;
        self.indirect_mode = false;
        self.offset_surface_mode = false;
        self.trimmed3d_mode = false;
        self.offset_curve_mode = false;
        self.trimmed2d_mode = false;
    }

    /// `Perform` (`cxx:112-358`).
    pub fn perform(&mut self, shape: &TopoShape) {
        self.clear();
        let mut mapsh: HashSet<usize> = HashSet::new();

        for sol in explorer_shapes(shape, ShapeType::Solid) {
            let mut sol = sol;
            sol.set_location(&TopLocLocation::identity());
            mapsh.insert(GeometryRegistry::shape_key(&sol));
            let mut nbs = 0;
            for _ in explorer_shapes(&sol, ShapeType::Shell) {
                nbs += 1;
            }
            if nbs > 1 {
                self.nb_solids_with_voids += 1;
            }
            self.nb_solids += 1;
        }
        self.nb_shared_solids = mapsh.len() as i32;

        mapsh.clear();
        let mut nbfaceshell = 0i32;
        for she in explorer_shapes(shape, ShapeType::Shell) {
            self.nb_shells += 1;
            let mut she = she;
            she.set_location(&TopLocLocation::identity());
            mapsh.insert(GeometryRegistry::shape_key(&she));
            for _ in faces_of(&she) {
                nbfaceshell += 1;
            }
        }
        self.nb_shared_shells = mapsh.len() as i32;

        mapsh.clear();
        for face_s in faces_of(shape) {
            let mut face = face_s.clone();
            self.nb_faces += 1;
            let surf_opt = BRepTool::face_surface(&face);
            face.0.set_location(&TopLocLocation::identity());
            mapsh.insert(GeometryRegistry::shape_key(&face.0));
            let Some(surf) = surf_opt else {
                continue;
            };

            // Trimmed basis unwrap (`cxx:171-177`).
            let surf = if let Some(basis) = surf.rectangular_trimmed_basis() {
                self.nb_trim_surf += 1;
                basis
            } else {
                surf
            };

            if !(surf.is_cnu(1).unwrap_or(true) && surf.is_cnv(1).unwrap_or(true)) {
                self.nb_c0_surfaces += 1;
            }
            if surf.is_bspline_surface() {
                self.nb_bspline_surf += 1;
                let nu = surf.nb_u_poles().max(0);
                let nv = surf.nb_v_poles().max(0);
                if nu.saturating_mul(nv) > 8192 {
                    self.nb_big_splines += 1;
                    if self.big_spline_mode {
                        self.big_spline_sec.push(face.clone());
                    }
                }
            }
            // `Geom_ElementarySurface::Position().Direct()` (`cxx:198-208`).
            if let Some(false) = elementary_position_direct(surf.as_ref()) {
                self.nb_indirect_surf += 1;
                if self.indirect_mode {
                    self.indirect_sec.push(face.clone());
                }
            }
            // `IsKind(Geom_OffsetSurface)` / Bezier (`cxx:210-221`).
            if surf.is_offset_surface() {
                self.nb_offset_surf += 1;
                if self.offset_surface_mode {
                    self.offset_surface_sec.push(face.clone());
                }
            } else if surf.is_bezier_surface() {
                self.nb_bezier_surf += 1;
            }

            let mut maxseam = 0i32;
            let mut nbwires = 0i32;
            for wire in wires_of(&face.0) {
                let mut nbseam = 0i32;
                nbwires += 1;
                for edge in edges_of(&wire.0) {
                    if BRepTool::is_closed_edge_face(&edge, &face) {
                        nbseam += 1;
                    }
                    // `cxx:237-247`: trimmed 3d curve on the edge.
                    if let Some(c3d) = BRepTool::edge_curve(&edge) {
                        if c3d.is_geom_trimmed() {
                            self.nb_trimmed_curve3d += 1;
                            if self.trimmed3d_mode {
                                self.trimmed3d_sec.push(face.clone());
                            }
                        }
                    }
                    // `cxx:249-269`: pcurve null / offset / trimmed2d.
                    match curve_on_surface_oriented(&edge, &face, false) {
                        None => {
                            self.nb_no_pcurve += 1;
                        }
                        Some((c2d, _, _)) => {
                            if c2d.offset_basis().is_some() {
                                self.nb_offset_curves += 1;
                                if self.offset_curve_mode {
                                    self.offset_curve_sec.push(face.0.clone());
                                }
                            } else if c2d.trimmed_basis().is_some() {
                                self.nb_trimmed_curve2d += 1;
                                if self.trimmed2d_mode {
                                    self.trimmed2d_sec.push(face.clone());
                                }
                            }
                        }
                    }
                }
                if nbseam > maxseam {
                    maxseam = nbseam;
                }
            }
            if maxseam == 1 {
                self.nb_wire_with_seam += 1;
            } else if maxseam > 1 {
                self.nb_wire_with_sev_seams += 1;
            }
            if nbwires > 1 {
                self.nb_face_with_sev_wires += 1;
            }
            let _ = surf;
        }
        self.nb_shared_faces = mapsh.len() as i32;

        mapsh.clear();
        for wire in wires_of(shape) {
            let mut w = wire.0;
            w.set_location(&TopLocLocation::identity());
            mapsh.insert(GeometryRegistry::shape_key(&w));
            self.nb_wires += 1;
        }
        self.nb_shared_wires = mapsh.len() as i32;
        self.nb_free_faces = self.nb_faces - nbfaceshell;

        mapsh.clear();
        for edge in edges_of(shape) {
            let mut e = edge.0.clone();
            e.set_location(&TopLocLocation::identity());
            mapsh.insert(GeometryRegistry::shape_key(&e));
            self.nb_edges += 1;
            // `cxx:313-325`: offset 3d / C0 continuity on the edge curve.
            if let Some(c3d) = BRepTool::edge_curve(&edge) {
                if c3d.offset_curve().is_some() {
                    self.nb_offset_curves += 1;
                    if self.offset_curve_mode {
                        self.offset_curve_sec.push(edge.0.clone());
                    }
                }
                if !c3d.is_cn(1).unwrap_or(true) {
                    self.nb_c0_curves += 1;
                }
            }
        }
        self.nb_shared_edges = mapsh.len() as i32;

        mapsh.clear();
        for v in vertices_of(shape) {
            let mut vert = v.0;
            vert.set_location(&TopLocLocation::identity());
            self.nb_vertices += 1;
            mapsh.insert(GeometryRegistry::shape_key(&vert));
        }
        self.nb_shared_vertices = mapsh.len() as i32;

        mapsh.clear();
        for e in explorer_shapes_avoiding(shape, ShapeType::Edge, ShapeType::Face) {
            let mut edge = e;
            edge.set_location(&TopLocLocation::identity());
            self.nb_free_edges += 1;
            mapsh.insert(GeometryRegistry::shape_key(&edge));
        }
        self.nb_shared_free_edges = mapsh.len() as i32;

        mapsh.clear();
        for w in explorer_shapes_avoiding(shape, ShapeType::Wire, ShapeType::Face) {
            let mut wire = w;
            wire.set_location(&TopLocLocation::identity());
            self.nb_free_wires += 1;
            mapsh.insert(GeometryRegistry::shape_key(&wire));
        }
        self.nb_shared_free_wires = mapsh.len() as i32;
    }
}

/// `Geom_ElementarySurface::Position().Direct()` for the gp elementary kinds
/// (`ShapeAnalysis_ShapeContents.cxx:198-208`).
fn elementary_position_direct(surf: &dyn occt_geom::Surface) -> Option<bool> {
    if let Some(pln) = surf.gp_pln() {
        return Some(pln.is_direct());
    }
    if let Some(cyl) = surf.gp_cylinder() {
        return Some(cyl.is_direct());
    }
    if let Some(cone) = surf.gp_cone() {
        return Some(cone.is_direct());
    }
    if let Some(sph) = surf.gp_sphere() {
        return Some(sph.is_direct());
    }
    if let Some(tor) = surf.gp_torus() {
        return Some(tor.is_direct());
    }
    None
}
