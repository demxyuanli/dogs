//! OCCT topology and modelling algorithms.
//!
//! The boundary representation data layer (`TKBRep`) lives in the
//! `occt-topology` crate; it is re-exported here so that
//! `occt_topo::{shape, tshape, abs, builder, brep_tool, ...}` keeps working.
//! Everything declared below this header is an algorithm.
//!
//! ```text
//! occt-topology   Shape (Vertex/Edge/Wire/Face/Shell/Solid/Compound), TShape,
//!                 Location, Orientation, BRep_Builder, BRep_Tool, TopExp
//! occt-topo       TKTopAlgo / TKBO / TKBool / TKFillet / TKOffset / TKPrim /
//!                 TKShHealing / TKMesh
//! ```

// GeomBndLib / BndLib geometry bounds and the GeomAbs_CurveType dispatch are
// pure geometry (TKGeomBase `GeomBndLib_*.cxx`, TKG3d `GeomAdaptor_Curve.cxx`)
// and live in `occt-geom`. Re-exported so `occt_topo::geom_bnd_lib_*` keeps
// resolving.
pub use occt_geom::geom_abs_curve_type;
pub use occt_geom::geom_bnd_lib::{
    add2d as bnd_lib_add2d, analytic3d as geom_bnd_lib_analytic3d,
    bezier2d as geom_bnd_lib_bezier2d, bspline2d as geom_bnd_lib_bspline2d,
    circle2d as geom_bnd_lib_circle2d, circle3d as geom_bnd_lib_circle3d,
    curve2d as geom_bnd_lib_curve2d, curve3d as geom_bnd_lib_curve3d,
    elclib2d as geom_bnd_lib_elclib2d, elclib_to3d as geom_bnd_lib_elclib_to3d,
    ellipse2d as geom_bnd_lib_ellipse2d, hyperbola2d as geom_bnd_lib_hyperbola2d,
    inf2d as geom_bnd_lib_inf2d, inf3d as geom_bnd_lib_inf3d, line2d as geom_bnd_lib_line2d,
    offset2d as geom_bnd_lib_offset2d, other_curve2d as geom_bnd_lib_other_curve2d,
    parabola2d as geom_bnd_lib_parabola2d, sample2d as geom_bnd_lib_sample2d,
    spline_helpers as geom_bnd_lib_spline_helpers, surface3d as geom_bnd_lib_surface3d,
};


pub use occt_topology::{
    abs, brep_builder_update_vertex, brep_lprop, brep_point_representation, brep_tool,
    brep_bnd_lib, brep_tool_curve_on_surface, brep_tools, brep_tools_modifier, brep_tools_uv,
    brep_tools_wire_explorer, brep_uv_bounds, brep_surface, shape_empty_copied, tshape_continuity,
    brep_tools_substitution, builder, debug_flags, iterator, shape, tgeometry, tools, topo_tools,
    topexp, transform, tshape, validate,
};

pub use abs::{ShapeType, Orientation};
pub use tshape::{TShape, VertexShape, EdgeShape, WireShape, FaceShape, ShellShape, SolidShape, CompoundShape};
pub use shape::{TopoShape, Vertex, Edge, Wire, Face, Shell, Solid, CompSolid, Compound};
pub use builder::TopoBuilder;
pub use iterator::{ShapeIterator, cumulated_children};

pub mod mesh;
pub mod primitives;
pub mod chfi2d;
pub mod chfi_ds;
pub mod chfi3d;
pub mod chfi_k_part;
pub mod local_analysis;

pub mod bin_tools;
pub mod brep_tools_write;
pub mod brep_tools_shape_set;
pub mod brep_tools_io;
pub mod brep_check;
pub mod brep_adaptor_curve2d;
pub mod brep_top_adaptor_hvertex;
pub mod brep_top_adaptor_fclass2d;
pub mod brep_top_adaptor_tool;
pub mod brep_top_adaptor_topol_tool;

// Phase 3 modules (filled in by task agents).
pub mod wireframe;
pub mod shape_mesh;
pub mod bbox_from_geometry;
pub mod ub_tree;
pub mod face_face;
pub mod edge_split;
pub mod shell_check;
pub mod solid_union;
pub mod mesh_to_brep;
pub mod brep_extrema;
pub mod brep_extrema_pf;
pub mod brep_extrema_solution_elem;
pub mod brep_extrema_ext_pc;
pub mod brep_extrema_ext_pf;
pub mod brep_extrema_ext_cc;
pub mod brep_extrema_ext_cf;
pub mod brep_extrema_ext_ff;
pub mod brep_extrema_distance_ss;
pub mod brep_extrema_dist_shape_shape;
pub mod brep_face_intersect;
pub mod shape_custom_surface;
pub mod shape_custom_curve2d;
pub mod shape_fix_compose_shell;
pub mod shape_upgrade;
pub mod shape_analysis;
pub mod shape_analysis_edge;
pub mod brep_gprop;
pub mod sweep;
pub mod brep_sweep;
pub mod brep_measure;
// Phase 4 modules.
pub mod brep_builder_api;
pub mod brep_builder_api_gtransform;
pub mod brep_builder_api_nurbs_convert;
pub mod brep_fillet_api;
pub mod fillet_surf;
pub mod fillet;
pub mod loft;
pub mod sweep_revolve;
pub mod shape_ops;
pub mod shape_naming;
pub mod brep_pipe;
pub mod brep_faces;
pub mod brep_sketch;
pub mod brep_compare;
pub mod shape_checks;
pub mod geometry_query;
pub mod brep_shell;
pub mod brep_connect;
pub mod brep_projection;
pub mod normal_projection;
pub mod brep_pattern;
pub mod shape_metrics;
mod bop_builder_core;
mod bop_builder_planar_geom;
mod bop_builder_planar_trace;
mod bop_builder_planar_weld;
mod bop_builder_planar;
mod bop_builder_dispatch;
mod bop_builder_repair;
mod bop_builder_report;
mod bop_builder_heal;
mod bop_builder_splitapi;
pub mod bop_builder;
pub mod inttools;
pub mod approx_int;
pub mod blend;
pub mod brep_blend;
pub mod brep_approx;
pub mod intpatch;
pub mod intpatch_point;
pub mod intpatch_line;
pub mod intpatch_line_ctor;
pub mod intpatch_vparams;
pub mod intpatch_h_inter_tool;
pub mod intpatch_h_curve2d_tool;
pub mod intpatch_cs_function;
pub mod intpatch_curv_int_surf;
pub mod intpatch_polygo;
pub mod intpatch_poly_line;
pub mod intpatch_poly_arc;
pub mod intpatch_polyhedron;
pub mod intpatch_polyhedron_bvh;
pub mod intpatch_interference_polyhedron;
pub mod intpatch_rst_int;
pub mod top_trans_curve_transition;
pub mod topcnx_edge_face_transition;
pub mod top_trans_surface_transition;
pub mod hatch_gen;
pub mod geom2d_hatch;
pub mod intwalk;
pub mod fillet_edge;
pub mod brep_offset;
pub mod brepfeat;
pub mod brep_feat;
pub mod fillet_var;
pub mod fillet_curved;
pub mod shhealing;
pub mod shape_process;
pub mod shape_extend;
pub mod brep_builder_full;
pub mod brep_lib_extend_face;
pub mod brep_lib_find_surface;
pub mod brep_lib_make_face;
pub mod brep_lib_make_wire;
pub mod brep_lib_make_edge;
pub mod brep_lib_validate_edge;
pub mod brep_lib_same_parameter;
pub mod brep_lib_continuity;
pub mod brep_lib_inner_tolerances;
pub mod brep_lib_update_tolerances;
pub mod brep_lib_update_deflection;
pub mod brep_lib_sort_faces;
pub mod brep_lib_build_curves3d;
pub mod brep_lib_tool_triangulated_shape;
pub mod brep_lib_same_range;
pub mod brep_fill;
pub mod brep_fill_compatible_wires;
pub mod brep_fill_section;
pub mod brep_fill_section_law;
pub mod brep_fill_location_law;
pub mod brep_fill_edge3d_law;
pub mod brep_fill_edge_on_surf_law;
pub mod brep_fill_acr_law;
pub mod brep_fill_draft;
pub mod brep_fill_draft_law;
pub mod brep_fill_shape_law;
pub mod brep_fill_n_sections;
pub mod brep_fill_section_placement;
pub mod brep_fill_generator;
pub mod brep_fill_multi_line;
pub mod brep_fill_approx_seewing;
pub mod brep_fill_trim_edge_tool;
pub mod brep_fill_trim_surface_tool;
pub mod brep_mat2d_explorer;
pub mod brep_mat2d_bisecting_locus;
pub mod brep_mat2d_link_topo_bilo;
pub mod brep_fill_offset_wire;
pub mod brep_fill_offset_ancestors;
pub mod brep_fill_sweep;
pub mod brep_fill_evolved;
pub mod brep_fill_advanced_evolved;
pub mod brep_fill_pipe;
pub mod brep_fill_pipe_shell;
pub mod brep_fill_filling;
pub mod brep_offset_api_make_evolved;
pub mod brep_offset_api_make_filling;
pub mod brep_offset_api_make_pipe;
pub mod brep_offset_api_make_pipe_shell;
pub mod brep_prim_api_make_sweep;
pub mod brep_builder_api_pipe_error;
pub mod brep_builder_api_transition_mode;
pub mod brep_builder_api_sewing;
pub mod mat;
pub mod mat2d;
pub mod brep_adaptor_comp_curve;
pub mod gprop_analytic;
pub mod brep_gprop_full;
pub mod meshing;
// Phase 15 modules (precise NURBS boolean — mechanical wave).
pub mod bopds_tools;
mod bopds_pave;
mod bopds_cb;
mod bopds_tree;
mod bopds_faceinfo;
mod bopds_ds_interf;
mod bopds_iter;
pub mod bopds;
pub mod bopds_ff;
pub mod bop_checker_si;
pub mod bop_check_result;
pub mod bop_make_connected;
pub mod brep_tools_purge_locations;
pub mod builder_area;
pub mod builder_face;
pub mod shell_splitter;
mod shell_splitter_block;
pub mod wire_splitter;
mod wire_splitter_block;
pub mod connexity_block;
pub mod bopalgo_options;
pub mod bop_hist;
// Phase 16 modules (precise NURBS boolean — IntTools mechanical layer + pcurve).
pub mod inttools_data;
pub mod inttools_range;
pub mod pcurve;
// Shared 2D sample-count helpers (`Geom2dAdaptor_Curve::NbSamples` /
// `Geom2dInt_Geom2dCurveTool::NbSamples`).
mod curve_sampling_2d;
// Phase 16b — IntTools sample/localize + full pcurve.
pub mod inttools_sample;
pub mod pcurve_full;
// Phase 16c — IntTools static root/parameter helpers.
pub mod inttools_roots;
// LocOpe (TKFeat) - local operations on a shape: splitting wires/faces.
pub mod locope;
// Phase 17 modules (precise NURBS boolean — wave C1: curve-surface intersect + 2D classify).
pub mod intcurvesurface;
pub mod int_curves_face;
pub mod brep_int_curve_surface_inter;
pub mod int_surf_quadric;
pub mod brep_class;
pub mod brep_class3d;
pub mod fclass2d;
// Phase 17b — wave C1 core: bean-face intersector + edge-face.
mod bean_face_range;
mod bean_face_sample;
mod bean_face_distance;
mod bean_face_grid;
mod bean_face_localize;
mod bean_face_kind;
mod bean_face_analytic;
mod bean_face_exact;
pub mod bean_face;
mod edge_face_kind;
mod edge_face_type;
pub mod edge_face;
// Phase 18 modules (precise NURBS boolean — wave C2a: edge-edge + face-face + algo tools).
pub mod edge_edge;
pub mod int_face_face;
pub mod geom_int;
pub mod int_tools_wline;
pub mod int_tools_lines;
pub mod intsurf_transition;
pub mod algo_tools;
// Phase 18b — full IntTools_Context + AlgoTools2D.
pub mod int_tools_full;
pub mod boptools_2d;
pub mod boptools_attach_pcurve;
// Phase 18c — IntTools_Curve data class.
pub mod int_curve;
// Phase 19 modules (precise NURBS boolean — wave C2b: PaveFiller core).
pub mod pave_filler;
pub mod pave_intersect;
pub mod pave_blocks;
pub mod pave_common;
pub mod pave_ff;
mod pave_ff_exist;
mod pave_ff_update;
mod pave_ff_paves;
mod pave_self;
pub mod bopalgo_tools;
pub mod bopalgo_tools_wires;
mod bopalgo_tools_class;
mod algo_tools3d;
mod algo_tools_face;
mod algo_tools_range;
mod pave_ef;
mod pave_ef_perform;
mod pave_force_ve;
mod pave_ee_perform;
mod pave_ff_make_blocks_helpers;
mod pave_new;
mod pave_split;
mod bop_builder_face_perform;
// The former `geom_bnd_lib_elclib2d_{d2,dn,param}` submodules were deleted:
// they were a *second* port of the 2D `ElCLib` derivative/parameter surface
// (`ElCLib::D1/D2/D3/DN/Parameter` for `gp_Lin2d`/`Circ2d`/`Elips2d`/`Hypr2d`/
// `Parab2d`) that nothing called, while `occt_core::elib::clib2d` already
// carries the faithful implementation the rest of the crate uses
// (`clib2d.rs:126-531`). They accounted for 45 `never used` warnings.
mod brep_class_intersector;
pub use brep_class_intersector::{BRepClassEdge, BRepClassIntersector};
/// `Adaptor3d_TopolTool` sampling. `sample_pnts` / `is_uniform_sampling` are
/// consumed by the pending `IntPatch_PrmPrmIntersection::Perform(..., ClearFlag)`
/// port (`IntPatch_PrmPrmIntersection.cxx:2488-3491`).
#[allow(dead_code)]
mod adaptor3d_topol_tool_sample;
mod bop_box2d_tree;
mod bvh_box2d;
mod bvh_traverse2d;
mod bop_box_selector;
mod bop_pair_selector;
mod bnd_tools;
mod pave_force_ee;
mod pave_force_ef;
mod pave_vf;
mod pave_pcurves;
mod pave_de;
mod pave_vv;
mod pave_ve;
mod pave_shrunk;
mod pave_split_blocks;
mod pave_ff_se;
mod pave_update_sd;
pub mod int_tools_vertex_line;
mod int_tools_curve_box;
mod int_tools_segpln;
mod pave_ff_perform;
mod pave_ff_pave_put;
mod pave_ff_pave_stick;
mod pave_ff_pave_bound;
mod pave_ff_make;
mod pave_ff_rebuild;
mod pave_ff_shared;
mod pave_ff_face_info;
mod pave_ff_exist_ve;
mod pave_ff_unused_vertices;
mod pave_ff_is_exist;
mod pave_ff_exist_es;
mod pave_ff_exist_onin;
mod pave_ff_post;
mod pave_ff_ef_pnts;
// Phase 20 modules (precise NURBS boolean — wave C2b-2a: BOPAlgo_Builder rebuild).
pub mod bop_builder2;
pub mod bop_maker_volume;
pub mod bop_bop;
mod bop_build_bop;
pub mod brep_algo;
pub mod brep_algo_api;
pub mod brep_algo_api_section;
pub mod brep_algo_face_restrictor;
pub mod brep_algo_image;
pub mod brep_algo_loop;
pub mod draft;
pub mod brep_offset_api_make_offset;
pub mod brep_offset_api_make_offset_shape;
pub mod brep_offset_api_make_thick_solid;
pub mod brep_offset_api_draft_angle;
pub mod brep_offset_api_find_contigous_edges;
pub mod brep_offset_api_make_draft;
pub mod brep_offset_api_normal_projection;
pub mod brep_offset_api_middle_path;
pub mod bi_tgte;
pub mod bop_cells;
pub mod bop_remove_features;
pub mod bop_make_periodic;
pub mod bop_build_faces;
pub mod bop_build_common;
pub mod bop_build_solids;
pub mod builder_solid;
pub mod bop_occt_util;
mod bop_split_seam;
mod bop_split_to_reverse;
mod bop_draft_face;
mod bop_tools_set;
mod bop_builder_split_faces;
mod bop_builder_draft_solid;
mod algo_tools_classify_faces;
mod bop_fill_in3d;
mod bop_builder_split_solids;
mod bop_builder_fill_internals;
mod bop_aabb_faces;
mod bop_connexity_faces;
mod bop_geomlib_closed;
mod bop_images_solids;
mod bopalgo_tools_blocks;
mod bop_pair_sd;
mod bop_same_domain_faces;
mod bop_fill_internal_verts;
// Wave S2 — classic boolean engine (`TKBool/TopOpeBRep*`).
pub mod topopebrep;
// Wave S2b — `TKGeomAlgo/IntPolyh` polygonal surface intersection.
pub mod intpolyh;

#[cfg(test)]
mod topo_tools_gates;

#[cfg(test)]
mod brep_surface_gates;
