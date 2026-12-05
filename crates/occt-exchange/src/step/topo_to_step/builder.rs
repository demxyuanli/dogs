//! `TopoDSToStep_Builder` (`TopoDSToStep_Builder.cxx`).

use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::abs::ShapeType;
use occt_topo::shape::{Face, Shell, TopoShape};
use occt_topo::topo_tools::explorer_shapes;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::errors::BuilderError;
use super::make_step_face::MakeStepFace;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_Builder`.
pub struct Builder {
    root: TopoDsToStepRoot,
    error: BuilderError,
    result: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl Default for Builder {
    fn default() -> Self {
        Self::new()
    }
}

impl Builder {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: BuilderError::BuilderOther,
            result: None,
            tessellated: None,
        }
    }

    /// `Init` (`cxx:62-243`).
    pub fn init(
        &mut self,
        a_shape: &TopoShape,
        my_tool: &mut Tool,
        fp: &FinderProcess,
        tessellated_geom_param: i32,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        self.init_with_progress(
            a_shape,
            my_tool,
            fp,
            tessellated_geom_param,
            factors,
            write_nonmanifold,
            &ProgressRange::default(),
        )
    }

    /// `Init(..., theProgress)` (`cxx:62-243`).
    pub fn init_with_progress(
        &mut self,
        a_shape: &TopoShape,
        my_tool: &mut Tool,
        fp: &FinderProcess,
        tessellated_geom_param: i32,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
        the_progress: &ProgressRange,
    ) {
        if my_tool.is_bound(a_shape) {
            self.error = BuilderError::BuilderDone;
            self.root.done = true;
            self.result = my_tool.find(a_shape);
            return;
        }

        match a_shape.shape_type() {
            ShapeType::Shell => {
                let Some(my_shell) = Shell::wrap(a_shape.clone()) else {
                    self.error = BuilderError::BuilderOther;
                    self.root.done = false;
                    return;
                };
                my_tool.set_current_shell(my_shell.clone());

                let mut seq: Vec<Arc<StepGeomItem>> = Vec::new();
                let mut mk_face = MakeStepFace::new();
                // `Message_ProgressScope aPS(theProgress, nullptr,
                // (theTessellatedGeomParam != 0) ? 2 : 1)` (`cxx:107`).
                let a_ps = ProgressScope::new(
                    the_progress,
                    None,
                    if tessellated_geom_param != 0 { 2.0 } else { 1.0 },
                    false,
                );
                // `for (anExp.Init(myShell, TopAbs_FACE); anExp.More(); anExp.Next()) nbshapes++`
                // (`cxx:110-113`).
                let face_shapes = explorer_shapes(a_shape, ShapeType::Face);
                // `Message_ProgressScope aPS1(aPS.Next(), nullptr, nbshapes)` (`cxx:114`).
                let a_ps1 = ProgressScope::new(
                    &a_ps.next_step(),
                    None,
                    face_shapes.len() as f64,
                    false,
                );
                for fsh in face_shapes {
                    // `anExp.More() && aPS1.More()` / `anExp.Next(), aPS1.Next()` (`cxx:115`).
                    if !a_ps1.more() {
                        break;
                    }
                    let a_face_range = a_ps1.next_step();
                    let Some(face) = Face::wrap(fsh) else {
                        continue;
                    };
                    mk_face.init(&face, my_tool, fp, factors, write_nonmanifold);
                    if mk_face.is_done() {
                        if let Some(fs) = mk_face.value() {
                            seq.push(fs);
                        }
                    }
                    drop(a_face_range);
                }

                // `if (!aPS1.More()) return;` (`cxx:137-140`) — a user break abandons the
                // shell without marking the root done, exactly like OCCT.
                if !a_ps1.more() {
                    return;
                }

                if seq.is_empty() {
                    self.error = BuilderError::NoFaceMapped;
                    self.root.done = false;
                } else {
                    let type_name = if a_shape.is_closed() {
                        "CLOSED_SHELL"
                    } else {
                        "OPEN_SHELL"
                    };
                    let mut cfs = StepGeomItem::new(type_name);
                    for f in seq {
                        cfs.push_ref(f);
                    }
                    let item = Arc::new(cfs);
                    my_tool.bind(a_shape, item.clone());
                    self.result = Some(item);
                    self.error = BuilderError::BuilderDone;
                    self.root.done = true;
                }

                // Tessellated when param requests it (`cxx:179-192`).
                if tessellated_geom_param == 1
                    || (tessellated_geom_param == 2 && self.result.is_none())
                {
                    if let Some(tess) = super::make_tessellated_item::make_tessellated_shell(
                        &my_shell,
                        my_tool,
                        fp,
                        factors,
                        &a_ps.next_step(),
                    ) {
                        self.tessellated = Some(tess);
                        self.error = BuilderError::BuilderDone;
                        self.root.done = true;
                    }
                }
            }
            ShapeType::Face => {
                let Some(face) = Face::wrap(a_shape.clone()) else {
                    self.error = BuilderError::BuilderOther;
                    self.root.done = false;
                    return;
                };
                let mut mk_face = MakeStepFace::new();
                mk_face.init(&face, my_tool, fp, factors, write_nonmanifold);

                let mut tess_done = false;
                if tessellated_geom_param == 1
                    || (tessellated_geom_param == 2 && !mk_face.is_done())
                {
                    // `Message_ProgressScope aPS(theProgress, nullptr, 1)` (`cxx:208`) and
                    // `MkTessFace.Init(..., aPS.Next())` (`cxx:211`).
                    let a_ps = ProgressScope::new(the_progress, None, 1.0, false);
                    if let Some(tess) = super::make_tessellated_item::make_tessellated_face(
                        &face,
                        my_tool,
                        fp,
                        false,
                        factors,
                        &a_ps.next_step(),
                    ) {
                        self.tessellated = Some(tess);
                        tess_done = true;
                    }
                }

                if mk_face.is_done() || tess_done {
                    if mk_face.is_done() {
                        self.result = mk_face.value();
                    }
                    self.error = BuilderError::BuilderDone;
                    self.root.done = true;
                } else {
                    self.error = BuilderError::BuilderOther;
                    self.root.done = false;
                }
            }
            _ => {
                self.error = BuilderError::BuilderOther;
                self.root.done = false;
            }
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn tessellated_value(&self) -> Option<Arc<StepGeomItem>> {
        self.tessellated.clone()
    }

    pub fn error(&self) -> BuilderError {
        self.error
    }
}
