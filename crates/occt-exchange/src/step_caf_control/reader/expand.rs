//! `ExpandSubShapes` and related helpers
//! (`STEPCAFControl_Reader.cxx:6074-6405`).

use std::collections::HashMap;

use occt_topo::topo_tools::ShapeMapKey;

use crate::if_select::Static;
use crate::xcaf_doc::{ShapeTool, XcafDocument};

use super::add_shape::ProductDefId;
use super::CafReader;

impl CafReader {
    /// `ExpandSubShapes` (`cxx:6162-6284`).
    ///
    /// Early-out mirrors `ReadSubshapeNames` static (`cxx:6173-6176`, default 0
    /// from `Controller.cxx:73`). When the static is on, the manifold-solid /
    /// shell expand that walks STEP `ShapeRepresentation` items is UNPORTED
    /// without typed StepShape entities + TransferBRep binders.
    pub fn expand_sub_shapes(
        &mut self,
        s_tool: &mut ShapeTool,
        doc: &mut XcafDocument,
        shape_pd_map: &HashMap<ShapeMapKey, ProductDefId>,
    ) {
        // `aStepModel->InternalParameters.ReadSubshapeNames` (`cxx:6173-6176`).
        let read_names = Static::ival("read.stepcaf.subshapes.name");
        if read_names == 0 {
            return;
        }

        if shape_pd_map.is_empty() {
            return;
        }

        for (_key, &_pd) in shape_pd_map {
            // UNPORTED: TypedSharings(PD, ShapeDefinitionRepresentation) ->
            // ShapeRepresentation items -> ManifoldSolidBrep / SBSM expand
            // (STEPCAFControl_Reader.cxx:6193-6280).
            //
            // Would call:
            //   SettleShapeData / ExpandManifoldSolidBrep / ExpandSBSM /
            //   ExpandShell (`cxx:6284-6405`).
            let _ = s_tool;
            let _ = doc;
            let _ = self;
            break;
        }
    }

    /// `SettleShapeData` (`cxx:6074-6158`).
    ///
    /// UNPORTED: RepresentationItem name + TransferBRep shape binder ->
    /// ShapeTool sub-label (STEPCAFControl_Reader.cxx:6074-6158).
    pub fn settle_shape_data(
        &mut self,
        _doc: &mut XcafDocument,
        _s_tool: &mut ShapeTool,
    ) -> Option<usize> {
        None
    }

    /// `ExpandManifoldSolidBrep` (`cxx:6284+`).
    ///
    /// UNPORTED without StepShape_ManifoldSolidBrep
    /// (STEPCAFControl_Reader.cxx:6284-6330).
    pub fn expand_manifold_solid_brep(
        &mut self,
        _doc: &mut XcafDocument,
        _s_tool: &mut ShapeTool,
        _root_lab: usize,
    ) {
    }

    /// `ExpandSBSM` (`cxx:6330+`).
    ///
    /// UNPORTED without StepShape_ShellBasedSurfaceModel
    /// (STEPCAFControl_Reader.cxx:6330-6365).
    pub fn expand_sbsm(
        &mut self,
        _doc: &mut XcafDocument,
        _s_tool: &mut ShapeTool,
        _root_lab: usize,
    ) {
    }

    /// `ExpandShell` (`cxx:6365-6405`).
    ///
    /// UNPORTED without StepShape_OpenShell / ClosedShell
    /// (STEPCAFControl_Reader.cxx:6365-6405).
    pub fn expand_shell(
        &mut self,
        _doc: &mut XcafDocument,
        _s_tool: &mut ShapeTool,
        _root_lab: usize,
    ) {
    }
}
