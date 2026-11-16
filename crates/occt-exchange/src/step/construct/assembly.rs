//! `STEPConstruct_Assembly` (`STEPConstruct_Assembly.cxx`).
//!
//! Builds CDSR / NAUO / SRRWT placement graphs and checks SRR vs NAUO
//! orientation against the Interface Graph.

use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::interface::ModelEntity;

/// Draft transform for axis-placement assembly links.
#[derive(Debug, Clone)]
pub enum AssemblyTransform {
    /// ItemDefinedTransformation(Ax0, AxLoc).
    AxisPair { ax0: usize, ax_loc: usize },
    /// CartesianTransformationOperator3d entity id.
    Cartesian(usize),
}

/// `STEPConstruct_Assembly` write helper.
#[derive(Clone, Default)]
pub struct Assembly {
    sdr: Option<usize>,
    sdr0: Option<usize>,
    sr: Option<usize>,
    sr0: Option<usize>,
    ax0: Option<usize>,
    loc: Option<usize>,
    trsf_op: Option<usize>,
    is_cartesian: bool,
    /// Result CDSR entity draft.
    val: Option<ModelEntity>,
    nauo_id: i32,
}

impl Assembly {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Init(SDR, SDR0, Ax0, AxLoc)` (`cxx:45-58`).
    pub fn init_axes(&mut self, sdr: usize, sdr0: usize, ax0: usize, ax_loc: usize) {
        self.sdr = Some(sdr);
        self.sdr0 = Some(sdr0);
        self.sr = Some(sdr);
        self.sr0 = Some(sdr0);
        self.ax0 = Some(ax0);
        self.loc = Some(ax_loc);
        self.trsf_op = None;
        self.is_cartesian = false;
        self.val = None;
    }

    /// `Init(SDR, SDR0, CartesianTrsf)` (`cxx:62-74`).
    pub fn init_cartesian(&mut self, sdr: usize, sdr0: usize, trsf_op: usize) {
        self.sdr = Some(sdr);
        self.sdr0 = Some(sdr0);
        self.sr = Some(sdr);
        self.sr0 = Some(sdr0);
        self.ax0 = None;
        self.loc = None;
        self.trsf_op = Some(trsf_op);
        self.is_cartesian = true;
        self.val = None;
    }

    /// `MakeRelationship` (`cxx:85-143`) — emit CDSR draft.
    pub fn make_relationship(&mut self) {
        self.nauo_id += 1;
        let sdr = self.sdr.unwrap_or(0);
        let sdr0 = self.sdr0.unwrap_or(0);
        let trsf = if self.is_cartesian {
            AssemblyTransform::Cartesian(self.trsf_op.unwrap_or(0))
        } else {
            AssemblyTransform::AxisPair {
                ax0: self.ax0.unwrap_or(0),
                ax_loc: self.loc.unwrap_or(0),
            }
        };
        let handle = Arc::new(AssemblyLinkDraft {
            nauo_id: self.nauo_id,
            relating_pd: sdr0,
            related_pd: sdr,
            trsf,
        });
        self.val = Some(ModelEntity::new(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
            handle,
        ));
    }

    /// OwnParams body for the complex SRRWT instance (`MakeRelationship` cxx).
    ///
    /// Layout matches `read_assembly::representation_relationship` members:
    /// `REPRESENTATION_RELATIONSHIP` ∧ `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION`
    /// ∧ `SHAPE_REPRESENTATION_RELATIONSHIP`.
    pub fn format_srrwt_complex(rep1: i32, rep2: i32, idt: i32) -> String {
        format_srrwt_complex(rep1, rep2, idt)
    }

    /// `ItemValue` (`cxx:147-154`).
    pub fn item_value(&self) -> Option<&ModelEntity> {
        self.val.as_ref()
    }

    pub fn item_location(&self) -> Option<usize> {
        self.loc
    }

    pub fn nauo_id(&self) -> i32 {
        self.nauo_id
    }

    /// `CheckSRRReversesNAUO` (`cxx:180-276`).
    ///
    /// `cdsr` is the CDSR entity id; `nauo_related` / `nauo_relating` are the
    /// NAUO product-definition ends; `rep1` / `rep2` are SRRWT representation
    /// ends. Graph sharings locate SDRs whose UsedRepresentation matches each
    /// rep, then compare their ProductDefinitions to the NAUO ends.
    pub fn check_srr_reverses_nauo(
        graph: &GraphView,
        cdsr: EntityId,
        nauo_related: EntityId,
        nauo_relating: EntityId,
        rep1: EntityId,
        rep2: EntityId,
    ) -> bool {
        let _ = cdsr;
        if rep1 <= 0 || rep2 <= 0 {
            return false;
        }
        let pd1 = pd_for_rep(graph, rep1);
        let pd2 = pd_for_rep(graph, rep2);

        if pd1 == Some(nauo_related) && pd2 == Some(nauo_relating) {
            return false;
        }
        if pd2 == Some(nauo_related) && pd1 == Some(nauo_relating) {
            return true;
        }
        if pd2 == Some(nauo_related) || pd1 == Some(nauo_relating) {
            return true;
        }
        false
    }
}

/// Internal draft payload for CDSR `ModelEntity` handle.
#[derive(Debug, Clone)]
pub struct AssemblyLinkDraft {
    pub nauo_id: i32,
    pub relating_pd: usize,
    pub related_pd: usize,
    pub trsf: AssemblyTransform,
}

/// Complex AND-instance body for SRR with transformation (`MakeRelationship`).
///
/// `rep1` / `rep2` are ShapeRepresentation entity numbers; `idt` is the
/// `ITEM_DEFINED_TRANSFORMATION` or `CARTESIAN_TRANSFORMATION_OPERATOR_3D` id.
pub fn format_srrwt_complex(rep1: i32, rep2: i32, idt: i32) -> String {
    format!(
        "(REPRESENTATION_RELATIONSHIP('','',#{rep1},#{rep2}) \
         REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{idt}) \
         SHAPE_REPRESENTATION_RELATIONSHIP())"
    )
}

fn pd_for_rep(graph: &GraphView, rep: EntityId) -> Option<EntityId> {
    let model = graph.model();
    let mut sharings = graph.sharings(rep);
    sharings.start();
    while sharings.more() {
        let ent = sharings.value();
        let ty = model.type_name(ent).to_ascii_uppercase();
        if ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
            // Shared list of SDR should include the PropertyDefinition / PD chain
            // via fill_shared; take first PRODUCT_DEFINITION among shareds.
            let mut shareds = graph.shareds(ent);
            shareds.start();
            while shareds.more() {
                let s = shareds.value();
                let sty = model.type_name(s).to_ascii_uppercase();
                if sty.contains("PRODUCT_DEFINITION")
                    && !sty.contains("SHAPE")
                    && !sty.contains("RELATIONSHIP")
                {
                    return Some(s);
                }
                // One more hop through PropertyDefinition.
                if sty.contains("PROPERTY_DEFINITION") || sty.contains("PRODUCT_DEFINITION_SHAPE") {
                    let mut inner = graph.shareds(s);
                    inner.start();
                    while inner.more() {
                        let p = inner.value();
                        let pty = model.type_name(p).to_ascii_uppercase();
                        if pty.contains("PRODUCT_DEFINITION")
                            && !pty.contains("SHAPE")
                            && !pty.contains("RELATIONSHIP")
                        {
                            return Some(p);
                        }
                        inner.next();
                    }
                }
                shareds.next();
            }
        }
        sharings.next();
    }
    None
}
