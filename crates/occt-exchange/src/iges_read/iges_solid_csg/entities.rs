//! `IGESSolid` CSG / constructive solid entity payloads (CN subset of Protocol).
//!
//! Analytic surfaces (190-198) and B-rep (186, 502-514) stay on the existing
//! `EntityData` / `igessolid` / `iges_surface_params` paths.

/// Protocol case numbers for the CSG subset (`IGESSolid_Protocol::TypeNumber`).
pub const CN_BLOCK: i32 = 1;
pub const CN_BOOLEAN_TREE: i32 = 2;
pub const CN_CONE_FRUSTUM: i32 = 3;
pub const CN_CYLINDER: i32 = 5;
pub const CN_ELLIPSOID: i32 = 8;
pub const CN_RIGHT_ANGULAR_WEDGE: i32 = 13;
pub const CN_SELECTED_COMPONENT: i32 = 14;
pub const CN_SOLID_ASSEMBLY: i32 = 16;
pub const CN_SOLID_INSTANCE: i32 = 17;
pub const CN_SOLID_OF_LINEAR_EXTRUSION: i32 = 18;
pub const CN_SOLID_OF_REVOLUTION: i32 = 19;
pub const CN_SPHERE: i32 = 20;
pub const CN_TORUS: i32 = 23;

/// CSG solid entity data selected by `IGESSolid_ReadWriteModule::CaseIGES`.
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) enum SolidCsgEntity {
    /// CN 1, type 150. `IGESSolid_ToolBlock`.
    Block {
        size: [f64; 3],
        corner: [f64; 3],
        x_axis: [f64; 3],
        z_axis: [f64; 3],
    },
    /// CN 2, type 180. `IGESSolid_ToolBooleanTree`.
    BooleanTree {
        /// Parallel to `operations`; `Some` means this slot is an operand
        /// (`IGESSolid_BooleanTree::IsOperand`).
        operands: Vec<Option<usize>>,
        operations: Vec<i32>,
    },
    /// CN 3, type 156. `IGESSolid_ToolConeFrustum`.
    ConeFrustum {
        height: f64,
        larger_radius: f64,
        smaller_radius: f64,
        center: [f64; 3],
        axis: [f64; 3],
    },
    /// CN 5, type 154. `IGESSolid_ToolCylinder`.
    Cylinder {
        height: f64,
        radius: f64,
        center: [f64; 3],
        axis: [f64; 3],
    },
    /// CN 8, type 168. `IGESSolid_ToolEllipsoid`.
    Ellipsoid {
        size: [f64; 3],
        center: [f64; 3],
        x_axis: [f64; 3],
        z_axis: [f64; 3],
    },
    /// CN 13, type 152. `IGESSolid_ToolRightAngularWedge`.
    RightAngularWedge {
        size: [f64; 3],
        low_x: f64,
        corner: [f64; 3],
        x_axis: [f64; 3],
        z_axis: [f64; 3],
    },
    /// CN 14, type 182. `IGESSolid_ToolSelectedComponent`.
    SelectedComponent {
        boolean_tree: Option<usize>,
        select_point: [f64; 3],
    },
    /// CN 16, type 184. `IGESSolid_ToolSolidAssembly`.
    SolidAssembly {
        items: Vec<Option<usize>>,
        matrices: Vec<Option<usize>>,
    },
    /// CN 17, type 430. `IGESSolid_ToolSolidInstance`.
    SolidInstance { entity: Option<usize> },
    /// CN 18, type 164. `IGESSolid_ToolSolidOfLinearExtrusion`.
    SolidOfLinearExtrusion {
        curve: Option<usize>,
        length: f64,
        direction: [f64; 3],
    },
    /// CN 19, type 162. `IGESSolid_ToolSolidOfRevolution`.
    SolidOfRevolution {
        curve: Option<usize>,
        fraction: f64,
        axis_point: [f64; 3],
        axis: [f64; 3],
    },
    /// CN 20, type 158. `IGESSolid_ToolSphere`.
    Sphere {
        radius: f64,
        center: [f64; 3],
    },
    /// CN 23, type 160. `IGESSolid_ToolTorus`.
    Torus {
        major_radius: f64,
        disc_radius: f64,
        center: [f64; 3],
        axis: [f64; 3],
    },
}

impl SolidCsgEntity {
    #[allow(dead_code)]
    pub fn case_number(&self) -> i32 {
        match self {
            Self::Block { .. } => CN_BLOCK,
            Self::BooleanTree { .. } => CN_BOOLEAN_TREE,
            Self::ConeFrustum { .. } => CN_CONE_FRUSTUM,
            Self::Cylinder { .. } => CN_CYLINDER,
            Self::Ellipsoid { .. } => CN_ELLIPSOID,
            Self::RightAngularWedge { .. } => CN_RIGHT_ANGULAR_WEDGE,
            Self::SelectedComponent { .. } => CN_SELECTED_COMPONENT,
            Self::SolidAssembly { .. } => CN_SOLID_ASSEMBLY,
            Self::SolidInstance { .. } => CN_SOLID_INSTANCE,
            Self::SolidOfLinearExtrusion { .. } => CN_SOLID_OF_LINEAR_EXTRUSION,
            Self::SolidOfRevolution { .. } => CN_SOLID_OF_REVOLUTION,
            Self::Sphere { .. } => CN_SPHERE,
            Self::Torus { .. } => CN_TORUS,
        }
    }
}

/// `IGESSolid_*::OwnShared` pointer targets for the CSG subset.
pub(in crate::iges_read) fn solid_csg_pointer_targets(data: &SolidCsgEntity) -> Vec<usize> {
    let mut v = Vec::new();
    match data {
        SolidCsgEntity::Block { .. }
        | SolidCsgEntity::ConeFrustum { .. }
        | SolidCsgEntity::Cylinder { .. }
        | SolidCsgEntity::Ellipsoid { .. }
        | SolidCsgEntity::RightAngularWedge { .. }
        | SolidCsgEntity::Sphere { .. }
        | SolidCsgEntity::Torus { .. } => {}
        SolidCsgEntity::BooleanTree { operands, .. } => {
            for o in operands.iter().flatten() {
                v.push(*o);
            }
        }
        SolidCsgEntity::SelectedComponent { boolean_tree, .. } => {
            push_opt(&mut v, *boolean_tree);
        }
        SolidCsgEntity::SolidAssembly { items, matrices } => {
            for i in items.iter().flatten() {
                v.push(*i);
            }
            for m in matrices.iter().flatten() {
                v.push(*m);
            }
        }
        SolidCsgEntity::SolidInstance { entity } => {
            push_opt(&mut v, *entity);
        }
        SolidCsgEntity::SolidOfLinearExtrusion { curve, .. }
        | SolidCsgEntity::SolidOfRevolution { curve, .. } => {
            push_opt(&mut v, *curve);
        }
    }
    v
}

fn push_opt(v: &mut Vec<usize>, o: Option<usize>) {
    if let Some(i) = o {
        v.push(i);
    }
}
