//! `IGESDimen_*` entity own-parameter payloads.
//!
//! Case numbers match `IGESDimen_Protocol::TypeNumber` /
//! `IGESDimen_ReadWriteModule::CaseIGES`.

/// One string row of `IGESDimen_GeneralNote` (`ToolGeneralNote.cxx:87-194`).
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) struct GeneralNoteString {
    pub nb_chars: i32,
    pub box_width: f64,
    pub box_height: f64,
    pub font_code: i32,
    pub font_entity: Option<usize>,
    pub slant_angle: f64,
    pub rotation_angle: f64,
    pub mirror_flag: i32,
    pub rotate_flag: i32,
    pub start_point: [f64; 3],
    pub text: String,
}

/// One string row of `IGESDimen_NewGeneralNote` (`ToolNewGeneralNote.cxx:117-289`).
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) struct NewGeneralNoteString {
    pub char_display: i32,
    pub char_width: f64,
    pub char_height: f64,
    pub inter_char_space: f64,
    pub interline_space: f64,
    pub font_style: i32,
    pub char_angle: f64,
    pub control_code: String,
    pub nb_chars: i32,
    pub box_width: f64,
    pub box_height: f64,
    pub char_set_code: i32,
    pub char_set_entity: Option<usize>,
    pub slant_angle: f64,
    pub rotation_angle: f64,
    pub mirror_flag: i32,
    pub rotate_flag: i32,
    pub start_point: [f64; 3],
    pub text: String,
}

/// One supplementary note triple of `IGESDimen_DimensionDisplayData`.
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) struct DisplayNoteTriple {
    pub note: i32,
    pub start_index: i32,
    pub end_index: i32,
}

/// One geometry row of `IGESDimen_NewDimensionedGeometry`.
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) struct NewDimGeomItem {
    pub geometry: Option<usize>,
    pub location_flag: i32,
    pub point: [f64; 3],
}

/// `IGESDimen` entity data selected by `CaseIGES` CN 1..23.
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(in crate::iges_read) enum DimenEntity {
    /// CN 1, type 202. `IGESDimen_ToolAngularDimension`.
    AngularDimension {
        note: Option<usize>,
        first_witness: Option<usize>,
        second_witness: Option<usize>,
        vertex: [f64; 2],
        radius: f64,
        first_leader: Option<usize>,
        second_leader: Option<usize>,
    },
    /// CN 2, type 406 form 31. `IGESDimen_ToolBasicDimension`.
    BasicDimension {
        nb_prop_val: i32,
        lower_left: [f64; 2],
        lower_right: [f64; 2],
        upper_right: [f64; 2],
        upper_left: [f64; 2],
    },
    /// CN 3, type 106 form 20/21. `IGESDimen_ToolCenterLine`.
    CenterLine {
        datatype: i32,
        z_displacement: f64,
        points: Vec<[f64; 2]>,
    },
    /// CN 4, type 204. `IGESDimen_ToolCurveDimension`.
    CurveDimension {
        note: Option<usize>,
        first_curve: Option<usize>,
        second_curve: Option<usize>,
        first_leader: Option<usize>,
        second_leader: Option<usize>,
        first_witness: Option<usize>,
        second_witness: Option<usize>,
    },
    /// CN 5, type 206. `IGESDimen_ToolDiameterDimension`.
    DiameterDimension {
        note: Option<usize>,
        first_leader: Option<usize>,
        second_leader: Option<usize>,
        center: [f64; 2],
    },
    /// CN 6, type 406 form 30. `IGESDimen_ToolDimensionDisplayData`.
    DimensionDisplayData {
        nb_props: i32,
        dim_type: i32,
        label_pos: i32,
        char_set: i32,
        l_string: String,
        deci_symb: i32,
        wit_line_ang: f64,
        text_align: i32,
        text_level: i32,
        text_place: i32,
        arr_head_orient: i32,
        init_val: f64,
        notes: Vec<DisplayNoteTriple>,
    },
    /// CN 7, type 406 form 29. `IGESDimen_ToolDimensionTolerance`.
    DimensionTolerance {
        nb_props: i32,
        second_tol_flag: i32,
        tol_type: i32,
        tol_place_flag: i32,
        upper_tol: f64,
        lower_tol: f64,
        sign_sup_flag: bool,
        frac_flag: i32,
        precision: i32,
    },
    /// CN 8, type 406 form 28. `IGESDimen_ToolDimensionUnits`.
    DimensionUnits {
        nb_props: i32,
        second_dimen_pos: i32,
        units_indic: i32,
        char_set: i32,
        format_string: String,
        frac_flag: i32,
        precision: i32,
    },
    /// CN 9, type 402 form 13. `IGESDimen_ToolDimensionedGeometry`.
    DimensionedGeometry {
        nb_dimen: i32,
        dimension: Option<usize>,
        geometries: Vec<Option<usize>>,
    },
    /// CN 10, type 208. `IGESDimen_ToolFlagNote`.
    FlagNote {
        lower_left: [f64; 3],
        angle: f64,
        note: Option<usize>,
        leaders: Vec<Option<usize>>,
    },
    /// CN 11, type 210. `IGESDimen_ToolGeneralLabel`.
    GeneralLabel {
        note: Option<usize>,
        leaders: Vec<Option<usize>>,
    },
    /// CN 12, type 212. `IGESDimen_ToolGeneralNote`.
    GeneralNote { strings: Vec<GeneralNoteString> },
    /// CN 13, type 228. `IGESDimen_ToolGeneralSymbol`.
    GeneralSymbol {
        note: Option<usize>,
        geoms: Vec<Option<usize>>,
        leaders: Vec<Option<usize>>,
    },
    /// CN 14, type 214. `IGESDimen_ToolLeaderArrow`.
    LeaderArrow {
        arrow_head_height: f64,
        arrow_head_width: f64,
        z_depth: f64,
        arrow_head: [f64; 2],
        segment_tails: Vec<[f64; 2]>,
    },
    /// CN 15, type 216. `IGESDimen_ToolLinearDimension`.
    LinearDimension {
        note: Option<usize>,
        first_leader: Option<usize>,
        second_leader: Option<usize>,
        first_witness: Option<usize>,
        second_witness: Option<usize>,
    },
    /// CN 16, type 402 form 21. `IGESDimen_ToolNewDimensionedGeometry`.
    NewDimensionedGeometry {
        nb_dimens: i32,
        dimension: Option<usize>,
        dim_orient_flag: i32,
        angle: f64,
        items: Vec<NewDimGeomItem>,
    },
    /// CN 17, type 213. `IGESDimen_ToolNewGeneralNote`.
    NewGeneralNote {
        width: f64,
        height: f64,
        justify_code: i32,
        area_loc: [f64; 3],
        area_rotation_angle: f64,
        base_line_pos: [f64; 3],
        normal_interline_space: f64,
        strings: Vec<NewGeneralNoteString>,
    },
    /// CN 18, type 218. `IGESDimen_ToolOrdinateDimension`.
    /// Form 0 stores one of witness/leader; `IsKind` discrimination needs the
    /// model and is deferred (pointer kept in `witness` when form is 0).
    OrdinateDimension {
        note: Option<usize>,
        form: i32,
        is_line: bool,
        witness: Option<usize>,
        leader: Option<usize>,
    },
    /// CN 19, type 220. `IGESDimen_ToolPointDimension`.
    PointDimension {
        note: Option<usize>,
        leader: Option<usize>,
        geom: Option<usize>,
    },
    /// CN 20, type 222. `IGESDimen_ToolRadiusDimension`.
    RadiusDimension {
        note: Option<usize>,
        leader: Option<usize>,
        arc_center: [f64; 2],
        leader2: Option<usize>,
    },
    /// CN 21, type 106 form 31..39. `IGESDimen_ToolSection`.
    Section {
        datatype: i32,
        z_displacement: f64,
        points: Vec<[f64; 2]>,
    },
    /// CN 22, type 230. `IGESDimen_ToolSectionedArea`.
    SectionedArea {
        exterior: Option<usize>,
        pattern: i32,
        passing_point: [f64; 3],
        distance: f64,
        angle: f64,
        islands: Vec<Option<usize>>,
    },
    /// CN 23, type 106 form 40. `IGESDimen_ToolWitnessLine`.
    WitnessLine {
        datatype: i32,
        z_displacement: f64,
        points: Vec<[f64; 2]>,
    },
}

/// `IGESDimen_*::OwnShared` pointer targets for reachability.
pub(in crate::iges_read) fn dimen_pointer_targets(data: &DimenEntity) -> Vec<usize> {
    let mut v = Vec::new();
    match data {
        DimenEntity::AngularDimension {
            note,
            first_witness,
            second_witness,
            first_leader,
            second_leader,
            ..
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *first_witness);
            push_opt(&mut v, *second_witness);
            push_opt(&mut v, *first_leader);
            push_opt(&mut v, *second_leader);
        }
        DimenEntity::BasicDimension { .. }
        | DimenEntity::CenterLine { .. }
        | DimenEntity::DimensionDisplayData { .. }
        | DimenEntity::DimensionTolerance { .. }
        | DimenEntity::DimensionUnits { .. }
        | DimenEntity::LeaderArrow { .. }
        | DimenEntity::Section { .. }
        | DimenEntity::WitnessLine { .. } => {}
        DimenEntity::CurveDimension {
            note,
            first_curve,
            second_curve,
            first_leader,
            second_leader,
            first_witness,
            second_witness,
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *first_curve);
            push_opt(&mut v, *second_curve);
            push_opt(&mut v, *first_leader);
            push_opt(&mut v, *second_leader);
            push_opt(&mut v, *first_witness);
            push_opt(&mut v, *second_witness);
        }
        DimenEntity::DiameterDimension {
            note,
            first_leader,
            second_leader,
            ..
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *first_leader);
            push_opt(&mut v, *second_leader);
        }
        DimenEntity::DimensionedGeometry {
            dimension,
            geometries,
            ..
        } => {
            push_opt(&mut v, *dimension);
            for g in geometries {
                push_opt(&mut v, *g);
            }
        }
        DimenEntity::FlagNote { note, leaders, .. } => {
            push_opt(&mut v, *note);
            for l in leaders {
                push_opt(&mut v, *l);
            }
        }
        DimenEntity::GeneralLabel { note, leaders } => {
            push_opt(&mut v, *note);
            for l in leaders {
                push_opt(&mut v, *l);
            }
        }
        DimenEntity::GeneralNote { strings } => {
            for s in strings {
                push_opt(&mut v, s.font_entity);
            }
        }
        DimenEntity::GeneralSymbol {
            note,
            geoms,
            leaders,
        } => {
            push_opt(&mut v, *note);
            for g in geoms {
                push_opt(&mut v, *g);
            }
            for l in leaders {
                push_opt(&mut v, *l);
            }
        }
        DimenEntity::LinearDimension {
            note,
            first_leader,
            second_leader,
            first_witness,
            second_witness,
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *first_leader);
            push_opt(&mut v, *second_leader);
            push_opt(&mut v, *first_witness);
            push_opt(&mut v, *second_witness);
        }
        DimenEntity::NewDimensionedGeometry {
            dimension, items, ..
        } => {
            push_opt(&mut v, *dimension);
            for item in items {
                push_opt(&mut v, item.geometry);
            }
        }
        DimenEntity::NewGeneralNote { strings, .. } => {
            for s in strings {
                push_opt(&mut v, s.char_set_entity);
            }
        }
        DimenEntity::OrdinateDimension {
            note,
            witness,
            leader,
            ..
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *witness);
            push_opt(&mut v, *leader);
        }
        DimenEntity::PointDimension { note, leader, geom } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *leader);
            push_opt(&mut v, *geom);
        }
        DimenEntity::RadiusDimension {
            note,
            leader,
            leader2,
            ..
        } => {
            push_opt(&mut v, *note);
            push_opt(&mut v, *leader);
            push_opt(&mut v, *leader2);
        }
        DimenEntity::SectionedArea {
            exterior, islands, ..
        } => {
            push_opt(&mut v, *exterior);
            for i in islands {
                push_opt(&mut v, *i);
            }
        }
    }
    v
}

fn push_opt(v: &mut Vec<usize>, o: Option<usize>) {
    if let Some(i) = o {
        v.push(i);
    }
}
