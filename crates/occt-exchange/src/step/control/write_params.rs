//! Write-side `StepData_StepModel` / `DESTEP_Parameters` stand-ins used by
//! `STEPControl_ActorWrite` (`STEPControl_ActorWrite.cxx`).

use crate::if_select::interface::Static;

/// Local length / angle factors (`StepData_Factors`).
#[derive(Debug, Clone, Copy)]
pub struct StepDataFactors {
    pub length_factor: f64,
    pub plane_angle_factor: f64,
    pub solid_angle_factor: f64,
    /// `myCascadeUnit` (`StepData_Factors.cxx:24`, `SetCascadeUnit` / `CascadeUnit`).
    pub cascade_unit: f64,
}

impl Default for StepDataFactors {
    fn default() -> Self {
        Self {
            length_factor: 1.0,
            plane_angle_factor: 1.0,
            solid_angle_factor: 1.0,
            cascade_unit: 1.0,
        }
    }
}

impl StepDataFactors {
    /// Construct with factors; cascade defaults to 1.0 (`StepData_Factors` ctor).
    pub fn initialize(length: f64, plane_angle: f64, solid_angle: f64) -> Self {
        Self {
            length_factor: length,
            plane_angle_factor: plane_angle,
            solid_angle_factor: solid_angle,
            cascade_unit: 1.0,
        }
    }

    /// `InitializeFactors` (`StepData_Factors.cxx:30-39`) — does not touch CascadeUnit.
    pub fn initialize_factors(&mut self, length: f64, plane_angle: f64, solid_angle: f64) {
        self.length_factor = length;
        self.plane_angle_factor = plane_angle;
        self.solid_angle_factor = solid_angle;
    }

    /// `SetCascadeUnit` (`StepData_Factors.cxx:78-81`).
    pub fn set_cascade_unit(&mut self, unit: f64) {
        self.cascade_unit = unit;
    }

    /// `CascadeUnit` (`StepData_Factors.cxx:85-88`).
    pub fn cascade_unit(&self) -> f64 {
        self.cascade_unit
    }

    /// `FactorRadianDegree` (`StepData_Factors.cxx:64-67`) — `1 / PlaneAngleFactor`
    /// after `InitializeFactors` (`cxx:37`).
    pub fn factor_radian_degree(&self) -> f64 {
        let a = self.plane_angle_factor;
        if a == 0.0 {
            1.0
        } else {
            1.0 / a
        }
    }

    /// `FactorDegreeRadian` (`StepData_Factors.cxx:71-74`) — `PlaneAngleFactor`.
    pub fn factor_degree_radian(&self) -> f64 {
        self.plane_angle_factor
    }
}

/// Internal write parameters read from Interface_Static (model InternalParameters).
#[derive(Debug, Clone)]
pub struct StepWriteParams {
    pub write_schema: i32,
    pub write_assembly: i32,
    pub write_vertex_mode: i32,
    pub write_nonmanifold: i32,
    pub write_precision_mode: i32,
    pub write_precision_val: f64,
    pub write_surface_curve_mode: i32,
    /// `DESTEP_Parameters::ReadSurfaceCurveMode` / `read.surfacecurve.mode`
    /// (`TranslateCompositeCurve.cxx:106-110`, `TranslateEdgeLoop.cxx:233`).
    /// `-3` = 3DUse_Forced (disable SurfMode pcurves);
    /// `3` = 3DUse_Preferred (EdgeLoop ignores file pcurves);
    /// `2` / `-2` = 2DUse_Preferred / Forced (EdgeLoop takes file pcurves).
    pub read_surface_curve_mode: i32,
    pub write_scaling_trsf: bool,
    pub write_product_name: String,
    pub angle_unit: i32,
    pub read_max_precision_val: f64,
    pub local_length_unit: f64,
    pub write_length_unit: f64,
    /// `DESTEP_Parameters::WriteUnit` / `write.step.unit` enum
    /// (`STEPControl_Controller.cxx:151-164`): 1=INCH .. 11=UIN, default 2=MM.
    pub write_unit: i32,
    pub unit_initialized: bool,
}

impl Default for StepWriteParams {
    fn default() -> Self {
        Self {
            write_schema: 4, // AP214IS
            write_assembly: 2, // Auto
            write_vertex_mode: 0,
            write_nonmanifold: 0,
            write_precision_mode: 0,
            write_precision_val: 1.0e-4,
            write_surface_curve_mode: 1,
            read_surface_curve_mode: 0,
            write_scaling_trsf: false,
            write_product_name: String::new(),
            angle_unit: 0,
            read_max_precision_val: 1.0,
            local_length_unit: 1.0,
            write_length_unit: 1.0,
            write_unit: 2, // MM
            unit_initialized: false,
        }
    }
}

/// `StepData_StepModel::WriteLengthUnit` map (`StepData_StepModel.cxx:281-311`)
/// and `STEPConstruct_UnitContext::Init` scale (`cxx:81-122`): millimetres per
/// STEP length unit.
pub fn write_unit_length_mm(write_unit: i32) -> f64 {
    match write_unit {
        1 => 25.4,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1_000_000.0,
        8 => 0.0254,
        9 => 0.001,
        10 => 10.0,
        11 => 0.0000254,
        // 2 = MM (default); 0 / 3 / unknown → MM
        _ => 1.0,
    }
}

/// Parse `write.step.unit` cval / ival (`STEPControl_Controller.cxx:151-164`).
pub fn write_unit_from_statics() -> i32 {
    let c = Static::cval("write.step.unit");
    match c.to_ascii_uppercase().as_str() {
        "INCH" => 1,
        "MM" | "" => 2,
        "FT" => 4,
        "MI" => 5,
        "M" => 6,
        "KM" => 7,
        "MIL" => 8,
        "UM" => 9,
        "CM" => 10,
        "UIN" => 11,
        _ => {
            let v = Static::ival("write.step.unit");
            if (1..=11).contains(&v) && v != 3 {
                v
            } else {
                2
            }
        }
    }
}

impl StepWriteParams {
    /// Load from Interface_Static names used by STEPControl_Controller.
    pub fn from_statics() -> Self {
        let mut p = Self::default();
        // write.step.schema enum: AP214CD=1 .. AP242DIS=5; default AP214IS=4
        let schema = Static::cval("write.step.schema");
        p.write_schema = match schema.to_ascii_uppercase().as_str() {
            "AP214CD" => 1,
            "AP214DIS" => 2,
            "AP203" => 3,
            "AP214IS" | "" => 4,
            "AP242DIS" => 5,
            _ => Static::ival("write.step.schema").max(1),
        };
        let asm = Static::cval("write.step.assembly");
        p.write_assembly = match asm.to_ascii_uppercase().as_str() {
            "OFF" => 0,
            "ON" => 1,
            "AUTO" | "" => 2,
            _ => Static::ival("write.step.assembly"),
        };
        p.write_vertex_mode = Static::ival("write.step.vertex.mode");
        p.write_nonmanifold = Static::ival("write.step.nonmanifold");
        // `write.precision.mode` keeps `DESTEP_Parameters::WriteMode_PrecisionMode`
        // verbatim: 0 = Average is the OCCT default, 2 = Session.
        p.write_precision_mode = Static::ival("write.precision.mode");
        let pv = Static::rval("write.precision.val");
        if pv > 0.0 {
            p.write_precision_val = pv;
        }
        p.write_surface_curve_mode = Static::ival("write.surfacecurve.mode");
        p.read_surface_curve_mode = Static::ival("read.surfacecurve.mode");
        p.write_unit = write_unit_from_statics();
        p.write_length_unit = write_unit_length_mm(p.write_unit);
        p.write_scaling_trsf = Static::cval("write.step.scaling.trsf").eq_ignore_ascii_case("ON");
        p.write_product_name = Static::cval("write.step.product.name");
        let ang = Static::cval("step.angleunit.mode");
        p.angle_unit = match ang.to_ascii_uppercase().as_str() {
            "RAD" => 1,
            "DEG" => 2,
            _ => 0, // File
        };
        let rmax = Static::rval("read.maxprecision.val");
        if rmax > 0.0 {
            p.read_max_precision_val = rmax;
        }
        p
    }
}

/// Lightweight STEP model handle held on FinderProcess for ActorWrite.
#[derive(Debug, Clone, Default)]
pub struct StepModelHandle {
    pub params: StepWriteParams,
}

impl StepModelHandle {
    pub fn new() -> Self {
        Self {
            params: StepWriteParams::from_statics(),
        }
    }

    pub fn is_initialized_unit(&self) -> bool {
        self.params.unit_initialized
    }

    pub fn set_local_length_unit(&mut self, u: f64) {
        self.params.local_length_unit = u;
        self.params.unit_initialized = true;
    }

    pub fn write_length_unit(&self) -> f64 {
        self.params.write_length_unit
    }

    pub fn local_length_unit(&self) -> f64 {
        self.params.local_length_unit
    }
}
