//! IGESSelect FileModifier / ModelModifier concretes (Activator cases 40-60).

use std::sync::Arc;

use crate::if_select::io::{
    ContextModif, ContextWrite, Dispatch, GeneralModifier, GeneralModifierState, Modifier,
};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::Selection;

/// `IGESSelect_FileModifier` — Perform on ContextWrite + writer handle.
pub trait FileModifier: GeneralModifier {
    fn perform_file(&self, ctx: &mut ContextWrite);
}

/// `IGESSelect_FloatFormat`.
pub struct FloatFormat {
    state: GeneralModifierState,
    zero_suppress: bool,
    main_form: String,
    form_range: String,
    range_min: f64,
    range_max: f64,
}

impl Default for FloatFormat {
    fn default() -> Self {
        Self::new()
    }
}

impl FloatFormat {
    pub fn new() -> Self {
        Self {
            state: GeneralModifierState::new(false),
            zero_suppress: true,
            main_form: "%E".to_string(),
            form_range: "%f".to_string(),
            range_min: 0.1,
            range_max: 1000.0,
        }
    }
    pub fn set_default(&mut self, digits: i32) {
        self.zero_suppress = true;
        if digits > 0 {
            self.main_form = format!("%.{digits}E");
            self.form_range = format!("%.{digits}f");
        } else {
            self.main_form = "%E".to_string();
            self.form_range = "%f".to_string();
        }
        self.range_min = 0.1;
        self.range_max = 1000.0;
    }
    pub fn set_zero_suppress(&mut self, mode: bool) {
        self.zero_suppress = mode;
    }
    pub fn set_format(&mut self, format: &str) {
        self.main_form = format.to_string();
    }
    pub fn set_format_for_range(&mut self, format: &str, rmin: f64, rmax: f64) {
        self.form_range = format.to_string();
        self.range_min = rmin;
        self.range_max = rmax;
    }
    pub fn state_mut(&mut self) -> &mut GeneralModifierState {
        &mut self.state
    }
}

impl GeneralModifier for FloatFormat {
    fn may_change_graph(&self) -> bool {
        self.state.may_change_graph()
    }
    fn dispatch(&self) -> Option<Arc<dyn Dispatch>> {
        self.state.dispatch()
    }
    fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool {
        self.state.applies(disp)
    }
    fn has_selection(&self) -> bool {
        self.state.has_selection()
    }
    fn selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.selection()
    }
    fn label(&self) -> String {
        let zs = if self.zero_suppress {
            " [ZeroSuppress]"
        } else {
            ""
        };
        let mut lab = format!("Float Format{zs} {}", self.main_form);
        if !self.form_range.is_empty() {
            lab.push_str(&format!(
                ", in range {}-{} {}",
                self.range_min, self.range_max, self.form_range
            ));
        }
        lab
    }
    fn is_model_modifier(&self) -> bool {
        false
    }
}

impl FileModifier for FloatFormat {
    fn perform_file(&self, _ctx: &mut ContextWrite) {
        // FloatWriter format apply UNPORTED without IGESWriter float state.
    }
}

macro_rules! simple_model_mod {
    ($name:ident, $label:literal) => {
        pub struct $name {
            state: GeneralModifierState,
        }
        impl Default for $name {
            fn default() -> Self {
                Self::new()
            }
        }
        impl $name {
            pub fn new() -> Self {
                Self {
                    state: GeneralModifierState::new(false),
                }
            }
            pub fn state_mut(&mut self) -> &mut GeneralModifierState {
                &mut self.state
            }
        }
        impl GeneralModifier for $name {
            fn may_change_graph(&self) -> bool {
                self.state.may_change_graph()
            }
            fn dispatch(&self) -> Option<Arc<dyn Dispatch>> {
                self.state.dispatch()
            }
            fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool {
                self.state.applies(disp)
            }
            fn has_selection(&self) -> bool {
                self.state.has_selection()
            }
            fn selection(&self) -> Option<Arc<dyn Selection>> {
                self.state.selection()
            }
            fn label(&self) -> String {
                $label.to_string()
            }
            fn is_model_modifier(&self) -> bool {
                true
            }
        }
        impl Modifier for $name {
            fn perform(
                &self,
                _ctx: &mut ContextModif,
                _target: &mut dyn InterfaceModel,
                _protocol: &dyn Protocol,
            ) {
                // Specific IGES model edit UNPORTED (directory/global section).
            }
        }
    };
}

simple_model_mod!(SetVersion5, "Set IGES Version to 5.1");
simple_model_mod!(UpdateCreationDate, "Update Creation Date");
simple_model_mod!(UpdateLastChange, "Update Last Change Date");
simple_model_mod!(UpdateFileName, "Update File Name");
simple_model_mod!(AutoCorrect, "AutoCorrect");
simple_model_mod!(ComputeStatus, "Compute Status");
simple_model_mod!(RebuildGroups, "Rebuild Groups");
simple_model_mod!(RebuildDrawings, "Rebuild Drawings");
simple_model_mod!(AddGroup, "Add Group");

/// `IGESSelect_SetGlobalParameter`.
pub struct SetGlobalParameter {
    state: GeneralModifierState,
    numpar: i32,
    value: String,
}

impl SetGlobalParameter {
    pub fn new(numpar: i32) -> Self {
        Self {
            state: GeneralModifierState::new(false),
            numpar,
            value: String::new(),
        }
    }
    pub fn set_value(&mut self, val: &str) {
        self.value = val.to_string();
    }
    pub fn state_mut(&mut self) -> &mut GeneralModifierState {
        &mut self.state
    }
}

impl GeneralModifier for SetGlobalParameter {
    fn may_change_graph(&self) -> bool {
        self.state.may_change_graph()
    }
    fn dispatch(&self) -> Option<Arc<dyn Dispatch>> {
        self.state.dispatch()
    }
    fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool {
        self.state.applies(disp)
    }
    fn has_selection(&self) -> bool {
        self.state.has_selection()
    }
    fn selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.selection()
    }
    fn label(&self) -> String {
        format!("Set Global Parameter {}", self.numpar)
    }
    fn is_model_modifier(&self) -> bool {
        true
    }
}

impl Modifier for SetGlobalParameter {
    fn perform(
        &self,
        _ctx: &mut ContextModif,
        _target: &mut dyn InterfaceModel,
        _protocol: &dyn Protocol,
    ) {
        let _ = (&self.value, self.numpar);
    }
}

/// `IGESSelect_SplineToBSpline`.
pub struct SplineToBSpline {
    state: GeneralModifierState,
    try_c2: bool,
}

impl SplineToBSpline {
    pub fn new(try_c2: bool) -> Self {
        Self {
            state: GeneralModifierState::new(true),
            try_c2,
        }
    }
    pub fn state_mut(&mut self) -> &mut GeneralModifierState {
        &mut self.state
    }
}

impl GeneralModifier for SplineToBSpline {
    fn may_change_graph(&self) -> bool {
        true
    }
    fn dispatch(&self) -> Option<Arc<dyn Dispatch>> {
        self.state.dispatch()
    }
    fn applies(&self, disp: &Arc<dyn Dispatch>) -> bool {
        self.state.applies(disp)
    }
    fn has_selection(&self) -> bool {
        self.state.has_selection()
    }
    fn selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.selection()
    }
    fn label(&self) -> String {
        if self.try_c2 {
            "Spline to BSpline (try C2)".to_string()
        } else {
            "Spline to BSpline".to_string()
        }
    }
    fn is_model_modifier(&self) -> bool {
        true
    }
}

impl Modifier for SplineToBSpline {
    fn perform(
        &self,
        _ctx: &mut ContextModif,
        _target: &mut dyn InterfaceModel,
        _protocol: &dyn Protocol,
    ) {
    }
}
