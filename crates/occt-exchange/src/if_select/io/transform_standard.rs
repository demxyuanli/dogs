//! `IFSelect_TransformStandard` (`IFSelect_TransformStandard.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::Selection;

use super::context_modif::ContextModif;
use super::copy_tool::CopyTool;
use super::modifier::Modifier;
use super::transformer::Transformer;

/// `IFSelect_TransformStandard`.
pub struct TransformStandard {
    copy: bool,
    selection: Option<Arc<dyn Selection>>,
    modifiers: Vec<Arc<dyn Modifier>>,
    /// Last Perform copy map for `Updated`.
    last_map: Option<CopyTool>,
}

impl Default for TransformStandard {
    fn default() -> Self {
        Self::new()
    }
}

impl TransformStandard {
    /// Ctor (`cxx:38-41`) — copy option defaults true.
    pub fn new() -> Self {
        Self {
            copy: true,
            selection: None,
            modifiers: Vec::new(),
            last_map: None,
        }
    }

    pub fn set_copy_option(&mut self, option: bool) {
        self.copy = option;
    }

    pub fn copy_option(&self) -> bool {
        self.copy
    }

    pub fn set_selection(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.selection = sel;
    }

    pub fn selection(&self) -> Option<Arc<dyn Selection>> {
        self.selection.clone()
    }

    pub fn nb_modifiers(&self) -> i32 {
        self.modifiers.len() as i32
    }

    pub fn modifier(&self, num: i32) -> Option<Arc<dyn Modifier>> {
        if num <= 0 || num as usize > self.modifiers.len() {
            return None;
        }
        Some(self.modifiers[(num as usize) - 1].clone())
    }

    pub fn modifier_rank(&self, modif: &Arc<dyn Modifier>) -> i32 {
        for (i, m) in self.modifiers.iter().enumerate().rev() {
            if Arc::ptr_eq(m, modif) {
                return (i + 1) as i32;
            }
        }
        0
    }

    pub fn add_modifier(&mut self, modif: Arc<dyn Modifier>, atnum: i32) -> bool {
        if atnum < 0 || atnum as usize > self.modifiers.len() {
            return false;
        }
        if atnum == 0 {
            self.modifiers.push(modif);
        } else {
            self.modifiers.insert((atnum as usize) - 1, modif);
        }
        true
    }

    pub fn remove_modifier_at(&mut self, num: i32) -> bool {
        if num <= 0 || num as usize > self.modifiers.len() {
            return false;
        }
        self.modifiers.remove((num as usize) - 1);
        true
    }

    pub fn remove_modifier(&mut self, modif: &Arc<dyn Modifier>) -> bool {
        let num = self.modifier_rank(modif);
        self.remove_modifier_at(num)
    }

    /// `StandardCopy` (`cxx:140-156`) — identity bind + keep original model.
    ///
    /// UNPORTED: NewEmptyModel + TransferEntity + FillModel without CopyTool
    /// entity transfer (`TransformStandard.cxx:145-155`).
    pub fn standard_copy(&self, g: &GraphView, tc: &mut CopyTool) -> Arc<dyn InterfaceModel> {
        let original = g.model().clone();
        tc.clear();
        let nb = g.size();
        for i in 1..=nb {
            tc.bind(i, i);
        }
        original
    }

    /// `OnTheSpot` (`cxx:172-181`).
    pub fn on_the_spot(&self, g: &GraphView, tc: &mut CopyTool) -> Arc<dyn InterfaceModel> {
        let nb = g.size();
        for i in 1..=nb {
            tc.bind(i, i);
        }
        g.model().clone()
    }

    pub fn copy_model(&self, g: &GraphView, tc: &mut CopyTool) -> Arc<dyn InterfaceModel> {
        if self.copy_option() {
            self.standard_copy(g, tc)
        } else {
            self.on_the_spot(g, tc)
        }
    }

    /// `ApplyModifiers` (`cxx:191-257`).
    pub fn apply_modifiers(
        &self,
        g: &GraphView,
        protocol: &dyn Protocol,
        tc: &CopyTool,
        checks: &mut Vec<String>,
        newmod: &mut Option<Arc<dyn InterfaceModel>>,
    ) -> bool {
        let mut res = true;
        let mut chg = false;
        let nb = self.nb_modifiers();
        let original = g.model().clone();
        let Some(model) = newmod.clone() else {
            return true;
        };

        for i in 1..=nb {
            let Some(unmod) = self.modifier(i) else {
                continue;
            };
            if unmod.may_change_graph() {
                chg = true;
            }
            let mut ctx = ContextModif::new(g.clone(), "");
            let mut sel = self.selection.clone();
            if sel.is_none() {
                sel = unmod.selection();
            }
            if let Some(sel) = sel {
                let entiter = sel.unique_result(g);
                ctx.select(&entiter);
            }
            if ctx.is_for_none() {
                continue;
            }
            // Perform needs &mut InterfaceModel — Arc shared model cannot mutate
            // in place without interior mutability.
            // UNPORTED: Modifier::Perform mut target (TransformStandard.cxx:231)
            let _ = (unmod.as_ref(), protocol, tc, &model);
            for c in ctx.checks() {
                checks.push(c.clone());
            }
            if ctx.checks().iter().any(|c| c.starts_with("FAIL:")) {
                println!(" --  Abandon TransformStandard  --");
                res = false;
                break;
            }
        }

        if let Some(m) = newmod {
            if Arc::ptr_eq(m, &original) && !chg {
                *newmod = None;
            }
        }
        res
    }
}

impl Transformer for TransformStandard {
    /// `Perform` (`cxx:122-131`).
    fn perform(
        &mut self,
        g: &GraphView,
        protocol: &dyn Protocol,
        checks: &mut Vec<String>,
        new_mod: &mut Option<Arc<dyn InterfaceModel>>,
    ) -> bool {
        let mut tc = CopyTool::new();
        *new_mod = Some(self.copy_model(g, &mut tc));
        self.last_map = Some(tc.clone());
        self.apply_modifiers(g, protocol, &tc, checks, new_mod)
    }

    fn updated(&self, ent_from: EntityId) -> Option<EntityId> {
        self.last_map.as_ref().and_then(|m| m.search(ent_from))
    }

    fn label(&self) -> String {
        let mut labl = if self.copy_option() {
            "Standard Copy".to_string()
        } else {
            "On the spot Edition".to_string()
        };
        let nb = self.nb_modifiers();
        let lab = if nb == 0 {
            " (no Modifier)".to_string()
        } else if nb == 1 {
            format!(
                " - {}",
                self.modifier(1)
                    .map(|m| m.label())
                    .unwrap_or_default()
            )
        } else {
            format!(" - {nb} Modifiers")
        };
        labl.push_str(&lab);
        labl
    }
}
