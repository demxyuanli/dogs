//! `IFSelect_SelectSignature` (`IFSelect_SelectSignature.hxx` / `.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::signature::{match_value, SignCounter, Signature};

use super::extract::SelectExtractState;
use super::iterator::SelectionIterator;
use super::selection::Selection;

/// Parsed multi-sign clause (`multsign` in SelectSignature.cxx:29-100).
#[derive(Debug, Clone)]
struct SignClause {
    text: String,
    mode: i32,
}

/// `IFSelect_SelectSignature`.
pub struct SelectSignature {
    pub extract: SelectExtractState,
    matcher: Option<Arc<dyn Signature>>,
    counter: Option<Arc<SignCounter>>,
    sign_text: String,
    /// -1 exact, 0 single contains, >0 multi-clause count.
    exact: i32,
    clauses: Vec<SignClause>,
}

impl SelectSignature {
    pub fn with_signature(matcher: Arc<dyn Signature>, sign_text: &str, exact: bool) -> Self {
        let mut s = Self {
            extract: SelectExtractState::default(),
            matcher: Some(matcher),
            counter: None,
            sign_text: sign_text.to_string(),
            exact: if exact { -1 } else { 0 },
            clauses: Vec::new(),
        };
        if !exact {
            s.exact = multsign(&s.sign_text, &mut s.clauses);
        }
        s
    }

    pub fn with_counter(counter: Arc<SignCounter>, sign_text: &str, exact: bool) -> Self {
        let mut s = Self {
            extract: SelectExtractState::default(),
            matcher: None,
            counter: Some(counter),
            sign_text: sign_text.to_string(),
            exact: if exact { -1 } else { 0 },
            clauses: Vec::new(),
        };
        if !exact {
            s.exact = multsign(&s.sign_text, &mut s.clauses);
        }
        s
    }

    pub fn signature(&self) -> Option<Arc<dyn Signature>> {
        self.matcher.clone()
    }

    pub fn counter(&self) -> Option<Arc<SignCounter>> {
        self.counter.clone()
    }

    pub fn signature_text(&self) -> &str {
        &self.sign_text
    }

    pub fn is_exact(&self) -> bool {
        self.exact < 0
    }

    /// `SortInGraph` (`cxx:151-240`).
    fn sort_in_graph(&self, _rank: i32, ent: EntityId, g: &GraphView) -> bool {
        let model = g.model().as_ref();
        if self.exact <= 0 {
            if let Some(m) = &self.matcher {
                return m.matches(ent, model, &self.sign_text, self.exact < 0);
            }
            if let Some(c) = &self.counter {
                let txt = c.computed_sign(ent, g);
                return match_value(&txt, &self.sign_text, self.exact < 0);
            }
            return false;
        }

        let hmod = self.clauses[0].mode;
        let jmod = hmod / 8;
        let imod = hmod - (jmod * 8);
        let mut res = imod == 2 || imod == 4;
        for clause in &self.clauses {
            let hmod = clause.mode;
            let jmod = hmod / 8;
            let imod = hmod - (jmod * 8);
            let quid = if jmod == 0 {
                if let Some(m) = &self.matcher {
                    m.matches(ent, model, &clause.text, imod > 2)
                } else if let Some(c) = &self.counter {
                    match_value(&c.computed_sign(ent, g), &clause.text, imod > 2)
                } else {
                    false
                }
            } else {
                let txt = if let Some(m) = &self.matcher {
                    m.value(ent, model).to_string()
                } else if let Some(c) = &self.counter {
                    c.computed_sign(ent, g)
                } else {
                    String::new()
                };
                let val: i32 = txt.parse().unwrap_or(0);
                let lav: i32 = clause.text.parse().unwrap_or(0);
                match jmod {
                    2 => val < lav,
                    3 => val <= lav,
                    4 => val > lav,
                    5 => val >= lav,
                    _ => false,
                }
            };
            if (imod == 1 || imod == 3) && quid {
                res = true;
            }
            if (imod == 2 || imod == 4) && quid {
                res = false;
            }
        }
        res
    }

    fn extract_label(&self) -> String {
        let name = if let Some(m) = &self.matcher {
            m.name().to_string()
        } else if let Some(c) = &self.counter {
            c.name().to_string()
        } else {
            String::new()
        };
        let mid = if self.exact < 0 {
            " matching "
        } else if self.exact == 0 {
            " containing "
        } else {
            " matching list "
        };
        format!("{name}{mid}{}", self.sign_text)
    }
}

impl Selection for SelectSignature {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.extract
            .root_result_with(g, |rank, ent, g| self.sort_in_graph(rank, ent, g))
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.extract.label_with(&self.extract_label())
    }
}

/// `multsign` (`SelectSignature.cxx:29-100`).
fn multsign(sign_text: &str, clauses: &mut Vec<SignClause>) -> i32 {
    let bytes: Vec<char> = sign_text.chars().collect();
    let mut mode = 0i32;
    for &c in &bytes {
        if c == '|' || c == '!' || c == '=' || c == '<' || c == '>' {
            mode = 1;
            break;
        }
    }
    if mode == 0 {
        return mode;
    }
    let mut item = String::new();
    let mut imod = 1i32;
    for &unsign in &bytes {
        if unsign == '|' || unsign == '!' {
            if !item.is_empty() {
                clauses.push(SignClause {
                    text: item.clone(),
                    mode: imod,
                });
                item.clear();
                mode += 1;
            }
            imod = if unsign == '|' { 1 } else { 2 };
        } else if unsign == '<' {
            imod += 16;
        } else if unsign == '>' {
            imod += 32;
        } else if unsign == '=' {
            if imod < 8 {
                imod += 2;
            } else {
                imod += 8;
            }
        } else {
            item.push(unsign);
        }
    }
    if !item.is_empty() {
        clauses.push(SignClause {
            text: item,
            mode: imod,
        });
    }
    mode
}

// silence unused import when InterfaceModel only used via trait object
#[allow(dead_code)]
fn _use_model(_: &dyn InterfaceModel) {}
