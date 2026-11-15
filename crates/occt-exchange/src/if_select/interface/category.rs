//! `Interface_Category` (`Interface_Category.cxx`).

use std::collections::HashMap;
use std::sync::{Mutex, OnceLock};

fn cat_names() -> &'static Mutex<Vec<String>> {
    static N: OnceLock<Mutex<Vec<String>>> = OnceLock::new();
    N.get_or_init(|| {
        Mutex::new(vec![
            "Shape".into(),
            "Drawing".into(),
            "Structure".into(),
            "Description".into(),
            "Auxiliary".into(),
            "Professional".into(),
            "FEA".into(),
            "Unknown".into(),
        ])
    })
}

/// Category number per entity (`Interface_Category`).
#[derive(Debug, Clone, Default)]
pub struct Category {
    /// Entity number -> category number (1-based cats).
    nums: HashMap<i32, i32>,
}

impl Category {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.nums.clear();
    }

    pub fn set_num(&mut self, ent_num: i32, cat_num: i32) {
        self.nums.insert(ent_num, cat_num);
    }

    pub fn num(&self, ent_num: i32) -> i32 {
        self.nums.get(&ent_num).copied().unwrap_or(0)
    }

    /// `AddCategory` — append name, return number (1-based).
    pub fn add_category(name: &str) -> i32 {
        let mut names = cat_names().lock().unwrap();
        if let Some(i) = names.iter().position(|n| n == name) {
            return (i + 1) as i32;
        }
        names.push(name.to_string());
        names.len() as i32
    }

    pub fn nb_categories() -> i32 {
        cat_names().lock().unwrap().len() as i32
    }

    pub fn name(num: i32) -> String {
        cat_names()
            .lock()
            .unwrap()
            .get((num as usize).checked_sub(1).unwrap_or(usize::MAX))
            .cloned()
            .unwrap_or_else(|| "Unknown".into())
    }

    pub fn number(name: &str) -> i32 {
        cat_names()
            .lock()
            .unwrap()
            .iter()
            .position(|n| n == name)
            .map(|i| (i + 1) as i32)
            .unwrap_or(0)
    }

    /// Init default categories (`Init` residual).
    pub fn init() {
        let _ = cat_names();
    }
}
