//! `Interface_STAT` (`Interface_STAT.cxx`).
//!
//! Progress form description + active fill/query state.

use std::sync::{Mutex, OnceLock};

#[derive(Debug, Clone, Default)]
struct PhaseDesc {
    name: String,
    weight: f64,
    step_begin: usize,
    step_end: usize,
}

#[derive(Debug, Clone, Default)]
struct ActiveState {
    title: String,
    phase: usize,
    cycle: i32,
    step: usize,
    item: i32,
    items_in_cycle: i32,
    cycles_in_phase: i32,
    phase_items: i32,
    ended: bool,
    form: StatForm,
}

#[derive(Debug, Clone, Default)]
struct StatForm {
    title: String,
    total: f64,
    phases: Vec<PhaseDesc>,
    step_weights: Vec<f64>,
}

fn active() -> &'static Mutex<ActiveState> {
    static A: OnceLock<Mutex<ActiveState>> = OnceLock::new();
    A.get_or_init(|| Mutex::new(ActiveState::default()))
}

/// `Interface_STAT` form description.
#[derive(Debug, Clone, Default)]
pub struct Stat {
    form: StatForm,
}

impl Stat {
    pub fn new(title: &str) -> Self {
        let mut s = Self::default();
        s.form.title = title.to_string();
        s.form.total = 1.0;
        s.form.phases.push(PhaseDesc {
            name: String::new(),
            weight: 1.0,
            step_begin: 0,
            step_end: 0,
        });
        s.form.step_weights.push(1.0);
        s
    }

    pub fn add_phase(&mut self, weight: f64, name: &str) {
        if self.form.phases.len() == 1 && self.form.phases[0].name.is_empty() {
            self.form.phases[0].name = name.to_string();
            self.form.phases[0].weight = weight;
            self.form.total = weight;
            return;
        }
        let begin = self.form.step_weights.len();
        self.form.phases.push(PhaseDesc {
            name: name.to_string(),
            weight,
            step_begin: begin,
            step_end: begin,
        });
        self.form.total += weight;
        self.form.step_weights.push(1.0);
    }

    pub fn add_step(&mut self, weight: f64) {
        if self.form.phases.is_empty() {
            return;
        }
        let last = self.form.phases.len() - 1;
        self.form.step_weights.push(weight);
        self.form.phases[last].step_end = self.form.step_weights.len() - 1;
    }

    pub fn description(&self) -> (i32, f64, &str) {
        (
            self.form.phases.len() as i32,
            self.form.total,
            self.form.title.as_str(),
        )
    }

    pub fn phase(&self, num: i32) -> Option<(usize, usize, f64, &str)> {
        let p = self.form.phases.get((num as usize).checked_sub(1)?)?;
        let nb = if p.step_end >= p.step_begin {
            p.step_end - p.step_begin + 1
        } else {
            1
        };
        Some((p.step_begin, nb, p.weight, p.name.as_str()))
    }

    pub fn step_weight(&self, num: i32) -> f64 {
        if num < 0 {
            return 1.0;
        }
        self.form
            .step_weights
            .get(num as usize)
            .copied()
            .unwrap_or(1.0)
    }

    /// `Start` activates this form (`cxx` Start).
    pub fn start(&self, items: i32, cycles: i32) {
        let mut a = active().lock().unwrap();
        a.form = self.form.clone();
        a.title = self.form.title.clone();
        a.phase = 0;
        a.cycle = 0;
        a.step = a.form.phases.first().map(|p| p.step_begin).unwrap_or(0);
        a.item = 0;
        a.items_in_cycle = items;
        a.cycles_in_phase = cycles;
        a.phase_items = items * cycles.max(1);
        a.ended = false;
        if cycles <= 1 {
            a.cycle = 1;
        }
    }

    pub fn start_count(items: i32, title: &str) {
        let s = Stat::new(title);
        s.start(items, 1);
    }

    pub fn next_phase(items: i32, cycles: i32) {
        let mut a = active().lock().unwrap();
        if a.phase + 1 >= a.form.phases.len() {
            return;
        }
        a.phase += 1;
        a.cycle = 0;
        a.step = a.form.phases[a.phase].step_begin;
        a.item = 0;
        a.items_in_cycle = items;
        a.cycles_in_phase = cycles;
        a.phase_items = items * cycles.max(1);
        if cycles <= 1 {
            a.cycle = 1;
        }
    }

    pub fn set_phase(items: i32, cycles: i32) {
        let mut a = active().lock().unwrap();
        a.items_in_cycle = items;
        a.cycles_in_phase = cycles;
        a.phase_items = items * cycles.max(1);
    }

    pub fn next_cycle(items: i32) {
        let mut a = active().lock().unwrap();
        if a.cycle >= a.cycles_in_phase {
            return;
        }
        a.cycle += 1;
        a.item = 0;
        a.items_in_cycle = items;
        a.step = a.form.phases.get(a.phase).map(|p| p.step_begin).unwrap_or(0);
    }

    pub fn next_step() {
        let mut a = active().lock().unwrap();
        let end = a
            .form
            .phases
            .get(a.phase)
            .map(|p| p.step_end)
            .unwrap_or(0);
        if a.step >= end {
            return;
        }
        a.step += 1;
        a.item = 0;
    }

    pub fn next_item(nbitems: i32) {
        let mut a = active().lock().unwrap();
        if a.item >= a.items_in_cycle {
            return;
        }
        a.item = (a.item + nbitems).min(a.items_in_cycle);
    }

    pub fn end() {
        let mut a = active().lock().unwrap();
        a.ended = true;
    }

    pub fn where_phase(phase: bool) -> String {
        let a = active().lock().unwrap();
        if phase {
            a.form
                .phases
                .get(a.phase)
                .map(|p| p.name.clone())
                .unwrap_or_default()
        } else {
            a.title.clone()
        }
    }

    pub fn percent(phase: bool) -> i32 {
        let a = active().lock().unwrap();
        if a.ended {
            return 100;
        }
        if phase {
            if a.phase_items <= 0 {
                return 0;
            }
            let done = (a.cycle.saturating_sub(1)) * a.items_in_cycle + a.item;
            return ((done as f64 / a.phase_items as f64) * 100.0) as i32;
        }
        if a.form.total <= 0.0 {
            return 0;
        }
        let mut w = 0.0;
        for i in 0..a.phase {
            w += a.form.phases.get(i).map(|p| p.weight).unwrap_or(0.0);
        }
        let pw = a.form.phases.get(a.phase).map(|p| p.weight).unwrap_or(1.0);
        let phase_pct = if a.phase_items > 0 {
            let done = (a.cycle.saturating_sub(1)) * a.items_in_cycle + a.item;
            done as f64 / a.phase_items as f64
        } else {
            0.0
        };
        ((w + pw * phase_pct) / a.form.total * 100.0) as i32
    }
}
