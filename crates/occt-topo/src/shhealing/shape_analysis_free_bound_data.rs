//! `ShapeAnalysis_FreeBoundData` (`ShapeAnalysis_FreeBoundData.cxx`).

use crate::shape::Wire;
use crate::topo_tools::is_same;

/// `ShapeAnalysis_FreeBoundData` (`ShapeAnalysis_FreeBoundData.hxx`).
#[derive(Clone, Debug)]
pub struct ShapeAnalysisFreeBoundData {
    freebound: Option<Wire>,
    area: f64,
    perimeter: f64,
    ratio: f64,
    width: f64,
    notches: Vec<Wire>,
    notch_widths: Vec<f64>,
}

impl Default for ShapeAnalysisFreeBoundData {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisFreeBoundData {
    /// `ShapeAnalysis_FreeBoundData()` (`cxx:29-33`).
    pub fn new() -> Self {
        let mut s = Self {
            freebound: None,
            area: -1.0,
            perimeter: -1.0,
            ratio: -1.0,
            width: -1.0,
            notches: Vec::new(),
            notch_widths: Vec::new(),
        };
        s.clear();
        s
    }

    /// `ShapeAnalysis_FreeBoundData(freebound)` (`cxx:40-45`).
    pub fn with_freebound(freebound: Wire) -> Self {
        let mut s = Self::new();
        s.set_freebound(freebound);
        s
    }

    /// `Clear()` (`cxx:52-60`).
    pub fn clear(&mut self) {
        self.area = -1.0;
        self.perimeter = -1.0;
        self.ratio = -1.0;
        self.width = -1.0;
        self.notches.clear();
        self.notch_widths.clear();
    }

    pub fn set_freebound(&mut self, freebound: Wire) {
        self.freebound = Some(freebound);
    }

    pub fn freebound(&self) -> Option<&Wire> {
        self.freebound.as_ref()
    }

    pub fn set_area(&mut self, area: f64) {
        self.area = area;
    }
    pub fn area(&self) -> f64 {
        self.area
    }
    pub fn set_perimeter(&mut self, perimeter: f64) {
        self.perimeter = perimeter;
    }
    pub fn perimeter(&self) -> f64 {
        self.perimeter
    }
    pub fn set_ratio(&mut self, ratio: f64) {
        self.ratio = ratio;
    }
    pub fn ratio(&self) -> f64 {
        self.ratio
    }
    pub fn set_width(&mut self, width: f64) {
        self.width = width;
    }
    pub fn width(&self) -> f64 {
        self.width
    }

    /// `AddNotch` (`cxx:67-75`).
    pub fn add_notch(&mut self, notch: Wire, width: f64) {
        if self
            .notches
            .iter()
            .any(|n| is_same(&n.0, &notch.0))
        {
            return;
        }
        self.notches.push(notch);
        self.notch_widths.push(width);
    }

    /// `NbNotches`.
    pub fn nb_notches(&self) -> i32 {
        self.notches.len() as i32
    }

    /// `Notch(index)` 1-based.
    pub fn notch(&self, index: i32) -> Option<&Wire> {
        self.notches.get((index as usize).checked_sub(1)?)
    }

    /// `NotchWidth(index)` (`cxx:83-87`).
    pub fn notch_width(&self, index: i32) -> Option<f64> {
        self.notch_widths
            .get((index as usize).checked_sub(1)?)
            .copied()
    }

    /// `NotchWidth(notch)` (`cxx:95-98`).
    pub fn notch_width_of(&self, notch: &Wire) -> Option<f64> {
        self.notches
            .iter()
            .position(|n| is_same(&n.0, &notch.0))
            .map(|i| self.notch_widths[i])
    }
}
