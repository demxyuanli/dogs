//! DimTolTool create / classify (`XCAFDoc_DimTolTool.cxx:90-280`, `:601-705`).

use super::super::attrs::dim_tol::{
    DatumData, DgtAttr, DimTolData, DimensionData, GeomToleranceData,
};
use super::super::guids::LOCK_GUID;
use super::super::label::{LabelId, XcafDocument};
use super::DimTolTool;

impl DimTolTool {
    pub fn is_dim_tol(&self, doc: &XcafDocument, lab: usize) -> bool {
        matches!(doc.get(lab).and_then(|l| l.dgt.as_ref()), Some(DgtAttr::DimTol(_)))
    }

    pub fn is_dimension(&self, doc: &XcafDocument, lab: usize) -> bool {
        matches!(
            doc.get(lab).and_then(|l| l.dgt.as_ref()),
            Some(DgtAttr::Dimension(_))
        )
    }

    pub fn is_geom_tolerance(&self, doc: &XcafDocument, lab: usize) -> bool {
        matches!(
            doc.get(lab).and_then(|l| l.dgt.as_ref()),
            Some(DgtAttr::GeomTolerance(_))
        )
    }

    pub fn is_datum(&self, doc: &XcafDocument, lab: usize) -> bool {
        matches!(doc.get(lab).and_then(|l| l.dgt.as_ref()), Some(DgtAttr::Datum(_)))
    }

    pub fn get_dim_tol_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        self.children_matching(doc, |d, l| self.is_dim_tol(d, l))
    }

    pub fn get_dimension_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        self.children_matching(doc, |d, l| self.is_dimension(d, l))
    }

    pub fn get_geom_tolerance_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        self.children_matching(doc, |d, l| self.is_geom_tolerance(d, l))
    }

    pub fn get_datum_labels(&self, doc: &XcafDocument) -> Vec<usize> {
        self.children_matching(doc, |d, l| self.is_datum(d, l))
    }

    fn children_matching<F>(&self, doc: &XcafDocument, pred: F) -> Vec<usize>
    where
        F: Fn(&XcafDocument, usize) -> bool,
    {
        let Some(base) = doc.get(self.base) else {
            return Vec::new();
        };
        base.children
            .iter()
            .copied()
            .filter(|&c| pred(doc, c))
            .collect()
    }

    /// `FindDimTol` (`cxx:162-218`).
    pub fn find_dim_tol(
        &self,
        doc: &XcafDocument,
        kind: i32,
        values: &[f64],
        name: Option<&str>,
        description: Option<&str>,
    ) -> LabelId {
        for lab in self.get_dim_tol_labels(doc) {
            if let Some(DgtAttr::DimTol(d)) = doc.get(lab).and_then(|l| l.dgt.clone()) {
                if d.kind == kind
                    && d.values.as_slice() == values
                    && d.name.as_deref() == name
                    && d.description.as_deref() == description
                {
                    return Some(lab);
                }
            }
        }
        None
    }

    /// `AddDimTol` (`cxx:235-256`).
    pub fn add_dim_tol(
        &self,
        doc: &mut XcafDocument,
        kind: i32,
        values: Vec<f64>,
        name: Option<String>,
        description: Option<String>,
    ) -> usize {
        let lab = doc.new_child(self.base);
        let data = DimTolData {
            kind,
            values,
            name,
            description,
        };
        if let Some(l) = doc.get_mut(lab) {
            l.dgt = Some(DgtAttr::DimTol(data));
            l.alive = true;
        }
        lab
    }

    /// `AddDimension` (`cxx:260-270`).
    pub fn add_dimension(&self, doc: &mut XcafDocument) -> usize {
        let lab = doc.new_child(self.base);
        if let Some(l) = doc.get_mut(lab) {
            l.dgt = Some(DgtAttr::Dimension(DimensionData::default()));
            l.alive = true;
        }
        lab
    }

    /// `AddGeomTolerance` (`cxx:273-283`).
    pub fn add_geom_tolerance(&self, doc: &mut XcafDocument) -> usize {
        let lab = doc.new_child(self.base);
        if let Some(l) = doc.get_mut(lab) {
            l.dgt = Some(DgtAttr::GeomTolerance(GeomToleranceData::default()));
            l.alive = true;
        }
        lab
    }

    /// `AddDatum` (`cxx:680-704`).
    pub fn add_datum(
        &self,
        doc: &mut XcafDocument,
        name: Option<String>,
        description: Option<String>,
        identification: Option<String>,
    ) -> usize {
        let lab = doc.new_child(self.base);
        let data = DatumData {
            name,
            description,
            identification,
            ..Default::default()
        };
        if let Some(l) = doc.get_mut(lab) {
            l.dgt = Some(DgtAttr::Datum(data));
            l.alive = true;
        }
        lab
    }

    pub fn add_datum_empty(&self, doc: &mut XcafDocument) -> usize {
        self.add_datum(doc, None, None, None)
    }

    /// `GetDimTol` (`cxx:601-618`).
    pub fn get_dim_tol(&self, doc: &XcafDocument, lab: usize) -> Option<DimTolData> {
        match doc.get(lab).and_then(|l| l.dgt.clone()) {
            Some(DgtAttr::DimTol(d)) => Some(d),
            _ => None,
        }
    }

    /// `GetDatum` (`cxx:813-828`).
    pub fn get_datum(&self, doc: &XcafDocument, lab: usize) -> Option<DatumData> {
        match doc.get(lab).and_then(|l| l.dgt.clone()) {
            Some(DgtAttr::Datum(d)) => Some(d),
            _ => None,
        }
    }

    /// `FindDatum` (`cxx:646-676`).
    pub fn find_datum(
        &self,
        doc: &XcafDocument,
        name: Option<&str>,
        description: Option<&str>,
        identification: Option<&str>,
    ) -> LabelId {
        for lab in self.get_datum_labels(doc) {
            if let Some(d) = self.get_datum(doc, lab) {
                if d.name.as_deref() == name
                    && d.description.as_deref() == description
                    && d.identification.as_deref() == identification
                {
                    return Some(lab);
                }
            }
        }
        None
    }

    pub fn is_locked(&self, doc: &XcafDocument, lab: usize) -> bool {
        doc.get(lab).map(|l| l.locked).unwrap_or(false)
    }

    pub fn lock(&self, doc: &mut XcafDocument, lab: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.locked = true;
            let _ = LOCK_GUID;
        }
    }

    pub fn unlock(&self, doc: &mut XcafDocument, lab: usize) {
        if let Some(l) = doc.get_mut(lab) {
            l.locked = false;
        }
    }
}
