//! DimTolTool shape / datum linking (`XCAFDoc_DimTolTool.cxx:286-900`).

use super::super::graph_node::link_graph;
use super::super::guids::{
    DATUM_REF_GUID, DATUM_TOL_REF_GUID, DIMENSION_REF_FIRST_GUID, DIMENSION_REF_SECOND_GUID,
    DIM_TOL_REF_GUID, GEOM_TOLERANCE_REF_GUID,
};
use super::super::label::XcafDocument;
use super::DimTolTool;

impl DimTolTool {
    fn link_shape_to_dgt(
        &self,
        doc: &mut XcafDocument,
        shape_l: usize,
        dgt_l: usize,
        guid: &'static str,
    ) {
        link_graph(&mut doc.labels, dgt_l, shape_l, guid);
        if let Some(l) = doc.get_mut(shape_l) {
            if !l.dim_tol_links.contains(&dgt_l) {
                l.dim_tol_links.push(dgt_l);
            }
        }
        if let Some(d) = doc.get_mut(dgt_l) {
            if !d.dim_tol_users.contains(&shape_l) {
                d.dim_tol_users.push(shape_l);
            }
            // `GetRefShapeLabel` splits the references by GUID
            // (`XCAFDoc_DimTolTool.cxx:507-523`), so the two dimension slots
            // are recorded separately.
            if guid == DIMENSION_REF_FIRST_GUID {
                if !d.dim_tol_first_refs.contains(&shape_l) {
                    d.dim_tol_first_refs.push(shape_l);
                }
            } else if guid == DIMENSION_REF_SECOND_GUID {
                if !d.dim_tol_second_refs.contains(&shape_l) {
                    d.dim_tol_second_refs.push(shape_l);
                }
            }
        }
    }

    /// `SetDimTol` (`cxx:454-462`).
    pub fn set_dim_tol(&self, doc: &mut XcafDocument, shape_l: usize, dim_tol_l: usize) {
        self.link_shape_to_dgt(doc, shape_l, dim_tol_l, DIM_TOL_REF_GUID);
    }

    /// `SetDimTol` create+link (`cxx:466-476`).
    pub fn set_dim_tol_new(
        &self,
        doc: &mut XcafDocument,
        shape_l: usize,
        kind: i32,
        values: Vec<f64>,
        name: Option<String>,
        description: Option<String>,
    ) -> usize {
        let lab = self.add_dim_tol(doc, kind, values, name, description);
        self.set_dim_tol(doc, shape_l, lab);
        lab
    }

    /// `SetDimension(first, second, dim)` (`cxx:294-308`).
    pub fn set_dimension_pair(
        &self,
        doc: &mut XcafDocument,
        first: usize,
        second: usize,
        dim_l: usize,
    ) {
        self.link_shape_to_dgt(doc, first, dim_l, DIMENSION_REF_FIRST_GUID);
        self.link_shape_to_dgt(doc, second, dim_l, DIMENSION_REF_SECOND_GUID);
    }

    /// `SetDimension(L, dim)` (`cxx:286-290`).
    pub fn set_dimension(&self, doc: &mut XcafDocument, shape_l: usize, dim_l: usize) {
        self.link_shape_to_dgt(doc, shape_l, dim_l, DIMENSION_REF_FIRST_GUID);
    }

    /// `SetDimension(firstSeq, secondSeq, dim)` (`cxx:312-388`) — links each label.
    pub fn set_dimension_sequences(
        &self,
        doc: &mut XcafDocument,
        first: &[usize],
        second: &[usize],
        dim_l: usize,
    ) {
        for &f in first {
            self.link_shape_to_dgt(doc, f, dim_l, DIMENSION_REF_FIRST_GUID);
        }
        for &s in second {
            self.link_shape_to_dgt(doc, s, dim_l, DIMENSION_REF_SECOND_GUID);
        }
    }

    /// `SetGeomTolerance` (`cxx:392-450`).
    pub fn set_geom_tolerance(&self, doc: &mut XcafDocument, shape_l: usize, tol_l: usize) {
        self.link_shape_to_dgt(doc, shape_l, tol_l, GEOM_TOLERANCE_REF_GUID);
    }

    pub fn set_geom_tolerance_seq(&self, doc: &mut XcafDocument, shapes: &[usize], tol_l: usize) {
        for &s in shapes {
            self.set_geom_tolerance(doc, s, tol_l);
        }
    }

    /// `SetDatum` to shapes (`cxx:707-750`).
    pub fn set_datum_to_shapes(&self, doc: &mut XcafDocument, shapes: &[usize], datum_l: usize) {
        for &s in shapes {
            self.link_shape_to_dgt(doc, s, datum_l, DATUM_REF_GUID);
        }
    }

    /// `SetDatumToGeomTol` (`cxx:789-809`).
    pub fn set_datum_to_geom_tol(&self, doc: &mut XcafDocument, datum_l: usize, tol_l: usize) {
        link_graph(&mut doc.labels, tol_l, datum_l, DATUM_TOL_REF_GUID);
    }

    /// `GetRefShapeLabel` (`cxx:480-534`).
    pub fn get_ref_shape_labels(&self, doc: &XcafDocument, dgt_l: usize) -> Vec<usize> {
        doc.get(dgt_l)
            .map(|l| l.dim_tol_users.clone())
            .unwrap_or_default()
    }

    /// `GetRefDimensionLabels` (`cxx:538-561`).
    pub fn get_ref_dimension_labels(&self, doc: &XcafDocument, shape_l: usize) -> Vec<usize> {
        doc.get(shape_l)
            .map(|l| {
                l.dim_tol_links
                    .iter()
                    .copied()
                    .filter(|&d| self.is_dimension(doc, d))
                    .collect()
            })
            .unwrap_or_default()
    }

    pub fn get_ref_geom_tolerance_labels(&self, doc: &XcafDocument, shape_l: usize) -> Vec<usize> {
        doc.get(shape_l)
            .map(|l| {
                l.dim_tol_links
                    .iter()
                    .copied()
                    .filter(|&d| self.is_geom_tolerance(doc, d))
                    .collect()
            })
            .unwrap_or_default()
    }

    pub fn get_ref_datum_labels(&self, doc: &XcafDocument, shape_l: usize) -> Vec<usize> {
        doc.get(shape_l)
            .map(|l| {
                l.dim_tol_links
                    .iter()
                    .copied()
                    .filter(|&d| self.is_datum(doc, d))
                    .collect()
            })
            .unwrap_or_default()
    }

    /// `GetDatumOfTolerLabels` (`cxx:832-847`).
    pub fn get_datum_of_toler_labels(&self, doc: &XcafDocument, tol_l: usize) -> Vec<usize> {
        doc.get(tol_l)
            .map(|l| {
                l.graph
                    .children
                    .iter()
                    .copied()
                    .filter(|&c| self.is_datum(doc, c))
                    .collect()
            })
            .unwrap_or_default()
    }

    /// `GetTolerOfDatumLabels` (`cxx:888-903`).
    pub fn get_toler_of_datum_labels(&self, doc: &XcafDocument, datum_l: usize) -> Vec<usize> {
        doc.get(datum_l)
            .map(|l| {
                l.graph
                    .fathers
                    .iter()
                    .copied()
                    .filter(|&f| self.is_geom_tolerance(doc, f) || self.is_dim_tol(doc, f))
                    .collect()
            })
            .unwrap_or_default()
    }
}
