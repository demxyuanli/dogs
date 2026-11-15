//! `readPMIPresentation` (`STEPCAFControl_Reader.cxx:2528+`).
//!
//! Collect AnnotationOccurrence / TessellatedAnnotationOccurrence geometry
//! into polyline segments and optional tessellated surface-set ids. Full
//! TransientProcess Transfer / BRep_Builder face mesh stays caller-side.

use std::collections::HashMap;

use crate::step::dim_tol::parse_util::{opt_ref, ref_or_list, req_str, type_upper};
use crate::step::Record;

/// One tessellated curve polyline in model coordinates (after `theFact` scale).
#[derive(Debug, Clone, Default)]
pub struct PmiPolyline {
    pub points: Vec<(f64, f64, f64)>,
}

/// Result of `readPMIPresentation` without TopoDS compound.
#[derive(Debug, Clone, Default)]
pub struct PmiPresentation {
    pub present_name: String,
    pub annotation_ids: Vec<usize>,
    pub curve_item_ids: Vec<usize>,
    pub polylines: Vec<PmiPolyline>,
    pub tess_surface_set_ids: Vec<usize>,
    /// Axis2 placement transform residual for repositioned tess sets.
    pub transform_location: Option<usize>,
    pub ok: bool,
}

/// BBox stand-in from polyline extents.
#[derive(Debug, Clone, Default)]
pub struct PmiBox {
    pub xmin: f64,
    pub ymin: f64,
    pub zmin: f64,
    pub xmax: f64,
    pub ymax: f64,
    pub zmax: f64,
    pub void: bool,
}

impl PmiBox {
    pub fn new_void() -> Self {
        Self {
            void: true,
            ..Default::default()
        }
    }

    pub fn add_point(&mut self, p: (f64, f64, f64)) {
        if self.void {
            self.xmin = p.0;
            self.ymin = p.1;
            self.zmin = p.2;
            self.xmax = p.0;
            self.ymax = p.1;
            self.zmax = p.2;
            self.void = false;
        } else {
            self.xmin = self.xmin.min(p.0);
            self.ymin = self.ymin.min(p.1);
            self.zmin = self.zmin.min(p.2);
            self.xmax = self.xmax.max(p.0);
            self.ymax = self.ymax.max(p.1);
            self.zmax = self.zmax.max(p.2);
        }
    }
}

/// `readPMIPresentation` (`cxx:2532-`).
pub fn read_pmi_presentation(
    records: &HashMap<usize, Record>,
    present_entity: usize,
    fact: f64,
) -> PmiPresentation {
    let mut out = PmiPresentation::default();
    let Some(rec) = records.get(&present_entity) else {
        return out;
    };
    let ty = type_upper(&rec.type_name);

    // AnnotationOccurrence / TessellatedAnnotationOccurrence (`cxx:2547-2556`).
    if ty.contains("ANNOTATION_OCCURRENCE")
        || ty.contains("TESSELLATED_ANNOTATION_OCCURRENCE")
        || ty == "ANNOTATION_CURVE_OCCURRENCE"
        || ty == "ANNOTATION_FILL_AREA_OCCURRENCE"
        || ty == "ANNOTATION_TEXT_OCCURRENCE"
    {
        out.present_name = req_str(rec.args.first().map(String::as_str));
        out.annotation_ids.push(present_entity);
    } else if ty.contains("DRAUGHTING_CALLOUT") {
        // DraughtingCallout contents (`cxx:2558-2577`).
        out.present_name = req_str(rec.args.first().map(String::as_str));
        let contents = ref_or_list(rec.args.get(1).map(String::as_str));
        for c in contents {
            let Some(crec) = records.get(&c) else {
                continue;
            };
            let cty = type_upper(&crec.type_name);
            if cty.contains("ANNOTATION_OCCURRENCE")
                || cty.contains("TESSELLATED_ANNOTATION_OCCURRENCE")
            {
                out.annotation_ids.push(c);
            }
        }
    } else {
        return out;
    }

    if out.annotation_ids.is_empty() {
        return out;
    }

    let mut bbox = PmiBox::new_void();
    let annotation_ids = out.annotation_ids.clone();
    for &ann in &annotation_ids {
        let Some(arec) = records.get(&ann) else {
            continue;
        };
        let aty = type_upper(&arec.type_name);
        // StyledItem Item is typically arg index 2 (name, styles, item).
        let item = opt_ref(arec.args.get(2).map(String::as_str))
            .or_else(|| opt_ref(arec.args.last().map(String::as_str)));
        let Some(item) = item else {
            continue;
        };

        if aty.contains("TESSELLATED_ANNOTATION_OCCURRENCE")
            || type_upper(
                &records
                    .get(&item)
                    .map(|r| r.type_name.as_str())
                    .unwrap_or(""),
            )
            .contains("TESSELLATED")
        {
            collect_tess_set(records, item, fact, &mut out, &mut bbox);
        } else {
            // Curve annotation — record RepresentationItem for Transfer (`cxx:2597-2606`).
            out.curve_item_ids.push(item);
            // If item is a geometric curve with sampled points (POLYLINE), scrape.
            if let Some(prec) = records.get(&item) {
                if type_upper(&prec.type_name).contains("POLYLINE") {
                    if let Some(pl) = scrape_polyline(prec, fact) {
                        for p in &pl.points {
                            bbox.add_point(*p);
                        }
                        out.polylines.push(pl);
                    }
                }
            }
        }
    }

    out.ok = !out.annotation_ids.is_empty()
        && (!out.polylines.is_empty()
            || !out.curve_item_ids.is_empty()
            || !out.tess_surface_set_ids.is_empty());
    let _ = bbox;
    out
}

fn collect_tess_set(
    records: &HashMap<usize, Record>,
    item: usize,
    fact: f64,
    out: &mut PmiPresentation,
    box_: &mut PmiBox,
) {
    let Some(rec) = records.get(&item) else {
        return;
    };
    let ty = type_upper(&rec.type_name);
    if ty.contains("REPOSITIONED_TESSELLATED_GEOMETRIC_SET") {
        // Location axis (`cxx:2623-2641`).
        out.transform_location = opt_ref(rec.args.last().map(String::as_str));
    }
    if !ty.contains("TESSELLATED_GEOMETRIC_SET") {
        return;
    }
    // Items list — usually second arg.
    let items = ref_or_list(rec.args.get(1).map(String::as_str));
    for ti in items {
        let Some(trec) = records.get(&ti) else {
            continue;
        };
        let tty = type_upper(&trec.type_name);
        if tty.contains("TESSELLATED_CURVE_SET") {
            scrape_tess_curve_set(records, trec, fact, out, box_);
        } else if tty.contains("COMPLEX_TRIANGULATED_SURFACE_SET")
            || tty.contains("TRIANGULATED_SURFACE_SET")
        {
            out.tess_surface_set_ids.push(ti);
        }
    }
}

fn scrape_tess_curve_set(
    records: &HashMap<usize, Record>,
    trec: &Record,
    fact: f64,
    out: &mut PmiPresentation,
    box_: &mut PmiBox,
) {
    // CoordList + Curves (`cxx:2655-2697`).
    let coord_list = opt_ref(trec.args.first().map(String::as_str));
    let Some(cl) = coord_list else {
        return;
    };
    let Some(cl_rec) = records.get(&cl) else {
        return;
    };
    let points = scrape_coordinates_list(cl_rec, fact);
    if points.is_empty() {
        return;
    }
    // Curves: sequences of indices — often arg 1 as nested lists; scrape all ints.
    let curves_arg = trec.args.get(1).map(String::as_str).unwrap_or("");
    let index_runs = scrape_index_sequences(curves_arg);
    if index_runs.is_empty() {
        // Fallback: single polyline through all points.
        let mut pl = PmiPolyline {
            points: points.clone(),
        };
        for p in &pl.points {
            box_.add_point(*p);
        }
        out.polylines.push(pl);
        return;
    }
    for run in index_runs {
        let mut pl = PmiPolyline::default();
        for idx in run {
            if idx >= 1 && (idx as usize) <= points.len() {
                let p = points[(idx as usize) - 1];
                pl.points.push(p);
                box_.add_point(p);
            }
        }
        if pl.points.len() >= 2 {
            out.polylines.push(pl);
        }
    }
}

fn scrape_coordinates_list(rec: &Record, fact: f64) -> Vec<(f64, f64, f64)> {
    // COORDINATES_LIST('', (p1, p2, ...)) — points often as (x,y,z) groups in args.
    let mut out = Vec::new();
    for a in &rec.args {
        let t = a.trim();
        if t.starts_with('(') {
            scrape_xyz_groups(t, fact, &mut out);
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            scrape_xyz_groups(a, fact, &mut out);
        }
    }
    out
}

fn scrape_xyz_groups(text: &str, fact: f64, out: &mut Vec<(f64, f64, f64)>) {
    let mut nums: Vec<f64> = Vec::new();
    let mut cur = String::new();
    for ch in text.chars() {
        if ch.is_ascii_digit() || ch == '.' || ch == '-' || ch == '+' || ch == 'e' || ch == 'E' {
            cur.push(ch);
        } else if !cur.is_empty() {
            if let Ok(v) = cur.parse::<f64>() {
                nums.push(v);
            }
            cur.clear();
        }
    }
    if !cur.is_empty() {
        if let Ok(v) = cur.parse::<f64>() {
            nums.push(v);
        }
    }
    let mut i = 0;
    while i + 2 < nums.len() {
        out.push((nums[i] * fact, nums[i + 1] * fact, nums[i + 2] * fact));
        i += 3;
    }
}

fn scrape_index_sequences(text: &str) -> Vec<Vec<i32>> {
    let mut runs = Vec::new();
    let mut cur_run = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in text.chars() {
        match ch {
            '(' => {
                depth += 1;
                if depth > 1 {
                    cur_run.clear();
                }
            }
            ')' => {
                if !cur.is_empty() {
                    if let Ok(v) = cur.parse::<i32>() {
                        cur_run.push(v);
                    }
                    cur.clear();
                }
                if depth > 1 && !cur_run.is_empty() {
                    runs.push(std::mem::take(&mut cur_run));
                }
                depth -= 1;
            }
            c if c.is_ascii_digit() || c == '-' => cur.push(c),
            _ => {
                if !cur.is_empty() {
                    if let Ok(v) = cur.parse::<i32>() {
                        cur_run.push(v);
                    }
                    cur.clear();
                }
            }
        }
    }
    runs
}

fn scrape_polyline(rec: &Record, fact: f64) -> Option<PmiPolyline> {
    let mut pts = Vec::new();
    for a in &rec.args {
        scrape_xyz_groups(a, fact, &mut pts);
    }
    if pts.len() < 2 {
        return None;
    }
    Some(PmiPolyline { points: pts })
}
