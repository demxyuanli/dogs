//! `STEPConstruct_Styles` writing half as text: `MakeColorPSA`
//! (`STEPConstruct_Styles.cxx:597-711`) and `AddStyle` (`cxx:290-321`).
//!
//! `STYLED_ITEM.styles` is a set of `PRESENTATION_STYLE_ASSIGNMENT` selects
//! (`StepVisual_StyledItem::Styles`), and a reader walks exactly that set:
//! `STEPConstruct_Styles::GetColors` (`cxx:735-770`) and
//! `STEPCAFControl_Reader::SetStyle` skip anything whose type is not
//! `PRESENTATION_STYLE_ASSIGNMENT` / `PRESENTATION_STYLE_BY_CONTEXT`, so a
//! `SURFACE_STYLE_USAGE` placed directly in the set resolves to no colour at
//! all. The wrapper is therefore part of the style, not decoration.
//!
//! The surface chain is `COLOUR_RGB` -> `FILL_AREA_STYLE_COLOUR` ->
//! `FILL_AREA_STYLE` -> `SURFACE_STYLE_FILL_AREA` -> `SURFACE_SIDE_STYLE` ->
//! `SURFACE_STYLE_USAGE(.BOTH.,...)`; the curve chain is `COLOUR_RGB` ->
//! `DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')` -> `CURVE_STYLE`.

use super::*;

impl WriteCtx {    /// `MakeColorPSA(item, SurfCol, null, props, false)` (`cxx:601-660`) plus
    /// `AddStyle(item, PSA, null)` (`cxx:290-321`): the fill-area colour chain,
    /// its `PRESENTATION_STYLE_ASSIGNMENT`, and the `STYLED_ITEM` that
    /// references it. Returns the `STYLED_ITEM` id.
    pub(crate) fn emit_surface_styled_item(
        &mut self,
        item: usize,
        color: (f64, f64, f64),
    ) -> usize {
        let colour = self.emit_colour_rgb(color);
        let fill_colour = self.w.emit(format!("FILL_AREA_STYLE_COLOUR('',#{colour})"));
        let fill = self.w.emit(format!("FILL_AREA_STYLE('',(#{fill_colour}))"));
        let fill_area = self.w.emit(format!("SURFACE_STYLE_FILL_AREA(#{fill})"));
        let side = self.w.emit(format!("SURFACE_SIDE_STYLE('',(#{fill_area}))"));
        let usage = self
            .w
            .emit(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
        let psa = self
            .w
            .emit(format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
        self.w.emit(format!("STYLED_ITEM('color',(#{psa}),#{item})"))
    }

    /// `MakeColorPSA(item, null, CurveCol, props, false)` (`cxx:663-711`): the
    /// curve-style chain, its `PRESENTATION_STYLE_ASSIGNMENT`, and the
    /// `STYLED_ITEM`. Returns the `STYLED_ITEM` id.
    pub(crate) fn emit_curve_styled_item(
        &mut self,
        item: usize,
        color: (f64, f64, f64),
    ) -> usize {
        let colour = self.emit_colour_rgb(color);
        let font = self
            .w
            .emit("DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')".into());
        let curve = self.w.emit(format!(
            "CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{colour})"
        ));
        let psa = self
            .w
            .emit(format!("PRESENTATION_STYLE_ASSIGNMENT((#{curve}))"));
        self.w.emit(format!("STYLED_ITEM('color',(#{psa}),#{item})"))
    }

    fn emit_colour_rgb(&mut self, (r, g, b): (f64, f64, f64)) -> usize {
        self.w.emit(format!(
            "COLOUR_RGB('',{},{},{})",
            step_real(r),
            step_real(g),
            step_real(b)
        ))
    }
}
