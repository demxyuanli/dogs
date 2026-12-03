use super::*;

impl WriteCtx {
    /// ActorWrite / `TransferShape` default `AXIS2_PLACEMENT_3D` at origin.
    pub(crate) fn emit_default_axis(&mut self) -> usize {
        self.w
            .add_axis2_placement_3d(&GpPnt::zero(), &dir_z(), &dir_x())
    }

    /// ShapeRepresentation items = `[default_axis] + geom` (`ActorWrite` item_seq).
    pub(crate) fn emit_advanced_brep_shape_rep(
        &mut self,
        name: &str,
        geom_items: &[usize],
    ) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let mut rep_items = Vec::with_capacity(geom_items.len() + 1);
        rep_items.push(axis);
        rep_items.extend_from_slice(geom_items);
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('{n}',({}),#{})",
            join_refs(&rep_items),
            ctx
        ))
    }

    /// Face/Shell path matching `TopoDSToStep_MakeShellBasedSurfaceModel` +
    /// ActorWrite `ShellBasedSurfaceModel` → `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`.
    pub(crate) fn emit_manifold_surface_shape_rep(
        &mut self,
        name: &str,
        geom_items: &[usize],
    ) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let mut rep_items = Vec::with_capacity(geom_items.len() + 1);
        rep_items.push(axis);
        rep_items.extend_from_slice(geom_items);
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('{n}',({}),#{})",
            join_refs(&rep_items),
            ctx
        ))
    }

    /// Assembly-level `SHAPE_REPRESENTATION` with default axis only
    /// (`STEPConstruct_Assembly` parent SR end when the root has no B-rep).
    pub(crate) fn emit_assembly_shape_rep(&mut self, name: &str) -> usize {
        let n = esc_str(name);
        let axis = self.emit_default_axis();
        let ctx = self.ensure_geom_ctx();
        self.w.emit(format!(
            "SHAPE_REPRESENTATION('{n}',(#{axis}),#{})",
            ctx
        ))
    }

    /// Axis2 from `gp_Trsf` (`GeomToStep_MakeAxis2Placement3d::from_trsf`).
    pub(crate) fn emit_axis_from_trsf(&mut self, t: &occt_core::gp::GpTrsf) -> usize {
        let mut a = GpAx2::standard();
        a.transform(t);
        self.emit_ax2(&a)
    }

    /// `GeomToStep_MakeCartesianTransformationOperator` (`cxx:24-49`) into WriteCtx ids.
    pub(crate) fn emit_cartesian_trsf_operator(
        &mut self,
        the_trsf: &occt_core::gp::GpTrsf,
    ) -> usize {
        let mut an_inv = the_trsf.clone();
        let _ = an_inv.invert();
        let a_scale = an_inv.scale_factor();
        let an_inv_mat = an_inv.h_vectorial_part();
        let a_mat = the_trsf.h_vectorial_part();
        // `aTranslation = anInvTrsf.TranslationPart().Multiplied(aMat); Reverse`
        let mut a_translation = a_mat.multiplied(&an_inv.translation_part());
        a_translation = occt_core::gp::GpXyz::new(
            -a_translation.x(),
            -a_translation.y(),
            -a_translation.z(),
        );
        let d1 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(1).x()),
            step_real(an_inv_mat.row(1).y()),
            step_real(an_inv_mat.row(1).z())
        ));
        let d2 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(2).x()),
            step_real(an_inv_mat.row(2).y()),
            step_real(an_inv_mat.row(2).z())
        ));
        let d3 = self.w.emit(format!(
            "DIRECTION('',({},{},{}))",
            step_real(an_inv_mat.row(3).x()),
            step_real(an_inv_mat.row(3).y()),
            step_real(an_inv_mat.row(3).z())
        ));
        let loc = self.w.add_cartesian_point(&GpPnt::new(
            a_translation.x(),
            a_translation.y(),
            a_translation.z(),
        ));
        self.w.emit(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{d1},#{d2},#{d3},#{loc},{})",
            step_real(a_scale)
        ))
    }
}
