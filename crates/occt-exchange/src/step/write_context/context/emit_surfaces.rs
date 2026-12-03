use super::*;

impl WriteCtx {
    pub(crate) fn emit_surface(&mut self, f: &Face) -> usize {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            return self.emit_plane_fallback();
        };
        // `MakeStepFace.cxx:176-184`: peel RectangularTrimmedSurface to basis
        // before MakeSurface — STEP faces never carry RECTANGULAR_TRIMMED_SURFACE.
        let surf = match surf.rectangular_trimmed_basis() {
            Some(b) => b,
            None => surf,
        };
        // `MakeStepFace.cxx:194-267`: degenerate torus (major < minor) ->
        // SurfaceOfRevolution (shared with TopoDSToStep_MakeStepFace).
        let surf = crate::step::topo_to_step::degenerate_torus_to_revolution(f, surf);
        // `GeomToStep_MakeSurface.cxx:44-48` transfers a `Geom_BoundedSurface`
        // (`Geom_BSplineSurface` / `Geom_BezierSurface`) by dynamic type
        // **before** the elementary, swept and offset arms, and
        // `GeomToStep_MakeBoundedSurface.cxx:39-80` writes the surface's own
        // poles and knots. The geometric classifier below cannot identify those
        // classes, so it must not see them first.
        self.emit_surface_geom(surf.as_ref())
            .unwrap_or_else(|| self.emit_plane_fallback())
    }

    /// `GeomToStep_MakeSurface` OwnParams for a surface handle (no face peel).
    pub(super) fn emit_surface_geom(&mut self, surf: &dyn occt_geom::Surface) -> Option<usize> {
        // `MakeBoundedSurface.cxx:83-88`: exact RTS before BSpline/Bezier.
        if surf.rectangular_trimmed_basis().is_some() {
            return self.emit_rectangular_trimmed(surf);
        }
        // Exact B-spline / Bezier (same as ActorWrite / `MakeSurface::from_surface`).
        if let Some(bs) = bounded_bspline_surface(surf) {
            return write_bspline_surface(&mut self.w, &bs).ok();
        }
        // Elementary via `gp_*`, then swept / offset.
        if let Some(pln) = surf.gp_pln() {
            let ax = self.emit_ax3(&pln.position());
            return Some(self.w.emit(format!("PLANE('',#{ax})")));
        }
        if let Some(cyl) = surf.gp_cylinder() {
            let ax = self.emit_ax3(&cyl.position());
            return Some(self.w.emit(format!(
                "CYLINDRICAL_SURFACE('',#{ax},{})",
                step_real(cyl.radius())
            )));
        }
        if let Some(cone) = surf.gp_cone() {
            let ax = self.emit_ax3(&cone.position());
            return Some(self.w.emit(format!(
                "CONICAL_SURFACE('',#{ax},{},{})",
                step_real(cone.radius()),
                step_real(cone.semi_angle())
            )));
        }
        if let Some(sph) = surf.gp_sphere() {
            let ax = self.emit_ax3(sph.position());
            return Some(self.w.emit(format!(
                "SPHERICAL_SURFACE('',#{ax},{})",
                step_real(sph.radius())
            )));
        }
        if let Some(tor) = surf.gp_torus() {
            let ax = self.emit_ax3(tor.position());
            return Some(self.w.emit(format!(
                "TOROIDAL_SURFACE('',#{ax},{},{})",
                step_real(tor.major_radius()),
                step_real(tor.minor_radius())
            )));
        }
        self.emit_swept_or_offset_surface(surf)
    }

    /// `GeomToStep_MakeRectangularTrimmedSurface` (`cxx:36-99`).
    pub(super) fn emit_rectangular_trimmed(&mut self, s: &dyn occt_geom::Surface) -> Option<usize> {
        let basis = s.rectangular_trimmed_basis()?;
        let (u1, u2, v1, v2, _ut, _vt) = s.rectangular_trimmed_spec()?;
        let basis_id = self.emit_surface_geom(basis.as_ref())?;
        // WriteCtx SI mm + radian cascade: LengthFactor=1 (`StepDataFactors::default`).
        let factors = StepDataFactors::default();
        let (u_fact, v_fact) =
            rectangular_trimmed_uv_scale(basis.as_ref(), length_scale(&factors));
        Some(self.w.emit(format!(
            "RECTANGULAR_TRIMMED_SURFACE('',#{basis_id},{},{},{},{},.T.,.T.)",
            step_real(u1 * u_fact),
            step_real(u2 * u_fact),
            step_real(v1 * v_fact),
            step_real(v2 * v_fact),
        )))
    }

    /// `SURFACE_OF_REVOLUTION` / `SURFACE_OF_LINEAR_EXTRUSION` / `OFFSET_SURFACE`
    /// (`GeomToStep_MakeSurface` swept arms).
    pub(crate) fn emit_swept_or_offset_surface(
        &mut self,
        surf: &dyn occt_geom::Surface,
    ) -> Option<usize> {
        if surf.is_surface_of_revolution() {
            if let (Some(basis), Some(axis)) =
                (surf.revolution_basis_curve(), surf.revolution_axis())
            {
                let curve_id = self.emit_curve_entity(basis.as_ref())?;
                let ax1 = self.emit_ax1(&axis);
                return Some(self.w.emit(format!(
                    "SURFACE_OF_REVOLUTION('',#{curve_id},#{ax1})"
                )));
            }
        }
        if surf.is_surface_of_linear_extrusion() {
            if let (Some(basis), Some(dir)) =
                (surf.extrusion_basis_curve(), surf.extrusion_direction())
            {
                // GeomToStep_MakeSurfaceOfLinearExtrusion.cxx:41-49: MakeVector.
                let curve_id = self.emit_curve_entity(basis.as_ref())?;
                let vid = self.w.add_vector(&dir, 1.0);
                return Some(self.w.emit(format!(
                    "SURFACE_OF_LINEAR_EXTRUSION('',#{curve_id},#{vid})"
                )));
            }
        }
        if let (Some(basis), Some(dist)) =
            (surf.offset_basis_surface(), surf.offset_distance())
        {
            // `MakeSurface.cxx:61-74`: recurse MakeSurface on the basis (RTS stays).
            let basis_id = self.emit_surface_geom(basis.as_ref())?;
            // Init selfIntersect = LFalse (`RWStepGeom_RWOffsetSurface.cxx:65-83`).
            return Some(self.w.emit(format!(
                "OFFSET_SURFACE('',#{basis_id},{},.F.)",
                step_real(dist)
            )));
        }
        None
    }

    /// `AXIS1_PLACEMENT` (`GeomToStep_MakeAxis1Placement`).
    pub(crate) fn emit_ax1(&mut self, ax1: &occt_core::gp::GpAx1) -> usize {
        let loc = self.w.add_cartesian_point(&ax1.location());
        let dir = self.w.add_direction(ax1.direction());
        self.w.emit(format!("AXIS1_PLACEMENT('',#{loc},#{dir})"))
    }

    pub(crate) fn emit_ax2(&mut self, ax2: &GpAx2) -> usize {
        self.w
            .add_axis2_placement_3d(&ax2.location(), &ax2.direction(), &ax2.x_direction())
    }

    /// `GeomToStep_MakeAxis2Placement3d` from `gp_Ax3` (`MakeSurface` elementary).
    pub(crate) fn emit_ax3(&mut self, ax3: &GpAx3) -> usize {
        self.w
            .add_axis2_placement_3d(&ax3.location(), &ax3.direction(), ax3.x_direction())
    }

    pub(crate) fn emit_plane_fallback(&mut self) -> usize {
        let ax = self.w.add_axis2_placement_3d(&GpPnt::zero(), &dir_z(), &dir_x());
        self.w.emit(format!("PLANE('',#{ax})"))
    }
}
