//! `StepToTopoDS_TranslateMappedItem` with `StepToGeom::MakeTransformation3d` (`StepToGeom.cxx:2153-2214`): assembly instances and the axis-to-axis transform.
use super::*;

impl<'a> Resolver<'a> {
    /// `STEPControl_ActorRead::TransferEntity(StepRepr_MappedItem)`
    /// (`STEPControl_ActorRead.cxx:1971-2045`): an assembly instance. The shape
    /// of `mapping_source.mapped_representation` is placed by the transform
    /// from `mapping_source.mapping_origin` to `mapping_target`, or, when the
    /// mapping target is a `CARTESIAN_TRANSFORMATION_OPERATOR_3D`, by the
    /// transform carried by that operator (`cxx:2013-2032`). `MAPPED_ITEM(name,
    /// mapping_source, mapping_target)` (`RWStepRepr_RWMappedItem.cxx:37-63`);
    /// `REPRESENTATION_MAP(mapping_origin, mapped_representation)`
    /// (`RWStepRepr_RWRepresentationMap.cxx:34-57`).
    pub(in crate::step) fn resolve_mapped_item(&self, rec: &'a Record) -> Result<TopoShape, String> {
        let source_ref = parse_ref(&rec.args[1]).ok_or("MAPPED_ITEM: bad mapping_source ref")?;
        let target_ref = parse_ref(&rec.args[2]).ok_or("MAPPED_ITEM: bad mapping_target ref")?;
        let source = self.record(source_ref)?;
        if source.type_name != "REPRESENTATION_MAP" {
            return Err(format!(
                "MAPPED_ITEM: mapping_source #{source_ref} is {}",
                source.type_name
            ));
        }
        let origin_ref =
            parse_ref(&source.args[0]).ok_or("REPRESENTATION_MAP: bad mapping_origin ref")?;
        let maprep_ref = parse_ref(&source.args[1])
            .ok_or("REPRESENTATION_MAP: bad mapped_representation ref")?;
        // `cxx:1989-2001`: transfer the mapped representation, then warn when it
        // produced no shape.
        let (_, shapes) = self.resolve_representation(maprep_ref)?;
        if shapes.is_empty() {
            return Err(format!(
                "MAPPED_ITEM: mapped representation #{maprep_ref} produced no shape"
            ));
        }
        let mut mapped = if shapes.len() == 1 {
            shapes.into_iter().next().unwrap()
        } else {
            TopoBuilder::new().make_compound_of(&shapes).0
        };
        // `StepToTopoDS_MakeTransformed::TranslateMappedItem` Compute
        // (`MakeTransformed.cxx:118-134` / ActorRead `:2013-2032`).
        let target = self.record(target_ref)?;
        let mut mk = crate::step::step_to_topo_ds::MakeTransformed::new();
        let ok = if target.type_name == "CARTESIAN_TRANSFORMATION_OPERATOR_3D" {
            // `Compute(Operator)` (`cxx:77-82` / `:131-134`).
            match self.make_transformation3d(target_ref) {
                Ok(t) => {
                    mk.set_transformation(t);
                    true
                }
                Err(_) => false,
            }
        } else {
            // `Compute(Origin, Target)` (`cxx:43-73` / `:126-129`).
            match (self.resolve_axis2(origin_ref), self.resolve_axis2(target_ref)) {
                (Ok(ax_orig), Ok(ax_targ)) => mk.compute_ax2_pair(&ax_orig, &ax_targ),
                _ => false,
            }
        };
        if !ok {
            // `MakeTransformed.cxx:136-138`.
            self.warn(format!(
                "MAPPED_ITEM #{target_ref}: case not recognized, location ignored"
            ));
        } else if mk.transformation().form() != occt_core::gp::TrsfForm::Identity {
            // `cxx:156` Transform: `shape.Move(TopLoc_Location(Trsf))`. Keeping the
            // transform as a location (instead of baking it into new geometry) is
            // what lets a later writer recognise the repeated instance: the
            // unlocated `TShape` is the identity key (STEPControl_ActorWrite
            // `TransferSubShape`, `cxx:1894-2071`). Geometry access applies the
            // location in `BRepTool::*_world` (`BRep_Tool::Surface(F)`,
            // `BRep_Tool.cxx:123-140`).
            mapped.move_location(&occt_core::toploc::TopLocLocation::from_transformation(
                &mk.transformation(),
            ));
        }
        Ok(mapped)
    }

    /// `StepToGeom::MakeTransformation3d` (`StepToGeom.cxx:2153-2214`) for a
    /// `CARTESIAN_TRANSFORMATION_OPERATOR_3D`.
    ///
    /// Attribute layouts accepted:
    /// * OCCT RW 8-param (`RWCartesianTransformationOperator3d.cxx:82-128`):
    ///   two FDT names, then axis1, axis2, local_origin, scale, axis3.
    /// * WriteCtx / `format_step_geom_entity` OwnParams 6-param:
    ///   name, axis1, axis2, axis3, local_origin, scale
    ///   (`GeomToStep_MakeCartesianTransformationOperator` ref order).
    /// * EXPRESS 6-param fallback: name, axis1, axis2, local_origin, scale, axis3.
    pub(in crate::step) fn make_transformation3d(&self, id: usize) -> Result<occt_core::gp::GpTrsf, String> {
        let rec = self.record(id)?;
        let (a1_i, a2_i, a3_i, origin_i, scale_i) = cto3d_arg_indices(&rec.args)
            .ok_or_else(|| "CTO3D: expected 6 or 8 attributes".to_string())?;
        let origin_ref = parse_ref(
            rec.args
                .get(origin_i)
                .ok_or("CTO3D: bad local_origin ref")?,
        )
        .ok_or("CTO3D: bad local_origin ref")?;
        // `cxx:2158`: `MakeCartesianPoint(LocalOrigin)` - scaled by LengthFactor.
        let p = self.resolve_point(origin_ref)?;
        // `cxx:2163-2198`: default X / Y, overridden by axis1 / axis2.
        let mut d1 = dir_x();
        if let Some(r) = rec.args.get(a1_i).and_then(|a| parse_ref(a)) {
            if let Ok(d) = self.resolve_direction(r) {
                d1 = d;
            }
        }
        let mut d2 = dir_y();
        if let Some(r) = rec.args.get(a2_i).and_then(|a| parse_ref(a)) {
            if let Ok(d) = self.resolve_direction(r) {
                d2 = d;
            }
        }
        // `cxx:2186-2202`: axis3, or `D1.Crossed(D2)` when absent.
        let d3 = match a3_i.and_then(|i| rec.args.get(i)).and_then(|a| parse_ref(a)) {
            Some(r) => self
                .resolve_direction(r)
                .unwrap_or_else(|_| d1.crossed(&d2).unwrap_or_else(|_| dir_z())),
            None => d1.crossed(&d2).unwrap_or_else(|_| dir_z()),
        };
        // `gp_Ax3(P, D3, D1)`: Vy = D3 ^ D1, X re-orthogonalized as Vy ^ D3.
        let ydir = d3.crossed(&d1).map_err(|e| format!("CTO3D: {e}"))?;
        let xdir = ydir.crossed(&d3).map_err(|e| format!("CTO3D: {e}"))?;
        let ax3 = GpAx3 {
            axis: GpAx1::new(p, d3),
            vxdir: xdir,
            vydir: ydir,
        };
        let mut t = occt_core::gp::GpTrsf::identity();
        t.set_transformation(&ax3);
        // `cxx:2205-2208`: `if (HasScale) CT.SetScaleFactor(Scale())`.
        if let Some(s) = rec.args.get(scale_i).and_then(|a| parse_f64(a).ok()) {
            t.scale = s;
        }
        // `cxx:2210`: `CT = CT.Inverted()`.
        t.invert().map_err(|e| format!("CTO3D: {e}"))?;
        Ok(t)
    }

    /// `STEPControl_ActorRead::ComputeTransformation` axis-pair arm
    /// (`STEPControl_ActorRead.cxx:2471-2489`):
    /// `Trsf.SetTransformation(ax3Targ, ax3Orig)`
    /// (`gp_Trsf.cxx:172-192`) maps `ax3Orig`-frame coordinates into the
    /// `ax3Targ` frame, i.e. `world->ax3Orig` composed with the inverse of
    /// `world->ax3Targ`.
    pub(in crate::step) fn compute_axis_transform(&self, orig: &GpAx2, targ: &GpAx2) -> occt_core::gp::GpTrsf {
        let ax3_orig = GpAx3 {
            axis: orig.axis,
            vxdir: orig.vxdir,
            vydir: orig.vydir,
        };
        let ax3_targ = GpAx3 {
            axis: targ.axis,
            vxdir: targ.vxdir,
            vydir: targ.vydir,
        };
        // One call, not `world->orig` times an inverted `world->targ`: OCCT
        // evaluates `matrix = Rows(ToA2) * gp_Mat(cols of FromA1)` as a single
        // product (`gp_Trsf.cxx:172-193`), while inverting the target frame first
        // multiplies in a different order and shifts the matrix by a few ulps.
        // On Honda that leaks into a product placement's X direction, whose Y is
        // a cancellation of two ~0.16 terms, so 3 ulps there become 2e-16 and
        // flip the discrete `floor(V/(PI/4))` selection in `BndLib::Add(gp_Torus)`.
        let mut t = occt_core::gp::GpTrsf::identity();
        t.set_transformation_from_to(&ax3_targ, &ax3_orig);
        t
    }

}

/// Attribute index map for `CARTESIAN_TRANSFORMATION_OPERATOR_3D`.
///
/// Returns `(axis1, axis2, axis3?, local_origin, scale)`.
fn cto3d_arg_indices(args: &[String]) -> Option<(usize, usize, Option<usize>, usize, usize)> {
    if args.len() >= 8 {
        // OCCT RW: skip two FDT name strings; fields start at index 2/3.
        return Some((3, 4, Some(7), 5, 6));
    }
    if args.len() < 6 {
        return None;
    }
    // OwnParams / WriteCtx: name, a1, a2, a3, origin, scale — arg[3] and arg[4]
    // are both entity refs.
    if parse_ref(&args[3]).is_some() && parse_ref(&args[4]).is_some() {
        return Some((1, 2, Some(3), 4, 5));
    }
    // EXPRESS 6-field: name, a1, a2, origin, scale, a3.
    Some((1, 2, parse_ref(args.get(5)?).map(|_| 5), 3, 4))
}
