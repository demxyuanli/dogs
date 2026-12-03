use super::*;

impl WriteCtx {
    /// `STEPConstruct_Assembly::MakeRelationship` (`cxx:85-143`) placement link.
    ///
    /// Emits NAUO + PDS(NAUO) + (IDT axis-pair | CTO) + complex SRRWT + CDSR.
    /// `Rep1` = child SR, `Rep2` = parent SR. `placement` mirrors
    /// `TransferSubShape` (`cxx:1980-2015`): scale≈1 or `!write_scaling_trsf`
    /// → IDT(Ax0, AxLoc); else → CTO.
    pub(crate) fn emit_assembly_placement_link(
        &mut self,
        nauo_name: Option<&str>,
        relating_pd: usize,
        related_pd: usize,
        parent_rep: usize,
        child_rep: usize,
        placement: Option<&occt_core::gp::GpTrsf>,
    ) -> usize {
        self.emit_assembly_placement_link_ids(nauo_name, relating_pd, related_pd, parent_rep, child_rep, placement).1
    }

    pub(crate) fn emit_assembly_placement_link_ids(
        &mut self,
        nauo_name: Option<&str>,
        relating_pd: usize,
        related_pd: usize,
        parent_rep: usize,
        child_rep: usize,
        placement: Option<&occt_core::gp::GpTrsf>,
    ) -> (usize, usize) {
        // `STEPConstruct_Assembly.cxx:96-100`:
        //   static int id = 0;
        //   ocid   = new TCollection_HAsciiString(++id);
        //   ocname = new TCollection_HAsciiString("");
        //   ocdesc = new TCollection_HAsciiString("");
        //   NAUO->Init(ocid, ocname, true, ocdesc, PDING, PDED, false, refdes);
        // The id is a running counter, not the occurrence or product name, and
        // the name/description default to empty. `STEPCAFControl_Writer::
        // WriteNames` is the only place that replaces the name, with the label
        // name of the component (`STEPCAFControl_Writer.cxx:1731`
        // `aNAUO->SetName(aHName)`), so `nauo_name` carries exactly that.
        self.nauo_id += 1;
        let ocid = self.nauo_id;
        let ocname = nauo_name.map(esc_str).unwrap_or_default();
        let nauo = self.w.emit(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{ocid}','{ocname}','',#{relating_pd},#{related_pd},$)"
        ));
        // `cxx:104-110`: the PDS carrying the NAUO is named
        //   pdsname = "Placement", pdsdesc = "Placement of an item"
        //   PDS->Init(pdsname, true, pdsdesc, CD)
        let pds = self
            .w
            .emit(format!("PRODUCT_DEFINITION_SHAPE('Placement','Placement of an item',#{nauo})"));
        let ax0 = self.emit_default_axis();
        let transform = match placement {
            Some(t)
                if (t.scale_factor() - 1.0).abs() >= 1.0e-7 && self.write_scaling_trsf =>
            {
                self.emit_cartesian_trsf_operator(t)
            }
            Some(t) => {
                let ax_loc = self.emit_axis_from_trsf(t);
                self.w
                    .emit(format!("ITEM_DEFINED_TRANSFORMATION('','',#{ax0},#{ax_loc})"))
            }
            None => self
                .w
                .emit(format!("ITEM_DEFINED_TRANSFORMATION('','',#{ax0},#{ax0})")),
        };
        let srr_body = crate::step::construct::format_srrwt_complex(
            child_rep as i32,
            parent_rep as i32,
            transform as i32,
        );
        let srr = self.w.emit(srr_body);
        let cdsr = self.w.emit(format!("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{srr},#{pds})"));
        (nauo, cdsr)
    }

    /// `STEPConstruct_Part::MakeSDR` product / PDF / PD chain (AP214 shared contexts).
    ///
    /// Returns `(product, product_definition)`.
    pub(crate) fn emit_part_product_chain(&mut self, name: &str) -> (usize, usize) {
        let n = esc_str(name);
        let product = self
            .w
            .emit(format!("PRODUCT('{n}','{n}','',(#{}))", self.prod_ctx));
        let formation = self
            .w
            .emit(format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
        let def = self.w.emit(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{})",
            self.def_ctx
        ));
        (product, def)
    }

    /// PDS + SDR binding a product definition to a shape representation.
    pub(crate) fn emit_part_sdr(&mut self, def: usize, rep: usize) -> usize {
        let pds = self.w.emit(format!("PRODUCT_DEFINITION_SHAPE('','',#{def})"));
        self.w
            .emit(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"))
    }

    /// `STEPConstruct_Part.cxx:151-173` PRPC for AP214 default schema.
    pub(crate) fn emit_prpc(&mut self, product: usize) -> usize {
        self.w.emit(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part',.F.,$,(#{product}))"
        ))
    }

    /// `STEPConstruct_ContextTool::AddAPD` AP214 (schema 4) — once per model.
    /// `STEPConstruct_ContextTool.cxx:127-132` sets, in EXPRESS attribute order,
    /// `status = "international standard"` then
    /// `application_interpreted_model_schema_name = "automotive_design"`, with
    /// year 2000; `StepBasic_ApplicationProtocolDefinition` writes `status`
    /// first (`application_context_element` subtypes precede the derived
    /// schema-name attribute), so the two labels must not be swapped here.
    pub(crate) fn emit_apd(&mut self) {
        if self.apd_emitted {
            return;
        }
        self.w.emit(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{})",
            self.app_ctx
        ));
        self.apd_emitted = true;
    }

    /// Full `MakeSDR` for one named shape: ShapeRep + product chain + SDR + PRPC + APD.
    ///
    /// Face/Shell follow ActorWrite `ShellBasedSurfaceModel` (OPEN_SHELL /
    /// CLOSED_SHELL → SHELL_BASED_SURFACE_MODEL → MANIFOLD_SURFACE_SHAPE_REPRESENTATION).
    /// Putting a bare `ADVANCED_FACE` into `ADVANCED_BREP_SHAPE_REPRESENTATION`
    /// is rejected by viewers that expect a solid B-rep item there.
    pub(crate) fn write_shape_named(&mut self, name: &str, shape: &TopoShape) -> Option<usize> {
        self.set_write_tolerance_from(shape);
        let items = self.emit_top(shape);
        if items.is_empty() {
            return None;
        }
        let rep = match shape.shape_type() {
            ShapeType::Face => {
                let open = self
                    .w
                    .emit(format!("OPEN_SHELL('',({}))", join_refs(&items)));
                let sbsm = self
                    .w
                    .emit(format!("SHELL_BASED_SURFACE_MODEL('',(#{open}))"));
                self.emit_manifold_surface_shape_rep(name, &[sbsm])
            }
            ShapeType::Shell => {
                let sbsm = self.w.emit(format!(
                    "SHELL_BASED_SURFACE_MODEL('',({}))",
                    join_refs(&items)
                ));
                self.emit_manifold_surface_shape_rep(name, &[sbsm])
            }
            _ => self.emit_advanced_brep_shape_rep(name, &items),
        };
        let (product, def) = self.emit_part_product_chain(name);
        self.emit_part_sdr(def, rep);
        self.emit_prpc(product);
        self.emit_apd();
        Some(rep)
    }
}
