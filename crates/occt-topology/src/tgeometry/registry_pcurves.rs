use super::*;

/// `Precision::PConfusion()`.
const CON_PC: f64 = 1.0e-11;

/// Temporary probe: report a COS range written one period off the [pi/6, pi]
/// window that `a3n00` face 7 stores as `[pi/6 + 2*pi, pi + 2*pi]`.
pub(crate) fn tag_period_shift<E>(who: &str, edge: *const E, first: f64, last: f64) {
    if std::env::var_os("OCC_PCRANGE_TAG").is_none() {
        return;
    }
    const TWO_PI: f64 = std::f64::consts::TAU;
    let off = (first - std::f64::consts::FRAC_PI_6).rem_euclid(TWO_PI);
    let shifted = off < 1e-6 || (TWO_PI - off) < 1e-6;
    let exactly_first = (first - std::f64::consts::FRAC_PI_6).abs() < 1e-9;
    if !shifted || exactly_first {
        return;
    }
    eprintln!(
        "PCRANGE-SHIFT {who} first={first:.17e} last={last:.17e} edge={edge:p}\n{}",
        std::backtrace::Backtrace::force_capture()
    );
}

impl GeometryRegistry {
    /// The pcurve of edge `s` on the face identified by `face_key` (see
    /// `shape_key`), if one has been attached. For a seam edge this is the
    /// forward pcurve; use [`GeometryRegistry::edge_pcurves`] to get both.
    ///
    /// When no entry exists for `face_key`, a pcurve attached for another face
    /// that shares the same surface handle is returned (`BRep_Tool::CurveOnSurface`
    /// keys representations by `Geom_Surface`, not by face TShape).
    pub fn edge_pcurve(&self, s: &TopoShape, face_key: usize) -> Option<Arc<dyn Curve2d>> {
        self.edge_pcurves(s, face_key).into_iter().next()
    }

    /// All pcurves of edge `s` on the face identified by `face_key`
    /// (forward-then-reversed for a seam edge, one for a normal edge).
    pub fn edge_pcurves(&self, s: &TopoShape, face_key: usize) -> Vec<Arc<dyn Curve2d>> {
        let key = self.repr_key(face_key);
        let ts = s.tshape.read().unwrap();
        ts.edge_pcurves()
            .map(|p| p.pcurves(key))
            .unwrap_or_default()
    }

    /// `BRep_Tool::CurveOnSurface(E, F)`: match both the surface handle and
    /// `F.Location().Predivided(E.Location())`.
    pub fn edge_pcurves_on_face(
        &self,
        edge: &TopoShape,
        face: &TopoShape,
    ) -> Vec<Arc<dyn Curve2d>> {
        let key = self.repr_key(Self::shape_key(face));
        let wanted = face.location().predivided(edge.location());
        let ts = edge.tshape.read().unwrap();
        let Some(pcurves) = ts.edge_pcurves() else {
            return Vec::new();
        };
        if !pcurves.location(key).is_equal(&wanted) {
            return Vec::new();
        }
        pcurves.pcurves(key)
    }

    /// Attach a pcurve to edge `s` for the face identified by `face_key`.
    /// Mirrors `BRep_Builder::UpdateEdge(edge, curve2d, face, tol)`.
    pub fn set_edge_pcurve(&self, s: &TopoShape, face_key: usize, curve: Arc<dyn Curve2d>) {
        if crate::debug_flags::pcset_bt() {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 24 {
                        break;
                    }
                }
            }
            let width = format!(
                "face={} key={}",
                face_key,
                self.repr_key(face_key)
            );
            eprintln!(
                "PCSETBT edge={:p} id={} {width} np={} {}",
                Arc::as_ptr(&s.tshape),
                s.tshape.read().unwrap().id,
                curve
                    .bspline_copy2d()
                    .map(|b| b.xs.len())
                    .unwrap_or(0),
                names.join(" <- ")
            );
        }
        if crate::debug_flags::pc_set() {
            let info = curve
                .bspline_copy2d()
                .map(|b| format!("bs np={} nk={}", b.xs.len(), b.flat_knots().len()))
                .unwrap_or_else(|| "nobs".to_string());
            let a = curve.first_parameter();
            let b = curve.last_parameter();
            let p0 = curve.value(a);
            let p1 = curve.value(b);
            let wrap = (p1.x() - p0.x()).abs() > 6.28 || (p1.y() - p0.y()).abs() > 6.28;
            if !wrap
                || std::env::var_os("PCSET_WRAP").is_none()
                || std::env::var_os("PCSET_ALL").is_some()
            {
                eprintln!(
                    "PCSET1 edge={:p} face={face_key} [{:.17e},{:.17e}] uv=({:.9},{:.9})->({:.9},{:.9}) {info}",
                    Arc::as_ptr(&s.tshape),
                    a,
                    b,
                    p0.x(),
                    p0.y(),
                    p1.x(),
                    p1.y()
                );
            }
            if wrap && std::env::var_os("PCSET_WRAP").is_some() {
                let text = format!("{}", std::backtrace::Backtrace::force_capture());
                let frames: Vec<&str> = text
                    .lines()
                    .filter(|l| l.contains("occt_topo::") || l.contains("occt_topology::"))
                    .take(10)
                    .collect();
                eprintln!(
                    "PCSETWRAPBT edge={:p} face={face_key} {}",
                    Arc::as_ptr(&s.tshape),
                    frames.join(" <- ")
                );
            }
        }
        let (first, last) = self.edge_parameters(s);
        let surf = self.face_surfaces.read().unwrap().get(&face_key).cloned();
        let key = self.repr_key(face_key);
        if let Some(ref surf) = surf {
            self.surface_by_ptr
                .write()
                .unwrap()
                .insert(Arc::as_ptr(surf) as *const () as usize, surf.clone());
        }
        let mut ts = s.tshape.write().unwrap();
        let g = ts.edge_pcurves_mut();
        tag_period_shift("set_pcurve", Arc::as_ptr(&s.tshape), first, last);
        g.set_pcurve(key, curve, first, last);
        if let Some(surf) = surf {
            g.set_surface(key, surf);
        }
    }

    /// Replace the pcurves of edge `s` on the face identified by `face_key`.
    /// Mirrors the seam overload `BRep_Builder::UpdateEdge(edge, c1, c2, face)`.
    pub fn set_edge_pcurves(&self, s: &TopoShape, face_key: usize, curves: Vec<Arc<dyn Curve2d>>) {
        if crate::debug_flags::pc_set() {
            let (rf, rl) = self.edge_parameters(s);
            for c in &curves {
                let info = c
                    .bspline_copy2d()
                    .map(|b| format!("bs np={} nk={}", b.xs.len(), b.flat_knots().len()))
                    .unwrap_or_else(|| "nobs".to_string());
                eprintln!(
                    "PCSET edge={:p} id={} face={face_key} key={} r=({rf:.9},{rl:.9}) [{:.17e},{:.17e}] {info}",
                    Arc::as_ptr(&s.tshape),
                    s.tshape.read().unwrap().id,
                    self.repr_key(face_key),
                    c.first_parameter(),
                    c.last_parameter()
                );
            }
        }
        if crate::debug_flags::pc_s2d() && curves.len() >= 2 {
            let (e0, e1) = self.edge_parameters(s);
            let mut line = format!(
                "PCS2 edge={:p} face={face_key} n={}",
                Arc::as_ptr(&s.tshape),
                curves.len()
            );
            for (q, c) in curves.iter().enumerate() {
                let (mut a, mut b) = (c.first_parameter(), c.last_parameter());
                if !(a.is_finite() && b.is_finite()) {
                    a = e0;
                    b = e1;
                }
                let p0 = c.d0(a);
                let p1 = c.d0(b);
                line += &format!(
                    " q{q}=({:.6},{:.6})->({:.6},{:.6})",
                    p0.x(),
                    p0.y(),
                    p1.x(),
                    p1.y()
                );
            }
            let bt = std::backtrace::Backtrace::force_capture();
            let text = format!("{bt}");
            let mut names: Vec<String> = Vec::new();
            for l in text.lines() {
                if let Some(pos) = l.find("occt_topo::") {
                    names.push(l[pos..].trim().to_string());
                    if names.len() >= 8 {
                        break;
                    }
                }
            }
            eprintln!("{line} {}", names.join(" <- "));
        }
        let (first, last) = self.edge_parameters(s);
        let surf = self.face_surfaces.read().unwrap().get(&face_key).cloned();
        let key = self.repr_key(face_key);
        if let Some(ref surf) = surf {
            self.surface_by_ptr
                .write()
                .unwrap()
                .insert(Arc::as_ptr(surf) as *const () as usize, surf.clone());
        }
        let mut ts = s.tshape.write().unwrap();
        let g = ts.edge_pcurves_mut();
        tag_period_shift("set_pcurves", Arc::as_ptr(&s.tshape), first, last);
        g.set_pcurves(key, curves, first, last);
        if let Some(surf) = surf {
            g.set_surface(key, surf);
        }
    }

    /// Drop the pcurves of edge `s` on the face identified by `face_key`,
    /// mirroring `BRep_Builder::UpdateEdge(edge, null, face, tol)` /
    /// `BRep_GCurve::PCurve(null)` (`BRep_Builder.cxx:149`: only a non-null
    /// curve is appended, so a null assignment removes the representation).
    pub fn remove_edge_pcurves_by_key(&self, s: &TopoShape, face_key: usize) {
        let key = self.repr_key(face_key);
        if crate::debug_flags::pcset_bt() {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 8 {
                        break;
                    }
                }
            }
            eprintln!(
                "PCREMOVE edge={:p} face={face_key} key={key} {}",
                Arc::as_ptr(&s.tshape),
                names.join(" <- ")
            );
        }
        let mut ts = s.tshape.write().unwrap();
        let g = ts.edge_pcurves_mut();
        g.curves.remove(&key);
        g.surfaces.remove(&key);
        g.ranges.remove(&key);
        g.locations.remove(&key);
        g.continuities.remove(&key);
    }

    /// `BRep_Builder::UpdateEdge(E, C1, C2, F, Tol)`: store the
    /// CurveOnSurface representation location relative to the edge.
    pub fn set_edge_pcurves_on_face(
        &self,
        edge: &TopoShape,
        face: &TopoShape,
        curves: Vec<Arc<dyn Curve2d>>,
    ) {
        let (first, last) = self.edge_parameters(edge);
        let face_key = Self::shape_key(face);
        let surf = self.face_surfaces.read().unwrap().get(&face_key).cloned();
        let key = self.repr_key(face_key);
        let location = face.location().predivided(edge.location());
        if let Some(ref surf) = surf {
            self.surface_by_ptr
                .write()
                .unwrap()
                .insert(Arc::as_ptr(surf) as *const () as usize, surf.clone());
        }
        let mut ts = edge.tshape.write().unwrap();
        let g = ts.edge_pcurves_mut();
        g.set_pcurves_at(key, location, curves, first, last);
        if let Some(surf) = surf {
            g.set_surface(key, surf);
        }
    }

    /// `ShapeBuild_Edge::CopyPCurves` (`ShapeBuild_Edge.cxx:360-413`) at the
    /// `BRep_TEdge` level: copy every CurveOnSurface representation (pcurve
    /// list + range) of `from` onto `to`, keyed by the surface pointer.
    ///
    /// Deliberately independent of `edge_geom`: OCCT's CurveRepresentation
    /// list exists for edges that carry **only** pcurves.
    /// `ShapeFix_ComposeShell::SplitByLine` (`ShapeFix_ComposeShell.cxx:2061-2070`)
    /// creates exactly such an edge (no 3D curve, two pcurves + range), and
    /// `DispatchWires` copies it with `ShapeBuild_Edge::Copy`; routing that
    /// through `edge_geom` dropped the pcurves and the resulting face had
    /// mesh-less edges.
    pub fn copy_edge_pcurve_slots(&self, to: &TopoShape, from: &TopoShape) {
        if Arc::ptr_eq(&from.tshape, &to.tshape) {
            return;
        }
        let (curves, surfaces, ranges, locations, continuities) = {
            let fts = from.tshape.read().expect("poisoned TShape lock");
            match fts.edge_pcurves() {
                Some(g) => (
                    g.curves.clone(),
                    g.surfaces.clone(),
                    g.ranges.clone(),
                    g.locations.clone(),
                    g.continuities.clone(),
                ),
                None => return,
            }
        };
        let mut tts = to.tshape.write().expect("poisoned TShape lock");
        let slot = tts.edge_pcurves_mut();
        // `cxx:395-399`: a representation the target does not carry yet is a
        // full `fromGC->Copy()`, so it brings the source `First/Last` along.
        // One the target already carries (`cxx:400-411`) only has its
        // `PCurve` / `PCurve2` / `Location` replaced - its own range is left
        // untouched, which is exactly what keeps `FixSameParameter`'s
        // `GeomLib::SameRange` re-parameterisation of the temporary copy from
        // leaking back into the original edge.
        let carried: Vec<usize> = slot.curves.iter().map(|(k, _)| *k).collect();
        // `ShapeBuild_Edge::CopyPCurves` (`cxx:364-412`) walks the source
        // representation list and appends each one the target does not carry
        // yet, so the target's list order follows the source's.
        for (k, v) in curves.iter() {
            slot.curves.insert(*k, v.clone());
        }
        for (k, v) in surfaces.iter() {
            slot.surfaces.insert(*k, v.clone());
        }
        for (k, v) in ranges.iter() {
            if carried.contains(k) && slot.ranges.contains_key(k) {
                continue;
            }
            tag_period_shift("copy_edge_pcurve_slots", Arc::as_ptr(&to.tshape), v.0, v.1);
            slot.ranges.insert(*k, *v);
        }
        for (k, v) in locations.iter() {
            slot.locations.insert(*k, v.clone());
        }
        for (k, v) in continuities.iter() {
            slot.continuities.insert(*k, *v);
        }
    }

    /// `BRep_Builder::Range(edge, face, first, last)` (`BRep_Builder.cxx:1121`).
    pub fn set_pcurve_range(&self, s: &TopoShape, face_key: usize, first: f64, last: f64) {
        tag_period_shift("set_pcurve_range", Arc::as_ptr(&s.tshape), first, last);
        if crate::debug_flags::pcset_bt() {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 6 {
                        break;
                    }
                }
            }
            eprintln!(
                "PCRANGE edge={:p} id={} key={} [{first:.17e},{last:.17e}] {}",
                Arc::as_ptr(&s.tshape),
                s.tshape.read().unwrap().id,
                self.repr_key(face_key),
                names.join(" <- ")
            );
        }
        if std::env::var_os("OCC_PCRANGE_TAG").is_some()
            && (first - 6.806784082777884).abs() < 1e-9
            && (last - 9.42477796076938).abs() < 1e-9
        {
            eprintln!(
                "PCRANGE first={first:.17e} last={last:.17e} edge={:p}\n{}",
                Arc::as_ptr(&s.tshape),
                std::backtrace::Backtrace::force_capture()
            );
        }
        let key = self.repr_key(face_key);
        s.tshape
            .write()
            .unwrap()
            .edge_pcurves_mut()
            .ranges
            .insert(key, (first, last));
    }

    /// COS representation `[First, Last]` for `face_key`, with the same
    /// same-surface fallback as [`GeometryRegistry::edge_pcurve`].
    pub fn pcurve_range(&self, s: &TopoShape, face_key: usize) -> Option<(f64, f64)> {
        let key = self.repr_key(face_key);
        let ts = s.tshape.read().unwrap();
        ts.edge_pcurves()?.ranges.get(&key).copied()
    }

    pub fn pcurve_range_on_face(&self, edge: &TopoShape, face: &TopoShape) -> Option<(f64, f64)> {
        let key = self.repr_key(Self::shape_key(face));
        let wanted = face.location().predivided(edge.location());
        let ts = edge.tshape.read().unwrap();
        let pcurves = ts.edge_pcurves()?;
        if !pcurves.location(key).is_equal(&wanted) {
            return None;
        }
        pcurves.ranges.get(&key).copied()
    }

    /// `BRep_Builder::Range(edge, face, first, last)` (`BRep_Builder.cxx:1121`)
    /// addressed by the `Geom_Surface` handle instead of a face TShape: the
    /// reference call sites that hold only the surface
    /// (`BRepFill_Sweep.cxx:1642`) cannot form a face key.
    pub fn set_pcurve_range_on_surface(
        &self,
        s: &TopoShape,
        surface: &Arc<dyn Surface>,
        first: f64,
        last: f64,
    ) {
        let key = Arc::as_ptr(surface) as *const () as usize;
        tag_period_shift("set_pcurve_range_on_surface", Arc::as_ptr(&s.tshape), first, last);
        if std::env::var_os("OCC_PCRANGE_TAG").is_some()
            && (first - 6.806784082777884).abs() < 1e-9
            && (last - 9.42477796076938).abs() < 1e-9
        {
            eprintln!(
                "PCRANGE-ONSURF first={first:.17e} last={last:.17e} edge={:p}\n{}",
                Arc::as_ptr(&s.tshape),
                std::backtrace::Backtrace::force_capture()
            );
        }
        s.tshape
            .write()
            .unwrap()
            .edge_pcurves_mut()
            .ranges
            .insert(key, (first, last));
    }

    /// `BRep_Builder::SameRange`.
    pub fn set_same_range(&self, s: &TopoShape, value: bool) {
        if value && std::env::var_os("OCC_SAMERANGE_TAG").is_some() {
            // Probe: `BRep_Builder::SameRange(edge, true)` claims every
            // representation shares one range (`BRepLib.cxx:187-263`). Flagging
            // it while a COS range still differs hides the edge from
            // `ShapeFix_Edge::FixSameParameter`'s `!SameRange` guard
            // (`ShapeFix_Edge.cxx:816-819`) and leaves a 2*pi-shifted p-curve
            // in place.
            let bad = {
                let ts = s.tshape.read().unwrap();
                match ts.edge_core() {
                    Some(c) if c.curve.is_some() && !c.curve3d_null => ts.edge_pcurves().and_then(|g| {
                        g.ranges.keys().find_map(|k| {
                            let (f, l) = g.ranges[k];
                            ((f - c.first).abs() > CON_PC || (l - c.last).abs() > CON_PC)
                                .then(|| format!("3d=[{:.9},{:.9}] cos=[{f:.9},{l:.9}]", c.first, c.last))
                        })
                    }),
                    _ => None,
                }
            };
            if let Some(text) = bad {
                eprintln!(
                    "SAMERANGE-TRUE-MISMATCH edge={:p} {text}\n{}",
                    Arc::as_ptr(&s.tshape),
                    std::backtrace::Backtrace::force_capture()
                );
            }
        }
        s.tshape.write().unwrap().edge_core_mut().same_range = value;
    }

    /// `BRep_Builder::SameParameter`.
    pub fn set_same_parameter(&self, s: &TopoShape, value: bool) {
        s.tshape.write().unwrap().edge_core_mut().same_parameter = value;
    }

    /// `BRep_Builder::UpdateEdge` tolerance write.
    pub fn set_edge_tolerance(&self, s: &TopoShape, tol: f64) {
        s.tshape.write().unwrap().edge_core_mut().tolerance = tol;
    }

    /// CurveOnSurface representations: surface, pcurve, COS `[first, last]`.
    ///
    /// Prefers `EdgePcurves::surfaces` (`BRep_CurveOnSurface::mySurface`), then
    /// falls back to `surface_by_ptr` for slots written before Cos surface
    /// ownership was stored.
    pub fn edge_pcurve_reps(
        &self,
        s: &TopoShape,
    ) -> Vec<(Arc<dyn Surface>, Arc<dyn Curve2d>, f64, f64)> {
        let by_ptr = self.surface_by_ptr.read().unwrap();
        // T-25 end phase: pcurves, their COS ranges and the 3D range all come
        // off the edge's own `TShape`.
        let (slot, three_d) = {
            let ts = s.tshape.read().unwrap();
            let Some(core) = ts.edge_core() else {
                return Vec::new();
            };
            (ts.edge_pcurves().cloned(), (core.first, core.last))
        };
        let Some(g) = slot else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for (&fk, pcs) in g.curves.iter() {
            let Some(surf) = g
                .surfaces
                .get(&fk)
                .cloned()
                .or_else(|| by_ptr.get(&fk).cloned())
            else {
                continue;
            };
            let (a, b) = g.ranges.get(&fk).copied().unwrap_or(three_d);
            for pc in pcs {
                out.push((surf.clone(), pc.clone(), a, b));
            }
        }
        out
    }

    /// CurveOnSurface representations including
    /// `BRep_CurveRepresentation::Location`.
    pub fn edge_pcurve_reps_with_location(
        &self,
        s: &TopoShape,
    ) -> Vec<(Arc<dyn Surface>, Arc<dyn Curve2d>, f64, f64, TopLocLocation)> {
        let by_ptr = self.surface_by_ptr.read().unwrap();
        let (slot, three_d) = {
            let ts = s.tshape.read().unwrap();
            let Some(core) = ts.edge_core() else {
                return Vec::new();
            };
            (ts.edge_pcurves().cloned(), (core.first, core.last))
        };
        let Some(g) = slot else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for (&key, curves) in g.curves.iter() {
            let Some(surface) = g
                .surfaces
                .get(&key)
                .cloned()
                .or_else(|| by_ptr.get(&key).cloned())
            else {
                continue;
            };
            let (first, last) = g.ranges.get(&key).copied().unwrap_or(three_d);
            let location = g.location(key);
            for pcurve in curves {
                out.push((
                    surface.clone(),
                    pcurve.clone(),
                    first,
                    last,
                    location.clone(),
                ));
            }
        }
        out
    }

    /// `BRep_Builder::UpdateEdge(E, C2, S, L, Tol)` (`BRep_Builder.cxx:655-672`
    /// through `UpdateCurves` `cxx:104-167` and `cxx:149-164`): the pcurve of
    /// `edge` on the `Geom_Surface` `surface` is replaced, keeping the 3D
    /// representation's range; a null `curve` removes that representation
    /// instead (`cxx:149`: only a non-null `C` is appended). The edge
    /// tolerance is raised to `tol` without ever being lowered
    /// (`BRep_TEdge::UpdateTolerance`, `BRep_TEdge.lxx:33-37`).
    ///
    /// Unlike [`GeometryRegistry::set_edge_pcurve`] the key is the surface
    /// pointer itself, so a surface that no face has registered yet still
    /// anchors the representation. Location defaults to identity (the L =
    /// identity short-cut of `L.Predivided(E.Location())`).
    pub fn update_edge_pcurve_on_surface(
        &self,
        edge: &TopoShape,
        surface: &Arc<dyn Surface>,
        curve: Option<Arc<dyn Curve2d>>,
        tol: f64,
    ) {
        self.update_edge_pcurve_on_surface_at(
            edge,
            surface,
            curve,
            TopLocLocation::identity(),
            tol,
        );
    }

    /// `UpdateEdge(E, C, S, L, Tol)` with an absolute location `L`
    /// (`cxx:655-672`): stores `L.Predivided(E.Location())` on the
    /// representation.
    pub fn update_edge_pcurve_on_surface_at(
        &self,
        edge: &TopoShape,
        surface: &Arc<dyn Surface>,
        curve: Option<Arc<dyn Curve2d>>,
        location: TopLocLocation,
        tol: f64,
    ) {
        let key = Arc::as_ptr(surface) as *const () as usize;
        let (first, last) = self.edge_parameters(edge);
        let relative = location.predivided(edge.location());
        // Keep the surface recoverable for later Transfert / Continuity walks.
        self.surface_by_ptr
            .write()
            .unwrap()
            .insert(key, surface.clone());
        let mut ts = edge.tshape.write().unwrap();
        match curve {
            Some(c) => {
                let g = ts.edge_pcurves_mut();
                g.set_pcurve_at(key, relative, c, first, last);
                g.set_surface(key, surface.clone());
            }
            None => {
                let g = ts.edge_pcurves_mut();
                g.curves.remove(&key);
                g.surfaces.remove(&key);
                g.ranges.remove(&key);
                g.locations.remove(&key);
                g.continuities.remove(&key);
            }
        }
        let c = ts.edge_core_mut();
        if c.tolerance < tol {
            c.tolerance = tol;
        }
    }

    /// The seam overload `BRep_Builder::UpdateEdge(E, C1, C2, S, L, Tol)`
    /// (`BRep_Builder.cxx:702-720`): both pcurves of a seam edge attached to
    /// the same `Geom_Surface` handle, keyed by that surface's pointer.
    pub fn set_edge_pcurves_on_surface(
        &self,
        edge: &TopoShape,
        surface: &Arc<dyn Surface>,
        curves: Vec<Arc<dyn Curve2d>>,
        tol: f64,
    ) {
        self.set_edge_pcurves_on_surface_at(
            edge,
            surface,
            curves,
            TopLocLocation::identity(),
            tol,
        );
    }

    /// Seam `UpdateEdge` with absolute location `L` (`cxx:702-720`).
    pub fn set_edge_pcurves_on_surface_at(
        &self,
        edge: &TopoShape,
        surface: &Arc<dyn Surface>,
        curves: Vec<Arc<dyn Curve2d>>,
        location: TopLocLocation,
        tol: f64,
    ) {
        let key = Arc::as_ptr(surface) as *const () as usize;
        let (first, last) = self.edge_parameters(edge);
        let relative = location.predivided(edge.location());
        self.surface_by_ptr
            .write()
            .unwrap()
            .insert(key, surface.clone());
        let mut ts = edge.tshape.write().unwrap();
        {
            let g = ts.edge_pcurves_mut();
            g.set_pcurves_at(key, relative, curves, first, last);
            g.set_surface(key, surface.clone());
        }
        let c = ts.edge_core_mut();
        if c.tolerance < tol {
            c.tolerance = tol;
        }
    }

    /// `ShapeBuild_Edge::RemovePCurve` — drop every pcurve of `edge` on the
    /// same `Geom_Surface` handle as `face`.
    pub fn remove_pcurves_on_surface(&self, edge: &TopoShape, face: &TopoShape) {
        let Some(want) = self.face_surface(face) else {
            return;
        };
        let want_key = Arc::as_ptr(&want) as *const () as usize;
        if crate::debug_flags::pcset_bt() {
            let text = format!("{}", std::backtrace::Backtrace::force_capture());
            let mut names: Vec<String> = Vec::new();
            for line in text.lines() {
                let line = line.trim();
                if let Some(pos) = line.find("occt_topo") {
                    let name = line[pos..].split(" at ").next().unwrap_or("").trim();
                    if names.last().map(|l| l != name).unwrap_or(true) {
                        names.push(name.to_string());
                    }
                    if names.len() >= 8 {
                        break;
                    }
                }
            }
            eprintln!(
                "PCSURFREMOVE edge={:p} id={} key={want_key} {}",
                Arc::as_ptr(&edge.tshape),
                edge.tshape.read().unwrap().id,
                names.join(" <- ")
            );
        }
        let mut ts = edge.tshape.write().unwrap();
        if let Some(g) = ts.edge_pcurves.as_mut() {
            g.curves.remove(&want_key);
            g.surfaces.remove(&want_key);
            g.ranges.remove(&want_key);
            g.locations.remove(&want_key);
            g.continuities.remove(&want_key);
        }
    }

    /// Stable pointer-identity key for a shape, usable as a `HashMap` key.
    /// Same value as the internal `key` used to index the side-table.
    pub fn shape_key(s: &TopoShape) -> usize {
        key(s)
    }

    /// Diagnostic only (`DOGS_FIX_TIME`): pcurve slots attached to `s` on any
    /// surface, plus the first slot key, for the `FixAddPCurve` miss census.
    pub fn edge_pcurve_slot_census(&self, s: &TopoShape, face_key: usize) -> (usize, usize, usize) {
        let ts = s.tshape.read().unwrap();
        let repr = self.repr_key(face_key);
        match ts.edge_pcurves() {
            Some(g) => (
                g.curves.len(),
                g.curves.keys().next().copied().unwrap_or(0),
                repr,
            ),
            None => (0, 0, repr),
        }
    }
}
