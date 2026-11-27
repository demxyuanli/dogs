use super::*;

impl GeometryRegistry {

    /// Drop all geometry entries owned by `s`. Call when a shape is discarded
    /// to keep the side-table from growing without bound.
    pub fn clear_shape(&self, s: &TopoShape) {
        let k = key(s);

        if crate::debug_flags::value("PCSET_BT").is_some() {
            let ts = s.tshape.read().unwrap();
            if let Some(p) = ts.edge_pcurves() {
                if !p.curves.keys().next().is_none() {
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
                        "PCCLEAR edge={:p} keys={} {}",
                        std::sync::Arc::as_ptr(&s.tshape),
                        p.curves.keys().count(),
                        names.join(" <- ")
                    );
                }
            }
        }

        self.face_surfaces.write().unwrap().remove(&k);
        // T-25: the edge geometry lives on the shape itself now.
        {
            let mut ts = s.tshape.write().unwrap();
            ts.edge_pcurves = None;
            ts.edge_core = None;
            ts.vertex_core = None;
            ts.face_core = None;
        }
    }

    /// Remove every geometry entry keyed by the raw `TShape` address. Called
    /// from `TShape::drop` so entries die with their shape — this prevents a
    /// stale entry from leaking into a future shape that reuses the address.
    pub fn remove_by_ptr(&self, ptr: usize, id: u64) {
        {
            let mut ids = self.ids.write().unwrap();
            if ids.get(&ptr).copied() != Some(id) {
                // The address has been reused by a later shape: its geometry is
                // not ours to erase.
                return;
            }
            ids.remove(&ptr);
        }

        self.face_surfaces.write().unwrap().remove(&ptr);
    }

    /// Number of live entries (vertices + edges + faces).
    pub fn len(&self) -> usize {
        self.ids.read().unwrap().len()
    }

    pub fn is_empty(&self) -> bool { self.len() == 0 }

    /// Remove every entry (for tests / teardown).
    pub fn clear_all(&self) {
        self.ids.write().unwrap().clear();

        self.face_surfaces.write().unwrap().clear();
    }
}
