//! `Interface_EntityCluster` (`Interface_EntityCluster.cxx`).

use std::sync::Arc;

pub type EntityHandle = Arc<dyn std::any::Any + Send + Sync>;

/// Fixed 4-slot cluster chained via `next` (`hxx:108-109`).
#[derive(Clone, Default)]
pub struct EntityCluster {
    ents: [Option<EntityHandle>; 4],
    next: Option<Box<EntityCluster>>,
}

impl std::fmt::Debug for EntityCluster {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EntityCluster")
            .field("nb_local", &self.nb_local())
            .field("has_next", &self.has_next())
            .finish()
    }
}

impl EntityCluster {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_entity(ent: EntityHandle) -> Self {
        let mut c = Self::new();
        c.ents[0] = Some(ent);
        c
    }

    pub fn with_next(next: EntityCluster) -> Self {
        Self {
            next: Some(Box::new(next)),
            ..Default::default()
        }
    }

    pub fn with_entity_next(ent: EntityHandle, next: EntityCluster) -> Self {
        Self {
            ents: [Some(ent), None, None, None],
            next: Some(Box::new(next)),
        }
    }

    /// `Append` (`cxx:52-90`).
    pub fn append(&mut self, ent: EntityHandle) {
        if self.ents[0].is_none() {
            self.ents[0] = Some(ent);
        } else if self.ents[1].is_none() {
            self.ents[1] = Some(ent);
        } else if self.ents[2].is_none() {
            self.ents[2] = Some(ent);
        } else if self.ents[3].is_none() {
            self.ents[3] = Some(ent);
        } else if self.next.is_none() {
            self.next = Some(Box::new(EntityCluster::with_entity(ent)));
        } else {
            let mut cur = self.next.as_mut().unwrap();
            while cur.has_next() && cur.is_local_full() {
                cur = cur.next.as_mut().unwrap();
            }
            cur.append(ent);
        }
    }

    /// `Remove(ent)` (`cxx:92-133`).
    pub fn remove_entity(&mut self, ent: &EntityHandle) -> bool {
        let i = if self.same(&self.ents[0], ent) {
            1
        } else if self.same(&self.ents[1], ent) {
            2
        } else if self.same(&self.ents[2], ent) {
            3
        } else if self.same(&self.ents[3], ent) {
            4
        } else {
            if let Some(next) = self.next.as_mut() {
                let res = next.remove_entity(ent);
                if res {
                    self.next = next.next.take();
                }
            }
            return false;
        };
        self.remove_rank(i)
    }

    fn same(&self, slot: &Option<EntityHandle>, ent: &EntityHandle) -> bool {
        slot.as_ref().is_some_and(|e| Arc::ptr_eq(e, ent))
    }

    /// `Remove(num)` (`cxx:135-161`), 1-based.
    pub fn remove_rank(&mut self, num: i32) -> bool {
        if num < 1 {
            return false;
        }
        let n = self.nb_local();
        if num > n {
            let Some(next) = self.next.as_mut() else {
                return false;
            };
            let res = next.remove_rank(num - n);
            if res {
                self.next = next.next.take();
            }
            return false;
        }
        let num_u = num as usize;
        for j in num_u..n as usize {
            self.ents[j - 1] = self.ents[j].take();
        }
        self.ents[3] = None;
        n == 1
    }

    pub fn nb_entities(&self) -> i32 {
        let mut nb = self.nb_local();
        if let Some(n) = &self.next {
            nb += n.nb_entities();
        }
        nb
    }

    /// `Value(num)` 1-based (`cxx:175-198`).
    pub fn value(&self, num: i32) -> Option<&EntityHandle> {
        if num <= 0 {
            return None;
        }
        let nb = self.nb_local();
        if num <= nb {
            return self.ents[(num - 1) as usize].as_ref();
        }
        let mut cur = self.next.as_ref()?;
        let mut local = num - nb;
        while local > cur.nb_local() {
            local -= cur.nb_local();
            cur = cur.next.as_ref()?;
        }
        cur.ents[(local - 1) as usize].as_ref()
    }

    pub fn set_value(&mut self, num: i32, ent: EntityHandle) {
        if num <= 0 {
            return;
        }
        let nb = self.nb_local();
        if num <= nb {
            self.ents[(num - 1) as usize] = Some(ent);
            return;
        }
        if let Some(next) = self.next.as_mut() {
            next.set_value(num - nb, ent);
        }
    }

    pub fn fill_iterator(&self, out: &mut Vec<EntityHandle>) {
        for e in &self.ents {
            if let Some(ent) = e {
                out.push(ent.clone());
            }
        }
        if let Some(n) = &self.next {
            n.fill_iterator(out);
        }
    }

    pub fn is_local_full(&self) -> bool {
        self.ents[3].is_some()
    }

    pub fn nb_local(&self) -> i32 {
        for i in 0..4 {
            if self.ents[i].is_none() {
                return i as i32;
            }
        }
        4
    }

    pub fn has_next(&self) -> bool {
        self.next.is_some()
    }

    pub fn next(&self) -> Option<&EntityCluster> {
        self.next.as_deref()
    }
}
