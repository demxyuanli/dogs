//! `NCollection_PackedMap<int>` (`TColStd_PackedMapOfInteger`).
//!
//! OCCT 8.0.0 keeps one node per block of 32 consecutive keys and hashes the
//! block index into `nbBuckets` chains (`NCollection_PackedMap.hxx:66-74`,
//! `203-210`, `471-500`, `524-548`). The iterator walks bucket by bucket and,
//! inside a bucket, newest node first (`:249-300`, `:430-460`), so the order of
//! `ElementsOfDomain()` / `LinksOfDomain()` is ascending only while every key
//! stays below `32 * nbBuckets` (3232 for the 101 buckets
//! `NCollection_Primes::NextPrimeForMap(0)` picks). Past that index the blocks
//! wrap modulo `nbBuckets` and the traversal interleaves low and high ids.
//!
//! That order is load bearing: `BRepMesh_DelaunayDeflectionControlMeshAlgo`
//! builds its control-node list by walking `ElementsOfDomain()`
//! (`BRepMesh_DelaunayDeflectionControlMeshAlgo.hxx:102-107`), and
//! `BRepMesh_MeshTool::getEdgesByType` walks `LinksOfDomain()` in the same way
//! (`BRepMesh_MeshTool.cxx:284-300`). A sorted set silently reorders both.

/// Low bits of a key that index into the 32-bit block (`MaskLowBits`).
const MASK_LOW_BITS: i32 = 5;

/// `NCollection_Primes::NextPrimeForMap` (`NCollection_Primes.hxx:32-36`).
fn next_prime_for_map(n: usize) -> usize {
    const PRIMES: [usize; 24] = [
        101, 1009, 2003, 5003, 10007, 20011, 37003, 57037, 65003, 100019, 209953, 472393, 995329,
        2359297, 4478977, 9437185, 17915905, 35831809, 71663617, 150994945, 301989889, 573308929,
        1019215873, 2038431745,
    ];
    for &p in PRIMES.iter() {
        if p >= n {
            return p;
        }
    }
    n + 1
}

/// One packed block of at most 32 consecutive keys, stored ascending.
#[derive(Debug, Clone)]
struct BlockNode {
    keys: Vec<i32>,
}

impl BlockNode {
    fn block(&self) -> i32 {
        self.keys[0] >> MASK_LOW_BITS
    }
}

/// Faithful `TColStd_PackedMapOfInteger`.
#[derive(Debug, Clone, Default)]
pub struct PackedMapOfInteger {
    /// Bucket 0 is never used (`hashCode` returns `1..=nbBuckets`), but OCCT
    /// keeps the slot, and so does this port.
    buckets: Vec<Vec<BlockNode>>,
    nb_buckets: usize,
    nb_nodes: usize,
    extent: usize,
}

impl PackedMapOfInteger {
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of keys. Source: `NCollection_PackedMap::Extent`.
    pub fn len(&self) -> usize {
        self.extent
    }

    /// Source: `NCollection_PackedMap::Extent`.
    pub fn extent(&self) -> usize {
        self.extent
    }

    /// Source: `NCollection_PackedMap::IsEmpty` (`hxx:583`): no block node
    /// left, i.e. every key has been removed.
    pub fn is_empty(&self) -> bool {
        self.nb_nodes == 0
    }

    /// Source: `NCollection_PackedMap::Resizable` (`hxx:706`).
    fn resizable(&self) -> bool {
        self.is_empty() || self.nb_nodes > self.nb_buckets
    }

    /// Source: `NCollection_PackedMap::hashCode` (`hxx:715-718`).
    fn bucket_of(&self, block: i32) -> usize {
        block as usize % self.nb_buckets + 1
    }

    /// Source: `NCollection_PackedMap::ReSize` (`hxx:524-548`).
    fn resize(&mut self, nb_buckets: usize) {
        let mut new_nb = next_prime_for_map(nb_buckets);
        if new_nb <= self.nb_buckets {
            if !self.is_empty() {
                return;
            }
            new_nb = self.nb_buckets;
        }
        let mut new_buckets: Vec<Vec<BlockNode>> = vec![Vec::new(); new_nb + 1];
        for chain in &self.buckets {
            for node in chain {
                let b = node.block() as usize % new_nb + 1;
                // Rehashing prepends to the new chain head, which reverses the
                // order of every old chain it touches.
                new_buckets[b].insert(0, node.clone());
            }
        }
        self.buckets = new_buckets;
        self.nb_buckets = new_nb;
    }

    /// Source: `NCollection_PackedMap::Add` (`hxx:471-500`).
    pub fn add(&mut self, key: i32) -> bool {
        if self.resizable() {
            self.resize(self.nb_nodes);
        }
        let block = key >> MASK_LOW_BITS;
        let b = self.bucket_of(block);
        for node in self.buckets[b].iter_mut() {
            if node.block() == block {
                return match node.keys.binary_search(&key) {
                    Ok(_) => false,
                    Err(pos) => {
                        node.keys.insert(pos, key);
                        self.extent += 1;
                        true
                    }
                };
            }
        }
        self.buckets[b].insert(0, BlockNode { keys: vec![key] });
        self.nb_nodes += 1;
        self.extent += 1;
        true
    }

    /// Source: `NCollection_PackedMap::Remove` (`hxx:524-...`).
    pub fn remove(&mut self, key: i32) -> bool {
        if self.is_empty() {
            return false;
        }
        let block = key >> MASK_LOW_BITS;
        let b = self.bucket_of(block);
        let Some(node_pos) = self.buckets[b].iter().position(|n| n.block() == block) else {
            return false;
        };
        let node = &mut self.buckets[b][node_pos];
        let Ok(key_pos) = node.keys.binary_search(&key) else {
            return false;
        };
        node.keys.remove(key_pos);
        self.extent -= 1;
        if node.keys.is_empty() {
            self.buckets[b].remove(node_pos);
            self.nb_nodes -= 1;
        }
        true
    }

    /// Source: `NCollection_PackedMap::Contains` (`hxx:502-522`).
    pub fn contains(&self, key: &i32) -> bool {
        if self.is_empty() {
            return false;
        }
        let block = *key >> MASK_LOW_BITS;
        let b = self.bucket_of(block);
        self.buckets[b]
            .iter()
            .find(|n| n.block() == block)
            .is_some_and(|n| n.keys.binary_search(key).is_ok())
    }

    /// Source: `NCollection_PackedMap::Clear` (`hxx:437-465`): the bucket array
    /// is released but `myNbBuckets` survives.
    pub fn clear(&mut self) {
        self.buckets.clear();
        self.nb_nodes = 0;
        self.extent = 0;
    }

    /// Bucket order traversal. Source: `NCollection_PackedMap::Iterator`.
    pub fn iter(&self) -> impl Iterator<Item = &i32> + '_ {
        self.buckets
            .iter()
            .skip(1)
            .flat_map(|chain| chain.iter())
            .flat_map(|node| node.keys.iter())
    }
}

impl<'a> IntoIterator for &'a PackedMapOfInteger {
    type Item = &'a i32;
    type IntoIter = std::vec::IntoIter<&'a i32>;

    fn into_iter(self) -> Self::IntoIter {
        let ids: Vec<&i32> = self.iter().collect();
        ids.into_iter()
    }
}