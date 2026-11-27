//! `NCollection_UBTree` (`NCollection_UBTree.hxx:64-517`) and
//! `NCollection_UBTreeFiller` (`NCollection_UBTreeFiller.hxx:56-173`): a
//! bounding-box tree with a selector-driven `Select`.
//!
//! OCCT builds this tree wherever a query would otherwise be a linear scan over
//! every sub-shape. Two consumers in this crate:
//!
//! * `shhealing::box_bnd_tree` — `ShapeAnalysis_BoxBndTreeSelector`
//!   (`ShapeAnalysis_BndBoxTree.cxx:28-196`), the wire chaining of
//!   `ShapeAnalysis_FreeBounds::connectWiresToWiresImpl`.
//! * `brep_class3d` — `BRepClass3d_SolidExplorer::myTree`
//!   (`BRepClass3d_SolidExplorer.cxx:970-982`), the `myMapEV` box tree that
//!   `BRepClass3d_SClassifier::Perform` selects over
//!   (`BRepClass3d_SClassifier.cxx:215-236`).
//!
//! The traversal is reproduced exactly because its answer is order dependent:
//!
//! * `NCollection_UBTree::Add` (`hxx:421-475`) inserts a leaf by descending the
//!   branch whose union box grows least, gemmating a leaf into a branch when the
//!   branch box is out or the node is a leaf (`hxx:179-199`).
//! * `NCollection_UBTreeFiller::Fill` (`hxx:147-173`) inserts the items in
//!   Fisher-Yates order driven by `std::mt19937` default-seeded with 5489
//!   (`hxx:80`). [`Mt19937`] is that generator, so the tree shape (and hence
//!   the leaf order) is identical.
//! * `Select` (`hxx:479-517`) is a depth first walk that visits `child(0)`
//!   before `child(1)`, calls `Reject` on every visited node box (leaves
//!   included) and `Accept` on every visited leaf, and stops as soon as the
//!   selector answers `Stop`.
//!
//! The selector carries a context type `C` so a selector that answers from
//! data owned by the caller (the wire sequence of `FreeBounds`) needs no copy:
//! `Select` hands the same `&C` to every `Accept`.

use occt_core::bnd::BndBox;

/// `std::mt19937` (`NCollection_UBTreeFiller.hxx:80`).
pub(crate) struct Mt19937 {
    state: [u32; 624],
    index: usize,
}

impl Default for Mt19937 {
    fn default() -> Self {
        Self::new()
    }
}

impl Mt19937 {
    /// `std::mt19937(5489u)`, the canonical MT19937 seeding
    /// (`mersenne_twister_engine::seed`), which leaves `index == 624` so the
    /// first draw twists the state.
    pub(crate) fn new() -> Self {
        let mut state = [0u32; 624];
        state[0] = 5489;
        for i in 1..624 {
            let prev = state[i - 1];
            state[i] = 1_812_433_253u32
                .wrapping_mul(prev ^ (prev >> 30))
                .wrapping_add(i as u32);
        }
        Self { state, index: 624 }
    }

    /// `mersenne_twister_engine::_M_gen_rand`.
    fn twist(&mut self) {
        for i in 0..624 {
            let y = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % 624] & 0x7fff_ffff);
            let mut next = self.state[(i + 397) % 624] ^ (y >> 1);
            if y & 1 != 0 {
                next ^= 0x9908_b0df;
            }
            self.state[i] = next;
        }
        self.index = 0;
    }

    /// `mersenne_twister_engine::operator()`: temper the next state word.
    pub(crate) fn next(&mut self) -> u32 {
        if self.index >= 624 {
            self.twist();
        }
        let mut y = self.state[self.index];
        self.index += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }
}

/// `NCollection_UBTree<int, Bnd_Box>::TreeNode` (`hxx:132-200`).
struct UbNode {
    bnd: BndBox,
    /// `myObject`; `None` is the nullified object of a gemmated branch
    /// (`hxx:198`).
    object: Option<usize>,
    /// `myChildren`; `None` is `IsLeaf()`.
    children: Option<[usize; 2]>,
    parent: Option<usize>,
}

impl UbNode {
    fn leaf(bnd: BndBox, object: usize) -> Self {
        Self {
            bnd,
            object: Some(object),
            children: None,
            parent: None,
        }
    }
}

/// `NCollection_UBTree::Selector` (`hxx:78-123`), the three methods the tree
/// calls. `C` is the context `Select` hands to `Accept`.
pub(crate) trait UbSelector<C: ?Sized> {
    fn reject(&self, the_bnd: &BndBox) -> bool;
    fn accept(&mut self, the_obj: usize, ctx: &C) -> bool;
    fn stop(&self) -> bool;
}

/// `NCollection_UBTree<int, Bnd_Box>` (`hxx:64-418`): the `Add` / `Select`
/// pair over an arena, which stands in for the `TreeNode` pointers.
pub(crate) struct UbTree {
    nodes: Vec<UbNode>,
    root: Option<usize>,
}

impl Default for UbTree {
    fn default() -> Self {
        Self::new()
    }
}

impl UbTree {
    pub(crate) fn new() -> Self {
        Self {
            nodes: Vec::new(),
            root: None,
        }
    }

    /// `IsEmpty()` (`hxx:404-406`).
    pub(crate) fn is_empty(&self) -> bool {
        self.root.is_none()
    }

    fn push(&mut self, node: UbNode) -> usize {
        self.nodes.push(node);
        self.nodes.len() - 1
    }

    fn node(&self, i: usize) -> &UbNode {
        &self.nodes[i]
    }

    /// `NCollection_UBTree::Add(theObj, theBnd)` (`hxx:421-475`).
    pub(crate) fn add(&mut self, the_obj: usize, the_bnd: BndBox) {
        let Some(mut branch) = self.root else {
            // `hxx:425-431`: accepting the first object.
            self.root = Some(self.push(UbNode::leaf(the_bnd, the_obj)));
            return;
        };
        let mut is_out_of_branch = self.node(branch).bnd.is_out_box(&the_bnd);
        loop {
            // `hxx:438-447`: the walk stops when the branch box is out or the
            // node is a leaf, and the leaf is gemmated aside on this level.
            if is_out_of_branch || self.node(branch).children.is_none() {
                let mut new_bnd = the_bnd;
                new_bnd.add_box(&self.node(branch).bnd);
                let old_bnd = self.node(branch).bnd;
                let old_object = self.node(branch).object;
                let old_children = self.node(branch).children;
                // `hxx:184-197`: `children[0] = *this`, `children[1]` = new.
                let first = self.push(UbNode {
                    bnd: old_bnd,
                    object: old_object,
                    children: old_children,
                    parent: Some(branch),
                });
                let second = self.push(UbNode {
                    bnd: the_bnd,
                    object: Some(the_obj),
                    children: None,
                    parent: Some(branch),
                });
                if let Some([g0, g1]) = old_children {
                    // `hxx:191-195`: the moved children point at the copy.
                    self.nodes[g0].parent = Some(first);
                    self.nodes[g1].parent = Some(first);
                }
                self.nodes[branch].bnd = new_bnd;
                self.nodes[branch].object = None;
                self.nodes[branch].children = Some([first, second]);
                return;
            }

            // `hxx:449-450`: the branch box grows.
            self.nodes[branch].bnd.add_box(&the_bnd);

            // `hxx:452-468`: pick the only child that is not out, or else the
            // child whose union with `theBnd` is smallest.
            let [c0, c1] = self.node(branch).children.unwrap();
            let out0 = self.node(c0).bnd.is_out_box(&the_bnd);
            let out1 = self.node(c1).bnd.is_out_box(&the_bnd);
            let best = if out0 != out1 {
                if out0 { 1 } else { 0 }
            } else {
                let mut union0 = the_bnd;
                union0.add_box(&self.node(c0).bnd);
                let mut union1 = the_bnd;
                union1.add_box(&self.node(c1).bnd);
                if union0.square_extent() > union1.square_extent() {
                    1
                } else {
                    0
                }
            };
            is_out_of_branch = if best == 0 { out0 } else { out1 };
            branch = if best == 0 { c0 } else { c1 };
        }
    }

    /// `NCollection_UBTree::Select(theBranch, theSelector)` (`hxx:479-517`): a
    /// depth first walk that visits `child(0)` before `child(1)`, calls
    /// `Reject` on every visited node and `Accept` on every visited leaf, and
    /// stops as soon as the selector answers `Stop`.
    pub(crate) fn select<C: ?Sized>(&self, selector: &mut dyn UbSelector<C>, ctx: &C) -> usize {
        let Some(root) = self.root else {
            return 0;
        };
        let mut stack = vec![root];
        let mut n_sel = 0usize;
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if selector.reject(&node.bnd) {
                continue;
            }
            match node.children {
                Some([c0, c1]) => {
                    // `hxx:511-513`: push child(1) first so child(0) pops
                    // first.
                    stack.push(c1);
                    stack.push(c0);
                }
                None => {
                    if let Some(obj) = node.object {
                        if selector.accept(obj, ctx) {
                            n_sel += 1;
                        }
                    }
                    if selector.stop() {
                        break;
                    }
                }
            }
        }
        n_sel
    }
}

/// `NCollection_UBTreeFiller<int, Bnd_Box>` (`hxx:56-142`).
pub(crate) struct UbTreeFiller {
    items: Vec<(usize, BndBox)>,
    random: Mt19937,
    full_random: bool,
}

impl Default for UbTreeFiller {
    fn default() -> Self {
        Self::new()
    }
}

impl UbTreeFiller {
    /// `NCollection_UBTreeFiller(theTree, theAlloc, isFullRandom = true)`
    /// (`hxx:76-83`).
    pub(crate) fn new() -> Self {
        Self {
            items: Vec::new(),
            random: Mt19937::new(),
            full_random: true,
        }
    }

    /// `Add(theObj, theBnd)` (`hxx:86-89`).
    pub(crate) fn add(&mut self, the_obj: usize, the_bnd: BndBox) {
        self.items.push((the_obj, the_bnd));
    }

    /// `Fill()` (`hxx:147-173`): insert in Fisher-Yates order, drawing the
    /// index from `std::mt19937 % i` and moving the last item into the hole.
    pub(crate) fn fill(&mut self, tree: &mut UbTree) -> usize {
        let nb_add = self.items.len();
        for i in (1..=nb_add).rev() {
            let draw = self.random.next() % i as u32;
            let ind = if self.full_random {
                draw as usize
            } else {
                i - draw as usize - 1
            };
            let (obj, bnd) = self.items[ind];
            tree.add(obj, bnd);
            self.items[ind] = self.items[i - 1];
        }
        self.items.clear();
        nb_add
    }
}
