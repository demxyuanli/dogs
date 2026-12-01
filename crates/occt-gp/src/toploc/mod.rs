//! Topology location — nested datum transforms. Source: `TopLoc/`
pub mod datum;
pub mod location_set;
pub use location_set::LocationSet;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};
use crate::gp::{GpPnt, GpTrsf};

/// Identity of one `TopLoc_Datum3D` object.
///
/// `TopLoc_Location::IsEqual` compares the datum *handles*
/// (`TopLoc_Location.lxx:80-107`): `TopLoc_Location(T)` allocates a new datum
/// every call (`TopLoc_Location.cxx:35-38`), so two datums built from bit-equal
/// `gp_Trsf`s are different locations, while `Multiplied` / `Inverted` /
/// `Powered` reuse the same handles and stay equal. A value-only comparison
/// would merge those two instances and make the reader's `TopExp::MapShapes`
/// census drift from OCCT's.
fn next_datum_id() -> u64 {
    static NEXT: AtomicU64 = AtomicU64::new(1);
    NEXT.fetch_add(1, Ordering::Relaxed)
}

/// Nested chain of transformations (like a singly-linked list of gp_Trsf).
///
/// The chain is immutable, so it is shared instead of copied: a
/// [`TopLocLocation`] is one `Arc` to its outermost link. Copying a
/// `TopoDS_Shape` copies its location on every `oriented` / `located` /
/// `clone`, and that copy is now a reference count rather than a deep walk of
/// the chain.
///
/// Each link memoizes the two values OCCT recomputes on every query:
/// [`TopLocLocation::transformation`] (the product of the chain) and
/// [`TopLocLocation::key`] (the comparison unit of `IsEqual`).
///
/// Identity links are never stored. `TopLoc_Location::Multiplied` returns
/// `*this` / `Other` unchanged when either side is identity, so
/// [`TopLocLocation::composed`] with an identity transform is exactly the
/// parent; a chain therefore has one link per real datum, which is also what
/// [`TopLocLocation::elementary_transforms`] relied on when it skipped identity
/// links.
#[derive(Clone)]
pub struct TopLocLocation {
    head: Option<Arc<LocNode>>,
}

/// One link of the chain: the datum's transform plus the shared state derived
/// from the rest of the chain.
///
/// Mirrors `TopLoc_ItemLocation` (`TopLoc_ItemLocation.hxx`): `transform` is
/// the elementary datum (`myDatum->Transformation()`), `power` is `myPower`.
#[derive(Debug)]
struct LocNode {
    /// Elementary datum transform (`TopLoc_ItemLocation::myDatum`).
    transform: GpTrsf,
    /// Identity of the datum handle this link came from
    /// (`TopLoc_ItemLocation::myDatum` compared by pointer, `TopLoc_Location
    /// .lxx:80-107`). Composition reuses the id; only `TopLoc_Location(trsf)`
    /// mints a new one.
    datum: u64,
    /// Exponent of this datum (`TopLoc_ItemLocation::myPower`). Default 1.
    power: i32,
    /// The next, older link (a `TopLoc_Location`'s `myNext`).
    parent: Option<Arc<LocNode>>,
    /// Links in this chain; `1` for a single datum.
    depth: u32,
    /// `Transformation()` of this chain, cached when its value is bit-for-bit
    /// the product OCCT's left-to-right fold produces. The fold multiplies
    /// outermost first (`((t1 * t2) * t3) ...`), which a parent's cached
    /// product can only reproduce for chains of one or two links, so deeper
    /// chains leave this empty and fall back to the fold.
    cumulative: Option<GpTrsf>,
    /// [`TopLocLocation::elementary_transforms`] as hash keys, outermost
    /// first; built on the first [`TopLocLocation::key`] and shared from then
    /// on, so map keys no longer rebuild the sequence per lookup.
    key: OnceLock<LocationKey>,
}

impl std::fmt::Debug for TopLocLocation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("TopLocLocation")
            .field(&self.elementary_transforms())
            .finish()
    }
}

impl TopLocLocation {
    /// Identity location (no transform).
    pub fn identity() -> Self { Self { head: None } }

    /// `TopLoc_Location(const gp_Trsf& T)` (`TopLoc_Location.cxx:35-38`) — the
    /// single-datum location used by `TopoDS_Shape::Move`.
    pub fn from_transformation(t: &GpTrsf) -> Self {
        Self::from_transform(t)
    }

    /// Location holding exactly one datum (`TopLoc_Location(theDatum)`), power 1.
    fn from_transform(t: &GpTrsf) -> Self {
        Self::from_transform_powered(t, 1)
    }

    /// One-item location with explicit power (`TopLoc_ItemLocation(D, P)`).
    fn from_transform_powered(t: &GpTrsf, power: i32) -> Self {
        if power == 0 || t.form() == crate::gp::TrsfForm::Identity {
            return Self::identity();
        }
        Self::push_datum(t.clone(), next_datum_id(), power, None)
    }

    /// One-item location over an existing datum (`TopLoc_Location(D)` /
    /// `Powered`, `TopLoc_Location.cxx:26-38`, `:157-188`).
    fn from_datum_powered(t: &GpTrsf, datum: u64, power: i32) -> Self {
        if power == 0 || t.form() == crate::gp::TrsfForm::Identity {
            return Self::identity();
        }
        Self::push_datum(t.clone(), datum, power, None)
    }

    /// Prepend one `TopLoc_ItemLocation(transform, datum, power)` link in front
    /// of `parent` (`TopLoc_SListOfItemLocation::Construct`).
    fn push_datum(transform: GpTrsf, datum: u64, power: i32, parent: Option<Arc<LocNode>>) -> Self {
        if power == 0 || transform.form() == crate::gp::TrsfForm::Identity {
            return Self { head: parent };
        }
        let link_trsf = link_powered_trsf(&transform, power);
        // The fold multiplies the outermost link first, so a two-link chain is
        // `t.Multiplied(parent product)`. From three links on that grouping
        // differs from `((t1 * t2) * t3)`, so no cached product is kept.
        let (depth, cumulative) = match &parent {
            Some(p) if p.depth == 1 => (2, p.cumulative.as_ref().map(|c| link_trsf.multiplied(c))),
            Some(p) => (p.depth + 1, None),
            None => (1, Some(link_trsf)),
        };
        Self {
            head: Some(Arc::new(LocNode {
                transform,
                datum,
                power,
                parent,
                depth,
                cumulative,
                key: OnceLock::new(),
            })),
        }
    }

    /// Compose a transform with an existing location (`t * parent`), power 1.
    pub fn composed(t: &GpTrsf, parent: TopLocLocation) -> Self {
        Self::composed_powered(t, 1, parent)
    }

    /// Prepend datum `t^power` in front of `parent`
    /// (`TopLoc_Location::Multiplied` Construct path). `t` is a bare transform,
    /// so this mints a new datum, like `TopLoc_Location(trsf)` does.
    pub fn composed_powered(t: &GpTrsf, power: i32, parent: TopLocLocation) -> Self {
        if power == 0 || t.form() == crate::gp::TrsfForm::Identity {
            return parent;
        }
        Self::push_datum(t.clone(), next_datum_id(), power, parent.head)
    }

    /// `TopLoc_Location::FirstPower` (`TopLoc_Location.hxx:82`).
    pub fn first_power(&self) -> i32 {
        self.head.as_ref().map(|n| n.power).unwrap_or(0)
    }

    /// `TopLoc_Location::FirstDatum` as a unit-power location of the same datum
    /// (`TopLoc_Location.hxx:78-84`).
    pub fn first_datum(&self) -> Self {
        match &self.head {
            Some(n) => Self::from_datum_powered(&n.transform, n.datum, 1),
            None => Self::identity(),
        }
    }

    /// `TopLoc_Location::NextLocation` (`TopLoc_Location.hxx:90`).
    pub fn next_location(&self) -> Self {
        match &self.head {
            Some(n) => Self {
                head: n.parent.clone(),
            },
            None => Self::identity(),
        }
    }

    /// `TopLoc_Location::Powered` (`TopLoc_Location.cxx:157-188`).
    pub fn powered(&self, pwr: i32) -> Self {
        if self.is_identity() || pwr == 1 {
            return self.clone();
        }
        if pwr == 0 {
            return Self::identity();
        }
        // Single-item optimisation (`cxx:173-177`).
        if self.next_location().is_identity() {
            let Some(n) = &self.head else {
                return Self::identity();
            };
            return Self::from_datum_powered(&n.transform, n.datum, n.power.saturating_mul(pwr));
        }
        if pwr > 0 {
            self.multiplied(&self.powered(pwr - 1))
        } else {
            self.inverted().powered(-pwr)
        }
    }

    /// Compute the cumulative transformation (product of chain).
    pub fn transformation(&self) -> GpTrsf {
        let Some(node) = &self.head else {
            return GpTrsf::identity();
        };
        if let Some(cumulative) = &node.cumulative {
            return cumulative.clone();
        }
        // Fallback for chains long enough that the cached grouping would
        // differ: the same outer-to-inner fold as before.
        let mut result = GpTrsf::identity();
        let mut current = Some(&**node);
        while let Some(link) = current {
            result = result.multiplied(&link_powered_trsf(&link.transform, link.power));
            current = link.parent.as_deref();
        }
        result
    }

    /// Invert the location (`TopLoc_Location.cxx:62-80`): reverse chain with
    /// negated powers, same datums (`TopLoc_ItemLocation(myDatum, -myPower)`).
    pub fn inverted(&self) -> Self {
        let mut result = Self::identity();
        let mut cur = self.head.as_deref();
        while let Some(link) = cur {
            result = Self::push_datum(link.transform.clone(), link.datum, -link.power, result.head);
            cur = link.parent.as_deref();
        }
        result
    }

    /// `TopLoc_Location::Multiplied` / `operator*` (`TopLoc_Location.cxx:88-121`):
    /// `this * Other` — Other is applied first. Prepends Other's ItemLocation
    /// chain, cancelling null exponents when adjacent heads share a datum.
    pub fn multiplied(&self, other: &Self) -> Self {
        if self.is_identity() {
            return other.clone();
        }
        if other.is_identity() {
            return self.clone();
        }
        // Prepend the chain of Other (`cxx:103-119`).
        let mut result = self.multiplied(&other.next_location());
        let Some(head) = &other.head else {
            return result;
        };
        let mut p = head.power;
        if !result.is_identity()
            && result.head.as_ref().map(|h| h.datum) == Some(head.datum)
        {
            p += result.first_power();
            result = result.next_location();
        }
        if p != 0 {
            result = Self::push_datum(head.transform.clone(), head.datum, p, result.head);
        }
        result
    }

    /// `TopLoc_Location::Predivided` (`TopLoc_Location.cxx:138-153`):
    /// `Other.Inverted() * this`.
    ///
    /// The reference's three short cuts are kept because they decide
    /// `IsIdentity()` on the result, which callers use to skip the transform
    /// altogether: identity `Other` returns `this`, identity `this` returns
    /// `Other.Inverted()`, and `this == Other` returns the identity location.
    pub fn predivided(&self, other: &Self) -> Self {
        if other.is_identity() {
            return self.clone();
        }
        if self.is_identity() {
            return other.inverted();
        }
        if self.is_equal(other) {
            return Self::identity();
        }
        // `Other.Inverted().Multiplied(*this)` (`cxx:152`).
        other.inverted().multiplied(self)
    }

    /// Is identity (no transform)?
    pub fn is_identity(&self) -> bool {
        self.head.is_none()
    }

    /// The chain's elementary datum transforms (unpowered), outermost first.
    /// Powers are carried separately via [`Self::first_power`] / LocNode.
    pub fn elementary_transforms(&self) -> Vec<GpTrsf> {
        let mut out = Vec::with_capacity(self.head.as_ref().map_or(0, |n| n.depth as usize));
        let mut cur = self.head.as_deref();
        while let Some(node) = cur {
            out.push(node.transform.clone());
            cur = node.parent.as_deref();
        }
        out
    }

    /// `TopLoc_Location::IsEqual` (`TopLoc_Location.lxx:80-107`): the two
    /// locations hold the same series of datum *handles* and powers. Datums
    /// compare by identity, which [`LocationKey`] captures exactly.
    pub fn is_equal(&self, other: &Self) -> bool {
        self.key() == other.key()
    }

    /// Hashable value form used as the second half of a `TopTools_ShapeMapHasher`
    /// key (`TopTools_ShapeMapHasher.hxx:44-52` hashes `TShape` and `Location`
    /// together; `IsSame` is `TShape` plus `Location`, `TopoDS_Shape.hxx:262-267`).
    /// Two locations produce equal keys exactly when
    /// [`TopLocLocation::is_equal`] holds, so a map keyed by
    /// `(TShape address, LocationKey)` compares like `TopoDS_Shape::IsSame`:
    /// two occurrences of one `TShape` under different locations stay distinct.
    pub fn key(&self) -> LocationKey {
        let Some(node) = &self.head else {
            return LocationKey::identity();
        };
        node.key
            .get_or_init(|| {
                let mut keys = Vec::with_capacity(node.depth as usize);
                let mut cur = Some(&**node);
                while let Some(link) = cur {
                    keys.push(TrsfKey::of(link.datum, &link.transform, link.power));
                    cur = link.parent.as_deref();
                }
                LocationKey(Some(Arc::from(keys)))
            })
            .clone()
    }

    /// Transform a point through the full chain.
    pub fn transforms_point(&self, p: &GpPnt) -> GpPnt { p.transformed(&self.transformation()) }
}

impl Default for TopLocLocation { fn default() -> Self { Self::identity() } }

/// Hashable value form of a [`TopLocLocation`] ([`TopLocLocation::key`]).
/// Ordered so shape-map keys (`(TShape, LocationKey)`) can be sorted
/// deterministically; the order itself carries no OCCT meaning.
///
/// Backed by a shared slice so that copying a key (every shape-map lookup
/// copies one) does not rebuild or reallocate the elementary-transform
/// sequence. `None` is the identity location, whose sequence is empty.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LocationKey(Option<Arc<[TrsfKey]>>);

impl LocationKey {
    /// The identity location's key: an empty elementary-transform sequence.
    fn identity() -> Self {
        Self(None)
    }
}

/// Hashable value form of one elementary datum plus its ItemLocation power.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct TrsfKey {
    /// The datum handle's identity (`TopLoc_Location.lxx:93-96` compares
    /// `myDatum` by pointer, not by transform value).
    datum: u64,
    scale: u64,
    form: u8,
    matrix: [[u64; 3]; 3],
    loc: [u64; 3],
    power: i32,
}

impl TrsfKey {
    fn of(datum: u64, t: &GpTrsf, power: i32) -> Self {
        // `-0.0` and `0.0` compare equal field-wise, so they must hash alike.
        fn bits(v: f64) -> u64 {
            if v == 0.0 {
                0.0f64.to_bits()
            } else {
                v.to_bits()
            }
        }
        let mut matrix = [[0u64; 3]; 3];
        for (i, row) in t.matrix.m.iter().enumerate() {
            for (j, v) in row.iter().enumerate() {
                matrix[i][j] = bits(*v);
            }
        }
        Self {
            datum,
            scale: bits(t.scale),
            form: form_code(t.shape),
            matrix,
            loc: [bits(t.loc.x), bits(t.loc.y), bits(t.loc.z)],
            power,
        }
    }
}

/// `myDatum.Transformation().Powered(myPower)` for one ItemLocation link.
fn link_powered_trsf(t: &GpTrsf, power: i32) -> GpTrsf {
    if power == 1 {
        return t.clone();
    }
    if power == 0 {
        return GpTrsf::identity();
    }
    let mut out = t.clone();
    if out.power(power).is_err() {
        t.clone()
    } else {
        out
    }
}

/// `gp_TrsfForm` discriminant, for the hash key.
fn form_code(f: crate::gp::TrsfForm) -> u8 {
    use crate::gp::TrsfForm::*;
    match f {
        Identity => 0,
        Rotation => 1,
        Translation => 2,
        PntMirror => 3,
        Ax1Mirror => 4,
        Ax2Mirror => 5,
        Scale => 6,
        CompoundTrsf => 7,
        Other => 8,
    }
}
