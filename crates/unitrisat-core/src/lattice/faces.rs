//! Codimension-1 faces of the simplices, and which of them are internal.
//!
//! Julia's `internal_faces` lists every set of `d` lattice points (`d` the
//! dimension) that does not lie on one facet hyperplane of the polytope, by
//! testing all `C(n, d)` point sets against all facets. Its only consumer of
//! the face covering clauses, `compute_face_clauses`, then scans every
//! simplex for every internal face of every simplex (quadratic).
//!
//! [`faces`] instead lists each distinct face of the given simplices once,
//! with the sorted simplices containing it and whether it is internal. The
//! test is Julia's: a face is on the boundary if and only if all of its
//! points satisfy `normal · x = bound` for one common facet. It is decided
//! by precomputing, for every point, the bit set of facets it lies on; a
//! face is internal if and only if the bit sets of its points have an empty
//! intersection. The faces are grouped by one sort of the `(d + 1) m` face
//! slots of the `m` simplices, so everything is `O(d m log(d m))` plus the
//! point-facet incidence.

use crate::hull::Facet;
use crate::matrix::Matrix;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::ops::Range;
use std::sync::OnceLock;

/// Failure of [`faces`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum FacesError {
    /// A facet normal does not have one entry per point coordinate.
    #[error("a facet normal has {found} entries for {expected} coordinates")]
    Dimension {
        /// Number of point coordinates.
        expected: usize,
        /// Entries of the offending normal.
        found: usize,
    },
    /// The simplex list is not a whole number of simplices with `d + 1`
    /// labels each.
    #[error("{len} simplex labels are not a multiple of {width}")]
    Shape {
        /// Number of labels given.
        len: usize,
        /// Labels per simplex.
        width: usize,
    },
    /// A simplex label is not a row of the point matrix.
    #[error("simplex label {0} is not a point")]
    UnknownPoint(u32),
    /// A facet value `normal · x` does not fit `i128`.
    #[error("a facet value does not fit a 128-bit integer")]
    Overflow,
    /// The simplices have more face slots than a `u32` index supports.
    #[error("{0} face slots exceed the supported maximum of 2^32 - 1")]
    TooManyFaces(usize),
    /// An internal invariant failed. This indicates a bug.
    #[error("internal invariant of the face computation violated")]
    Internal,
}

/// The distinct codimension-1 faces of a list of simplices.
///
/// Faces are numbered `0..len()` in lexicographic order of their point
/// labels. Each simplex has `d + 1` face slots: slot `k` is the face
/// opposite its `k`-th vertex (the simplex without its `k`-th label).
#[derive(Clone, Debug)]
pub struct Faces {
    /// Points per face, `d`.
    width: usize,
    /// Number of simplices.
    count: usize,
    /// `width` increasing point labels per face.
    labels: Vec<u32>,
    /// Whether each face is internal.
    internal: Vec<bool>,
    /// The simplices containing face `f` are
    /// `simplices[offsets[f]..offsets[f + 1]]`.
    offsets: Vec<u32>,
    /// Containing simplices, increasing within each face.
    simplices: Vec<u32>,
    /// `width + 1` face numbers per simplex, one per slot; computed on first
    /// use if the labels of every simplex increase.
    slots: OnceLock<Vec<u32>>,
}

impl PartialEq for Faces {
    fn eq(&self, other: &Self) -> bool {
        // The slots may not have been computed yet on one side.
        self.width == other.width
            && self.count == other.count
            && self.labels == other.labels
            && self.internal == other.internal
            && self.offsets == other.offsets
            && self.simplices == other.simplices
            && self.slots() == other.slots()
    }
}

impl Eq for Faces {}

/// One face of [`Faces`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Face<'a> {
    /// The `d` point labels of the face, increasing.
    pub labels: &'a [u32],
    /// Whether the face is internal: its points do not all lie on one facet
    /// of the polytope (Julia's `internal_faces` membership).
    pub internal: bool,
    /// The simplices containing the face, increasing. An internal face of
    /// simplex `s` gives Julia's face clause `-s ∨ t_1 ∨ ...` over the other
    /// simplices `t_i` listed here.
    pub simplices: &'a [u32],
}

impl Faces {
    /// Number of distinct faces.
    pub fn len(&self) -> usize {
        self.internal.len()
    }

    /// Whether there are no faces (no simplices).
    pub fn is_empty(&self) -> bool {
        self.internal.is_empty()
    }

    /// Face number `face`, if it exists.
    pub fn get(&self, face: u32) -> Option<Face<'_>> {
        let f = usize::try_from(face).ok()?;
        let start = f.checked_mul(self.width)?;
        let labels = self.labels.get(start..start.checked_add(self.width)?)?;
        let internal = *self.internal.get(f)?;
        let simplices = self.simplices.get(self.range(f)?)?;
        Some(Face {
            labels,
            internal,
            simplices,
        })
    }

    /// Where the simplices of face `f` lie in the list of all faces'
    /// simplices, one face after the other.
    pub(super) fn range(&self, f: usize) -> Option<Range<usize>> {
        let from = usize::try_from(*self.offsets.get(f)?).ok()?;
        let to = usize::try_from(*self.offsets.get(f.checked_add(1)?)?).ok()?;
        Some(from..to)
    }

    /// Number of simplices the faces were computed from.
    pub(crate) fn simplex_count(&self) -> usize {
        self.count
    }

    /// Points per face.
    pub(super) fn width(&self) -> usize {
        self.width
    }

    /// All faces in order.
    pub fn iter(&self) -> impl Iterator<Item = Face<'_>> {
        (0..u32::try_from(self.len()).unwrap_or(u32::MAX)).filter_map(|f| self.get(f))
    }

    /// The face numbers of simplex `simplex`, one per slot (slot `k` is the
    /// face opposite vertex `k`), if the simplex exists.
    pub fn of_simplex(&self, simplex: u32) -> Option<&[u32]> {
        let per_simplex = self.width.checked_add(1)?;
        let start = usize::try_from(simplex).ok()?.checked_mul(per_simplex)?;
        self.slots().get(start..start.checked_add(per_simplex)?)
    }

    /// The face numbers of all simplices.
    ///
    /// For increasing labels, dropping an earlier label gives a
    /// lexicographically larger face, so the faces of one simplex, met in
    /// increasing order, fill its slots from the last to the first.
    fn slots(&self) -> &[u32] {
        self.slots.get_or_init(|| {
            let per_simplex = self.width.saturating_add(1);
            let mut slots = vec![0u32; self.simplices.len()];
            let mut open = vec![per_simplex; self.count];
            for (f, face) in (0u32..).zip(self.iter()) {
                for &s in face.simplices {
                    let Some((s, open)) = usize::try_from(s)
                        .ok()
                        .and_then(|s| Some((s, open.get_mut(s)?)))
                    else {
                        continue;
                    };
                    *open = open.saturating_sub(1);
                    let index = s.saturating_mul(per_simplex).saturating_add(*open);
                    if let Some(slot) = slots.get_mut(index) {
                        *slot = f;
                    }
                }
            }
            slots
        })
    }
}

/// The distinct codimension-1 faces of `simplices` (`d + 1` zero-based point
/// labels per simplex, as returned by [`crate::lattice::simplices`]), each
/// classified as internal or boundary against the polytope's `facets` (as
/// returned by [`crate::hull::facets`]) and listed with the simplices
/// containing it.
pub fn faces(points: &Matrix, facets: &[Facet], simplices: &[u32]) -> Result<Faces, FacesError> {
    faces_until(points, facets, simplices, &|| false)?.ok_or(FacesError::Internal)
}

/// [`faces`], or `None` if `interrupted` returned `true`. It is asked between
/// the steps, every 65536 face slots and between the parts of a long sort;
/// only labels too large for a key of 128 bits are sorted in one go.
pub fn faces_until(
    points: &Matrix,
    facets: &[Facet],
    simplices: &[u32],
    interrupted: &(dyn Fn() -> bool + Sync),
) -> Result<Option<Faces>, FacesError> {
    let d = points.columns();
    if let Some(facet) = facets.iter().find(|f| f.normal.len() != d) {
        return Err(FacesError::Dimension {
            expected: d,
            found: facet.normal.len(),
        });
    }
    let per_simplex = d.checked_add(1).ok_or(FacesError::Internal)?;
    if simplices.len().checked_rem(per_simplex) != Some(0) {
        return Err(FacesError::Shape {
            len: simplices.len(),
            width: per_simplex,
        });
    }
    if let Some(&label) = simplices
        .iter()
        .find(|&&l| usize::try_from(l).map_or(true, |l| l >= points.rows()))
    {
        return Err(FacesError::UnknownPoint(label));
    }
    let slot_count = simplices.len();
    let slot_count_u32 =
        u32::try_from(slot_count).map_err(|_| FacesError::TooManyFaces(slot_count))?;
    let words = facets.len().div_ceil(64).max(1);
    let on_facets = incidence(points, facets, words)?;

    let slots = Slots {
        simplices,
        per_simplex,
    };
    let bits = usize::BITS
        .checked_sub(points.rows().saturating_sub(1).leading_zeros())
        .ok_or(FacesError::Internal)?;
    let slot_bits = u32::BITS
        .checked_sub(slot_count_u32.leading_zeros())
        .ok_or(FacesError::Internal)?;
    let key_bits = u32::try_from(d)
        .ok()
        .and_then(|d| d.checked_mul(bits))
        .and_then(|b| b.checked_add(slot_bits))
        .unwrap_or(u32::MAX);
    let group = Group {
        slots,
        width: d,
        on_facets: &on_facets,
        words,
        interrupted,
    };
    if interrupted() {
        return Ok(None);
    }
    // The slots by face, and by slot number (so by simplex) within a face.
    if key_bits <= u64::BITS {
        let keys = slots.keys(bits, slot_bits, interrupted);
        let Some(keys): Option<Vec<u64>> = keys.ok_or(FacesError::Internal)? else {
            return Ok(None);
        };
        group.faces(keys.into_iter().map(|key| key.split(slot_bits)))
    } else if key_bits <= u128::BITS {
        let keys = slots.keys(bits, slot_bits, interrupted);
        let Some(keys): Option<Vec<u128>> = keys.ok_or(FacesError::Internal)? else {
            return Ok(None);
        };
        group.faces(keys.into_iter().map(|key| key.split(slot_bits)))
    } else {
        let order = slots.order(slot_count_u32);
        let mut previous = None;
        let mut face = 0u32;
        group.faces(order.into_iter().map(|s| {
            if previous.is_some_and(|p| slots.compare(p, s) != Ordering::Equal) {
                face = face.wrapping_add(1);
            }
            previous = Some(s);
            Some((face, s))
        }))
    }
}

/// The face slots of the simplices: slot `s` drops label `s % per_simplex` of
/// simplex `s / per_simplex`.
#[derive(Clone, Copy)]
struct Slots<'a> {
    simplices: &'a [u32],
    per_simplex: usize,
}

impl<'a> Slots<'a> {
    /// The simplex number and the labels of slot `slot`.
    fn get(self, slot: u32) -> Option<(usize, impl Iterator<Item = u32> + 'a)> {
        let slot = usize::try_from(slot).ok()?;
        let simplex = slot.checked_div(self.per_simplex)?;
        let dropped = slot.checked_rem(self.per_simplex)?;
        let start = simplex.checked_mul(self.per_simplex)?;
        let labels = self
            .simplices
            .get(start..start.checked_add(self.per_simplex)?)?;
        let kept = move |(i, &l): (usize, &u32)| (i != dropped).then_some(l);
        Some((simplex, labels.iter().enumerate().filter_map(kept)))
    }

    /// Lexicographic comparison of the labels of two slots.
    fn compare(self, a: u32, b: u32) -> Ordering {
        match (self.get(a), self.get(b)) {
            (Some((_, a)), Some((_, b))) => a.cmp(b),
            _ => Ordering::Equal,
        }
    }

    /// The slot numbers `0..count` sorted by labels, ties by slot number, for
    /// labels that do not fit a key.
    fn order(self, count: u32) -> Vec<u32> {
        let mut order: Vec<u32> = (0..count).collect();
        order.par_sort_unstable_by(|&a, &b| self.compare(a, b).then(a.cmp(&b)));
        order
    }

    /// The sorted keys of all slots: the labels, `bits` bits each, followed by
    /// the slot number in `slot_bits` bits. The keys are distinct, so their
    /// order does not depend on the threads. The outer `None` is a failure,
    /// the inner one an interruption.
    fn keys<K: Key>(
        self,
        bits: u32,
        slot_bits: u32,
        interrupted: &(dyn Fn() -> bool + Sync),
    ) -> Option<Option<Vec<K>>> {
        let key = |(slot, dropped, simplex): (u32, usize, &[u32])| {
            let mut key = K::default();
            for (i, &label) in simplex.iter().enumerate() {
                if i != dropped {
                    key = key.append(bits, label);
                }
            }
            key.append(slot_bits, slot)
        };
        let mut keys = Vec::with_capacity(self.simplices.len());
        let mut slot = 0u32;
        for simplex in self.simplices.chunks_exact(self.per_simplex) {
            if slot & 0xffff < 16 && interrupted() {
                return Some(None);
            }
            for dropped in 0..simplex.len() {
                keys.push(key((slot, dropped, simplex)));
                slot = slot.checked_add(1)?;
            }
        }
        let labels = u32::try_from(self.per_simplex).ok()?.checked_sub(1)?;
        let label_bits = bits.checked_mul(labels)?;
        let digit_bits = label_bits.min(DIGIT_BITS);
        let shift = label_bits.checked_add(slot_bits)?.checked_sub(digit_bits)?;
        Some(sort_until(&mut keys, shift, digit_bits, interrupted).then_some(keys))
    }
}

/// Fewer keys than this are sorted in one go, within about a tenth of a second.
const LONG: usize = if cfg!(test) { 64 } else { 1 << 20 };

/// Leading bits by which a longer list is divided into parts.
const DIGIT_BITS: u32 = 12;

/// Sorts distinct `keys`, whose bits above `shift` are below `2^digit_bits`.
/// Returns whether it finished, that is, `interrupted` never returned true.
#[allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "digits are below the number of parts, and all positions are at most the length"
)]
fn sort_until<K: Key>(
    keys: &mut [K],
    shift: u32,
    digit_bits: u32,
    interrupted: &(dyn Fn() -> bool + Sync),
) -> bool {
    let parallel = rayon::current_num_threads() > 1;
    let sort = |keys: &mut [K]| {
        if parallel {
            keys.par_sort_unstable();
        } else {
            keys.sort_unstable();
        }
    };
    if keys.len() < LONG {
        sort(keys);
        return true;
    }
    let mut ends = vec![0usize; 1 << digit_bits];
    for part in keys.chunks(1 << 20) {
        if interrupted() {
            return false;
        }
        for key in part {
            ends[key.digit(shift)] += 1;
        }
    }
    // The next free position of every part, and its end.
    let mut next = Vec::with_capacity(ends.len());
    let mut sum = 0;
    for end in &mut ends {
        next.push(sum);
        sum += *end;
        *end = sum;
    }
    // Every swap brings one key into its part.
    let mut steps = 0u32;
    for part in 0..ends.len() {
        while next[part] < ends[part] {
            steps = steps.wrapping_add(1);
            if steps.trailing_zeros() >= 20 && interrupted() {
                return false;
            }
            let position = next[part];
            let digit = keys[position].digit(shift);
            keys.swap(position, next[digit]);
            next[digit] += 1;
        }
    }
    let mut start = 0;
    let mut unchecked = 0;
    for end in ends {
        unchecked += end - start;
        if unchecked >= LONG {
            unchecked = 0;
            if interrupted() {
                return false;
            }
        }
        sort(&mut keys[start..end]);
        start = end;
    }
    true
}

/// A sort key: an unsigned integer filled from the low end.
trait Key: Copy + Default + Ord + Send {
    /// `self * 2^bits + value`, for `value < 2^bits` and enough free bits.
    fn append(self, bits: u32, value: u32) -> Self;
    /// The part above the low `bits` bits, as a number that differs between
    /// neighbours exactly when the parts do, and the low `bits <= 32` bits.
    fn split(self, bits: u32) -> Option<(Self, u32)>;
    /// `self / 2^shift`, which must fit.
    fn digit(self, shift: u32) -> usize;
}

macro_rules! key {
    ($integer:ty) => {
        impl Key for $integer {
            #[inline]
            fn append(self, bits: u32, value: u32) -> Self {
                self.wrapping_shl(bits) | Self::from(value)
            }
            #[inline]
            fn split(self, bits: u32) -> Option<(Self, u32)> {
                let high = self.wrapping_shr(bits);
                let low = u32::try_from(self ^ high.wrapping_shl(bits)).ok()?;
                Some((high, low))
            }
            #[inline]
            fn digit(self, shift: u32) -> usize {
                usize::try_from(self.wrapping_shr(shift)).unwrap_or(usize::MAX)
            }
        }
    };
}

key!(u64);
key!(u128);

/// Collects sorted slots into faces.
struct Group<'a> {
    slots: Slots<'a>,
    /// Points per face.
    width: usize,
    /// The facets of each point ([`incidence`]).
    on_facets: &'a [u64],
    /// Words per point in `on_facets`.
    words: usize,
    /// Asked now and then whether to give up.
    interrupted: &'a (dyn Fn() -> bool + Sync),
}

impl Group<'_> {
    /// The faces, from the slots in order, each with a value that is the same
    /// for slots of one face and differs between neighbouring faces. `None` if
    /// interrupted.
    fn faces<T: PartialEq>(
        &self,
        order: impl Iterator<Item = Option<(T, u32)>>,
    ) -> Result<Option<Faces>, FacesError> {
        let internal_error = || FacesError::Internal;
        let slot_count = self.slots.simplices.len();
        let mut faces = Faces {
            width: self.width,
            count: slot_count
                .checked_div(self.slots.per_simplex)
                .ok_or_else(internal_error)?,
            labels: Vec::new(),
            internal: Vec::new(),
            offsets: vec![0],
            simplices: Vec::with_capacity(slot_count),
            slots: OnceLock::new(),
        };
        // Simplices with increasing labels get their slots on demand.
        let increasing = self
            .slots
            .simplices
            .chunks_exact(self.slots.per_simplex)
            .all(|s| s.is_sorted_by(|a, b| a < b));
        let mut slots = vec![0u32; if increasing { 0 } else { slot_count }];
        let mut labels = Vec::with_capacity(self.width);
        let mut previous = None;
        let mut face = 0u32;
        let mut position = 0u32;
        for item in order {
            if position.trailing_zeros() >= 16 && (self.interrupted)() {
                return Ok(None);
            }
            let (value, slot) = item.ok_or_else(internal_error)?;
            let same = previous.as_ref() == Some(&value);
            if !same {
                if previous.is_some() {
                    faces.offsets.push(position);
                    face = face.checked_add(1).ok_or_else(internal_error)?;
                }
                labels.clear();
                labels.extend(self.slots.get(slot).ok_or_else(internal_error)?.1);
                faces.labels.extend_from_slice(&labels);
                faces.internal.push(
                    !on_common_facet(self.on_facets, self.words, &labels)
                        .ok_or_else(internal_error)?,
                );
                previous = Some(value);
            }
            let index = usize::try_from(slot).map_err(|_| internal_error())?;
            let simplex = index
                .checked_div(self.slots.per_simplex)
                .and_then(|s| u32::try_from(s).ok())
                .ok_or_else(internal_error)?;
            faces.simplices.push(simplex);
            position = position.checked_add(1).ok_or_else(internal_error)?;
            if !increasing {
                *slots.get_mut(index).ok_or_else(internal_error)? = face;
            }
        }
        if previous.is_some() {
            faces.offsets.push(position);
        }
        if !increasing {
            faces.slots = OnceLock::from(slots);
        }
        faces.labels.shrink_to_fit();
        faces.internal.shrink_to_fit();
        faces.offsets.shrink_to_fit();
        Ok(Some(faces))
    }
}

/// For every point, `words` 64-bit words whose bit `j` is set if the point
/// lies on facet `j` (`normal · x = bound`).
fn incidence(points: &Matrix, facets: &[Facet], words: usize) -> Result<Vec<u64>, FacesError> {
    let size = points
        .rows()
        .checked_mul(words)
        .ok_or(FacesError::Internal)?;
    let mut masks = vec![0u64; size];
    for (mask, point) in masks.chunks_exact_mut(words).zip(points.iter_rows()) {
        for (word, group) in mask.iter_mut().zip(facets.chunks(64)) {
            for (bit, facet) in (0u32..).zip(group) {
                let mut value: i128 = 0;
                for (&a, &x) in facet.normal.iter().zip(point) {
                    let term = i128::from(a)
                        .checked_mul(i128::from(x))
                        .ok_or(FacesError::Overflow)?;
                    value = value.checked_add(term).ok_or(FacesError::Overflow)?;
                }
                if value == i128::from(facet.bound) {
                    *word |= 1u64.checked_shl(bit).ok_or(FacesError::Internal)?;
                }
            }
        }
    }
    Ok(masks)
}

/// Whether all points of `face` lie on one common facet. `None` if a label
/// is not a point of `masks`.
fn on_common_facet(masks: &[u64], words: usize, face: &[u32]) -> Option<bool> {
    for w in 0..words {
        let mut common = u64::MAX;
        for &label in face {
            let index = usize::try_from(label)
                .ok()?
                .checked_mul(words)?
                .checked_add(w)?;
            common &= *masks.get(index)?;
        }
        if common != 0 {
            return Some(true);
        }
    }
    Some(false)
}

#[cfg(test)]
mod tests;
