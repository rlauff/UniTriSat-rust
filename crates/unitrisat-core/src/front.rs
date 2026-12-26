//! An advancing front that builds a regular unimodular triangulation directly,
//! or else a small candidate set around one, without enumerating simplices.
//!
//! A *lifting* is a list of integer height functions on the lattice points,
//! compared lexicographically (the first is the most significant): it stands
//! for `h_0 + eps h_1 + eps^2 h_2 + ...` with an infinitesimal `eps`. Its
//! regular subdivision is a triangulation unless heights tie on all levels.
//!
//! For a unimodular simplex `S` every lattice point `x` has integer barycentric
//! coordinates `lambda_i(x)`, and for each level the integer
//! `e(x) = h(x) - sum_i lambda_i(x) h(s_i)` is the height of `x` above the
//! lifted simplex. `S` is a cell of the regular triangulation exactly if no
//! `e(x)` is lexicographically negative; it is then called *clean*. The
//! simplex on the other side of the ridge opposite to `s_i` is `S` with `s_i`
//! replaced by the point that minimises `e(x) / -lambda_i(x)` over
//! `lambda_i(x) < 0`. The front only takes points with `lambda_i(x) = -1`,
//! the apexes that keep the simplex unimodular, and among them the
//! lexicographically lowest `e(x)`. That choice depends on the ridge and the
//! side only, not on `S`.
//!
//! [`front`] closes a seed simplex under this step. A *defect* is a simplex
//! that is not clean, a ridge with points beyond it but none at distance one,
//! a simplex dropped for having more than `below` points strictly under it on
//! the first level, or reaching `cap`. Without defects the result is the
//! regular triangulation of the lifting: every simplex is clean, so they are
//! cells of one subdivision, and every internal ridge has its neighbour, so
//! they are all cells reachable from the seed, which is all of them. It is
//! unimodular by construction. A *strict* front looks for points below most of
//! its simplices only among the apexes, so it may miss defects of the first
//! kind; [`regular_triangulation`] therefore relies on the certificate below. With
//! defects the result is a candidate set for a SAT search
//! ([`crate::cnf::compact()`]), best united over several liftings.
//!
//! # Liftings that work
//!
//! First level: the unimodular-invariant form `sum_F a_F a_F^T` over the facet
//! normals. Second level: [`principal_form`], a random form of Voronoi's
//! principal type `sum c_ij (y_i + ... + y_j)^2`, where `y` are the facet
//! normals at a unimodular vertex in a random order; its Delaunay
//! triangulation of the whole lattice is the alcove triangulation, which is
//! unimodular. Third level: random integers. Random heights alone as the
//! second level leave large cospherical cells badly triangulated.
//!
//! # Attempts
//!
//! [`regular_triangulation`] tries a few fronts with fresh seeds and principal
//! forms and returns the first one without defects that passes the
//! certificate. Its fronts are *strict*: they end at the first defect, so a
//! failed attempt costs little more than the walk to the first clean simplex.
//! Failing says nothing about the polytope: it may have unimodular or regular
//! unimodular triangulations all the same. Callers then need another search.
//!
//! # Certificate
//!
//! [`is_triangulation`] accepts a list of simplices if each is unimodular,
//! every ridge lies in two simplices whose opposite vertices are on opposite
//! sides or in one simplex and on a facet of the polytope, and a generic
//! point is covered exactly once. Then the number of simplices covering a
//! point does not change across any ridge, so it is one everywhere, and the
//! simplices meet face to face (both arguments are those for the models of
//! [`crate::cnf::compact()`]: the certificate checks what its clauses state);
//! no pairwise intersection test is needed. It uses the given `points` and
//! `facets` and nothing of how the simplices were found. [`regular_heights`] checks that the lifting is strictly convex
//! across every internal ridge, which makes a triangulation the regular one
//! of the lifting, and returns one integer per point with the same property:
//! `sum_l h_l M^(L-1-l)` for an `M` larger than every sum of the lower-level
//! heights of an apex above the neighbouring simplex.
//!
//! All arithmetic is exact and checked: heights and coordinates are `i64`,
//! the inverse is computed fraction-free in `i128`, the combined heights are
//! `rug` integers. Where a bound shows that no value can exceed `2^63`, an
//! analysis uses wrapping `i64` arithmetic, which is then exact: one pass over
//! the points for the first level, the lower levels only where it ties, and
//! the apexes of each ridge from the points sorted by the ridge normal (the
//! sortings are cached, as few normals recur in most triangulations). Inverses
//! are computed in floating point and accepted only after an exact check.
//! `stop` is polled once per batch of 256 analysed simplices (each costs
//! `O(n d)`) and between the steps of the certificate, which is where a
//! deadline goes.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Arc, RwLock};

use rayon::prelude::*;
use rug::Integer;

use crate::hull::Facet;
use crate::matrix::Matrix;

/// Failure of [`front`] and its helpers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum FrontError {
    /// A level, the seed or a form does not fit the points.
    #[error("the lifting, seed or form does not fit the points")]
    Shape,
    /// A simplex key needs more than 128 bits.
    #[error("too many points for this dimension")]
    Size,
    /// An intermediate value does not fit its integer type.
    #[error("integer overflow in the advancing front")]
    Overflow,
    /// No generic point was found for the covering test.
    #[error("no generic point found for the covering test")]
    Generic,
}

/// Simplices analysed between two polls of `stop`, at first; later a quarter
/// of those analysed before, up to [`LARGE_BATCH`], so that threads have
/// enough to share and a front that fails early does little in vain.
const BATCH: usize = 256;

/// Simplices between two polls of `stop` at most, in a front and in the certificate.
const LARGE_BATCH: usize = 8192;

/// Simplices of a batch that one task analyses.
const TASK: usize = 32;

/// Parts of a hash table that threads fill at the same time.
fn shards() -> usize {
    rayon::current_num_threads().clamp(1, 64)
}

/// Whether the bit of `position` is set.
fn is_known(known: u32, position: usize) -> bool {
    u32::try_from(position).is_ok_and(|p| p < 32 && known.wrapping_shr(p) & 1 == 1)
}

/// The part of a table of `shards` parts that holds `key`.
fn shard(key: u128, shards: usize) -> usize {
    if shards <= 1 {
        return 0;
    }
    let mut hash = Fold::default();
    hash.write_u128(key);
    // Not the bits that the table itself uses.
    let hash = mix(hash.finish());
    usize::try_from(hash.checked_rem(shards as u64).unwrap_or(0)).unwrap_or(0)
}

/// Result of [`front`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Front {
    /// The simplices, `d + 1` ascending labels each.
    pub simplices: Vec<u32>,
    /// Number of defects; zero means a regular unimodular triangulation.
    pub defects: usize,
    /// Simplices analysed, including the walk to the first clean one.
    pub analysed: usize,
    /// Whether `stop` ended the search early (counted as a defect too).
    pub stopped: bool,
}

/// What [`Work::analyze`] finds for one simplex.
#[derive(Debug, PartialEq, Eq)]
struct Analysis {
    clean: bool,
    below: usize,
    /// Per ridge (opposite to the vertex of the same position): the apex.
    partner: Vec<Option<u32>>,
    /// Ridges with points beyond them but no apex at distance one.
    missing: usize,
}

struct Work<'a> {
    points: &'a Matrix,
    levels: &'a [Vec<i64>],
    width: usize,
    /// Per coordinate, then `1` for the constant: the largest absolute value.
    extent: Vec<i128>,
    /// Per level: the largest absolute height.
    tallest: Vec<i128>,
    /// Per point: its height on the first level, then its coordinates.
    packed: Vec<i64>,
    /// [`Slices`] per primitive ridge normal (first nonzero entry positive).
    slices: RwLock<HashMap<Vec<i64>, Arc<Slices>, Fast>>,
}

/// The points ordered by the value of one linear form, and then by label: the
/// points at lattice distance one beyond a ridge with this normal are one run.
struct Slices {
    order: Vec<(i64, u32)>,
    min: i64,
    max: i64,
}

/// Points stored in [`Work::slices`] at most, over all normals: in polytopes
/// whose triangulations have few ridge directions (boxes, dilated simplices,
/// alcoved polytopes) every normal fits; otherwise the scan takes over.
const SLICED: usize = 1 << 24;

/// A strict front looks for points below a simplex among all points for its
/// first `SAMPLED` simplices, where most failing fronts fail, and then for
/// every 16th; for the others only among the apexes. A point that is missed
/// costs time, not correctness: then some ridge is not convex, or the
/// simplices are no triangulation, and the certificate refuses them.
const SAMPLED: usize = 4096;

/// Hasher for the integer keys of the front (labels and normals, not chosen
/// by an adversary): one multiply per word and a final [`mix`].
#[derive(Default)]
struct Fold(u64);

impl Hasher for Fold {
    fn finish(&self) -> u64 {
        mix(self.0)
    }

    fn write(&mut self, bytes: &[u8]) {
        for chunk in bytes.chunks(8) {
            let mut word = [0u8; 8];
            for (w, &b) in word.iter_mut().zip(chunk) {
                *w = b;
            }
            self.write_u64(u64::from_le_bytes(word));
        }
    }

    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(26) ^ x).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }

    fn write_u128(&mut self, x: u128) {
        let [low, high] =
            [x, x.wrapping_shr(64)].map(|v| u64::try_from(v & u128::from(u64::MAX)).unwrap_or(0));
        self.write_u64(low);
        self.write_u64(high);
    }

    fn write_usize(&mut self, x: usize) {
        self.write_u64(u64::try_from(x).unwrap_or(u64::MAX));
    }
}

type Fast = BuildHasherDefault<Fold>;

/// The inverse of a square integer matrix (`k` rows of `k`) if it is
/// unimodular, as rows. A floating-point Gauss-Jordan inverse is rounded and
/// accepted only if its exact product with `rows` is the identity, which
/// proves it is the inverse; otherwise [`unimodular_inverse`] decides.
fn fast_inverse(rows: &[Vec<i64>]) -> Result<Option<Vec<Vec<i64>>>, FrontError> {
    let k = rows.len();
    let mut m: Vec<Vec<f64>> = Vec::with_capacity(k);
    for (i, row) in rows.iter().enumerate() {
        if row.len() != k {
            return Err(FrontError::Shape);
        }
        #[allow(clippy::cast_precision_loss, reason = "only a guess, verified below")]
        let line = row
            .iter()
            .map(|&v| v as f64)
            .chain((0..k).map(|j| f64::from(u8::from(i == j))));
        m.push(line.collect());
    }
    let mut ok = true;
    for c in 0..k {
        let pivot_at = m
            .iter()
            .enumerate()
            .skip(c)
            .max_by(|a, b| {
                let x = a.1.get(c).map_or(0.0, |v| v.abs());
                let y = b.1.get(c).map_or(0.0, |v| v.abs());
                x.total_cmp(&y)
            })
            .map(|(i, _)| i);
        let Some(p) = pivot_at else {
            ok = false;
            break;
        };
        m.swap(c, p);
        let (head, tail) = m.split_at_mut(c);
        let Some((pivot_row, rest)) = tail.split_first_mut() else {
            ok = false;
            break;
        };
        let pivot = pivot_row.get(c).copied().unwrap_or(0.0);
        if pivot.abs() < 1e-9 {
            ok = false;
            break;
        }
        let scale = pivot.recip();
        for v in pivot_row.iter_mut() {
            *v *= scale;
        }
        for row in head.iter_mut().chain(rest.iter_mut()) {
            let f = row.get(c).copied().unwrap_or(0.0);
            if f != 0.0 {
                for (v, &pv) in row.iter_mut().zip(pivot_row.iter()) {
                    *v -= f * pv;
                }
            }
        }
    }
    if ok {
        let mut out: Vec<Vec<i64>> = Vec::with_capacity(k);
        for row in &m {
            let mut line = Vec::with_capacity(k);
            for &v in row.iter().skip(k) {
                let r = v.round();
                if !r.is_finite() || r.abs() >= 1e15 || (v - r).abs() > 0.25 {
                    ok = false;
                    break;
                }
                #[allow(clippy::cast_possible_truncation, reason = "integral and below 2^50")]
                line.push(r as i64);
            }
            out.push(line);
        }
        // Exact check: rows times out is the identity.
        if ok {
            for (i, row) in rows.iter().enumerate() {
                for j in 0..k {
                    let mut sum = 0i128;
                    for (&a, line) in row.iter().zip(&out) {
                        let b = line.get(j).copied().ok_or(FrontError::Shape)?;
                        sum = i128::from(a)
                            .checked_mul(i128::from(b))
                            .and_then(|p| sum.checked_add(p))
                            .ok_or(FrontError::Overflow)?;
                    }
                    if sum != i128::from(i == j) {
                        ok = false;
                    }
                }
            }
        }
        if ok {
            return Ok(Some(out));
        }
    }
    unimodular_inverse(
        rows.iter()
            .map(|r| r.iter().map(|&v| i128::from(v)).collect())
            .collect(),
    )
}

/// Fraction-free Gauss-Jordan elimination: the inverse of a square integer
/// matrix if its determinant is `1` or `-1`, as rows.
fn unimodular_inverse(mut rows: Vec<Vec<i128>>) -> Result<Option<Vec<Vec<i64>>>, FrontError> {
    let k = rows.len();
    for (i, row) in rows.iter_mut().enumerate() {
        if row.len() != k {
            return Err(FrontError::Shape);
        }
        row.extend((0..k).map(|j| i128::from(i == j)));
    }
    let mut previous: i128 = 1;
    for c in 0..k {
        let found = rows
            .iter()
            .enumerate()
            .skip(c)
            .find(|(_, row)| row.get(c).is_some_and(|&v| v != 0))
            .map(|(i, _)| i);
        let Some(p) = found else { return Ok(None) };
        rows.swap(c, p);
        let pivot_row = rows.get(c).cloned().ok_or(FrontError::Shape)?;
        let pivot = pivot_row.get(c).copied().ok_or(FrontError::Shape)?;
        for (i, row) in rows.iter_mut().enumerate() {
            if i == c {
                continue;
            }
            let factor = row.get(c).copied().ok_or(FrontError::Shape)?;
            for (v, &pv) in row.iter_mut().zip(&pivot_row) {
                let a = pivot.checked_mul(*v).ok_or(FrontError::Overflow)?;
                let b = factor.checked_mul(pv).ok_or(FrontError::Overflow)?;
                let numerator = a.checked_sub(b).ok_or(FrontError::Overflow)?;
                *v = numerator
                    .checked_div(previous)
                    .ok_or(FrontError::Overflow)?;
            }
        }
        previous = pivot;
    }
    // The left block is now `previous` times the identity, `previous = ±det`.
    if previous != 1 && previous != -1 {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(k);
    for row in &rows {
        let mut line = Vec::with_capacity(k);
        for &v in row.iter().skip(k) {
            let v = v.checked_mul(previous).ok_or(FrontError::Overflow)?;
            line.push(i64::try_from(v).map_err(|_| FrontError::Overflow)?);
        }
        out.push(line);
    }
    Ok(Some(out))
}

/// `a - b * c`, checked.
pub(crate) fn sub_mul(a: i64, b: i64, c: i64) -> Result<i64, FrontError> {
    b.checked_mul(c)
        .and_then(|p| a.checked_sub(p))
        .ok_or(FrontError::Overflow)
}

/// `a + b * c`, checked.
pub(crate) fn add_mul(a: i64, b: i64, c: i64) -> Result<i64, FrontError> {
    b.checked_mul(c)
        .and_then(|p| a.checked_add(p))
        .ok_or(FrontError::Overflow)
}

/// The barycentric coordinates of the point `row` for a simplex with the
/// given inverse: `(row, 1)` times the inverse.
pub(crate) fn barycentric(
    inverse: &[Vec<i64>],
    row: &[i64],
    out: &mut Vec<i64>,
) -> Result<(), FrontError> {
    let (last, linear) = inverse.split_last().ok_or(FrontError::Shape)?;
    out.clone_from(last);
    for (&c, line) in row.iter().zip(linear) {
        for (l, &v) in out.iter_mut().zip(line) {
            *l = add_mul(*l, c, v)?;
        }
    }
    Ok(())
}

/// The row of a point.
fn point(points: &Matrix, label: u32) -> Result<&[i64], FrontError> {
    let label = usize::try_from(label).map_err(|_| FrontError::Shape)?;
    points.iter_rows().nth(label).ok_or(FrontError::Shape)
}

/// The inverse of the matrix of rows `(point, 1)` of a simplex; `None` if the
/// simplex is not unimodular.
pub(crate) fn simplex_inverse(
    points: &Matrix,
    simplex: &[u32],
) -> Result<Option<Vec<Vec<i64>>>, FrontError> {
    let mut rows = Vec::with_capacity(simplex.len());
    for &s in simplex {
        let mut row: Vec<i64> = point(points, s)?.to_vec();
        row.push(1);
        rows.push(row);
    }
    fast_inverse(&rows)
}

/// Bits per label so that `width` labels below `n` fit a 128-bit key.
fn key_bits(n: usize, width: usize) -> Result<u32, FrontError> {
    let bits = usize::BITS.saturating_sub(n.leading_zeros()).max(1);
    let total = u32::try_from(width).ok().and_then(|w| w.checked_mul(bits));
    if total.is_some_and(|t| t <= u128::BITS) {
        Ok(bits)
    } else {
        Err(FrontError::Size)
    }
}

/// Appends the `width` labels of a key made by [`pack`].
fn unpack(bits: u32, width: usize, key: u128, out: &mut Vec<u32>) {
    let start = out.len();
    let mask = u128::MAX.wrapping_shr(u128::BITS.saturating_sub(bits));
    let mut rest = key;
    for _ in 0..width {
        out.push(u32::try_from(rest & mask).unwrap_or(u32::MAX));
        rest = rest.wrapping_shr(bits);
    }
    if let Some(labels) = out.get_mut(start..) {
        labels.reverse();
    }
}

/// The labels packed into one key.
fn pack(bits: u32, labels: impl Iterator<Item = u32>) -> u128 {
    labels.fold(0u128, |k, x| k.wrapping_shl(bits) | u128::from(x))
}

/// The smallest `row · key` over the rows of `packed` (`S` values each) named
/// by `run`, and the labels that attain it, ascending. Wrapping arithmetic as
/// in [`sweep`]. `None` if a label has no such row.
fn lowest<const S: usize>(
    packed: &[i64],
    run: &[(i64, u32)],
    key: &[i64],
) -> Option<(i64, Vec<u32>)> {
    let key: &[i64; S] = key.try_into().ok()?;
    let mut best = i64::MAX;
    let mut tied = Vec::new();
    for &(_, label) in run {
        let start = usize::try_from(label).ok()?.checked_mul(S)?;
        let row: &[i64; S] = packed.get(start..start.checked_add(S)?)?.try_into().ok()?;
        let e = row
            .iter()
            .zip(key)
            .fold(0i64, |s, (&a, &b)| s.wrapping_add(a.wrapping_mul(b)));
        if e < best {
            best = e;
            tied.clear();
        }
        if e == best {
            tied.push(label);
        }
    }
    Some((best, tied))
}

/// The points `x` (rows of `packed`, `S` values each) with
/// `x · key - constant` negative, counted, and those where it is zero. The
/// caller has bounded every partial sum below `2^63`, so wrapping arithmetic
/// is exact. `None` if the rows do not have `S` values.
fn sweep<const S: usize>(
    packed: &[i64],
    key: &[i64],
    constant: i64,
) -> Option<(usize, Vec<usize>)> {
    let key: &[i64; S] = key.try_into().ok()?;
    let mut below = 0usize;
    let mut zeros = Vec::new();
    for (x, row) in packed.chunks_exact(S).enumerate() {
        let row: &[i64; S] = row.try_into().ok()?;
        let e = row
            .iter()
            .zip(key)
            .fold(0i64, |s, (&a, &b)| s.wrapping_add(a.wrapping_mul(b)))
            .wrapping_sub(constant);
        if e < 0 {
            below = below.saturating_add(1);
        } else if e == 0 {
            zeros.push(x);
        }
    }
    Some((below, zeros))
}

impl<'a> Work<'a> {
    fn new(points: &'a Matrix, levels: &'a [Vec<i64>], width: usize) -> Self {
        let mut extent = vec![0i128; points.columns()];
        for row in points.iter_rows() {
            for (e, &v) in extent.iter_mut().zip(row) {
                *e = (*e).max(i128::from(v).abs());
            }
        }
        extent.push(1);
        let tallest = levels
            .iter()
            .map(|l| l.iter().map(|&h| i128::from(h).abs()).max().unwrap_or(0))
            .collect();
        let mut packed = Vec::with_capacity(points.rows().saturating_mul(width));
        let first = levels.first().map_or(&[][..], Vec::as_slice);
        for (row, &h) in points.iter_rows().zip(first) {
            packed.push(h);
            packed.extend_from_slice(row);
        }
        Self {
            points,
            levels,
            width,
            extent,
            tallest,
            packed,
            slices: RwLock::new(HashMap::default()),
        }
    }

    /// `None` if the simplex is not unimodular.
    /// Unless `full`, a simplex may be called clean although a point other
    /// than its apexes is below it (see [`SAMPLED`]). The ridges whose bit is
    /// set in `known` may be left out: they get no apex.
    fn analyze(
        &self,
        simplex: &[u32],
        full: bool,
        known: u32,
    ) -> Result<Option<Analysis>, FrontError> {
        let Some(inverse) = simplex_inverse(self.points, simplex)? else {
            return Ok(None);
        };
        if let Some(found) = self.local(simplex, &inverse, full, known)? {
            return Ok(Some(found));
        }
        self.scan(simplex, &inverse).map(Some)
    }

    /// The points ordered by `normal · x`, from the cache or computed and
    /// cached; `None` if the values may overflow or the cache is full.
    fn slices(&self, normal: &[i64]) -> Option<Arc<Slices>> {
        if let Some(found) = self.slices.read().ok()?.get(normal) {
            return Some(Arc::clone(found));
        }
        let mut bound = 0i128;
        for (&u, &e) in normal.iter().zip(&self.extent) {
            bound = bound.checked_add(i128::from(u).checked_abs()?.checked_mul(e)?)?;
        }
        if bound >= i128::from(i64::MAX) {
            return None;
        }
        // |normal · x| <= bound < 2^63 for every point, so no partial sum wraps.
        let mut order: Vec<(i64, u32)> = Vec::with_capacity(self.points.rows());
        for (x, row) in self.points.iter_rows().enumerate() {
            let value = row
                .iter()
                .zip(normal)
                .fold(0i64, |s, (&c, &u)| s.wrapping_add(c.wrapping_mul(u)));
            order.push((value, u32::try_from(x).ok()?));
        }
        order.sort_unstable();
        let min = order.first()?.0;
        let max = order.last()?.0;
        let found = Arc::new(Slices { order, min, max });
        let mut cache = self.slices.write().ok()?;
        let stored = cache.len().saturating_mul(self.points.rows());
        if stored < SLICED {
            cache.insert(normal.to_vec(), Arc::clone(&found));
        }
        Some(found)
    }

    /// The analysis of [`Work::scan`] without a scan for the apexes: the points
    /// at distance one beyond each ridge are looked up in [`Work::slices`], and
    /// the heights above the simplex use wrapping `i64` arithmetic where a
    /// bound shows it is exact. `None` if a bound or the cache does not allow
    /// this; the result is the same as that of the scan otherwise.
    fn local(
        &self,
        simplex: &[u32],
        inverse: &[Vec<i64>],
        full: bool,
        known: u32,
    ) -> Result<Option<Analysis>, FrontError> {
        // e_l(x) = h_l(x) - form_l · (x, 1), with form_l[c] = sum_i inverse[c][i] h_l(s_i).
        let mut forms: Vec<Vec<i64>> = Vec::with_capacity(self.levels.len());
        // The vertices with nonzero height, few on the levels of a pulling.
        let mut high: Vec<(usize, i64)> = Vec::with_capacity(self.width);
        for (level, &tallest) in self.levels.iter().zip(&self.tallest) {
            high.clear();
            for (i, &s) in simplex.iter().enumerate() {
                let s = usize::try_from(s).map_err(|_| FrontError::Shape)?;
                let h = level.get(s).copied().ok_or(FrontError::Shape)?;
                if h != 0 {
                    high.push((i, h));
                }
            }
            let mut form = Vec::with_capacity(self.width);
            let mut bound = tallest;
            for (line, &e) in inverse.iter().zip(&self.extent) {
                let mut v = 0i128;
                for &(i, h) in &high {
                    let m = line.get(i).copied().ok_or(FrontError::Shape)?;
                    v = i128::from(m)
                        .checked_mul(i128::from(h))
                        .and_then(|p| v.checked_add(p))
                        .ok_or(FrontError::Overflow)?;
                }
                let Some(b) = v
                    .checked_abs()
                    .and_then(|a| a.checked_mul(e))
                    .and_then(|a| bound.checked_add(a))
                else {
                    return Ok(None);
                };
                bound = b;
                let Ok(v) = i64::try_from(v) else {
                    return Ok(None);
                };
                form.push(v);
            }
            // |e_l(x)| and all its partial sums are at most `bound`.
            if bound >= i128::from(i64::MAX) {
                return Ok(None);
            }
            forms.push(form);
        }
        let height = |l: usize, x: usize, row: &[i64]| -> i64 {
            let (Some(level), Some(form)) = (self.levels.get(l), forms.get(l)) else {
                return 0;
            };
            let (last, linear) = form.split_last().unwrap_or((&0, &[]));
            let start = level.get(x).copied().unwrap_or(0).wrapping_sub(*last);
            row.iter()
                .zip(linear)
                .fold(start, |s, (&c, &w)| s.wrapping_sub(c.wrapping_mul(w)))
        };
        // First level for all points at once: e_0(x) = (h_0(x), x) · key - form_0[d].
        let (constant, linear) = forms
            .first()
            .and_then(|f| f.split_last())
            .ok_or(FrontError::Shape)?;
        let key: Vec<i64> = std::iter::once(1)
            .chain(linear.iter().map(|&w| w.wrapping_neg()))
            .collect();
        let (mut below, zeros) = if full {
            let swept = match self.width {
                3 => sweep::<3>(&self.packed, &key, *constant),
                4 => sweep::<4>(&self.packed, &key, *constant),
                5 => sweep::<5>(&self.packed, &key, *constant),
                6 => sweep::<6>(&self.packed, &key, *constant),
                7 => sweep::<7>(&self.packed, &key, *constant),
                8 => sweep::<8>(&self.packed, &key, *constant),
                9 => sweep::<9>(&self.packed, &key, *constant),
                10 => sweep::<10>(&self.packed, &key, *constant),
                11 => sweep::<11>(&self.packed, &key, *constant),
                12 => sweep::<12>(&self.packed, &key, *constant),
                13 => sweep::<13>(&self.packed, &key, *constant),
                _ => None,
            };
            let Some(swept) = swept else {
                return Ok(None);
            };
            swept
        } else {
            (0, Vec::new())
        };
        let mut clean = below == 0;
        for &x in &zeros {
            if !clean {
                break;
            }
            // The vertices are on the simplex on every level.
            if u32::try_from(x).is_ok_and(|x| simplex.contains(&x)) {
                continue;
            }
            let row = self.points.iter_rows().nth(x).ok_or(FrontError::Shape)?;
            let negative = (1..self.levels.len())
                .map(|l| height(l, x, row))
                .find(|&v| v != 0)
                .is_some_and(|v| v < 0);
            clean = !negative;
        }
        let d = self.width.saturating_sub(1);
        let mut partner = Vec::with_capacity(self.width);
        let mut missing = 0usize;
        let mut normal = vec![0i64; d];
        for i in 0..self.width {
            if is_known(known, i) {
                partner.push(None);
                continue;
            }
            // lambda_i(x) = offset + normal · x.
            for (u, line) in normal.iter_mut().zip(inverse) {
                *u = line.get(i).copied().ok_or(FrontError::Shape)?;
            }
            let offset = inverse
                .get(d)
                .and_then(|line| line.get(i))
                .copied()
                .ok_or(FrontError::Shape)?;
            let negative = normal.iter().find(|&&u| u != 0).is_some_and(|&u| u < 0);
            if negative {
                for u in &mut normal {
                    let Some(v) = u.checked_neg() else {
                        return Ok(None);
                    };
                    *u = v;
                }
            }
            let Some(slices) = self.slices(&normal) else {
                return Ok(None);
            };
            // With sign s = -1 if negated: lambda_i(x) = offset + s v(x), v the cached value.
            let (Some(minus), Some(target)) = (offset.checked_neg(), offset.checked_add(1)) else {
                return Ok(None);
            };
            let (beyond, target) = if negative {
                (slices.max > offset, target)
            } else {
                (
                    slices.min < minus,
                    target.checked_neg().ok_or(FrontError::Overflow)?,
                )
            };
            let start = slices.order.partition_point(|&(v, _)| v < target);
            let run = slices.order.get(start..).unwrap_or_default();
            let run = run
                .get(..run.partition_point(|&(v, _)| v == target))
                .unwrap_or_default();
            let lowest = match self.width {
                3 => lowest::<3>(&self.packed, run, &key),
                4 => lowest::<4>(&self.packed, run, &key),
                5 => lowest::<5>(&self.packed, run, &key),
                6 => lowest::<6>(&self.packed, run, &key),
                7 => lowest::<7>(&self.packed, run, &key),
                8 => lowest::<8>(&self.packed, run, &key),
                9 => lowest::<9>(&self.packed, run, &key),
                10 => lowest::<10>(&self.packed, run, &key),
                11 => lowest::<11>(&self.packed, run, &key),
                12 => lowest::<12>(&self.packed, run, &key),
                13 => lowest::<13>(&self.packed, run, &key),
                _ => None,
            };
            let Some((value, tied)) = lowest else {
                return Ok(None);
            };
            // Ties on the first level are decided by the lower ones, then by label.
            let mut tied = tied
                .into_iter()
                .map(|label| {
                    let x = usize::try_from(label).map_err(|_| FrontError::Shape)?;
                    Ok((label, x, point(self.points, label)?))
                })
                .collect::<Result<Vec<_>, FrontError>>()?;
            // `value` is below 2^63 with the constant, by the bound above.
            let e = value.wrapping_sub(*constant);
            // The first nonzero height of the lowest point, which matters
            // unless all points were tested.
            let mut sign = if full { 1 } else { e };
            for l in 1..self.levels.len() {
                if tied.is_empty() || tied.len() == 1 && sign != 0 {
                    break;
                }
                let heights: Vec<i64> = tied.iter().map(|&(_, x, row)| height(l, x, row)).collect();
                let least = heights.iter().copied().min().unwrap_or(0);
                let mut heights = heights.into_iter();
                tied.retain(|_| heights.next() == Some(least));
                if sign == 0 {
                    sign = least;
                }
            }
            let best = tied.first().map(|&(label, ..)| label);
            if best.is_some() && !full {
                below = below.saturating_add(usize::from(e < 0));
                clean &= sign >= 0;
            }
            if beyond && best.is_none() {
                missing = missing.saturating_add(1);
            }
            partner.push(best);
        }
        Ok(Some(Analysis {
            clean,
            below,
            partner,
            missing,
        }))
    }

    /// The analysis by a scan over all points with checked arithmetic.
    fn scan(&self, simplex: &[u32], inverse: &[Vec<i64>]) -> Result<Analysis, FrontError> {
        // Heights of the vertices of the simplex, per level.
        let mut corner = Vec::with_capacity(self.levels.len());
        for level in self.levels {
            let mut heights = Vec::with_capacity(self.width);
            for &s in simplex {
                let s = usize::try_from(s).map_err(|_| FrontError::Shape)?;
                heights.push(level.get(s).copied().ok_or(FrontError::Shape)?);
            }
            corner.push(heights);
        }
        let mut clean = true;
        let mut below = 0usize;
        let mut best: Vec<Option<(Vec<i64>, u32)>> = vec![None; self.width];
        let extend = |key: &mut Vec<i64>, x: usize, lambda: &[i64], count: usize| {
            for (level, heights) in (self.levels.iter().zip(&corner))
                .take(count)
                .skip(key.len())
            {
                let mut e = level.get(x).copied().ok_or(FrontError::Shape)?;
                for (&l, &h) in lambda.iter().zip(heights) {
                    e = sub_mul(e, l, h)?;
                }
                key.push(e);
            }
            Ok::<(), FrontError>(())
        };
        let mut beyond = vec![false; self.width];
        let mut lambda = vec![0i64; self.width];
        let mut spare = vec![0i64; self.width];
        // The heights of a point on the first levels; the others only where
        // these tie.
        let mut key: Vec<i64> = Vec::with_capacity(self.levels.len());
        for (x, row) in self.points.iter_rows().enumerate() {
            barycentric(inverse, row, &mut lambda)?;
            key.clear();
            extend(&mut key, x, &lambda, 1)?;
            if key.first() == Some(&0) {
                extend(&mut key, x, &lambda, usize::MAX)?;
            }
            if key.iter().find(|&&e| e != 0).is_some_and(|&e| e < 0) {
                clean = false;
                if key.first().is_some_and(|&e| e < 0) {
                    below = below.saturating_add(1);
                }
            }
            let label = u32::try_from(x).map_err(|_| FrontError::Size)?;
            for ((&l, slot), far) in lambda.iter().zip(best.iter_mut()).zip(beyond.iter_mut()) {
                if l < 0 {
                    *far = true;
                    if l != -1 {
                        continue;
                    }
                    let better = match slot {
                        Some((other, _)) if other.first() != key.first() => {
                            key.first() < other.first()
                        }
                        Some((other, at)) => {
                            let label_at = *at;
                            let at = usize::try_from(label_at).map_err(|_| FrontError::Shape)?;
                            barycentric(inverse, point(self.points, label_at)?, &mut spare)?;
                            extend(other, at, &spare, usize::MAX)?;
                            extend(&mut key, x, &lambda, usize::MAX)?;
                            key < *other
                        }
                        None => true,
                    };
                    if better {
                        *slot = Some((key.clone(), label));
                    }
                }
            }
        }
        let missing = best
            .iter()
            .zip(&beyond)
            .filter(|(b, far)| **far && b.is_none())
            .count();
        let partner = best.into_iter().map(|b| b.map(|b| b.1)).collect();
        Ok(Analysis {
            clean,
            below,
            partner,
            missing,
        })
    }
}

/// What one task of a [`front`] finds.
#[derive(Default)]
struct Task {
    /// The simplices that were not dropped, flat.
    kept: Vec<u32>,
    defects: usize,
    /// The keys of their neighbours, with the part of the table for them and
    /// the bit of the ridge between.
    next: Vec<(usize, u128, u32)>,
}

/// `simplex` with the vertex at `position` replaced by `apex`, ascending.
fn replaced(simplex: &[u32], position: usize, apex: u32) -> Vec<u32> {
    let mut out: Vec<u32> = simplex
        .iter()
        .enumerate()
        .map(|(i, &s)| if i == position { apex } else { s })
        .collect();
    out.sort_unstable();
    out
}

/// The advancing front of the module documentation.
///
/// `levels` is the lifting, one height per point and level. `seed` is any
/// unimodular simplex (`d + 1` labels); the front first walks from it to a
/// clean simplex. Simplices with more than `below` points strictly under them
/// on the first level are dropped. At most `cap` simplices are queued. A
/// `strict` front ends after the batch with its first defect, and looks for
/// points below its simplices only by samples, so that its result needs the
/// certificate even without defects. `stop` is
/// polled before every batch.
pub fn front(
    points: &Matrix,
    levels: &[Vec<i64>],
    seed: &[u32],
    below: usize,
    cap: usize,
    strict: bool,
    stop: &mut dyn FnMut() -> bool,
) -> Result<Front, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    let n = points.rows();
    if seed.len() != width || levels.is_empty() || levels.iter().any(|l| l.len() != n) {
        return Err(FrontError::Shape);
    }
    let bits = key_bits(n, width)?;
    let pack = |s: &[u32]| pack(bits, s.iter().copied());
    let work = Work::new(points, levels, width);
    let mut out = Front {
        simplices: Vec::new(),
        defects: 0,
        analysed: 0,
        stopped: false,
    };
    let mut first = seed.to_vec();
    first.sort_unstable();
    // Walk towards a clean simplex, crossing the ridges in turn. (Crossing the ridge that hides
    // the lowest point instead was tried and is much worse.) The walk may fail; the caller then
    // sees defects and retries with another seed or lifting.
    for hop in 0..width.saturating_mul(20) {
        out.analysed = out.analysed.saturating_add(1);
        let Some(a) = work.analyze(&first, true, 0)? else {
            break;
        };
        if a.clean || stop() {
            break;
        }
        let position = hop.checked_rem(width).ok_or(FrontError::Shape)?;
        if let Some(apex) = a.partner.get(position).copied().flatten() {
            first = replaced(&first, position, apex);
        }
    }
    // The keys of all simplices queued so far, in parts for the threads, with a bit for each
    // ridge across which the simplex was reached. There the apex is known: if both simplices are
    // clean, each is the neighbour of the other, and else the certificate of a strict front fails.
    let shards = shards();
    let mut seen: Vec<HashMap<u128, u32, Fast>> = vec![HashMap::default(); shards];
    let key = pack(&first);
    if let Some(part) = seen.get_mut(shard(key, shards)) {
        part.insert(key, 0);
    }
    let mut queued = 1usize;
    // Flat: `width` labels per simplex. Those before `at` are done.
    let mut queue = first;
    let mut at = 0usize;
    // First in, first out in batches: neither the threads nor the batches change the result.
    while let Some(rest) = queue.get(at..).filter(|b| !b.is_empty()) {
        if strict && out.defects > 0 {
            break;
        }
        if queued >= cap {
            out.defects = out.defects.saturating_add(1);
            break;
        }
        if stop() {
            out.stopped = true;
            out.defects = out.defects.saturating_add(1);
            break;
        }
        let done = out.simplices.len().checked_div(width).unwrap_or(0);
        let size = (done >> 2).clamp(BATCH, LARGE_BATCH);
        let batch = rest
            .get(..size.saturating_mul(width).min(rest.len()))
            .unwrap_or(rest);
        let full = !strict || done < SAMPLED;
        let tasks: Vec<Task> = batch
            .par_chunks(TASK.saturating_mul(width))
            .map(|simplices| {
                let mut task = Task::default();
                let mut other: Vec<u32> = Vec::with_capacity(width);
                for (i, simplex) in simplices.chunks_exact(width).enumerate() {
                    let key = pack(simplex);
                    let known = seen
                        .get(shard(key, shards))
                        .and_then(|part| part.get(&key))
                        .filter(|_| strict)
                        .map_or(0, |&known| known);
                    let full = full || i.trailing_zeros() >= 4;
                    let analysis = work.analyze(simplex, full, known)?;
                    let Some(a) = analysis.filter(|a| a.below <= below) else {
                        task.defects = task.defects.saturating_add(1);
                        continue;
                    };
                    task.defects = task
                        .defects
                        .saturating_add(a.missing)
                        .saturating_add(usize::from(!a.clean));
                    task.kept.extend_from_slice(simplex);
                    for (position, apex) in a.partner.iter().enumerate() {
                        let Some(apex) = *apex else { continue };
                        other.clear();
                        other.extend(
                            simplex.iter().enumerate().map(
                                |(i, &s)| {
                                    if i == position { apex } else { s }
                                },
                            ),
                        );
                        other.sort_unstable();
                        let key = pack(&other);
                        let back = other.iter().position(|&l| l == apex).unwrap_or(0);
                        let back = u32::try_from(back).ok().and_then(|b| 1u32.checked_shl(b));
                        task.next.push((shard(key, shards), key, back.unwrap_or(0)));
                    }
                }
                Ok(task)
            })
            .collect::<Result<_, FrontError>>()?;
        // Every part keeps its new keys with their place in the batch, which gives the order.
        let mut new: Vec<(usize, u128)> = seen
            .par_iter_mut()
            .enumerate()
            .flat_map_iter(|(own, part)| {
                let next = tasks.iter().flat_map(|task| &task.next).enumerate();
                let mut new = Vec::new();
                for (place, &(shard, key, back)) in next {
                    if shard != own {
                        continue;
                    }
                    let known = part.entry(key).or_insert_with(|| {
                        new.push((place, key));
                        0
                    });
                    *known |= back;
                }
                new
            })
            .collect();
        if shards > 1 {
            new.par_sort_unstable();
        }
        out.analysed = out
            .analysed
            .saturating_add(batch.len().checked_div(width).unwrap_or(0));
        for task in &tasks {
            out.defects = out.defects.saturating_add(task.defects);
            out.simplices.extend_from_slice(&task.kept);
        }
        at = at.saturating_add(batch.len());
        if at >= queue.len() >> 1 {
            queue.drain(..at);
            at = 0;
        }
        queued = queued.saturating_add(new.len());
        for (_, key) in new {
            unpack(bits, width, key, &mut queue);
        }
    }
    Ok(out)
}

/// The heights `sum_m c_m (m · x)^2` of all points, for integer linear
/// `forms` with `coefficients`.
pub fn quadratic_heights(
    points: &Matrix,
    forms: &[Vec<i64>],
    coefficients: &[i64],
) -> Result<Vec<i64>, FrontError> {
    if forms.len() != coefficients.len() || forms.iter().any(|m| m.len() != points.columns()) {
        return Err(FrontError::Shape);
    }
    let mut out = Vec::with_capacity(points.rows());
    for row in points.iter_rows() {
        let mut height = 0i64;
        for (form, &c) in forms.iter().zip(coefficients) {
            let mut value = 0i64;
            for (&a, &b) in form.iter().zip(row) {
                value = add_mul(value, a, b)?;
            }
            let square = value.checked_mul(value).ok_or(FrontError::Overflow)?;
            height = add_mul(height, square, c)?;
        }
        out.push(height);
    }
    Ok(out)
}

/// Random order, by `choose(k)`, a random number below `k`.
fn shuffle(list: &mut [Vec<i64>], choose: &mut dyn FnMut(usize) -> usize) {
    for i in (1..list.len()).rev() {
        let j = choose(i.saturating_add(1)).min(i);
        list.swap(i, j);
    }
}

/// A point with its tight facet normals.
type Corner = (usize, Vec<Vec<i64>>);

/// A random vertex with `d` tight facets whose normals are a lattice basis:
/// its label and these normals. `None` after `tries` failed choices.
fn unimodular_vertex(
    points: &Matrix,
    facets: &[Facet],
    tries: usize,
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Option<Corner>, FrontError> {
    let d = points.columns();
    // The points with at least `d` tight facets, with the normals of these.
    let mut corners: Vec<Corner> = Vec::new();
    for (label, row) in points.iter_rows().enumerate() {
        let mut tight = Vec::new();
        for facet in facets {
            let mut value = 0i64;
            for (&a, &b) in facet.normal.iter().zip(row) {
                value = add_mul(value, a, b)?;
            }
            if value == facet.bound && facet.normal.len() == d {
                tight.push(facet.normal.clone());
            }
        }
        if tight.len() >= d {
            corners.push((label, tight));
        }
    }
    if corners.is_empty() {
        return Ok(None);
    }
    for _ in 0..tries {
        let Some((label, tight)) = corners.get(choose(corners.len())) else {
            continue;
        };
        let (label, mut tight) = (*label, tight.clone());
        shuffle(&mut tight, choose);
        tight.truncate(d);
        let rows = tight
            .iter()
            .map(|m| m.iter().map(|&v| i128::from(v)).collect())
            .collect();
        if unimodular_inverse(rows)?.is_some() {
            return Ok(Some((label, tight)));
        }
    }
    Ok(None)
}

/// The linear forms of a random form of Voronoi's principal type: all sums of
/// consecutive facet normals at a vertex whose normals are a lattice basis,
/// in a random order. `choose(k)` returns a random number below `k`. Falls
/// back to the coordinates if `tries` random points give no such vertex.
pub fn principal_form(
    points: &Matrix,
    facets: &[Facet],
    tries: usize,
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Vec<Vec<i64>>, FrontError> {
    let d = points.columns();
    let mut basis = match unimodular_vertex(points, facets, tries, choose)? {
        Some((_, normals)) => normals,
        None => (0..d)
            .map(|i| (0..d).map(|j| i64::from(i == j)).collect())
            .collect(),
    };
    shuffle(&mut basis, choose);
    let mut out = Vec::new();
    for (i, _) in basis.iter().enumerate() {
        let mut sum = vec![0i64; d];
        for form in basis.iter().skip(i) {
            for (s, &v) in sum.iter_mut().zip(form) {
                *s = s.checked_add(v).ok_or(FrontError::Overflow)?;
            }
            out.push(sum.clone());
        }
    }
    Ok(out)
}

/// A unimodular seed simplex without any search: a vertex `v` whose facet
/// normals `y` are a lattice basis, and the first lattice point on each of
/// its edges, `v + b_j` with `y_i · b_j = -[i = j]`. At a vertex with more
/// than `d` facets the chosen `d` may give points outside the polytope; then
/// another choice is made. `None` after `tries` failed choices.
pub fn corner_seed(
    points: &Matrix,
    facets: &[Facet],
    tries: usize,
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Option<Vec<u32>>, FrontError> {
    'choice: for _ in 0..tries {
        let Some((label, normals)) = unimodular_vertex(points, facets, 1, choose)? else {
            continue;
        };
        let rows = normals
            .iter()
            .map(|m| m.iter().map(|&v| i128::from(v)).collect())
            .collect();
        let Some(inverse) = unimodular_inverse(rows)? else {
            continue;
        };
        let vertex = points.iter_rows().nth(label).ok_or(FrontError::Shape)?;
        let mut seed = vec![u32::try_from(label).map_err(|_| FrontError::Size)?];
        for j in 0..points.columns() {
            // The vertex minus column j of the inverse.
            let mut target = Vec::with_capacity(vertex.len());
            for (&v, line) in vertex.iter().zip(&inverse) {
                let step = line.get(j).copied().ok_or(FrontError::Shape)?;
                target.push(v.checked_sub(step).ok_or(FrontError::Overflow)?);
            }
            let Some(at) = points.iter_rows().position(|row| row == target.as_slice()) else {
                continue 'choice;
            };
            seed.push(u32::try_from(at).map_err(|_| FrontError::Size)?);
        }
        return Ok(Some(seed));
    }
    Ok(None)
}

/// The lifting of the module documentation: the invariant form of the facet
/// normals, a random principal form with coefficients `1..=1000`, and random
/// heights below `2^20`. `choose(k)` returns a random number below `k`.
pub fn lifting(
    points: &Matrix,
    facets: &[Facet],
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Vec<Vec<i64>>, FrontError> {
    let normals: Vec<Vec<i64>> = facets.iter().map(|f| f.normal.clone()).collect();
    let first = quadratic_heights(points, &normals, &vec![1; normals.len()])?;
    let forms = principal_form(points, facets, 64, choose)?;
    let coefficients: Vec<i64> = forms
        .iter()
        .map(|_| i64::try_from(choose(1000)).map_or(1, |c| c.saturating_add(1)))
        .collect();
    let second = quadratic_heights(points, &forms, &coefficients)?;
    let third = (0..points.rows())
        .map(|_| i64::try_from(choose(1_048_576)).unwrap_or(0))
        .collect();
    Ok(vec![first, second, third])
}

/// What one pass over a list of unimodular simplices finds, each ridge in at
/// most two of them; the inverses are not kept.
struct Paired {
    /// Ridges in one simplex: the simplex and the position of its opposite vertex.
    boundary: Vec<(usize, usize)>,
    /// The number of simplices with the generic point of round 0 (see
    /// [`generic_weights`]) in their interior, `None` if it lies on the
    /// boundary of one.
    covered: Option<usize>,
    /// With levels: the bound of [`regular_heights`] if every internal ridge
    /// is strictly convex, else `None`.
    convex: Option<i128>,
}

/// One ridge in [`paired`]: the first simplex, the position of its opposite
/// vertex, that vertex, and whether a second simplex came.
struct Ridge {
    simplex: usize,
    apex: u32,
    slot: u8,
    twice: bool,
}

/// One simplex in [`paired`]: its inverse, where the generic point lies
/// ([`generic_side`]), and the key of each ridge with its part of the table.
struct Checked {
    inverse: Vec<Vec<i64>>,
    side: Option<bool>,
    ridges: Vec<(usize, u128)>,
}

/// The barycentric weights of the generic point of a round.
fn generic_weights(round: u64, width: usize) -> Vec<i128> {
    (0..width)
        .map(|i| {
            let i = u64::try_from(i).unwrap_or(u64::MAX);
            i128::from((mix(round.wrapping_mul(1000).wrapping_add(i)) >> 34).saturating_add(1))
        })
        .collect()
}

/// Where the point `sum_k weights[k] first[k]` (scaled) lies for the simplex
/// with this inverse: `Some(true)` inside, `Some(false)` outside, `None` on
/// its boundary.
fn generic_side(
    points: &Matrix,
    first: &[u32],
    weights: &[i128],
    inverse: &[Vec<i64>],
    lambda: &mut Vec<i64>,
) -> Result<Option<bool>, FrontError> {
    let mut sums = vec![0i128; weights.len()];
    for (&label, &weight) in first.iter().zip(weights) {
        barycentric(inverse, point(points, label)?, lambda)?;
        for (sum, &l) in sums.iter_mut().zip(lambda.iter()) {
            *sum = weight
                .checked_mul(i128::from(l))
                .and_then(|p| sum.checked_add(p))
                .ok_or(FrontError::Overflow)?;
        }
    }
    Ok(if sums.iter().all(|&v| v > 0) {
        Some(true)
    } else if sums.iter().all(|&v| v >= 0) {
        None
    } else {
        Some(false)
    })
}

/// `None` unless every simplex is unimodular with increasing labels, and
/// every ridge lies in one simplex or in two with their opposite vertices on
/// opposite sides. For a ridge in two simplices both tests use the inverse of
/// the second: its opposite vertex and that of the first are on opposite
/// sides exactly if the first is at `lambda = -1` for the second, and the
/// lifting is strictly convex across the ridge exactly if the first's
/// opposite vertex lies above the lifted second simplex (both sides of the
/// ridge are symmetric in either statement). Also `None` if `stop`, asked
/// between blocks of simplices, returned `true`.
fn paired(
    points: &Matrix,
    simplices: &[u32],
    levels: Option<&[Vec<i64>]>,
    stop: &mut dyn FnMut() -> bool,
) -> Result<Option<Paired>, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    let n = points.rows();
    if simplices.is_empty() || simplices.len().checked_rem(width) != Some(0) {
        return Ok(None);
    }
    let bits = key_bits(n, width)?;
    let first = simplices
        .chunks_exact(width)
        .next()
        .ok_or(FrontError::Shape)?;
    let weights = generic_weights(0, width);
    let shards = shards();
    let mut out = Paired {
        boundary: Vec::new(),
        covered: Some(0),
        convex: levels.map(|_| 0),
    };
    let height = |level: &[i64], label: u32| -> Result<i64, FrontError> {
        usize::try_from(label)
            .ok()
            .and_then(|l| level.get(l))
            .copied()
            .ok_or(FrontError::Shape)
    };
    let check = |simplex: &[u32]| -> Result<Option<Checked>, FrontError> {
        let in_range = simplex
            .iter()
            .all(|&l| usize::try_from(l).is_ok_and(|l| l < n));
        let increasing = simplex
            .iter()
            .zip(simplex.iter().skip(1))
            .all(|(a, b)| a < b);
        if !in_range || !increasing {
            return Ok(None);
        }
        let Some(inverse) = simplex_inverse(points, simplex)? else {
            return Ok(None);
        };
        let side = generic_side(points, first, &weights, &inverse, &mut Vec::new())?;
        let ridges = (0..width).map(|slot| {
            let labels = simplex.iter().enumerate().filter(|(i, _)| *i != slot);
            let key = pack(bits, labels.map(|(_, &l)| l));
            (shard(key, shards), key)
        });
        let ridges = ridges.collect();
        Ok(Some(Checked {
            inverse,
            side,
            ridges,
        }))
    };
    // The second simplex of a ridge, `inverse` its inverse, `slot` the position opposite to the
    // ridge and `apex` the vertex of the first: `None` if `apex` is not at distance one beyond
    // the ridge, else the bound of the lifting there, `None` if that is not strictly convex.
    let join = |simplex: &[u32],
                inverse: &[Vec<i64>],
                slot: usize,
                apex: u32,
                lambda: &mut Vec<i64>|
     -> Result<Option<Option<i128>>, FrontError> {
        barycentric(inverse, point(points, apex)?, lambda)?;
        if lambda.get(slot) != Some(&-1) {
            return Ok(None);
        }
        // The height of the apex above the simplex, level by level: the first nonzero one must be positive.
        let mut positive = false;
        let mut lower = 0i128;
        for level in levels.unwrap_or_default() {
            let mut e = height(level, apex)?;
            for (&l, &s) in lambda.iter().zip(simplex) {
                e = sub_mul(e, l, height(level, s)?)?;
            }
            if positive {
                lower = lower
                    .checked_add(i128::from(e).abs())
                    .ok_or(FrontError::Overflow)?;
            } else if e < 0 {
                break;
            } else if e > 0 {
                positive = true;
            }
        }
        Ok(Some(positive.then_some(lower)))
    };
    let mut seen: Vec<HashMap<u128, Ridge, Fast>> = Vec::new();
    seen.resize_with(shards, HashMap::default);
    for (block, labels) in simplices
        .chunks(LARGE_BATCH.saturating_mul(width))
        .enumerate()
    {
        if stop() {
            return Ok(None);
        }
        let start = block.saturating_mul(LARGE_BATCH);
        let checked: Option<Vec<Checked>> = labels
            .par_chunks_exact(width)
            .map(check)
            .collect::<Result<_, _>>()?;
        let Some(checked) = checked else {
            return Ok(None);
        };
        for one in &checked {
            out.covered = match (out.covered, one.side) {
                (Some(covered), Some(inside)) => Some(covered.saturating_add(usize::from(inside))),
                _ => None,
            };
        }
        // Each part of the table takes its ridges in order: the bound of the lifting, or `None`
        // if the simplices are not paired.
        let bounds: Vec<Option<Option<i128>>> = seen
            .par_iter_mut()
            .enumerate()
            .map(|(own, part)| {
                let mut bound = Some(0i128);
                let mut lambda = Vec::new();
                for (t, (simplex, one)) in labels.chunks_exact(width).zip(&checked).enumerate() {
                    for (slot, (&apex, &(shard, key))) in
                        simplex.iter().zip(&one.ridges).enumerate()
                    {
                        if shard != own {
                            continue;
                        }
                        let Some(entry) = part.get_mut(&key) else {
                            let ridge = Ridge {
                                simplex: start.saturating_add(t),
                                apex,
                                slot: u8::try_from(slot).map_err(|_| FrontError::Size)?,
                                twice: false,
                            };
                            part.insert(key, ridge);
                            continue;
                        };
                        if entry.twice {
                            return Ok(None);
                        }
                        entry.twice = true;
                        match join(simplex, &one.inverse, slot, entry.apex, &mut lambda)? {
                            None => return Ok(None),
                            Some(lower) => {
                                bound = bound.zip(lower).map(|(a, b)| a.max(b));
                            }
                        }
                    }
                }
                Ok(Some(bound))
            })
            .collect::<Result<_, FrontError>>()?;
        for bound in bounds {
            let Some(bound) = bound else {
                return Ok(None);
            };
            out.convex = out.convex.zip(bound).map(|(a, b)| a.max(b));
        }
    }
    out.boundary = seen
        .par_iter()
        .flat_map_iter(|part| part.values().filter(|e| !e.twice))
        .map(|e| (e.simplex, usize::from(e.slot)))
        .collect();
    Ok(Some(out))
}

/// Splitmix64 of `x`.
fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Whether `simplices` (`d + 1` increasing labels each) are a unimodular
/// triangulation of the polytope with the lattice `points` and `facets`, by
/// the certificate of the module documentation.
pub fn is_triangulation(
    points: &Matrix,
    facets: &[Facet],
    simplices: &[u32],
) -> Result<bool, FrontError> {
    match paired(points, simplices, None, &mut || false)? {
        Some(paired) => covers(points, facets, simplices, &paired),
        None => Ok(false),
    }
}

/// The rest of [`is_triangulation`] for paired simplices: boundary ridges and the generic point.
fn covers(
    points: &Matrix,
    facets: &[Facet],
    simplices: &[u32],
    paired: &Paired,
) -> Result<bool, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    if facets.iter().any(|f| f.normal.len() != points.columns()) {
        return Err(FrontError::Shape);
    }
    // A ridge in one simplex lies on a facet.
    let on_facet = |&(t, slot): &(usize, usize)| -> Result<bool, FrontError> {
        let start = t.saturating_mul(width);
        let simplex = simplices
            .get(start..start.saturating_add(width))
            .ok_or(FrontError::Shape)?;
        'facets: for facet in facets {
            for (_, &label) in simplex.iter().enumerate().filter(|(i, _)| *i != slot) {
                let mut value = 0i64;
                for (&a, &b) in facet.normal.iter().zip(point(points, label)?) {
                    value = add_mul(value, a, b)?;
                }
                if value != facet.bound {
                    continue 'facets;
                }
            }
            return Ok(true);
        }
        Ok(false)
    };
    let all = paired
        .boundary
        .par_iter()
        .map(on_facet)
        .try_reduce(|| true, |a, b| Ok(a && b))?;
    if !all {
        return Ok(false);
    }
    // A generic point of the first simplex, with random barycentric weights, is covered once.
    if let Some(covered) = paired.covered {
        return Ok(covered == 1);
    }
    let first = simplices
        .chunks_exact(width)
        .next()
        .ok_or(FrontError::Shape)?;
    let mut lambda = Vec::new();
    'round: for round in 1..8u64 {
        let weights = generic_weights(round, width);
        let mut covered = 0usize;
        for simplex in simplices.chunks_exact(width) {
            let inverse = simplex_inverse(points, simplex)?.ok_or(FrontError::Shape)?;
            match generic_side(points, first, &weights, &inverse, &mut lambda)? {
                Some(true) => covered = covered.saturating_add(1),
                Some(false) => {}
                // On a ridge: not generic.
                None => continue 'round,
            }
        }
        return Ok(covered == 1);
    }
    Err(FrontError::Generic)
}

/// `sum_l levels[l][x] * base^(L - 1 - l)` for every point `x`.
#[allow(
    clippy::arithmetic_side_effects,
    reason = "rug integers cannot overflow"
)]
fn combined(levels: &[Vec<i64>], base: i128, n: usize) -> Vec<Integer> {
    let base = Integer::from(base);
    (0..n)
        .map(|x| {
            levels.iter().fold(Integer::new(), |sum, level| {
                sum * &base + level.get(x).copied().unwrap_or(0)
            })
        })
        .collect()
}

/// For a unimodular triangulation `simplices` (see [`is_triangulation`]):
/// one integer height per point that equals the lexicographic lifting
/// `levels` on the triangulation, if the lifting is strictly convex across
/// every internal ridge. Then the triangulation is regular, and anyone can
/// check that with the returned heights alone. `None` otherwise.
pub fn regular_heights(
    points: &Matrix,
    simplices: &[u32],
    levels: &[Vec<i64>],
) -> Result<Option<Vec<Integer>>, FrontError> {
    if levels.is_empty() || levels.iter().any(|l| l.len() != points.rows()) {
        return Err(FrontError::Shape);
    }
    match paired(points, simplices, Some(levels), &mut || false)? {
        Some(paired) => convex(levels, points.rows(), &paired),
        None => Ok(None),
    }
}

/// [`is_triangulation`] and [`regular_heights`] at once, with the pairing of
/// the ridges done once: the heights of [`regular_heights`] if `simplices`
/// are a unimodular triangulation by [`is_triangulation`] and the lifting is
/// strictly convex. `None` otherwise, and if `stop` returned `true`; it is
/// asked between the blocks of the pairing and between the parts.
pub fn convex_triangulation(
    points: &Matrix,
    facets: &[Facet],
    simplices: &[u32],
    levels: &[Vec<i64>],
    stop: &mut dyn FnMut() -> bool,
) -> Result<Option<Vec<Integer>>, FrontError> {
    if levels.is_empty() || levels.iter().any(|l| l.len() != points.rows()) {
        return Err(FrontError::Shape);
    }
    let Some(paired) = paired(points, simplices, Some(levels), stop)? else {
        return Ok(None);
    };
    if stop() || !covers(points, facets, simplices, &paired)? || stop() {
        return Ok(None);
    }
    convex(levels, points.rows(), &paired)
}

/// The rest of [`regular_heights`] for paired simplices: `sum_l h_l M^(L-1-l)`
/// for an `M` larger than every sum of the lower-level heights of an apex
/// above the neighbouring simplex.
fn convex(
    levels: &[Vec<i64>],
    n: usize,
    paired: &Paired,
) -> Result<Option<Vec<Integer>>, FrontError> {
    let Some(bound) = paired.convex else {
        return Ok(None);
    };
    let base = bound.checked_add(2).ok_or(FrontError::Overflow)?;
    Ok(Some(combined(levels, base, n)))
}

/// A regular unimodular triangulation found by [`regular_triangulation`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Regular {
    /// The simplices, `d + 1` increasing labels each.
    pub simplices: Vec<u32>,
    /// One height per point; the triangulation is the regular one of these.
    pub heights: Vec<Integer>,
    /// The number of the successful attempt, from 1.
    pub attempts: usize,
    /// Simplices analysed over all attempts.
    pub analysed: usize,
}

/// Up to `attempts` strict fronts, each from a fresh [`corner_seed`] and
/// [`lifting`]; the first one without defects that passes
/// [`is_triangulation`] and [`regular_heights`] is returned. If the polytope
/// has no usable corner, a random one of `seeds` (unimodular simplices,
/// `d + 1` labels each, for example a few from `lattice::Near`) is the seed.
/// `None` if all attempts fail, there is no seed, or `stop` (polled between
/// the batches of a front and the steps of the certificate) returned `true`. `cap` bounds the simplices of one
/// attempt; `choose(k)` returns a random number below `k`.
pub fn regular_triangulation(
    points: &Matrix,
    facets: &[Facet],
    seeds: &[u32],
    attempts: usize,
    cap: usize,
    choose: &mut dyn FnMut(usize) -> usize,
    stop: &mut dyn FnMut() -> bool,
) -> Result<Option<Regular>, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    let mut analysed = 0usize;
    for attempt in 1..=attempts {
        if stop() {
            return Ok(None);
        }
        let seed = match corner_seed(points, facets, 16, choose)? {
            Some(seed) => seed,
            None => {
                let count = seeds.len().checked_div(width).unwrap_or(0);
                let Some(seed) = seeds.chunks_exact(width).nth(choose(count.max(1))) else {
                    return Ok(None);
                };
                seed.to_vec()
            }
        };
        let levels = lifting(points, facets, choose)?;
        let result = front(points, &levels, &seed, 0, cap, true, stop)?;
        analysed = analysed.saturating_add(result.analysed);
        if result.stopped {
            return Ok(None);
        }
        if result.defects != 0 {
            continue;
        }
        if stop() {
            return Ok(None);
        }
        let Some(paired) = paired(points, &result.simplices, Some(&levels), stop)? else {
            continue;
        };
        if stop() {
            return Ok(None);
        }
        if !covers(points, facets, &result.simplices, &paired)? {
            continue;
        }
        if stop() {
            return Ok(None);
        }
        if let Some(heights) = convex(&levels, points.rows(), &paired)? {
            return Ok(Some(Regular {
                simplices: result.simplices,
                heights,
                attempts: attempt,
                analysed,
            }));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{hull, lattice, oracle::Oracle};

    fn rng(state: &mut u64) -> usize {
        *state = state.wrapping_add(1);
        (mix(*state) >> 11) as usize
    }

    fn polytope(vertices: Vec<i64>, d: usize) -> (Matrix, Vec<Facet>) {
        let vertices = Matrix::new(d, vertices).unwrap();
        let facets = hull::facets(&vertices).unwrap();
        let points = lattice::lattice_points(&vertices, &facets).unwrap();
        (points, facets)
    }

    fn box_vertices(sides: &[i64]) -> Vec<i64> {
        let d = sides.len();
        (0..1usize << d)
            .flat_map(|mask| (0..d).map(move |i| if mask >> i & 1 == 1 { sides[i] } else { 0 }))
            .collect()
    }

    fn simplex_vertices(d: usize, k: i64) -> Vec<i64> {
        (0..=d)
            .flat_map(|v| (0..d).map(move |i| if v == i + 1 { k } else { 0 }))
            .collect()
    }

    /// The definition: no two simplices overlap and every ridge is matched.
    fn pairwise(oracle: &Oracle, points: &Matrix, facets: &[Facet], simplices: &[u32]) -> bool {
        let Ok(faces) = lattice::faces(points, facets, simplices) else {
            return false;
        };
        let list: Vec<&[u32]> = simplices.chunks_exact(points.columns() + 1).collect();
        !list.is_empty()
            && faces
                .iter()
                .all(|f| f.simplices.len() == if f.internal { 2 } else { 1 })
            && list
                .iter()
                .enumerate()
                .all(|(i, a)| list[i + 1..].iter().all(|b| !oracle.overlap(a, b)))
    }

    /// Regularity from the heights alone: no point lies below any lifted simplex.
    fn globally_convex(points: &Matrix, simplices: &[u32], heights: &[Integer]) -> bool {
        let mut lambda = Vec::new();
        simplices.chunks_exact(points.columns() + 1).all(|simplex| {
            let inverse = simplex_inverse(points, simplex).unwrap().unwrap();
            points.iter_rows().enumerate().all(|(x, row)| {
                barycentric(&inverse, row, &mut lambda).unwrap();
                let mut e = heights[x].clone();
                for (&l, &s) in lambda.iter().zip(simplex) {
                    e -= Integer::from(&heights[s as usize] * l);
                }
                e >= 0
            })
        })
    }

    fn regular(points: &Matrix, facets: &[Facet], seed: u64) -> Regular {
        let mut state = seed;
        regular_triangulation(
            points,
            facets,
            &[],
            50,
            1 << 20,
            &mut |k| rng(&mut state) % k.max(1),
            &mut || false,
        )
        .unwrap()
        .expect("regular")
    }

    #[test]
    fn inverse_of_a_unimodular_matrix() {
        let rows: Vec<Vec<i128>> = vec![vec![2, 1, 0], vec![1, 1, 0], vec![3, 5, 1]];
        let inverse = unimodular_inverse(rows.clone()).unwrap().unwrap();
        for (i, row) in rows.iter().enumerate() {
            for j in 0..3 {
                let v: i128 = row
                    .iter()
                    .zip(&inverse)
                    .map(|(a, line)| a * i128::from(line[j]))
                    .sum();
                assert_eq!(v, i128::from(i == j));
            }
        }
        assert_eq!(
            unimodular_inverse(vec![vec![0, 1], vec![1, 0]]).unwrap(),
            Some(vec![vec![0, 1], vec![1, 0]])
        );
        assert_eq!(
            unimodular_inverse(vec![vec![2, 0], vec![0, 1]]).unwrap(),
            None
        );
        assert_eq!(
            unimodular_inverse(vec![vec![1, 1], vec![1, 1]]).unwrap(),
            None
        );
    }

    #[test]
    fn boxes_and_simplices_get_regular_unimodular_triangulations() {
        let cases: Vec<(Vec<i64>, usize, usize)> = vec![
            (box_vertices(&[2, 2]), 2, 8),
            (box_vertices(&[2, 3, 2]), 3, 72),
            (box_vertices(&[2, 2, 1, 2]), 4, 192),
            (simplex_vertices(3, 3), 3, 27),
            (simplex_vertices(4, 2), 4, 16),
        ];
        for (vertices, d, volume) in cases {
            let (points, facets) = polytope(vertices, d);
            let oracle = Oracle::new(points.values(), d);
            for seed in 1..6 {
                let found = regular(&points, &facets, seed);
                assert_eq!(
                    found.simplices.len(),
                    volume * (d + 1),
                    "d={d} volume={volume} seed={seed}"
                );
                // Too slow for the largest one, where convexity has to do.
                assert!(volume > 100 || pairwise(&oracle, &points, &facets, &found.simplices));
                assert!(is_triangulation(&points, &facets, &found.simplices).unwrap());
                assert!(globally_convex(&points, &found.simplices, &found.heights));
            }
        }
    }

    #[test]
    fn certificate_agrees_with_the_pairwise_check_on_corrupted_triangulations() {
        for (vertices, d) in [
            (box_vertices(&[2, 2, 2]), 3),
            (box_vertices(&[2, 1, 2, 1]), 4),
            (simplex_vertices(3, 3), 3),
        ] {
            let (points, facets) = polytope(vertices, d);
            let good = regular(&points, &facets, 7).simplices;
            let oracle = Oracle::new(points.values(), d);
            let (w, n) = (d + 1, points.rows());
            let count = good.len() / w;
            let mut state = 99u64;
            let mut rejected = 0;
            for round in 0..300 {
                let mut bad = good.clone();
                let t = rng(&mut state) % count;
                match round % 4 {
                    // One simplex less.
                    0 => drop(bad.drain(t * w..(t + 1) * w)),
                    // One simplex twice.
                    1 => bad.extend_from_slice(&good[t * w..(t + 1) * w]),
                    // One vertex of one simplex moved (twice in round 3).
                    _ => {
                        for _ in 1..round % 4 {
                            let t = rng(&mut state) % count;
                            bad[t * w + rng(&mut state) % w] = (rng(&mut state) % n) as u32;
                            bad[t * w..(t + 1) * w].sort_unstable();
                        }
                    }
                }
                let certificate = is_triangulation(&points, &facets, &bad).unwrap();
                // Repeated labels are no simplex; the pairwise check is not defined for them.
                let simplex = bad
                    .chunks_exact(w)
                    .all(|s| s.windows(2).all(|p| p[0] < p[1]));
                if simplex {
                    assert_eq!(
                        certificate,
                        pairwise(&oracle, &points, &facets, &bad),
                        "d={d} round={round}"
                    );
                } else {
                    assert!(!certificate);
                }
                rejected += usize::from(!certificate);
            }
            assert!(rejected > 250, "{rejected}");
        }
    }

    #[test]
    fn heights_of_a_lifting_that_is_not_convex_are_refused() {
        let (points, facets) = polytope(box_vertices(&[2, 2, 2]), 3);
        let found = regular(&points, &facets, 3);
        let mut state = 5u64;
        let levels = lifting(&points, &facets, &mut |k| rng(&mut state) % k.max(1)).unwrap();
        let concave: Vec<Vec<i64>> = levels
            .iter()
            .map(|l| l.iter().map(|&h| -h).collect())
            .collect();
        assert_eq!(
            regular_heights(&points, &found.simplices, &concave).unwrap(),
            None
        );
        assert_eq!(
            regular_heights(&points, &found.simplices, &levels[..0]),
            Err(FrontError::Shape)
        );
        assert!(!is_triangulation(&points, &facets, &[]).unwrap());
        assert!(!is_triangulation(&points, &facets, &found.simplices[..7]).unwrap());
    }

    #[test]
    fn local_analysis_agrees_with_the_scan() {
        let cases: Vec<(Vec<i64>, usize)> = vec![
            (box_vertices(&[2, 3, 2]), 3),
            (box_vertices(&[2, 2, 1, 2]), 4),
            (simplex_vertices(4, 3), 4),
            (vec![0, 0, 0, 3, 1, 0, 1, 4, 0, 2, 2, 5, 1, 1, 1], 3),
            (
                [simplex_vertices(9, 1), vec![1, 1, 0, 0, 0, 0, 0, 0, 0]]
                    .into_iter()
                    .chain([vec![0, 0, 1, 1, 1, 0, 0, 0, 0]])
                    .flatten()
                    .collect(),
                9,
            ),
        ];
        for (vertices, d) in cases {
            let (points, facets) = polytope(vertices, d);
            let n = points.rows();
            let mut state = 11u64;
            let mut choose = |k: usize| rng(&mut state) % k.max(1);
            let random = lifting(&points, &facets, &mut choose).unwrap();
            // Many levels that tie.
            let tied: Vec<Vec<i64>> = (0..12)
                .map(|_| (0..n).map(|_| -i64::from(choose(6) == 0)).collect())
                .collect();
            for levels in [random, tied] {
                let work = Work::new(&points, &levels, d + 1);
                let mut compared = 0;
                for _ in 0..3000 {
                    let mut labels: Vec<u32> = (0..n as u32).collect();
                    let mut simplex: Vec<u32> = (0..=d)
                        .map(|_| labels.swap_remove(choose(labels.len())))
                        .collect();
                    simplex.sort_unstable();
                    let Some(inverse) = simplex_inverse(&points, &simplex).unwrap() else {
                        continue;
                    };
                    let scan = work.scan(&simplex, &inverse).unwrap();
                    assert_eq!(scan, by_definition(&points, &levels, &simplex, &inverse));
                    // Without the test of all points only what the
                    // neighbours show is known.
                    let near = work.local(&simplex, &inverse, false, 0).unwrap().unwrap();
                    assert_eq!(near.partner, scan.partner);
                    assert!(near.clean || !scan.clean);
                    assert_eq!(
                        work.local(&simplex, &inverse, true, 0).unwrap(),
                        Some(scan),
                        "{simplex:?}"
                    );
                    compared += 1;
                }
                assert!(compared > 20, "{compared}");
            }
        }
    }

    /// [`Work::scan`] with every level at every point.
    fn by_definition(
        points: &Matrix,
        levels: &[Vec<i64>],
        simplex: &[u32],
        inverse: &[Vec<i64>],
    ) -> Analysis {
        let zero = vec![0; levels.len()];
        let mut lambda = vec![0i64; simplex.len()];
        let mut keys = Vec::new();
        for (x, row) in points.iter_rows().enumerate() {
            barycentric(inverse, row, &mut lambda).unwrap();
            let key: Vec<i64> = levels
                .iter()
                .map(|h| {
                    let flat = lambda.iter().zip(simplex).map(|(l, &s)| l * h[s as usize]);
                    h[x] - flat.sum::<i64>()
                })
                .collect();
            keys.push((key, x as u32, lambda.clone()));
        }
        let partner: Vec<Option<u32>> = (0..simplex.len())
            .map(|i| {
                let across = keys.iter().filter(|k| k.2[i] == -1);
                across.min_by_key(|k| (&k.0, k.1)).map(|k| k.1)
            })
            .collect();
        let missing = (0..simplex.len())
            .filter(|&i| partner[i].is_none() && keys.iter().any(|k| k.2[i] < 0))
            .count();
        Analysis {
            clean: keys.iter().all(|k| k.0 >= zero),
            below: keys.iter().filter(|k| k.0[0] < 0).count(),
            partner,
            missing,
        }
    }

    #[test]
    fn fast_inverse_agrees_with_the_exact_one() {
        let mut state = 3u64;
        for _ in 0..2000 {
            let k = 1 + rng(&mut state) % 6;
            let rows: Vec<Vec<i64>> = (0..k)
                .map(|_| (0..k).map(|_| (rng(&mut state) % 7) as i64 - 3).collect())
                .collect();
            let exact = unimodular_inverse(
                rows.iter()
                    .map(|r| r.iter().map(|&v| i128::from(v)).collect())
                    .collect(),
            )
            .unwrap();
            assert_eq!(fast_inverse(&rows).unwrap(), exact, "{rows:?}");
        }
    }

    #[test]
    fn threads_and_blocks_change_neither_the_result_nor_the_certificate() {
        let (points, facets) = polytope(box_vertices(&[12, 12, 12]), 3);
        let on = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
        };
        let good = on(1).install(|| regular(&points, &facets, 3));
        let (w, count) = (4, 12 * 12 * 12 * 6);
        assert_eq!(good.simplices.len(), count * w);
        assert!(count > LARGE_BATCH, "more than one block");
        for threads in [1, 3, 4] {
            on(threads).install(|| {
                assert_eq!(regular(&points, &facets, 3), good, "{threads}");
                // Faults in either block, and copies that meet their originals across blocks.
                for t in [0, 17, LARGE_BATCH - 1, LARGE_BATCH, count - 1] {
                    let simplex = t * w..(t + 1) * w;
                    let mut missing = good.simplices.clone();
                    drop(missing.drain(simplex.clone()));
                    assert!(!is_triangulation(&points, &facets, &missing).unwrap());
                    let mut twice = good.simplices.clone();
                    twice.extend_from_slice(&good.simplices[simplex.clone()]);
                    assert!(!is_triangulation(&points, &facets, &twice).unwrap());
                    let mut moved = good.simplices.clone();
                    let other = (t + 1000) % count;
                    moved.copy_within(other * w..(other + 1) * w, t * w);
                    assert!(!is_triangulation(&points, &facets, &moved).unwrap());
                }
            });
        }
    }

    #[test]
    fn stop_cap_and_strict_are_defects() {
        let (points, facets) = polytope(box_vertices(&[2, 2, 2]), 3);
        let mut state = 1u64;
        let mut choose = |k: usize| rng(&mut state) % k.max(1);
        let levels = lifting(&points, &facets, &mut choose).unwrap();
        let seed = corner_seed(&points, &facets, 64, &mut choose)
            .unwrap()
            .unwrap();
        let stopped = front(&points, &levels, &seed, 0, 1 << 20, false, &mut || true).unwrap();
        assert!(stopped.defects > 0);
        let capped = front(&points, &levels, &seed, 0, 3, false, &mut || false).unwrap();
        assert!(capped.defects > 0 && capped.simplices.len() < 48 * 4);
        let strict = front(&points, &levels, &seed, 0, 3, true, &mut || false).unwrap();
        assert!(strict.defects > 0 && strict.simplices.len() <= capped.simplices.len());
        assert_eq!(
            front(&points, &levels[..1], &seed[..3], 0, 9, false, &mut || {
                false
            }),
            Err(FrontError::Shape)
        );
        assert_eq!(
            regular_triangulation(&points, &facets, &[], 50, 1 << 20, &mut choose, &mut || {
                true
            })
            .unwrap(),
            None
        );
    }
}
