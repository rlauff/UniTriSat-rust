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
//! unimodular by construction. [`regular_triangulation`] still verifies the
//! result with the certificate below instead of relying on this. With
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
//! `rug` integers. `stop` is polled once per batch of 256 analysed simplices
//! (each costs `O(n d^2)`) and between the steps of the certificate, which is
//! where a deadline goes.

use std::collections::{HashMap, HashSet};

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

/// Simplices analysed between two polls of `stop`.
const BATCH: usize = 256;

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
fn sub_mul(a: i64, b: i64, c: i64) -> Result<i64, FrontError> {
    b.checked_mul(c)
        .and_then(|p| a.checked_sub(p))
        .ok_or(FrontError::Overflow)
}

/// `a + b * c`, checked.
fn add_mul(a: i64, b: i64, c: i64) -> Result<i64, FrontError> {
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
        let mut row: Vec<i128> = point(points, s)?.iter().map(|&v| i128::from(v)).collect();
        row.push(1);
        rows.push(row);
    }
    unimodular_inverse(rows)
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

/// The labels packed into one key.
fn pack(bits: u32, labels: impl Iterator<Item = u32>) -> u128 {
    labels.fold(0u128, |k, x| k.wrapping_shl(bits) | u128::from(x))
}

impl Work<'_> {
    /// `None` if the simplex is not unimodular.
    fn analyze(&self, simplex: &[u32]) -> Result<Option<Analysis>, FrontError> {
        let Some(inverse) = simplex_inverse(self.points, simplex)? else {
            return Ok(None);
        };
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
        let mut beyond = vec![false; self.width];
        let mut lambda = vec![0i64; self.width];
        let mut key = vec![0i64; self.levels.len()];
        for (x, row) in self.points.iter_rows().enumerate() {
            barycentric(&inverse, row, &mut lambda)?;
            for ((k, level), heights) in key.iter_mut().zip(self.levels).zip(&corner) {
                let mut e = level.get(x).copied().ok_or(FrontError::Shape)?;
                for (&l, &h) in lambda.iter().zip(heights) {
                    e = sub_mul(e, l, h)?;
                }
                *k = e;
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
                    let better = match slot {
                        Some(b) => key < b.0,
                        None => true,
                    };
                    if l == -1 && better {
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
        Ok(Some(Analysis {
            clean,
            below,
            partner,
            missing,
        }))
    }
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
/// `strict` front ends after the batch with its first defect. `stop` is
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
    let work = Work {
        points,
        levels,
        width,
    };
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
        let Some(a) = work.analyze(&first)? else {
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
    let mut seen: HashSet<u128> = HashSet::new();
    seen.insert(pack(&first));
    let mut queue = vec![first];
    let mut at = 0usize;
    // The queued simplices are analysed in batches, in parallel; the result does not depend on the threads.
    while let Some(batch) = queue.get(at..).filter(|b| !b.is_empty()) {
        if strict && out.defects > 0 {
            break;
        }
        if queue.len() >= cap {
            out.defects = out.defects.saturating_add(1);
            break;
        }
        if stop() {
            out.stopped = true;
            out.defects = out.defects.saturating_add(1);
            break;
        }
        let batch = batch.get(..BATCH.min(batch.len())).unwrap_or(batch);
        let analyses: Vec<Option<Analysis>> = batch
            .par_iter()
            .map(|s| work.analyze(s))
            .collect::<Result<_, _>>()?;
        let mut next = Vec::new();
        for (simplex, analysis) in batch.iter().zip(analyses) {
            out.analysed = out.analysed.saturating_add(1);
            let Some(a) = analysis.filter(|a| a.below <= below) else {
                out.defects = out.defects.saturating_add(1);
                continue;
            };
            out.defects = out
                .defects
                .saturating_add(a.missing)
                .saturating_add(usize::from(!a.clean));
            out.simplices.extend_from_slice(simplex);
            for (position, apex) in a.partner.iter().enumerate() {
                if let Some(apex) = *apex {
                    let other = replaced(simplex, position, apex);
                    if seen.insert(pack(&other)) {
                        next.push(other);
                    }
                }
            }
        }
        at = at.saturating_add(batch.len());
        queue.append(&mut next);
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

/// The ridges of a list of unimodular simplices, each in at most two of them.
struct Paired {
    /// The inverse of each simplex (see [`simplex_inverse`]).
    inverses: Vec<Vec<Vec<i64>>>,
    /// Ridges in two simplices: the first simplex, the position of its
    /// opposite vertex, and the opposite vertex of the second simplex, which
    /// lies at lattice distance one beyond the ridge.
    interior: Vec<(usize, usize, u32)>,
    /// Ridges in one simplex: the simplex and the position of its opposite vertex.
    boundary: Vec<(usize, usize)>,
}

/// `None` unless every simplex is unimodular with increasing labels, and
/// every ridge lies in one simplex or in two with their opposite vertices on
/// opposite sides.
fn paired(points: &Matrix, simplices: &[u32]) -> Result<Option<Paired>, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    let n = points.rows();
    if simplices.is_empty() || simplices.len().checked_rem(width) != Some(0) {
        return Ok(None);
    }
    let bits = key_bits(n, width)?;
    let mut out = Paired {
        inverses: Vec::new(),
        interior: Vec::new(),
        boundary: Vec::new(),
    };
    // Per ridge: the first simplex, the position of its opposite vertex, whether a second one came.
    let mut seen: HashMap<u128, (usize, usize, bool)> = HashMap::new();
    let mut lambda = Vec::new();
    for (t, simplex) in simplices.chunks_exact(width).enumerate() {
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
        out.inverses.push(inverse);
        for (slot, &apex) in simplex.iter().enumerate() {
            let key = pack(
                bits,
                simplex
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != slot)
                    .map(|(_, &l)| l),
            );
            match seen.get_mut(&key) {
                None => {
                    seen.insert(key, (t, slot, false));
                }
                Some(entry) => {
                    if entry.2 {
                        return Ok(None);
                    }
                    entry.2 = true;
                    let first = out.inverses.get(entry.0).ok_or(FrontError::Shape)?;
                    barycentric(first, point(points, apex)?, &mut lambda)?;
                    if lambda.get(entry.1) != Some(&-1) {
                        return Ok(None);
                    }
                    out.interior.push((entry.0, entry.1, apex));
                }
            }
        }
    }
    out.boundary = seen.values().filter(|e| !e.2).map(|e| (e.0, e.1)).collect();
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
    match paired(points, simplices)? {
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
    for &(t, slot) in &paired.boundary {
        let simplex = simplices
            .chunks_exact(width)
            .nth(t)
            .ok_or(FrontError::Shape)?;
        let mut on_facet = false;
        for facet in facets {
            let mut tight = true;
            for (_, &label) in simplex.iter().enumerate().filter(|(i, _)| *i != slot) {
                let mut value = 0i64;
                for (&a, &b) in facet.normal.iter().zip(point(points, label)?) {
                    value = add_mul(value, a, b)?;
                }
                if value != facet.bound {
                    tight = false;
                    break;
                }
            }
            if tight {
                on_facet = true;
                break;
            }
        }
        if !on_facet {
            return Ok(false);
        }
    }
    // A generic point of the first simplex, with random barycentric weights, is covered once.
    let first = simplices
        .chunks_exact(width)
        .next()
        .ok_or(FrontError::Shape)?;
    let mut lambda = Vec::new();
    'round: for round in 0..8u64 {
        let weights: Vec<i128> = (0..width)
            .map(|i| {
                i128::from(
                    (mix(round.wrapping_mul(1000).wrapping_add(i as u64)) >> 34).saturating_add(1),
                )
            })
            .collect();
        let mut covered = 0usize;
        for inverse in &paired.inverses {
            let mut sums = vec![0i128; width];
            for (&label, &weight) in first.iter().zip(&weights) {
                barycentric(inverse, point(points, label)?, &mut lambda)?;
                for (sum, &l) in sums.iter_mut().zip(&lambda) {
                    *sum = weight
                        .checked_mul(i128::from(l))
                        .and_then(|p| sum.checked_add(p))
                        .ok_or(FrontError::Overflow)?;
                }
            }
            if sums.iter().all(|&v| v > 0) {
                covered = covered.saturating_add(1);
            } else if sums.iter().all(|&v| v >= 0) {
                // On a ridge: not generic.
                continue 'round;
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
    match paired(points, simplices)? {
        Some(paired) => convex(points, simplices, levels, &paired),
        None => Ok(None),
    }
}

/// The rest of [`regular_heights`] for paired simplices.
fn convex(
    points: &Matrix,
    simplices: &[u32],
    levels: &[Vec<i64>],
    paired: &Paired,
) -> Result<Option<Vec<Integer>>, FrontError> {
    let width = points
        .columns()
        .checked_add(1)
        .ok_or(FrontError::Overflow)?;
    let n = points.rows();
    let height = |level: &[i64], label: u32| -> Result<i64, FrontError> {
        usize::try_from(label)
            .ok()
            .and_then(|l| level.get(l))
            .copied()
            .ok_or(FrontError::Shape)
    };
    let mut lambda = Vec::new();
    let mut bound = 0i128;
    for &(t, _, apex) in &paired.interior {
        let simplex = simplices
            .chunks_exact(width)
            .nth(t)
            .ok_or(FrontError::Shape)?;
        let inverse = paired.inverses.get(t).ok_or(FrontError::Shape)?;
        barycentric(inverse, point(points, apex)?, &mut lambda)?;
        // The height of the apex above the simplex, level by level: the first nonzero one must be positive.
        let mut positive = false;
        let mut lower = 0i128;
        for level in levels {
            let mut e = height(level, apex)?;
            for (&l, &s) in lambda.iter().zip(simplex) {
                e = sub_mul(e, l, height(level, s)?)?;
            }
            if positive {
                lower = lower
                    .checked_add(i128::from(e).abs())
                    .ok_or(FrontError::Overflow)?;
            } else if e < 0 {
                return Ok(None);
            } else if e > 0 {
                positive = true;
            }
        }
        if !positive {
            return Ok(None);
        }
        bound = bound.max(lower);
    }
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
        let Some(paired) = paired(points, &result.simplices)? else {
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
        if let Some(heights) = convex(points, &result.simplices, &levels, &paired)? {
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
    use crate::{hull, intersect, lattice};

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

    /// The check used before the certificate: no two simplices overlap and every ridge is matched.
    fn pairwise(points: &Matrix, facets: &[Facet], simplices: &[u32]) -> bool {
        let d = points.columns();
        let Ok(faces) = lattice::faces(points, facets, simplices) else {
            return false;
        };
        let Ok(pairs) = intersect::intersecting_pairs(points.values(), d, simplices) else {
            return false;
        };
        !simplices.is_empty()
            && pairs.is_empty()
            && faces
                .iter()
                .all(|f| f.simplices.len() == if f.internal { 2 } else { 1 })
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
            for seed in 1..6 {
                let found = regular(&points, &facets, seed);
                assert_eq!(
                    found.simplices.len(),
                    volume * (d + 1),
                    "d={d} volume={volume} seed={seed}"
                );
                assert!(pairwise(&points, &facets, &found.simplices));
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
                        pairwise(&points, &facets, &bad),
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
