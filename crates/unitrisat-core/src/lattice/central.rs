//! Central simplices: the simplices whose interior contains one fixed generic
//! point of the polytope.
//!
//! Julia's parallel split and incremental modes rest on such a point
//! (`find_generic_point`, `compute_central_indices`). The point lies in the
//! interior of the polytope and on no hyperplane spanned by a face of a
//! simplex, so every triangulation by these simplices has exactly one simplex
//! containing it: the central simplices split the triangulations into
//! disjoint classes.
//!
//! Built on the faces of
//! [`crate::lattice::faces`]:
//! - every face gets the integer normal `n` of its hyperplane (the cofactors
//!   of its edge matrix, so `n · (x - q) = det[edges; x - q]` for its first
//!   point `q`), and every simplex containing the face records on which side
//!   of that hyperplane its opposite vertex lies. The value at that vertex is
//!   the simplex's determinant up to sign, which tells whether all simplices
//!   are unimodular;
//! - the point is a weighted average `Σ w_i p_i / Σ w_i` of all lattice
//!   points with positive weights. The weights are first drawn from a seeded
//!   generator in `1..=10000` (Julia draws them unseeded), so the result is
//!   reproducible. If no draw avoids every hyperplane, the weights `t^i` for
//!   `t = 1, 2, ...` are tried: for each face, `n · (Σ t^i p_i - q Σ t^i)` is
//!   a polynomial in `t` of degree below the number of points `m` that is
//!   not identically zero (not all points lie on the hyperplane), so among
//!   `g (m - 1) + 1` values of `t` for `g` faces one avoids all hyperplanes.
//!   Julia gives up with an error after 1000 random draws instead;
//! - a simplex contains the point in its interior exactly when the point lies
//!   on the side of the opposite vertex for each of its faces.
//!
//! Julia tests the point against the hyperplanes of all `d`-subsets of
//! lattice points not on one facet; the faces of the simplices are the only
//! ones that matter for the central set, so only those are tested here.
//!
//! Everything is exact. It runs on checked `i64`, is redone on checked `i128`
//! and then on `rug` integers if a value does not fit, and goes to `rug`
//! integers if the fallback weights are needed. The faces are visited once,
//! by all threads, for a batch of weight draws; their normals are not stored.

use super::Faces;
use super::exact::{Overflow, Ring};
use super::minors::Minors;
use crate::matrix::Matrix;
use rayon::prelude::*;
use rug::Integer;
use std::cmp::Ordering;

/// Failure of [`central`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum CentralError {
    /// The simplices are not `d + 1` labels each, or the faces do not belong
    /// to them.
    #[error("the simplices and faces do not match the {0}-dimensional points")]
    Shape(usize),
    /// A simplex or face label is not a row of the point matrix.
    #[error("label {0} is not a point")]
    UnknownPoint(u32),
    /// A simplex has a vertex on the hyperplane of its opposite face, so it
    /// is not full-dimensional.
    #[error("simplex {0} is flat")]
    Flat(u32),
    /// An internal invariant failed. This indicates a bug.
    #[error("internal invariant of the central-set computation violated")]
    Internal,
}

/// The central simplices, and the side of the opposite vertex of every
/// simplex at each of its faces.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Central {
    /// For the simplices of each face, one face after the other: whether the
    /// vertex opposite the face lies on the positive side of its normal.
    apex_positive: Vec<bool>,
    /// The central simplices, increasing.
    simplices: Vec<u32>,
    /// Number of lattice points if every simplex has determinant `±1`.
    unimodular_points: Option<usize>,
}

impl Central {
    /// The simplices whose interior contains the generic point, increasing.
    /// Every triangulation by the simplices uses exactly one of them; if
    /// there are none, the simplices do not cover the polytope and there is
    /// no triangulation.
    pub fn simplices(&self) -> &[u32] {
        &self.simplices
    }

    /// For each simplex of [`Face::simplices`](super::Face::simplices) of
    /// face number `face` of `faces`, whether its vertex opposite the face
    /// lies on the positive side of the face's hyperplane, for an orientation
    /// fixed per face. Two simplices sharing a face overlap exactly when
    /// these vertices lie on the same side. `faces` must be those given to
    /// [`central`]; `None` if there is no such face.
    pub fn sides(&self, faces: &Faces, face: u32) -> Option<&[bool]> {
        self.apex_positive
            .get(faces.range(usize::try_from(face).ok()?)?)
    }

    /// The number of lattice points if every simplex is unimodular. Then
    /// every triangulation by the simplices has all of them as vertices: a
    /// further lattice point in a simplex would split it into smaller ones.
    pub(crate) fn unimodular_points(&self) -> Option<usize> {
        self.unimodular_points
    }
}

/// The central simplices of `simplices` (`d + 1` point labels each, as
/// returned by [`crate::lattice::simplices`]) with their `faces` (as returned
/// by [`crate::lattice::faces`] for the same simplices), for the lattice
/// `points` of the polytope, each given once.
pub fn central(points: &Matrix, simplices: &[u32], faces: &Faces) -> Result<Central, CentralError> {
    central_until(points, simplices, faces, &|| false)?.ok_or(CentralError::Internal)
}

/// [`central`], or `None` if `interrupted` returned `true`. It is asked every
/// few thousand faces.
pub fn central_until(
    points: &Matrix,
    simplices: &[u32],
    faces: &Faces,
    interrupted: &(dyn Fn() -> bool + Sync),
) -> Result<Option<Central>, CentralError> {
    match attempt(&Input::new(points, simplices, faces, interrupted)?) {
        Ok(central) => Ok(Some(central)),
        Err(Failure::Interrupted) => Ok(None),
        Err(failure) => Err(failure.into_error()),
    }
}

/// [`central_until`] in growing integers.
fn attempt(input: &Input<'_>) -> Result<Central, Failure> {
    let machine = match compute::<i64>(input, SEEDED_ATTEMPTS, false) {
        Err(Failure::Overflow) => compute::<i128>(input, SEEDED_ATTEMPTS, false),
        other => other,
    };
    match machine {
        Err(Failure::Overflow | Failure::NotGeneric) => {
            compute::<Integer>(input, SEEDED_ATTEMPTS, true)
        }
        other => other,
    }
}

/// Seed of the weight generator.
const SEED: u64 = 0x5eed_0000_c3e7_7a15;
/// Seeded weight draws before the deterministic fallback.
const SEEDED_ATTEMPTS: usize = 16;
/// Weight draws tested in one pass over the faces.
const BATCH: usize = 4;
/// Faces per task.
const CHUNK: usize = 4096;
/// Seeded weights are drawn from `1..=MAX_WEIGHT`, as in Julia.
const MAX_WEIGHT: u64 = 10_000;

/// Checked inputs.
struct Input<'a> {
    points: &'a Matrix,
    simplices: &'a [u32],
    faces: &'a Faces,
    /// Dimension.
    d: usize,
    /// Vertices per simplex, `d + 1`.
    width: usize,
    interrupted: &'a (dyn Fn() -> bool + Sync),
}

impl<'a> Input<'a> {
    fn new(
        points: &'a Matrix,
        simplices: &'a [u32],
        faces: &'a Faces,
        interrupted: &'a (dyn Fn() -> bool + Sync),
    ) -> Result<Self, CentralError> {
        let d = points.columns();
        let shape = CentralError::Shape(d);
        let width = d.checked_add(1).ok_or(shape)?;
        if simplices.len().checked_rem(width) != Some(0) {
            return Err(shape);
        }
        // The faces must belong to as many simplices.
        if simplices.len().checked_div(width) != Some(faces.simplex_count()) || faces.width() != d {
            return Err(shape);
        }
        let rows = points.rows();
        let known = |label: &u32| usize::try_from(*label).is_ok_and(|l| l < rows);
        if let Some(&label) = simplices
            .iter()
            .chain(faces.iter().flat_map(|face| face.labels))
            .find(|label| !known(label))
        {
            return Err(CentralError::UnknownPoint(label));
        }
        Ok(Self {
            points,
            simplices,
            faces,
            d,
            width,
            interrupted,
        })
    }

    /// The vertex of `simplex` that is not in its face with these `labels`.
    fn apex(&self, simplex: u32, labels: &[u32]) -> Result<u32, CentralError> {
        let vertices = usize::try_from(simplex)
            .ok()
            .and_then(|s| s.checked_mul(self.width))
            .and_then(|start| self.simplices.get(start..start.checked_add(self.width)?))
            .ok_or(CentralError::Shape(self.d))?;
        let slot = vertices
            .iter()
            .zip(labels)
            .take_while(|(a, b)| a == b)
            .count();
        let (before, rest) = vertices
            .split_at_checked(slot)
            .ok_or(CentralError::Internal)?;
        let (&apex, after) = rest.split_first().ok_or(CentralError::Internal)?;
        // Every vertex but this one must be in the face.
        if labels.get(..slot) != Some(before) || labels.get(slot..) != Some(after) {
            return Err(CentralError::Shape(self.d));
        }
        Ok(apex)
    }

    fn point(&self, label: u32) -> Result<&'a [i64], CentralError> {
        let start = usize::try_from(label)
            .ok()
            .and_then(|l| l.checked_mul(self.d))
            .ok_or(CentralError::UnknownPoint(label))?;
        let end = start
            .checked_add(self.d)
            .ok_or(CentralError::UnknownPoint(label))?;
        self.points
            .values()
            .get(start..end)
            .ok_or(CentralError::UnknownPoint(label))
    }
}

/// Why a lane gave up.
enum Failure {
    /// A value does not fit the lane's integers.
    Overflow,
    /// No weights tried avoid every hyperplane.
    NotGeneric,
    /// The caller asked to give up.
    Interrupted,
    /// The input is invalid.
    Error(CentralError),
}

impl Failure {
    /// The error of the final lane, which cannot overflow and always finds
    /// a generic point.
    fn into_error(self) -> CentralError {
        match self {
            Self::Error(error) => error,
            Self::Overflow | Self::NotGeneric | Self::Interrupted => CentralError::Internal,
        }
    }
}

impl From<CentralError> for Failure {
    fn from(error: CentralError) -> Self {
        Self::Error(error)
    }
}

impl From<Overflow> for Failure {
    fn from(_: Overflow) -> Self {
        Self::Overflow
    }
}

/// Entry `(row, column)` of a row-major matrix with `columns` columns.
fn at(row: usize, column: usize, columns: usize) -> Result<usize, CentralError> {
    row.checked_mul(columns)
        .and_then(|i| i.checked_add(column))
        .ok_or(CentralError::Internal)
}

fn entry<R: Ring>(m: &[R], row: usize, column: usize, size: usize) -> Result<&R, CentralError> {
    m.get(at(row, column, size)?).ok_or(CentralError::Internal)
}

/// The determinant of the `size x size` row-major matrix `m`, by fraction-free
/// (Bareiss) elimination in place.
fn determinant<R: Ring>(m: &mut [R], size: usize) -> Result<R, Failure> {
    let mut negate = false;
    let mut previous = R::from_i64(1);
    for i in 0..size {
        let Some(pivot) =
            (i..size).find(|&r| entry(m, r, i, size).is_ok_and(|x| x.sign() != Ordering::Equal))
        else {
            return Ok(R::from_i64(0));
        };
        if pivot != i {
            for c in 0..size {
                m.swap(at(i, c, size)?, at(pivot, c, size)?);
            }
            negate = !negate;
        }
        let p = entry(m, i, i, size)?.clone();
        for r in i.saturating_add(1)..size {
            let lead = entry(m, r, i, size)?.clone();
            for c in i.saturating_add(1)..size {
                let index = at(r, c, size)?;
                let x = m.get(index).ok_or(CentralError::Internal)?;
                let value = x
                    .mul(&p)?
                    .sub(&lead.mul(entry(m, i, c, size)?)?)?
                    .div_exact(&previous)?;
                *m.get_mut(index).ok_or(CentralError::Internal)? = value;
            }
        }
        previous = p;
    }
    if negate {
        Ok(previous.neg()?)
    } else {
        Ok(previous)
    }
}

/// Working space for one face.
struct Scratch<R> {
    edges: Vec<R>,
    minors: Vec<R>,
    next: Vec<R>,
    normal: Vec<R>,
}

/// Sets `scratch.normal` to the normal of the face with these `labels`: entry
/// `k` is the cofactor of column `k` in the last row of `[edges; x]`, where
/// the edges are the face's points minus its first point.
fn normal<R: Ring>(
    input: &Input<'_>,
    minors: Option<&Minors>,
    labels: &[u32],
    scratch: &mut Scratch<R>,
) -> Result<(), Failure> {
    let d = input.d;
    let (&first, others) = labels.split_first().ok_or(CentralError::Internal)?;
    let anchor = input.point(first)?;
    let Scratch {
        edges,
        minors: table,
        next,
        normal,
    } = scratch;
    edges.clear();
    for &label in others {
        for (&x, &q) in input.point(label)?.iter().zip(anchor) {
            edges.push(R::from_i64(x).sub(&R::from_i64(q))?);
        }
    }
    if let Some(minors) = minors {
        table.clear();
        table.push(R::from_i64(1));
        for (rows, row) in edges.chunks_exact(d).enumerate() {
            minors.extend(rows, table, row, next)?;
            std::mem::swap(table, next);
        }
        minors.cofactors(table, normal)?;
        return Ok(());
    }
    let rows = d.checked_sub(1).ok_or(CentralError::Internal)?;
    normal.clear();
    for k in 0..d {
        table.clear();
        for row in edges.chunks_exact(d) {
            table.extend(
                row.iter()
                    .enumerate()
                    .filter(|&(c, _)| c != k)
                    .map(|(_, x)| x.clone()),
            );
        }
        let cofactor = determinant(table, rows)?;
        // The sign of position (d - 1, k), zero-based.
        let odd = !rows
            .checked_add(k)
            .ok_or(CentralError::Internal)?
            .is_multiple_of(2);
        normal.push(if odd { cofactor.neg()? } else { cofactor });
    }
    Ok(())
}

/// The point `Σ w_i p_i / Σ w_i`: the numerator and the positive denominator.
struct Average<R> {
    numerator: Vec<R>,
    denominator: R,
}

impl<R: Ring> Average<R> {
    fn new(
        input: &Input<'_>,
        weights: impl Iterator<Item = Result<R, Overflow>>,
    ) -> Result<Self, Failure> {
        let mut numerator = vec![R::from_i64(0); input.d];
        let mut denominator = R::from_i64(0);
        let mut count = 0usize;
        for (weight, point) in weights.zip(input.points.iter_rows()) {
            let weight = weight?;
            for (sum, &x) in numerator.iter_mut().zip(point) {
                *sum = sum.add(&weight.mul(&R::from_i64(x))?)?;
            }
            denominator = denominator.add(&weight)?;
            count = count.checked_add(1).ok_or(CentralError::Internal)?;
        }
        if count != input.points.rows() {
            return Err(CentralError::Internal.into());
        }
        Ok(Self {
            numerator,
            denominator,
        })
    }

    /// The side of this point: `n · (N / W - q)` has the sign of
    /// `n · (N - W q)`, as `W > 0`.
    fn side(&self, normal: &[R], anchor: &[i64]) -> Result<Ordering, Overflow> {
        let mut value = R::from_i64(0);
        for ((n, x), &q) in normal.iter().zip(&self.numerator).zip(anchor) {
            let difference = x.sub(&self.denominator.mul(&R::from_i64(q))?)?;
            value = value.add(&n.mul(&difference)?)?;
        }
        Ok(value.sign())
    }
}

/// What a run of consecutive faces gives.
struct Sides {
    /// [`Central::apex_positive`] of these faces.
    apex_positive: Vec<bool>,
    /// For each face, the points on its positive side, as bits.
    points: Vec<u8>,
    /// The points on the hyperplane of some face, as bits.
    degenerate: u8,
    /// The first simplex with a vertex on the hyperplane of its opposite face.
    flat: Option<u32>,
    /// Whether all determinants are `±1`.
    unimodular: bool,
}

/// The sides of the opposite vertices and of at most 8 `points` at the faces
/// numbered `range`.
fn sides<R: Ring>(
    input: &Input<'_>,
    minors: Option<&Minors>,
    points: &[Average<R>],
    range: std::ops::Range<usize>,
) -> Result<Sides, Failure> {
    let mut result = Sides {
        apex_positive: Vec::new(),
        points: Vec::with_capacity(range.len()),
        degenerate: 0,
        flat: None,
        unimodular: true,
    };
    let mut scratch = Scratch::<R> {
        edges: Vec::new(),
        minors: Vec::new(),
        next: Vec::new(),
        normal: Vec::new(),
    };
    for f in range {
        let face = u32::try_from(f)
            .ok()
            .and_then(|f| input.faces.get(f))
            .ok_or(CentralError::Internal)?;
        normal(input, minors, face.labels, &mut scratch)?;
        let normal = &scratch.normal;
        let anchor = input.point(*face.labels.first().ok_or(CentralError::Internal)?)?;
        for &s in face.simplices {
            let apex = input.point(input.apex(s, face.labels)?)?;
            let mut value = R::from_i64(0);
            for ((n, &x), &q) in normal.iter().zip(apex).zip(anchor) {
                let difference = R::from_i64(x).sub(&R::from_i64(q))?;
                value = value.add(&n.mul(&difference)?)?;
            }
            result.unimodular &= value.is_unit();
            match value.sign() {
                Ordering::Greater => result.apex_positive.push(true),
                Ordering::Less => result.apex_positive.push(false),
                Ordering::Equal => {
                    result.apex_positive.push(false);
                    result.flat = Some(result.flat.map_or(s, |flat| flat.min(s)));
                }
            }
        }
        let mut positive = 0u8;
        for (i, point) in (0u32..).zip(points) {
            let bit = 1u8.checked_shl(i).ok_or(CentralError::Internal)?;
            match point.side(normal, anchor)? {
                Ordering::Greater => positive |= bit,
                Ordering::Less => {}
                Ordering::Equal => result.degenerate |= bit,
            }
        }
        result.points.push(positive);
    }
    Ok(result)
}

/// [`Central`] for the first of `points` that lies on no hyperplane of a face,
/// or `None` if there is none.
fn split<R: Ring>(
    input: &Input<'_>,
    minors: Option<&Minors>,
    points: &[Average<R>],
) -> Result<Option<Central>, Failure> {
    let faces = input.faces.len();
    let task = |start: usize| {
        if (input.interrupted)() {
            return Err(Failure::Interrupted);
        }
        let end = start.saturating_add(CHUNK).min(faces);
        sides(input, minors, points, start..end)
    };
    let starts: Vec<usize> = (0..faces).step_by(CHUNK).collect();
    // Collected before the first failure is taken, so that the outcome does
    // not depend on the threads.
    let parts: Vec<Result<Sides, Failure>> = if rayon::current_num_threads() <= 1 {
        starts.into_iter().map(task).collect()
    } else {
        starts.into_par_iter().map(task).collect()
    };
    let parts: Vec<Sides> = parts.into_iter().collect::<Result<_, _>>()?;
    if let Some(simplex) = parts.iter().filter_map(|part| part.flat).min() {
        return Err(CentralError::Flat(simplex).into());
    }
    let degenerate = parts.iter().fold(0, |bits, part| bits | part.degenerate);
    let count = u32::try_from(points.len()).map_err(|_| CentralError::Internal)?;
    let chosen = degenerate.trailing_ones();
    if chosen >= count {
        return Ok(None);
    }
    let unimodular = parts.iter().all(|part| part.unimodular);

    // A simplex is central if the point is on the side of its opposite vertex
    // at each of its faces.
    let mut outside = vec![false; input.faces.simplex_count()];
    let mut apex_positive = Vec::with_capacity(input.simplices.len());
    let mut face = 0usize;
    for part in parts {
        let mut apexes = part.apex_positive.iter();
        for bits in &part.points {
            let positive = bits.checked_shr(chosen).ok_or(CentralError::Internal)? & 1 == 1;
            let simplices = u32::try_from(face)
                .ok()
                .and_then(|f| input.faces.get(f))
                .ok_or(CentralError::Internal)?
                .simplices;
            for (&s, &apex) in simplices.iter().zip(&mut apexes) {
                if apex != positive {
                    let s = usize::try_from(s).map_err(|_| CentralError::Internal)?;
                    *outside.get_mut(s).ok_or(CentralError::Internal)? = true;
                }
            }
            face = face.checked_add(1).ok_or(CentralError::Internal)?;
        }
        apex_positive.extend_from_slice(&part.apex_positive);
    }
    Ok(Some(Central {
        apex_positive,
        simplices: (0u32..)
            .zip(&outside)
            .filter_map(|(s, &outside)| (!outside).then_some(s))
            .collect(),
        unimodular_points: unimodular.then_some(input.points.rows()),
    }))
}

/// SplitMix64, the weight generator.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ z.wrapping_shr(30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ z.wrapping_shr(27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ z.wrapping_shr(31)
    }

    /// A weight in `1..=MAX_WEIGHT`.
    fn weight(&mut self) -> u64 {
        self.next()
            .checked_rem(MAX_WEIGHT)
            .unwrap_or(0)
            .saturating_add(1)
    }
}

/// The central set in lane `R`: `attempts` seeded weight draws, then the
/// fallback weights `t^i` if `fallback`.
fn compute<R: Ring>(
    input: &Input<'_>,
    attempts: usize,
    fallback: bool,
) -> Result<Central, Failure> {
    let minors = Minors::new(input.d);
    let minors = minors.as_ref();
    let rows = input.points.rows();
    let mut generator = SplitMix(SEED);
    let mut left = attempts;
    while left > 0 {
        let batch = left.min(BATCH);
        left = left.saturating_sub(batch);
        let points = (0..batch)
            .map(|_| Average::new(input, (0..rows).map(|_| R::from_u64(generator.weight()))))
            .collect::<Result<Vec<_>, _>>()?;
        if let Some(central) = split(input, minors, &points)? {
            return Ok(central);
        }
    }
    if fallback {
        let faces = u64::try_from(input.faces.len()).unwrap_or(u64::MAX);
        let degree = u64::try_from(rows.saturating_sub(1)).unwrap_or(u64::MAX);
        let bound = faces.saturating_mul(degree).saturating_add(1);
        for t in 1..=bound {
            let base = R::from_u64(t)?;
            let mut power = R::from_i64(1);
            let weights = (0..rows).map(|_| {
                let weight = power.clone();
                power = power.mul(&base)?;
                Ok(weight)
            });
            let point = Average::new(input, weights)?;
            if let Some(central) = split(input, minors, &[point])? {
                return Ok(central);
            }
        }
    }
    Err(Failure::NotGeneric)
}

#[cfg(test)]
mod tests;
