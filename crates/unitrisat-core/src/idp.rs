//! Lattice points of multiples of a polytope that show that it has no
//! unimodular triangulation.
//!
//! A lattice polytope `P` has the *integer decomposition property* (IDP) if
//! every lattice point of `k P` is a sum of `k` lattice points of `P`, for all
//! `k >= 1`. A polytope with a unimodular triangulation has it: a lattice point
//! of `k P` lies in `k S` for a simplex `S` of the triangulation, and is there
//! a sum of `k` vertices of `S`, with nonnegative integer coefficients, as `S`
//! is unimodular. So a lattice point of some `k P` that is no such sum is a
//! short proof that there is none, regular or not. The converse is false:
//! there are polytopes with the property and without unimodular
//! triangulation, about which this module says nothing.
//!
//! [`undecomposable`] looks for such a point for `k = 2, ..., d - 1`; larger
//! `k` are not needed, as every lattice point of `k P` with `k >= d` is the sum
//! of one of `(d - 1) P` and `k - d + 1` ones of `P`. If all lattice points of
//! `(k - 1) P` are sums, then `z` in `k P` is one exactly if `z - a` lies in
//! `(k - 1) P` for some lattice point `a` of `P`, which the facets tell. Points
//! that are no sums are usually frequent where there are any, so the scan ends
//! early or not at all, and a bound on its work costs few answers.
//!
//! The scan runs over a box around the polytope, which can be far larger than
//! it. So the search first changes coordinates to make the box smaller.
//!
//! [`is_undecomposable`] checks a point by the definition, in the coordinates
//! given and from the lists of points and facets alone, and every point
//! returned has passed it.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "the indices are those of points and facets; `fits` bounds all values by 2^60, and \
              `work` the sizes and counters; `Slim` checks its own"
)]

use std::cell::Cell;
use std::collections::HashSet;

use crate::hull::Facet;
use crate::lattice::lines_until;
use crate::matrix::Matrix;

/// A lattice point of `degree * P` that is no sum of `degree` lattice points
/// of `P`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Undecomposable {
    /// The multiple of the polytope, at least 2.
    pub degree: usize,
    /// The point.
    pub point: Vec<i64>,
}

/// Facet values of the table of [`undecomposable`] at most (128 MB).
const TABLE: usize = 1 << 24;

/// Passes of [`Slim::new`] over all pairs of coordinates at most.
const PASSES: usize = 20;

/// Evaluations of a facet between two questions to `stop`.
const POLL: u64 = 1 << 18;

/// A lattice point that proves that the full-dimensional polytope with these
/// `facets`, whose lattice points are exactly `points`, has no unimodular
/// triangulation, by [`is_undecomposable`].
///
/// `None` says nothing about the polytope, not even that it has the integer
/// decomposition property: after about `work` evaluations of a facet at a
/// point, or if `stop` returned true, or if the numbers are too large, the
/// search ends without an answer.
pub fn undecomposable(
    points: &Matrix,
    facets: &[Facet],
    work: u64,
    stop: &dyn Fn() -> bool,
) -> Option<Undecomposable> {
    let (n, d, m) = (points.rows(), points.columns(), facets.len());
    // Polygons have the property.
    if n == 0 || d < 3 || m == 0 || facets.iter().any(|f| f.normal.len() != d) {
        return None;
    }
    let size = n.checked_mul(m).filter(|&size| size <= TABLE)?;
    let used = Cell::new(as_work(size));
    if used.get() >= work {
        return None;
    }
    let slim = Slim::new(points, facets, work, &used)?;
    let corners = corners(&slim.points);
    if !fits(&corners, &slim.facets, d) {
        return None;
    }
    let mut slacks = Vec::with_capacity(size);
    for row in slim.points.iter_rows() {
        slacks.extend(slim.facets.iter().map(|f| f.bound - value(f, row)));
    }
    // Points that were subtracted with success move to the front.
    let mut order: Vec<usize> = (0..n).collect();
    let mut slack = vec![0i64; m];
    for degree in 2..d {
        let k = i64::try_from(degree).ok()?;
        let vertices = Matrix::new(d, corners.iter().map(|x| k * x).collect()).ok()?;
        let multiple: Vec<Facet> = slim
            .facets
            .iter()
            .map(|f| Facet {
                normal: f.normal.clone(),
                bound: k * f.bound,
            })
            .collect();
        let mut found = None;
        let mut asked = used.get();
        // The scan asks this once in 4096 lines.
        let ended = || {
            used.set(used.get() + (as_work(m) << 12));
            used.get() >= work || stop()
        };
        let complete = lines_until(&vertices, &multiple, &ended, &mut |lo, hi, outer| {
            for x in lo..=hi {
                for (s, f) in slack.iter_mut().zip(&multiple) {
                    let rest: i64 = f.normal[1..].iter().zip(outer).map(|(a, y)| a * y).sum();
                    *s = f.bound - f.normal[0] * x - rest;
                }
                let place = order.iter().position(|&a| {
                    let of = &slacks[a * m..(a + 1) * m];
                    slack.iter().zip(of).all(|(s, a)| s >= a)
                });
                let tried = place.map_or(n, |place| place + 1);
                // Most comparisons end after one or two facets.
                used.set(used.get() + as_work(m + 2 * tried));
                let Some(place) = place else {
                    let point = std::iter::once(x).chain(outer.iter().copied());
                    found = Some(point.collect::<Vec<i64>>());
                    return Ok(false);
                };
                order.swap(place, place / 2);
                if used.get() >= work {
                    return Ok(false);
                }
                if used.get() - asked >= POLL {
                    asked = used.get();
                    if stop() {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        });
        if let Some(point) = found {
            let point = slim.restore(point)?;
            let found = Undecomposable { degree, point };
            return is_undecomposable(points, facets, &found, stop).then_some(found);
        }
        // Without all sums of this degree the next one means nothing.
        if !complete.ok()? {
            return None;
        }
    }
    None
}

/// The polytope in other coordinates of the lattice.
struct Slim {
    points: Matrix,
    facets: Vec<Facet>,
    /// `(i, j, s)`: `s` times the coordinate `j` was added to the coordinate `i`.
    steps: Vec<(usize, usize, i64)>,
    /// The coordinate that changed places with the first one in the end.
    first: usize,
}

impl Slim {
    /// Adds and subtracts coordinates as long as that makes the range of one
    /// smaller, and puts the longest one first, along which the lines run.
    /// `None` if a number is too large.
    fn new(points: &Matrix, facets: &[Facet], work: u64, used: &Cell<u64>) -> Option<Self> {
        let (n, d) = (points.rows(), points.columns());
        let mut columns: Vec<Vec<i64>> = (0..d)
            .map(|j| points.iter_rows().map(|row| row[j]).collect())
            .collect();
        let width = |column: &[i64]| {
            let (low, high) = (column.iter().min()?, column.iter().max()?);
            high.checked_sub(*low)
        };
        let mut widths = columns
            .iter()
            .map(|c| width(c))
            .collect::<Option<Vec<_>>>()?;
        let mut facets = facets.to_vec();
        let mut steps = Vec::new();
        for _ in 0..PASSES {
            let before = steps.len();
            for (i, j) in (0..d).flat_map(|i| (0..d).map(move |j| (i, j))) {
                for s in [1, -1] {
                    // The same step again as long as it helps.
                    while i != j && used.get() < work {
                        used.set(used.get() + as_work(n));
                        let sums = columns[i].iter().zip(&columns[j]);
                        let sums = sums.map(|(x, y)| x.checked_add(y.checked_mul(s)?));
                        let Some(sums) = sums.collect::<Option<Vec<i64>>>() else {
                            break;
                        };
                        let Some(less) = width(&sums).filter(|&w| w < widths[i]) else {
                            break;
                        };
                        columns[i] = sums;
                        widths[i] = less;
                        steps.push((i, j, s));
                        for facet in &mut facets {
                            let a = facet.normal[i].checked_mul(s)?;
                            facet.normal[j] = facet.normal[j].checked_sub(a)?;
                        }
                    }
                }
            }
            if steps.len() == before {
                break;
            }
        }
        let first = (0..d).max_by_key(|&j| widths[j])?;
        columns.swap(0, first);
        for facet in &mut facets {
            facet.normal.swap(0, first);
        }
        let values = (0..n).flat_map(|i| columns.iter().map(move |c| c[i]));
        Some(Self {
            points: Matrix::new(d, values.collect()).ok()?,
            facets,
            steps,
            first,
        })
    }

    /// The point in the old coordinates.
    fn restore(&self, mut point: Vec<i64>) -> Option<Vec<i64>> {
        point.swap(0, self.first);
        for &(i, j, s) in self.steps.iter().rev() {
            point[i] = point[i].checked_sub(s.checked_mul(point[j])?)?;
        }
        Some(point)
    }
}

/// Whether the point of `claim` lies in that multiple of the polytope with
/// these `facets` and is no sum of so many `points`, tried in all ways.
/// `false` also if `stop` returned true.
pub fn is_undecomposable(
    points: &Matrix,
    facets: &[Facet],
    claim: &Undecomposable,
    stop: &dyn Fn() -> bool,
) -> bool {
    let sums = Sums {
        points,
        known: points.iter_rows().collect(),
        facets,
        stop,
    };
    claim.degree >= 2
        && claim.point.len() == points.columns()
        && sums.contains(claim.degree, &claim.point)
        && sums.is_sum(claim.degree, &claim.point, &mut HashSet::new()) == Some(false)
}

/// The sums of lattice points.
struct Sums<'a> {
    points: &'a Matrix,
    known: HashSet<&'a [i64]>,
    facets: &'a [Facet],
    stop: &'a dyn Fn() -> bool,
}

impl Sums<'_> {
    /// Whether `z` lies in the multiple `k` of the polytope.
    fn contains(&self, k: usize, z: &[i64]) -> bool {
        self.facets.iter().all(|f| {
            let products = f.normal.iter().zip(z);
            let value: Option<i128> = products
                .map(|(&a, &x)| i128::from(a) * i128::from(x))
                .try_fold(0i128, i128::checked_add);
            let bound = i128::try_from(k).ok().map(|k| k * i128::from(f.bound));
            matches!((value, bound), (Some(value), Some(bound)) if value <= bound)
        })
    }

    /// Whether `z` is a sum of `k` points; `None` if it was stopped. `failed`
    /// has the points of lower degree known to be none.
    fn is_sum(&self, k: usize, z: &[i64], failed: &mut HashSet<(usize, Vec<i64>)>) -> Option<bool> {
        if k <= 1 {
            return Some(self.known.contains(z));
        }
        if (self.stop)() {
            return None;
        }
        let mut rest = z.to_vec();
        for a in self.points.iter_rows() {
            for ((rest, &z), &a) in rest.iter_mut().zip(z).zip(a) {
                *rest = z.checked_sub(a)?;
            }
            // The sums of k - 1 points lie in that multiple.
            if k > 2 && (failed.contains(&(k - 1, rest.clone())) || !self.contains(k - 1, &rest)) {
                continue;
            }
            if self.is_sum(k - 1, &rest, failed)? {
                return Some(true);
            }
            if k > 2 {
                failed.insert((k - 1, rest.clone()));
            }
        }
        Some(false)
    }
}

/// The smallest and the largest coordinates, as two points.
fn corners(points: &Matrix) -> Vec<i64> {
    let first = points.iter_rows().next().unwrap_or_default();
    let (mut low, mut high) = (first.to_vec(), first.to_vec());
    for row in points.iter_rows() {
        for ((lo, hi), &x) in low.iter_mut().zip(&mut high).zip(row) {
            *lo = (*lo).min(x);
            *hi = (*hi).max(x);
        }
    }
    low.append(&mut high);
    low
}

/// Whether the values of all facets on `d` times the box of `corners`, and all
/// partial sums, are at most `2^60`.
fn fits(corners: &[i64], facets: &[Facet], d: usize) -> bool {
    let (low, high) = corners.split_at(d);
    let largest: Vec<u128> = low
        .iter()
        .zip(high)
        .map(|(lo, hi)| u128::from(lo.unsigned_abs().max(hi.unsigned_abs())))
        .collect();
    let d = u128::try_from(d).unwrap_or(u128::MAX);
    let small = |x: u128| x.checked_mul(d).is_some_and(|x| x <= 1 << 60);
    largest.iter().all(|&x| small(x))
        && facets.iter().all(|f| {
            f.normal
                .iter()
                .zip(&largest)
                .try_fold(u128::from(f.bound.unsigned_abs()), |sum, (&a, &x)| {
                    sum.checked_add(u128::from(a.unsigned_abs()).checked_mul(x)?)
                })
                .is_some_and(small)
        })
}

fn value(facet: &Facet, x: &[i64]) -> i64 {
    facet.normal.iter().zip(x).map(|(a, x)| a * x).sum()
}

fn as_work(size: usize) -> u64 {
    u64::try_from(size).unwrap_or(u64::MAX >> 16)
}

#[cfg(test)]
mod tests;
