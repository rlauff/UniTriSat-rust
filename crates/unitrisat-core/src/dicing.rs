//! A regular unimodular triangulation from the hyperplane arrangement of the
//! facet normals, for polytopes whose normals are unimodular.
//!
//! Let every `d` linearly independent primitive facet normals `a_F` of a
//! lattice polytope `P` be a basis of the dual lattice. The hyperplanes
//! `a_F · x = k` for all integers `k` cut `P` into cells. Every vertex of a cell
//! lies on `d` independent ones, so it is a lattice point, and a cell is a
//! lattice polytope between two consecutive hyperplanes of each of its facet
//! normals. A pulling triangulation of such a polytope is unimodular: it joins
//! the pulled vertex to simplices, unimodular by induction, in facets at
//! lattice distance one. If all cells are pulled in one order of the points,
//! the triangulations agree on common faces, and the whole is regular
//! (C. Haase, A. Paffenholz, L. Piechnik and F. Santos, "Existence of
//! unimodular triangulations: positive results", arXiv 1405.1687). Examples
//! are dilated order polytopes, flow and transportation polytopes.
//!
//! # Heights
//!
//! The triangulation is written as a lifting in the sense of
//! [`crate::front`]. The first level `sum_F (a_F · x)^2` induces the cells, as
//! each square is linear exactly between consecutive integers. The other
//! levels pull. Two points of one cell are never congruent modulo 2: half of
//! their difference would be a lattice vector on which every normal is less
//! than one in absolute value, so 0. So at most `2^d` levels, each -1 on one
//! residue class and 0 elsewhere, pull all points of every cell one by one.
//! Several classes share a level, with heights far apart.
//!
//! # Use
//!
//! [`regular_triangulation`] starts one front in the simplex around a random
//! point, which it constructs, so that nothing is left to chance. It does not
//! rely on the theorem: [`may_be_unimodular`] tests the normals only by
//! samples, and what is returned has passed the certificate of
//! [`crate::front`].

use std::collections::HashMap;

use rug::{Integer, Rational};

use crate::front::{
    FrontError, Regular, add_mul, convex_triangulation, front, quadratic_heights, sub_mul,
};
use crate::hull::Facet;
use crate::matrix::Matrix;

/// Bases of the normals that [`may_be_unimodular`] tries.
const PIVOTS: usize = 200;

/// Residue classes pulled by one level: the height of each is [`BASE`] times
/// that of the next one. The coordinates of a point of a cell with respect to
/// a unimodular simplex in it are far smaller than that in the dimensions in
/// question; the certificate would notice.
const PACK: usize = 6;

/// See [`PACK`].
const BASE: i64 = 1 << 8;

/// Heights of a lifting at most (512 MB).
const MOST_HEIGHTS: usize = 1 << 26;

/// Random points tried for the first simplex.
const TRIES: usize = 8;

/// One front with the lifting of the module documentation, if
/// [`may_be_unimodular`]; its triangulation, if it passes
/// [`convex_triangulation`]. `None` says nothing about the polytope, also if
/// `stop` returned true. `cap` bounds the simplices; `choose(k)` returns a
/// random number below `k`.
pub fn regular_triangulation(
    points: &Matrix,
    facets: &[Facet],
    cap: usize,
    choose: &mut dyn FnMut(usize) -> usize,
    stop: &mut dyn FnMut() -> bool,
) -> Result<Option<Regular>, FrontError> {
    if !may_be_unimodular(facets, choose) {
        return Ok(None);
    }
    let Some((levels, order)) = lifting(points, facets, choose)? else {
        return Ok(None);
    };
    for _ in 0..TRIES {
        if stop() {
            return Ok(None);
        }
        let Some(seed) = seed(points, facets, &order, choose)? else {
            continue;
        };
        let found = front(points, &levels, &seed, 0, cap, true, stop)?;
        if found.stopped || found.defects > 0 {
            return Ok(None);
        }
        let heights = convex_triangulation(points, facets, &found.simplices, &levels, stop)?;
        return Ok(heights.map(|heights| Regular {
            simplices: found.simplices,
            heights,
            attempts: 1,
            analysed: found.analysed,
        }));
    }
    Ok(None)
}

/// `false` if some `d` independent normals are no basis of the dual lattice.
/// `true` proves nothing: only a few hundred random choices are tried. If all
/// normals have entries 0, 1 and -1 with respect to every basis among them,
/// all bases have the same determinant, up to sign.
pub fn may_be_unimodular(facets: &[Facet], choose: &mut dyn FnMut(usize) -> usize) -> bool {
    sampled(facets, choose).is_some()
}

/// [`may_be_unimodular`], as `Some` or `None`.
fn sampled(facets: &[Facet], choose: &mut dyn FnMut(usize) -> usize) -> Option<()> {
    let mut rows: Vec<Vec<i64>> = facets.iter().map(|f| f.normal.clone()).collect();
    rows.sort_unstable();
    rows.dedup();
    let (count, d) = (rows.len(), rows.first()?.len());
    // Unimodular column operations turn a random basis into unit vectors.
    for column in 0..d {
        let start = choose(count);
        let independent = |row: &&Vec<i64>| row.iter().skip(column).any(|&x| x != 0);
        let at = rows.iter().skip(start).position(|row| independent(&row));
        let at = match at {
            Some(at) => at.checked_add(start)?,
            None => rows.iter().position(|row| independent(&row))?,
        };
        // Euclid's algorithm on the entries from `column` on.
        loop {
            let row = rows.get(at)?;
            let entries = || row.iter().copied().enumerate().skip(column);
            let (pivot, least) = entries()
                .filter(|&(_, x)| x != 0)
                .min_by_key(|&(_, x)| x.unsigned_abs())?;
            let other = entries().find(|&(j, x)| j != pivot && x != 0);
            let Some((j, x)) = other else {
                if least.unsigned_abs() != 1 {
                    return None;
                }
                rows.iter_mut().for_each(|row| row.swap(column, pivot));
                break;
            };
            subtract(&mut rows, j, pivot, x.checked_div(least)?)?;
        }
        clear(&mut rows, at, column)?;
    }
    let small = |rows: &[Vec<i64>]| rows.iter().flatten().all(|x| x.unsigned_abs() <= 1);
    if !small(&rows) {
        return None;
    }
    for _ in 0..PIVOTS {
        // A random normal replaces one of the basis.
        let (at, start) = (choose(count), choose(d));
        let row = rows.get(at)?;
        let nonzero = |&j: &usize| row.get(j).is_some_and(|&x| x != 0);
        let Some(column) = (start..d).chain(0..start).find(nonzero) else {
            continue;
        };
        clear(&mut rows, at, column)?;
        if !small(&rows) {
            return None;
        }
    }
    Some(())
}

/// Makes all entries of row `at` zero but that in `column`, which is 1 or -1.
fn clear(rows: &mut [Vec<i64>], at: usize, column: usize) -> Option<()> {
    let row = rows.get(at)?.clone();
    let sign = *row.get(column)?;
    for (j, &x) in row.iter().enumerate() {
        if j != column && x != 0 {
            subtract(rows, j, column, x.checked_mul(sign)?)?;
        }
    }
    Some(())
}

/// Subtracts `factor` times the column `from` from the column `to`.
fn subtract(rows: &mut [Vec<i64>], to: usize, from: usize, factor: i64) -> Option<()> {
    for row in rows {
        let value = *row.get(from)?;
        let x = row.get_mut(to)?;
        *x = sub_mul(*x, factor, value).ok()?;
    }
    Some(())
}

/// The heights of a lifting, level by level, and the place of each point in
/// the order of the pulls.
type Pulls = (Vec<Vec<i64>>, Vec<usize>);

/// The lifting of the module documentation, with the residue classes in a
/// random order, and for each point the place of its class. `None` if it is
/// too large.
fn lifting(
    points: &Matrix,
    facets: &[Facet],
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Option<Pulls>, FrontError> {
    let mut classes: HashMap<Vec<bool>, usize> = HashMap::new();
    let mut order: Vec<usize> = points
        .iter_rows()
        .map(|row| {
            let next = classes.len();
            let class = row.iter().map(|x| x & 1 != 0).collect();
            *classes.entry(class).or_insert(next)
        })
        .collect();
    let mut places: Vec<usize> = (0..classes.len()).collect();
    for i in (1..places.len()).rev() {
        places.swap(i, choose(i.saturating_add(1)).min(i));
    }
    for place in &mut order {
        *place = *places.get(*place).ok_or(FrontError::Shape)?;
    }
    let pulls = places.len().div_ceil(PACK);
    if pulls.saturating_mul(points.rows()) > MOST_HEIGHTS {
        return Ok(None);
    }
    let normals: Vec<Vec<i64>> = facets.iter().map(|f| f.normal.clone()).collect();
    let mut levels = vec![quadratic_heights(
        points,
        &normals,
        &vec![1; normals.len()],
    )?];
    let mut rest = places.len();
    for level in 0..pulls {
        // The first class of a level is pulled first, so it is the lowest.
        let first = level.saturating_mul(PACK);
        let lower: Vec<i64> = (0..PACK.min(rest))
            .rev()
            .map(|i| {
                BASE.saturating_pow(u32::try_from(i).unwrap_or(0))
                    .saturating_neg()
            })
            .collect();
        rest = rest.saturating_sub(PACK);
        let height = |place: &usize| {
            let at = place.checked_sub(first);
            at.and_then(|at| lower.get(at)).copied().unwrap_or(0)
        };
        levels.push(order.iter().map(height).collect());
    }
    Ok(Some((levels, order)))
}

/// The simplex around a random point of the polytope in the triangulation of
/// [`lifting`], if the normals are unimodular. `None` if the point is on the
/// boundary of a cell or a simplex, or if they are not.
#[allow(
    clippy::arithmetic_side_effects,
    reason = "rug numbers cannot overflow; the total weight and the steps are not 0"
)]
fn seed(
    points: &Matrix,
    facets: &[Facet],
    order: &[usize],
    choose: &mut dyn FnMut(usize) -> usize,
) -> Result<Option<Vec<u32>>, FrontError> {
    let d = points.columns();
    // A combination of random lattice points with random positive weights.
    let mut sum = vec![Integer::new(); d];
    let mut total = Integer::new();
    for _ in 0..d.saturating_mul(4) {
        let row = points.iter_rows().nth(choose(points.rows()));
        let weight = Integer::from(choose(1 << 20)) + 1;
        for (s, &x) in sum.iter_mut().zip(row.ok_or(FrontError::Shape)?) {
            *s += Integer::from(x) * &weight;
        }
        total += weight;
    }
    let mut inside: Vec<Rational> = sum
        .into_iter()
        .map(|s| Rational::from((s, total.clone())))
        .collect();
    let at = |normal: &[i64], x: &[Rational]| {
        let terms = normal.iter().zip(x);
        terms.fold(Rational::new(), |sum, (&a, x)| {
            sum + Rational::from(x * Integer::from(a))
        })
    };
    // Its cell: the values of each normal there are `low` and `low + 1`.
    let mut walls: Vec<(&[i64], i64)> = Vec::with_capacity(facets.len());
    for facet in facets {
        let value = at(&facet.normal, &inside);
        if value.is_integer() {
            return Ok(None);
        }
        let low = value.floor().numer().to_i64().ok_or(FrontError::Overflow)?;
        walls.push((&facet.normal, low));
    }
    // 0 or 1 in the cell.
    let side = |&(normal, low): &(&[i64], i64), row: &[i64]| -> Result<i64, FrontError> {
        let value = normal
            .iter()
            .zip(row)
            .try_fold(0, |sum, (&a, &x)| add_mul(sum, a, x))?;
        value.checked_sub(low).ok_or(FrontError::Overflow)
    };
    let mut cell: Vec<(usize, u32, &[i64])> = Vec::new();
    'points: for ((label, row), &place) in (0u32..).zip(points.iter_rows()).zip(order) {
        for wall in &walls {
            if !(0..=1).contains(&side(wall, row)?) {
                continue 'points;
            }
        }
        cell.push((place, label, row));
    }
    let mut simplex = Vec::new();
    // The pulled point of a face and the ray from there through the point
    // inside, up to the first wall, which has the next face.
    while let Some(&(_, label, row)) = cell.iter().min_by_key(|x| x.0) {
        simplex.push(label);
        if simplex.len() > d {
            break;
        }
        let mut exit: Option<(Rational, usize, i64)> = None;
        for (i, wall) in walls.iter().enumerate() {
            let start = side(wall, row)?;
            let step = at(wall.0, &inside) - wall.1 - start;
            if step.is_zero() {
                continue;
            }
            let end = i64::from(step > 0);
            let time = Rational::from(end - start) / step;
            if exit.as_ref().is_none_or(|(least, ..)| time < *least) {
                exit = Some((time, i, end));
            }
        }
        let Some((time, wall, end)) = exit else {
            break;
        };
        for (x, &v) in inside.iter_mut().zip(row) {
            *x = (Rational::from(&*x - v)) * &time + v;
        }
        let wall = walls.get(wall).ok_or(FrontError::Shape)?;
        let mut kept = Vec::new();
        for point in cell {
            if side(wall, point.2)? == end {
                kept.push(point);
            }
        }
        cell = kept;
    }
    simplex.sort_unstable();
    simplex.dedup();
    Ok((simplex.len() == d.saturating_add(1)).then_some(simplex))
}

#[cfg(test)]
mod tests;
