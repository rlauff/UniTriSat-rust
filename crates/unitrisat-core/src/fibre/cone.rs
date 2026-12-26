//! Heights with `w_a + w_b < w_c + w_d` for given rows, or a small set of
//! rows that has none.
//!
//! With the rows as vectors `r_j` (`+1` at `a`, `b`, `-1` at `c`, `d`), some
//! `w` has `r_j · w < 0` for all `j` unless `0` is in their convex hull
//! (Gordan). Wolfe's algorithm finds the point `x` of the hull nearest to `0`:
//! it keeps a *corral* of affinely independent rows with `x` in the relative
//! interior of their hull, and `|x|` falls at every step, so it neither cycles
//! nor needs artificial variables. If `r_j · x > 0` for all `j`, then `w = -x`
//! works; if `x = 0`, the corral is a conflict, and being affinely independent
//! it is minimal.
//!
//! The steps are in floating point; the answer is not. Heights are rounded to
//! integers and checked against every row, a conflict is confirmed by positive
//! integer multipliers whose combination is exactly zero. When either fails,
//! cddlib's exact LP decides.

use rug::{Integer, Rational};
use unitrisat_cdd::{Lp, LpStatus, Sense, solve_lp};

use super::FibreError;

/// The inequality `w_a + w_b < w_c + w_d`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Row {
    pub(super) low: [usize; 2],
    pub(super) high: [usize; 2],
}

impl Row {
    fn terms(&self) -> [(usize, f64); 4] {
        let ([a, b], [c, d]) = (self.low, self.high);
        [(a, 1.0), (b, 1.0), (c, -1.0), (d, -1.0)]
    }

    fn dot(&self, x: &[f64]) -> f64 {
        self.terms()
            .iter()
            .map(|&(i, s)| s * x.get(i).copied().unwrap_or(0.0))
            .sum()
    }

    fn inner(&self, other: &Self) -> f64 {
        let theirs = other.terms();
        let mut sum = 0.0;
        for (i, s) in self.terms() {
            for (j, t) in theirs {
                if i == j {
                    sum += s * t;
                }
            }
        }
        sum
    }

    /// Whether integer heights satisfy the row.
    fn holds(&self, w: &[i64]) -> Option<bool> {
        let ([a, b], [c, d]) = (self.low, self.high);
        let low = w.get(a)?.checked_add(*w.get(b)?)?;
        let high = w.get(c)?.checked_add(*w.get(d)?)?;
        Some(low < high)
    }
}

/// An exact answer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Verdict {
    /// Integer heights that satisfy every row.
    Heights(Vec<Integer>),
    /// Positions of rows that no heights satisfy together, with positive
    /// integer multipliers that combine them to zero if they were found
    /// (otherwise cddlib showed the infeasibility).
    Conflict(Vec<usize>, Option<Vec<i64>>),
}

/// An unverified answer.
enum Guess {
    Heights(Vec<f64>, f64),
    Conflict(Vec<usize>, Vec<f64>),
    Stalled,
}

/// `|x|^2` below which `x` is taken for zero (the rows have norm at least 2).
const ZERO: f64 = 1e-16;

/// The corral with the Cholesky factor of its matrix `1 + r_i · r_j`.
#[derive(Default)]
struct Corral {
    rows: Vec<usize>,
    weights: Vec<f64>,
    factor: Vec<Vec<f64>>,
}

impl Corral {
    /// Appends a row with weight 0; false if it is affinely dependent on the
    /// corral up to rounding.
    fn push(&mut self, rows: &[Row], j: usize) -> bool {
        let Some(new) = rows.get(j) else { return false };
        let mut line: Vec<f64> = Vec::with_capacity(self.rows.len().saturating_add(1));
        for (row, factor) in self.rows.iter().zip(&self.factor) {
            let Some((diagonal, left)) = factor.split_last() else {
                return false;
            };
            let known: f64 = left.iter().zip(&line).map(|(a, b)| a * b).sum();
            let entry = 1.0 + rows.get(*row).map_or(0.0, |r| r.inner(new));
            line.push((entry - known) / diagonal);
        }
        let rest = 1.0 + new.inner(new) - line.iter().map(|v| v * v).sum::<f64>();
        if rest < 1e-9 {
            return false;
        }
        line.push(rest.sqrt());
        self.factor.push(line);
        self.rows.push(j);
        self.weights.push(0.0);
        true
    }

    /// Removes the rows of weight 0.
    fn drop_zeros(&mut self, rows: &[Row]) -> bool {
        let Some(first) = self.weights.iter().position(|&v| v <= 0.0) else {
            return true;
        };
        let tail_rows = self.rows.split_off(first);
        let tail_weights = self.weights.split_off(first);
        self.factor.truncate(first);
        for (j, weight) in tail_rows.into_iter().zip(tail_weights) {
            if weight > 0.0 {
                if !self.push(rows, j) {
                    return false;
                }
                if let Some(last) = self.weights.last_mut() {
                    *last = weight;
                }
            }
        }
        !self.rows.is_empty()
    }

    /// The affine combination of the corral nearest to 0.
    fn nearest(&self) -> Vec<f64> {
        let mut z: Vec<f64> = Vec::with_capacity(self.factor.len());
        for line in &self.factor {
            let known: f64 = line.iter().zip(&z).map(|(a, b)| a * b).sum();
            z.push((1.0 - known) / line.last().copied().unwrap_or(1.0));
        }
        for (i, line) in self.factor.iter().enumerate().rev() {
            let value = z.get(i).copied().unwrap_or(0.0) / line.last().copied().unwrap_or(1.0);
            for (entry, l) in z.iter_mut().zip(line).take(i) {
                *entry -= l * value;
            }
            if let Some(entry) = z.get_mut(i) {
                *entry = value;
            }
        }
        let sum: f64 = z.iter().sum();
        z.iter_mut().for_each(|v| *v /= sum);
        z
    }

    fn point(&self, rows: &[Row], n: usize) -> Vec<f64> {
        let mut x = vec![0.0; n];
        for (row, weight) in self.rows.iter().zip(&self.weights) {
            for (i, s) in rows.get(*row).iter().flat_map(|r| r.terms()) {
                if let Some(entry) = x.get_mut(i) {
                    *entry += s * weight;
                }
            }
        }
        x
    }
}

fn wolfe(rows: &[Row], n: usize) -> Guess {
    let mut corral = Corral::default();
    if !corral.push(rows, 0) {
        return Guess::Stalled;
    }
    corral.weights = vec![1.0];
    for _ in 0..n.saturating_mul(100).saturating_add(1000) {
        let x = corral.point(rows, n);
        let norm: f64 = x.iter().map(|v| v * v).sum();
        if norm < ZERO {
            return Guess::Conflict(corral.rows, corral.weights);
        }
        let mut least = (f64::INFINITY, 0);
        for (j, row) in rows.iter().enumerate() {
            let value = row.dot(&x);
            if value < least.0 {
                least = (value, j);
            }
        }
        if least.0 > 0.05 * norm {
            return Guess::Heights(x, least.0);
        }
        if corral.rows.contains(&least.1) || !corral.push(rows, least.1) {
            return Guess::Stalled;
        }
        loop {
            let goal = corral.nearest();
            if goal.iter().any(|v| !v.is_finite()) {
                return Guess::Stalled;
            }
            if goal.iter().all(|&v| v > 1e-12) {
                corral.weights = goal;
                break;
            }
            // Walk towards the goal until the first weight vanishes, and drop its row.
            let mut step = (1.0f64, None);
            for (i, (&w, &g)) in corral.weights.iter().zip(&goal).enumerate() {
                if g <= 1e-12 {
                    let t = if w > g { w / (w - g) } else { 0.0 };
                    if step.1.is_none() || t < step.0 {
                        step = (t, Some(i));
                    }
                }
            }
            for (i, (w, g)) in corral.weights.iter_mut().zip(&goal).enumerate() {
                *w += step.0 * (g - *w);
                if Some(i) == step.1 || *w < 1e-13 {
                    *w = 0.0;
                }
            }
            if !corral.drop_zeros(rows) {
                return Guess::Stalled;
            }
        }
    }
    Guess::Stalled
}

/// Rounds heights with margin `margin` in every row; `None` unless the
/// integers satisfy every row.
fn round_heights(rows: &[Row], x: &[f64], margin: f64) -> Option<Vec<Integer>> {
    let scale = 8.0 / margin;
    let mut w = Vec::with_capacity(x.len());
    for v in x {
        let v = (-v * scale).round();
        // Also false for NaN.
        if v.is_nan() || v.abs() >= 1e15 {
            return None;
        }
        w.push(v as i64);
    }
    for row in rows {
        if !row.holds(&w)? {
            return None;
        }
    }
    Some(w.into_iter().map(Integer::from).collect())
}

/// Positive integer multipliers near a multiple of `weights` that combine
/// the rows to exactly zero, if there are such.
fn combines_to_zero(
    rows: &[Row],
    support: &[usize],
    weights: &[f64],
    n: usize,
) -> Option<Vec<i64>> {
    let least = weights.iter().copied().fold(f64::INFINITY, f64::min);
    'scale: for scale in 1..=240u32 {
        let mut sums = vec![0i64; n];
        let mut multipliers = Vec::with_capacity(support.len());
        for (&j, &weight) in support.iter().zip(weights) {
            let exact = weight / least * f64::from(scale);
            let y = exact.round();
            if !(1.0..1e12).contains(&y) || (exact - y).abs() > 1e-4 {
                continue 'scale;
            }
            let row = rows.get(j)?;
            let y = y as i64;
            multipliers.push(y);
            for (list, y) in [(row.low, y), (row.high, y.wrapping_neg())] {
                for i in list {
                    let sum = sums.get_mut(i)?;
                    *sum = sum.checked_add(y)?;
                }
            }
        }
        if !support.is_empty() && sums.iter().all(|&v| v == 0) {
            return Some(multipliers);
        }
    }
    None
}

/// cddlib's exact answer for the rows at `positions`; `None` if no heights exist.
#[allow(
    clippy::arithmetic_side_effects,
    reason = "rug integers and rationals cannot overflow"
)]
fn exact(rows: &[Row], positions: &[usize], n: usize) -> Result<Option<Vec<Integer>>, FibreError> {
    let width = n.checked_add(1).ok_or(FibreError::Size)?;
    let mut inequalities = Vec::with_capacity(positions.len());
    for &j in positions {
        let row = rows.get(j).ok_or(FibreError::Internal)?;
        let mut dense = vec![Rational::new(); width];
        *dense.first_mut().ok_or(FibreError::Internal)? = Rational::from(-1);
        for (list, sign) in [(row.low, -1), (row.high, 1)] {
            for i in list {
                *dense
                    .get_mut(i.saturating_add(1))
                    .ok_or(FibreError::Internal)? += sign;
            }
        }
        inequalities.push(dense);
    }
    let solution = solve_lp(&Lp {
        inequalities: &inequalities,
        equations: &[],
        objective: &vec![Rational::new(); width],
        sense: Sense::Maximize,
    })?;
    match solution.status {
        LpStatus::Optimal => {
            let common = solution
                .point
                .iter()
                .fold(Integer::from(1), |l, v| l.lcm(v.denom()));
            let heights: Vec<Integer> = solution
                .point
                .iter()
                .map(|v| Integer::from(v.numer() * &common).div_exact(v.denom()))
                .collect();
            for &j in positions {
                let row = rows.get(j).ok_or(FibreError::Internal)?;
                let sum = |list: [usize; 2]| -> Option<Integer> {
                    let [a, b] = list;
                    Some(Integer::from(heights.get(a)? + heights.get(b)?))
                };
                if sum(row.low).ok_or(FibreError::Internal)?
                    >= sum(row.high).ok_or(FibreError::Internal)?
                {
                    return Err(FibreError::Certificate);
                }
            }
            Ok(Some(heights))
        }
        LpStatus::Inconsistent | LpStatus::StructurallyInconsistent => Ok(None),
        _ => Err(FibreError::Certificate),
    }
}

/// Decides exactly whether heights on `n` points satisfy all rows.
/// `fallbacks` counts the calls that needed cddlib.
pub(super) fn decide(rows: &[Row], n: usize, fallbacks: &mut u64) -> Result<Verdict, FibreError> {
    if rows.is_empty() {
        return Ok(Verdict::Heights(vec![Integer::new(); n]));
    }
    match wolfe(rows, n) {
        Guess::Heights(x, margin) => {
            if let Some(heights) = round_heights(rows, &x, margin) {
                return Ok(Verdict::Heights(heights));
            }
        }
        Guess::Conflict(support, weights) => {
            if let Some(multipliers) = combines_to_zero(rows, &support, &weights, n) {
                return Ok(Verdict::Conflict(support, Some(multipliers)));
            }
            *fallbacks = fallbacks.saturating_add(1);
            if exact(rows, &support, n)?.is_none() {
                return Ok(Verdict::Conflict(support, None));
            }
        }
        Guess::Stalled => {}
    }
    *fallbacks = fallbacks.saturating_add(1);
    let all: Vec<usize> = (0..rows.len()).collect();
    Ok(match exact(rows, &all, n)? {
        Some(heights) => Verdict::Heights(heights),
        None => Verdict::Conflict(all, None),
    })
}
