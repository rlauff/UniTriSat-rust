//! Affine symmetries of a point set, as permutations of the points.
//!
//! With `p_i` the points extended by a coordinate 1 and `Q = sum p_i p_i^T`,
//! the numbers `c(i, j) = p_i^T adj(Q) p_j` determine the point set up to
//! linear maps, since `adj(Q)` is positive definite: a permutation preserves
//! `c` exactly if a linear map induces it (Bremner, Dutour Sikirić, Schürmann).
//! That finds symmetries that are no coordinate permutations. Such a map
//! permutes the points, hence preserves the lattice they span; if that is not
//! all of `Z^d`, there is no unimodular triangulation in the first place.
//!
//! A few base points whose `c`-values tell all points apart fix a symmetry; a
//! backtracking search runs over their images, and every permutation found is
//! checked on all pairs.

use std::collections::HashMap;

use crate::matrix::Matrix;

/// Fraction-free inverse up to a positive factor; `None` on overflow or if singular.
fn adjugate(mut rows: Vec<Vec<i128>>) -> Option<Vec<Vec<i128>>> {
    let k = rows.len();
    for (i, row) in rows.iter_mut().enumerate() {
        row.extend((0..k).map(|j| i128::from(i == j)));
    }
    let mut previous = 1i128;
    for c in 0..k {
        // Q is positive definite, so the pivots are its leading minors, all positive.
        let pivot_row = rows.get(c)?.clone();
        let pivot = *pivot_row.get(c)?;
        if pivot <= 0 {
            return None;
        }
        for (i, row) in rows.iter_mut().enumerate() {
            if i != c {
                let factor = *row.get(c)?;
                for (v, &p) in row.iter_mut().zip(&pivot_row) {
                    *v = pivot
                        .checked_mul(*v)?
                        .checked_sub(factor.checked_mul(p)?)?
                        .checked_div(previous)?;
                }
            }
        }
        previous = pivot;
    }
    Some(
        rows.into_iter()
            .map(|r| r.into_iter().skip(k).collect())
            .collect(),
    )
}

/// The matrix `c`, with its values replaced by small numbers.
fn colours(points: &Matrix) -> Option<Vec<Vec<u32>>> {
    let lifted: Vec<Vec<i128>> = points
        .iter_rows()
        .map(|p| p.iter().map(|&v| i128::from(v)).chain([1]).collect())
        .collect();
    let width = points.columns().checked_add(1)?;
    let mut form = vec![vec![0i128; width]; width];
    for p in &lifted {
        for (row, &a) in form.iter_mut().zip(p) {
            for (entry, &b) in row.iter_mut().zip(p) {
                *entry = entry.checked_add(a.checked_mul(b)?)?;
            }
        }
    }
    let inverse = adjugate(form)?;
    let mut names: HashMap<i128, u32> = HashMap::new();
    let mut out = Vec::with_capacity(lifted.len());
    for p in &lifted {
        let mut image = vec![0i128; width];
        for (row, &a) in inverse.iter().zip(p) {
            for (entry, &b) in image.iter_mut().zip(row) {
                *entry = entry.checked_add(a.checked_mul(b)?)?;
            }
        }
        let mut line = Vec::with_capacity(lifted.len());
        for q in &lifted {
            let mut value = 0i128;
            for (&a, &b) in image.iter().zip(q) {
                value = value.checked_add(a.checked_mul(b)?)?;
            }
            let next = u32::try_from(names.len()).ok()?;
            line.push(*names.entry(value).or_insert(next));
        }
        out.push(line);
    }
    Some(out)
}

/// The colours of a point with itself and with every base point: the base
/// separates the points once these differ.
fn signature(c: &[Vec<u32>], base: &[usize], x: usize) -> Option<Vec<u32>> {
    let row = c.get(x)?;
    let mut out = Vec::with_capacity(base.len().saturating_add(1));
    out.push(*row.get(x)?);
    for &b in base {
        out.push(*row.get(b)?);
    }
    Some(out)
}

struct Search<'a> {
    c: &'a [Vec<u32>],
    base: &'a [usize],
    images: Vec<usize>,
    by_signature: Vec<Vec<u32>>,
    found: Vec<Vec<usize>>,
    limit: usize,
    nodes: usize,
}

impl Search<'_> {
    fn leaf(&self) -> Option<Vec<usize>> {
        let mut lookup = HashMap::with_capacity(self.c.len());
        for x in 0..self.c.len() {
            lookup.insert(signature(self.c, &self.images, x)?, x);
        }
        let mut permutation = Vec::with_capacity(self.c.len());
        for wanted in &self.by_signature {
            permutation.push(*lookup.get(wanted)?);
        }
        let mut seen = vec![false; self.c.len()];
        for &y in &permutation {
            if std::mem::replace(seen.get_mut(y)?, true) {
                return None;
            }
        }
        for (row, &y) in self.c.iter().zip(&permutation) {
            let image = self.c.get(y)?;
            for (value, &z) in row.iter().zip(&permutation) {
                if image.get(z)? != value {
                    return None;
                }
            }
        }
        Some(permutation)
    }

    fn extend(&mut self) -> Option<()> {
        let Some(&b) = self.base.get(self.images.len()) else {
            if let Some(permutation) = self.leaf() {
                self.found.push(permutation);
            }
            return Some(());
        };
        for y in 0..self.c.len() {
            if self.found.len() >= self.limit || self.nodes == 0 {
                return Some(());
            }
            self.nodes = self.nodes.saturating_sub(1);
            let row = self.c.get(y)?;
            let source = self.c.get(b)?;
            let fits = row.get(y) == source.get(b)
                && self
                    .base
                    .iter()
                    .zip(&self.images)
                    .all(|(&s, &t)| row.get(t) == source.get(s));
            if fits {
                self.images.push(y);
                self.extend()?;
                self.images.pop();
            }
        }
        Some(())
    }
}

/// At most `limit` affine symmetries of the points, the identity first; only
/// the identity if the numbers overflow. The list is the whole group if it is
/// shorter than `limit` (unless a cap on the search nodes was hit); callers
/// must not rely on it being a group.
pub(super) fn symmetries(points: &Matrix, limit: usize) -> Vec<Vec<usize>> {
    let identity: Vec<usize> = (0..points.rows()).collect();
    let mut found = nontrivial(points, limit).unwrap_or_default();
    found.retain(|g| *g != identity);
    found.truncate(limit.saturating_sub(1));
    found.insert(0, identity);
    found
}

fn nontrivial(points: &Matrix, limit: usize) -> Option<Vec<Vec<usize>>> {
    let c = colours(points)?;
    let n = c.len();
    // Greedy base: always the point that splits the classes most.
    let mut base: Vec<usize> = Vec::new();
    let mut class: Vec<usize> = vec![0; n];
    let mut classes = 0usize;
    while classes < n {
        let mut best = (0usize, 0usize, Vec::new());
        for b in 0..n {
            let mut names = HashMap::new();
            let mut refined = Vec::with_capacity(n);
            for (x, (row, &old)) in c.iter().zip(&class).enumerate() {
                let next = names.len();
                refined.push(
                    *names
                        .entry((old, *row.get(b)?, *row.get(x)?))
                        .or_insert(next),
                );
            }
            if names.len() > best.0 {
                best = (names.len(), b, refined);
            }
        }
        if best.0 <= classes {
            return None;
        }
        classes = best.0;
        base.push(best.1);
        class = best.2;
    }
    let mut by_signature = Vec::with_capacity(n);
    for x in 0..n {
        by_signature.push(signature(&c, &base, x)?);
    }
    let mut search = Search {
        c: &c,
        base: &base,
        images: Vec::new(),
        by_signature,
        found: Vec::new(),
        limit,
        nodes: 20_000_000,
    };
    search.extend()?;
    Some(search.found)
}
