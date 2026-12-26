//! An enumeration of triangulations for tests, by the definition: sets of
//! simplices that pairwise meet in a common face and together have the volume
//! of the polytope. It shares no code with the search (no faces, central
//! simplices, formula or solver) and is meant for small point sets.

use std::{
    cell::RefCell,
    collections::{BTreeMap, HashMap},
};

/// Points in general or special position, with their determinants.
pub(crate) struct Oracle {
    points: Vec<Vec<i128>>,
    dimension: usize,
    /// Determinants of `dimension + 1` points in increasing order, by the set.
    determinants: RefCell<HashMap<u128, i128>>,
    overlaps: RefCell<HashMap<[Vec<u32>; 2], bool>>,
}

/// How two simplices lie to each other.
struct Position {
    /// Some hyperplane separates them weakly: their interiors are disjoint.
    disjoint: bool,
    /// They intersect in the simplex of their common vertices.
    proper: bool,
}

/// The determinant, by fraction-free elimination.
fn determinant(mut m: Vec<Vec<i128>>) -> i128 {
    let n = m.len();
    let (mut sign, mut previous) = (1, 1);
    for k in 0..n {
        let Some(pivot) = (k..n).find(|&i| m[i][k] != 0) else {
            return 0;
        };
        if pivot != k {
            m.swap(k, pivot);
            sign = -sign;
        }
        for i in k + 1..n {
            for j in k + 1..n {
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) / previous;
            }
        }
        previous = m[k][k];
    }
    sign * previous
}

/// Calls `visit` with every increasing choice of `k` of the `items`, until it
/// returns `false`.
fn choices(
    items: &[u32],
    k: usize,
    chosen: &mut Vec<u32>,
    visit: &mut impl FnMut(&[u32]) -> bool,
) -> bool {
    if chosen.len() == k {
        return visit(chosen);
    }
    items.iter().enumerate().all(|(i, &item)| {
        chosen.push(item);
        let on = choices(&items[i + 1..], k, chosen, visit);
        chosen.pop();
        on
    })
}

/// The set of these points.
fn set(points: &[u32]) -> u128 {
    points.iter().map(|&p| 1u128 << p).sum()
}

impl Oracle {
    /// The points with these coordinates, `dimension` for each; at most 128.
    pub(crate) fn new(values: &[i64], dimension: usize) -> Self {
        assert!(values.len() <= 128 * dimension);
        Self {
            points: values
                .chunks_exact(dimension)
                .map(|p| p.iter().map(|&x| x.into()).chain([1]).collect())
                .collect(),
            dimension,
            determinants: RefCell::default(),
            overlaps: RefCell::default(),
        }
    }

    /// The determinant of this set of `dimension + 1` points, in increasing
    /// order.
    fn sorted_determinant(&self, points: u128) -> i128 {
        if let Some(&known) = self.determinants.borrow().get(&points) {
            return known;
        }
        let rows = (0..self.points.len())
            .filter(|p| points >> p & 1 == 1)
            .map(|p| self.points[p].clone())
            .collect();
        let value = determinant(rows);
        self.determinants.borrow_mut().insert(points, value);
        value
    }

    /// The side of the hyperplane through `plane` (increasing) on which `x`
    /// lies: the sign of the determinant with `x` as last row.
    fn side(&self, plane: &[u32], x: u32) -> i128 {
        let Err(at) = plane.binary_search(&x) else {
            return 0;
        };
        let sign = if (plane.len() - at).is_multiple_of(2) {
            1
        } else {
            -1
        };
        sign * self.sorted_determinant(set(plane) | 1 << x).signum()
    }

    /// The linear functions that are nonnegative on `a` and nonpositive on
    /// `b` form a pointed cone. Each of its extreme rays vanishes on
    /// `dimension` independent points of `a` and `b`, and the cone contains a
    /// function that is nonzero at some vertices exactly if for each of them
    /// some extreme ray is. Without `whole` only `disjoint` is computed.
    fn position(&self, a: &[u32], b: &[u32], whole: bool) -> Position {
        let mut all: Vec<u32> = a.iter().chain(b).copied().collect();
        all.sort_unstable();
        all.dedup();
        let mut nonzero: BTreeMap<u32, bool> = all.iter().map(|&v| (v, false)).collect();
        let mut disjoint = false;
        choices(&all, self.dimension, &mut Vec::new(), &mut |plane| {
            let sides: Vec<(u32, i128)> = all.iter().map(|&x| (x, self.side(plane, x))).collect();
            for sign in [1, -1] {
                let separates = sides.iter().all(|&(x, side)| {
                    (!a.contains(&x) || side * sign >= 0) && (!b.contains(&x) || side * sign <= 0)
                });
                if separates && sides.iter().any(|&(_, side)| side != 0) {
                    disjoint = true;
                    for &(x, side) in &sides {
                        if side != 0 {
                            nonzero.insert(x, true);
                        }
                    }
                }
            }
            whole || !disjoint
        });
        let proper = nonzero
            .iter()
            .all(|(x, &nonzero)| nonzero || a.contains(x) && b.contains(x));
        Position { disjoint, proper }
    }

    /// Whether the interiors of two simplices intersect.
    pub(crate) fn overlap(&self, a: &[u32], b: &[u32]) -> bool {
        let key = [a.to_vec(), b.to_vec()];
        if let Some(&known) = self.overlaps.borrow().get(&key) {
            return known;
        }
        let overlap = !self.position(a, b, false).disjoint;
        self.overlaps.borrow_mut().insert(key, overlap);
        overlap
    }

    /// The pairs `i < j` of simplices (consecutive groups of `labels`) whose
    /// interiors intersect.
    pub(crate) fn overlapping_pairs(&self, labels: &[u32]) -> Vec<(u32, u32)> {
        let simplices: Vec<&[u32]> = labels.chunks_exact(self.dimension + 1).collect();
        let mut pairs = Vec::new();
        for (i, a) in (0u32..).zip(&simplices) {
            for (j, b) in (0u32..).zip(&simplices).skip(i as usize + 1) {
                if self.overlap(a, b) {
                    pairs.push((i, j));
                }
            }
        }
        pairs
    }

    /// Every full-dimensional simplex, or every unimodular one.
    pub(crate) fn simplices(&self, unimodular: bool) -> Vec<Vec<u32>> {
        let all: Vec<u32> = (0u32..).take(self.points.len()).collect();
        let mut found = Vec::new();
        choices(&all, self.dimension + 1, &mut Vec::new(), &mut |simplex| {
            let volume = self.sorted_determinant(set(simplex)).abs();
            if volume == 1 || volume > 1 && !unimodular {
                found.push(simplex.to_vec());
            }
            true
        });
        found
    }

    /// The normalized volume of the convex hull: that of the triangulation
    /// induced by heights without ties.
    fn volume(&self) -> i128 {
        let all: Vec<u32> = (0u32..).take(self.points.len()).collect();
        let lifted: Vec<Vec<i128>> = (1i128..)
            .zip(&self.points)
            .map(|(i, p)| {
                let square: i128 = p.iter().map(|x| x * x).sum();
                let mut row = p.clone();
                row.push(square * 1_000_003 + i * i * i * 7919 % 100_003);
                row
            })
            .collect();
        let mut volume = 0;
        for simplex in self.simplices(false) {
            let orientation = self.sorted_determinant(set(&simplex)).signum();
            let above = all.iter().filter(|x| !simplex.contains(x)).all(|&x| {
                let rows = simplex
                    .iter()
                    .chain([&x])
                    .map(|&p| lifted[p as usize].clone());
                // The column of ones comes before the heights.
                let side = determinant(rows.collect()).signum() * orientation;
                assert_ne!(side, 0, "tied heights");
                side > 0
            });
            if above {
                volume += self.sorted_determinant(set(&simplex)).abs();
            }
        }
        volume
    }

    /// Every triangulation into these simplices, as sorted lists of simplices.
    pub(crate) fn triangulations(&self, unimodular: bool) -> Vec<Vec<Vec<u32>>> {
        let simplices = self.simplices(unimodular);
        let volumes: Vec<i128> = simplices
            .iter()
            .map(|s| self.sorted_determinant(set(s)).abs())
            .collect();
        let proper: Vec<Vec<bool>> = (simplices.iter().enumerate())
            .map(|(i, a)| {
                let later = simplices.iter().skip(i + 1);
                let later = later.map(|b| self.position(a, b, true).proper);
                vec![false; i + 1].into_iter().chain(later).collect()
            })
            .collect();
        let mut found = Vec::new();
        let candidates: Vec<usize> = (0..simplices.len()).collect();
        extend(
            &proper,
            &volumes,
            self.volume(),
            &candidates,
            &mut Vec::new(),
            &mut found,
        );
        let named = |t: Vec<usize>| t.into_iter().map(|s| simplices[s].clone()).collect();
        let mut found: Vec<Vec<Vec<u32>>> = found.into_iter().map(named).collect();
        found.sort();
        found
    }

    /// [`Self::triangulations`] as sorted lists of indices into `labels`.
    pub(crate) fn indexed(&self, labels: &[u32], unimodular: bool) -> Vec<Vec<u32>> {
        let index: BTreeMap<&[u32], u32> =
            labels.chunks_exact(self.dimension + 1).zip(0..).collect();
        let mut all: Vec<Vec<u32>> = self
            .triangulations(unimodular)
            .iter()
            .map(|t| {
                let mut t: Vec<u32> = t.iter().map(|s| index[s.as_slice()]).collect();
                t.sort_unstable();
                t
            })
            .collect();
        all.sort();
        all
    }
}

/// Extends `chosen` by `candidates`, which are compatible with it, in every way
/// that fills the volume `missing`.
fn extend(
    proper: &[Vec<bool>],
    volumes: &[i128],
    missing: i128,
    candidates: &[usize],
    chosen: &mut Vec<usize>,
    found: &mut Vec<Vec<usize>>,
) {
    if missing == 0 {
        found.push(chosen.clone());
        return;
    }
    let mut left: i128 = candidates.iter().map(|&s| volumes[s]).sum();
    for (i, &s) in candidates.iter().enumerate() {
        if left < missing {
            return;
        }
        left -= volumes[s];
        if volumes[s] > missing {
            continue;
        }
        let rest: Vec<usize> = candidates[i + 1..]
            .iter()
            .copied()
            .filter(|&t| proper[s][t])
            .collect();
        chosen.push(s);
        extend(proper, volumes, missing - volumes[s], &rest, chosen, found);
        chosen.pop();
    }
}

#[test]
fn known_counts() {
    // The square, the doubled square and the 3-cube.
    let square = Oracle::new(&[0, 0, 0, 1, 1, 0, 1, 1], 2);
    assert_eq!(square.triangulations(true).len(), 2);
    let grid: Vec<i64> = (0..3)
        .flat_map(|x| (0..3).flat_map(move |y| [x, y]))
        .collect();
    let grid = Oracle::new(&grid, 2);
    assert_eq!(grid.triangulations(true).len(), 64);
    assert_eq!(grid.triangulations(false).len(), 387);
    let cube: Vec<i64> = (0..8)
        .flat_map(|m| [m >> 2 & 1, m >> 1 & 1, m & 1])
        .collect();
    let cube = Oracle::new(&cube, 3);
    assert_eq!(cube.simplices(false).len(), 58);
    assert_eq!(cube.simplices(true).len(), 56);
    assert_eq!(cube.triangulations(true).len(), 72);
    assert_eq!(cube.triangulations(false).len(), 74);
}

#[test]
fn positions_of_two_triangles() {
    // 0 (0,0), 1 (2,0), 2 (0,2), 3 (2,2), 4 (1,0), 5 (1,1), 6 (3,3)
    let o = Oracle::new(&[0, 0, 2, 0, 0, 2, 2, 2, 1, 0, 1, 1, 3, 3], 2);
    let position = |a: &[u32], b: &[u32]| {
        let p = o.position(a, b, true);
        (p.disjoint, p.proper)
    };
    // A common edge, twice; nothing in common.
    assert_eq!(position(&[0, 1, 2], &[1, 2, 3]), (true, true));
    assert_eq!(position(&[0, 1, 5], &[0, 2, 5]), (true, true));
    assert_eq!(position(&[0, 2, 4], &[1, 3, 6]), (true, true));
    // Touching in half an edge; overlapping; equal.
    assert_eq!(position(&[0, 1, 2], &[2, 3, 5]), (true, false));
    assert_eq!(position(&[0, 1, 2], &[0, 1, 3]), (false, false));
    assert_eq!(position(&[0, 1, 2], &[0, 1, 2]), (false, true));
    assert!(o.overlap(&[0, 1, 2], &[0, 4, 5]));
}
