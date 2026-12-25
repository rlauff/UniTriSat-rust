//! Local search over integer heights for a quadratic triangulation: one that
//! is regular, unimodular and flag.
//!
//! The method is the height search of D. Corey and S. Payne, "Quadratic
//! triangulations of smooth reflexive polytopes" (arXiv 2612.09770,
//! Section 3); this is an independent implementation from its description.
//!
//! For heights `h` on the lattice points `A`, take from every degree-2 fibre
//! `{ {a, b} : a + b = t }` the pair of least height `h(a) + h(b)`. The pairs
//! of distinct points among them are the edges of the *minimum height graph*
//! `G`. If `h` induces a unimodular triangulation, `G` is its edge graph. A
//! multiset of three points is *standard* if all its pairs are least ones.
//! The *cubic excess* sums, over the degree-3 fibres, the number of standard
//! multisets beyond the first. The search changes at most four heights at a
//! time, visits the next few regions in which `G` is constant, and updates
//! the excess from the edges that change.
//!
//! # This only finds
//!
//! Excess 0 is no proof: without a unimodular triangulation, for example, it
//! can also be 0. So [`search`] returns only what [`certify`] accepts. That
//! function sees the points, the facets and the heights, and nothing of the
//! state of the search. No result of [`search`] says anything about the
//! polytope.
//!
//! # Certificate
//!
//! [`certify`] computes `G` anew, and refuses heights with two least pairs in
//! a fibre. Its maximal cliques must be the simplices of a unimodular
//! triangulation `T` ([`is_triangulation`]) that is strictly convex under `h`
//! across every internal ridge ([`regular_heights`]). Then `T` is the regular
//! triangulation of `h`. Every edge of `G` lies in a maximal clique, so `G` is
//! the edge graph of `T`, and every clique of `G` lies in a simplex of `T`, so
//! `T` is flag.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "the hot loops index tables by points and fibres that `Engine::new` numbered; the \
              sizes are bounded by `MOST_POINTS`, the heights by `START_LIMIT` and `HEIGHT_LIMIT`"
)]

use std::collections::{HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hasher};

use rug::Integer;

use crate::fibre::{Fibres, Graph, cliques};
use crate::front::{is_triangulation, regular_heights};
use crate::hull::Facet;
use crate::matrix::Matrix;

/// More points than this are not tried: the tables grow with their square,
/// and the search was measured only up to 424 points.
pub const MOST_POINTS: usize = 500;

/// Rays between two polls of `stop`, which make one move.
const BATCH: u64 = 64;
/// Regions visited along one ray.
const REGIONS: usize = 6;
/// A move may exceed the best score by this much.
const ALLOWANCE: i64 = 12;
/// Moves without a new best before a round starts again from the best heights.
const STALL: usize = 400;
/// Rounds without a new best before a fresh start.
const ROUNDS: usize = 3;
/// Percentage of rays through points of a multiset in excess.
const BIASED: u64 = 80;
/// Percentage of rays that change one height only.
const SINGLE: u64 = 70;
/// Moves between two increases of the penalties.
const PENALTY_PERIOD: u64 = 8;
/// Moves for which the list of multisets in excess is used.
const HOT_AGE: usize = 24;
/// Graphs remembered as visited.
const TABU: usize = 50_000;
/// Refusals of the certificate before a search gives up.
const REFUSALS: usize = 3;
/// Weight of an empty fibre and of an unused point against one of excess.
const MISSING: i64 = 4;

/// Bound of the start heights.
const START_LIMIT: i64 = 1 << 50;
/// Bound of the heights where a ray starts.
const HEIGHT_LIMIT: i64 = 1 << 58;
/// Bound of one step on a ray.
const STEP_LIMIT: i64 = 1 << 40;
/// Bound of all steps on a ray. With the bounds above, sums of four heights
/// fit an `i64`.
const RAY_LIMIT: i64 = 1 << 44;

/// A quadratic triangulation that passed [`certify`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Found {
    /// The simplices, `d + 1` increasing labels each.
    pub simplices: Vec<u32>,
    /// One height per point; the triangulation is the regular one of these.
    pub heights: Vec<Integer>,
}

/// Searches for a quadratic triangulation of the full-dimensional polytope
/// with these `facets` whose lattice points are exactly `points`, along at
/// most `rays` rays and until `stop` returns true.
///
/// `None` means only that none was found: the limits were reached, the input
/// is too large, or the certificate refused heights of excess 0 too often.
pub fn search(
    points: &Matrix,
    facets: &[Facet],
    rays: u64,
    seed: u64,
    stop: &mut dyn FnMut() -> bool,
) -> Option<Found> {
    Session::new(points, facets, Start::Norm, seed).advance(rays, stop)
}

/// The heights where a search starts, and starts again when it is stuck.
/// Every start adds a small random perturbation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Start {
    /// The squared norm.
    Norm,
    /// The squared norm plus random positive semidefinite forms, new ones for
    /// every start: better for some polytopes, worse for most.
    Forms,
}

/// A search that can be interrupted and go on.
#[derive(Debug)]
pub struct Session<'a> {
    points: &'a Matrix,
    facets: &'a [Facet],
    start: Start,
    random: Random,
    engine: Option<Engine>,
    /// The state since the last fresh start; `None` if one is due.
    descent: Option<Descent>,
    /// How often [`certify`] refused heights of excess 0.
    refused: usize,
    over: bool,
}

impl<'a> Session<'a> {
    /// A search with the arguments of [`search`].
    pub fn new(points: &'a Matrix, facets: &'a [Facet], start: Start, seed: u64) -> Self {
        let n = points.rows();
        Self {
            points,
            facets,
            start,
            random: Random(mix(seed)),
            engine: None,
            descent: None,
            refused: 0,
            over: n == 0 || points.columns() == 0 || n > MOST_POINTS,
        }
    }

    /// Whether further calls of [`Session::advance`] are useless: the input
    /// is too large, a triangulation was found, or [`certify`] refused heights
    /// of excess 0 several times, as it does if the polytope has no
    /// unimodular triangulation.
    pub fn is_over(&self) -> bool {
        self.over
    }

    /// Goes on along at most `rays` rays and until `stop` returns true. The
    /// tables of the first call and the certificate have to fit into one call.
    pub fn advance(&mut self, mut rays: u64, stop: &mut dyn FnMut() -> bool) -> Option<Found> {
        if self.over {
            return None;
        }
        let mut stopped = false;
        let mut stop = || {
            stopped = stopped || stop();
            stopped
        };
        if self.engine.is_none() {
            self.engine = Engine::new(self.points, &mut stop);
        }
        let Some(engine) = &mut self.engine else {
            self.over = !stop();
            return None;
        };
        loop {
            let descent = match &mut self.descent {
                Some(descent) => descent,
                None => {
                    for _ in 0..20 {
                        let Some(heights) = start(self.points, self.start, &mut self.random) else {
                            self.over = true;
                            return None;
                        };
                        engine.reset(&heights);
                        if engine.ties == 0 {
                            break;
                        }
                    }
                    self.descent.insert(Descent::new(engine))
                }
            };
            match descend(engine, descent, &mut self.random, &mut rays, &mut stop) {
                Pause::Limit => return None,
                Pause::Stuck => {}
                Pause::Solved => {
                    let found = certify(self.points, self.facets, &engine.heights, &mut stop);
                    if found.is_some() {
                        self.over = true;
                        return found;
                    }
                    if stop() {
                        // Not refused, only interrupted: the next call tries again.
                        return None;
                    }
                    self.refused += 1;
                    if self.refused >= REFUSALS {
                        self.over = true;
                        return None;
                    }
                }
            }
            self.descent = None;
        }
    }
}

/// The triangulation that `heights` (one per point) induce, if it is
/// quadratic by the certificate of the module documentation. `None` if it is
/// not, if the numbers are too large to tell, or if `stop` returned true.
pub fn certify(
    points: &Matrix,
    facets: &[Facet],
    heights: &[i64],
    stop: &mut dyn FnMut() -> bool,
) -> Option<Found> {
    /// Cliques between two polls of `stop`.
    const POLL: usize = 1024;
    let n = points.rows();
    if n == 0 || points.columns() == 0 || heights.len() != n {
        return None;
    }
    let mut graph = Graph::new(n);
    for fibre in Fibres::new(points).ok()?.iter() {
        // Least height first, and whether another pair has the same.
        let mut least: Option<(i128, bool, usize, usize)> = None;
        for &(_, a, b) in fibre {
            let sum = i128::from(heights[a]) + i128::from(heights[b]);
            match &mut least {
                Some(l) if sum > l.0 => {}
                Some(l) if sum == l.0 => l.1 = true,
                _ => least = Some((sum, false, a, b)),
            }
        }
        let (_, tie, a, b) = least?;
        if tie {
            return None;
        }
        if a != b {
            graph.insert(a, b);
        }
    }
    let width = points.columns() + 1;
    let mut simplices: Vec<Vec<u32>> = Vec::new();
    let complete = cliques(&graph, &mut |clique| {
        if clique.len() != width || (simplices.len().is_multiple_of(POLL) && stop()) {
            return Ok(false);
        }
        let mut simplex: Vec<u32> = clique.iter().map(|&x| x as u32).collect();
        simplex.sort_unstable();
        simplices.push(simplex);
        Ok(true)
    });
    if !complete.ok()? {
        return None;
    }
    simplices.sort_unstable();
    let simplices = simplices.concat();
    if stop() || !is_triangulation(points, facets, &simplices).ok()? {
        return None;
    }
    let heights = regular_heights(points, &simplices, &[heights.to_vec()]).ok()??;
    Some(Found { simplices, heights })
}

/// Hasher for keys that are sums of point keys.
#[derive(Default)]
struct KeyHasher(u64);

impl Hasher for KeyHasher {
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 29)
    }

    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ u64::from(b)).wrapping_mul(0x0100_0000_01B3);
        }
    }

    fn write_u64(&mut self, x: u64) {
        self.0 = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
}

type Numbers = HashMap<u64, u32, BuildHasherDefault<KeyHasher>>;

/// Splitmix64 of `x`.
fn mix(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[derive(Debug)]
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix(self.0)
    }

    /// Below `n`, which is not zero.
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn percent(&mut self, share: u64) -> bool {
        self.next() % 100 < share
    }
}

/// No pair of the fibre is chosen yet.
const NO_PAIR: u32 = u32::MAX;

/// Heights with their minimum height graph and the numbers of standard
/// multisets, kept up to date while heights change.
#[derive(Debug)]
struct Engine {
    n: usize,
    /// Words per row of `adjacent`.
    words: usize,
    /// Additive keys of the points: equal sums of three keys, equal sums of
    /// points.
    keys: Vec<u64>,
    heights: Vec<i64>,
    /// The degree-2 fibre of a pair of points.
    fibre_of: Vec<u32>,
    /// The pairs of fibre `f` are `pairs[starts[f]..starts[f + 1]]`.
    starts: Vec<u32>,
    pairs: Vec<(u32, u32)>,
    /// The position in `pairs` of the least pair of a fibre.
    least: Vec<u32>,
    tied: Vec<bool>,
    /// The position in `pairs` of the doubled point of a fibre, if any.
    doubled: Vec<u32>,
    /// The graph, with loops at points whose double is a least pair.
    adjacent: Vec<u64>,
    /// The number of a degree-3 fibre by its key.
    cubic: Numbers,
    /// Standard multisets per degree-3 fibre.
    standard: Vec<u32>,
    /// Degree-3 fibres with a standard multiset.
    covered: i64,
    excess: i64,
    /// Points whose double is not a least pair.
    unused: i64,
    ties: i64,
    /// Hash of the graph.
    hash: u64,
    /// Extra weights of the degree-3 fibres, raised while they stay in excess.
    penalties: Vec<u32>,
    penalty: i64,
    /// Standard multisets of fibres in excess.
    hot: Vec<[u32; 3]>,
    /// The direction of the current ray.
    direction: Vec<i64>,
}

impl Engine {
    /// `None` if the coordinates are too large or `stop` returned true.
    fn new(points: &Matrix, stop: &mut dyn FnMut() -> bool) -> Option<Self> {
        let n = points.rows();
        let mut keys = vec![0u64; n];
        let mut place = 1u64;
        for (j, (least, largest)) in ranges(points)?.into_iter().enumerate() {
            let spread = u64::try_from(largest.checked_sub(least)?).ok()?;
            // Every sum of three keys is below the next place.
            let next = spread
                .checked_mul(3)
                .and_then(|radix| place.checked_mul(radix.checked_add(1)?))?;
            for (key, point) in keys.iter_mut().zip(points.iter_rows()) {
                *key += place * u64::try_from(point[j] - least).ok()?;
            }
            place = next;
        }
        let mut numbers = Numbers::default();
        let mut lists: Vec<Vec<(u32, u32)>> = Vec::new();
        let mut sums: Vec<u64> = Vec::new();
        let mut fibre_of = vec![0u32; n * n];
        for a in 0..n {
            for b in a..n {
                let key = keys[a] + keys[b];
                let f = *numbers.entry(key).or_insert_with(|| {
                    lists.push(Vec::new());
                    sums.push(key);
                    (lists.len() - 1) as u32
                });
                lists[f as usize].push((a as u32, b as u32));
                fibre_of[a * n + b] = f;
                fibre_of[b * n + a] = f;
            }
        }
        let mut starts = vec![0u32];
        let mut pairs = Vec::new();
        let mut doubled = Vec::new();
        for list in &lists {
            let position = list.iter().position(|p| p.0 == p.1);
            doubled.push(position.map_or(NO_PAIR, |p| (pairs.len() + p) as u32));
            pairs.extend_from_slice(list);
            starts.push(pairs.len() as u32);
        }
        let mut cubic = Numbers::default();
        for &sum in &sums {
            if stop() {
                return None;
            }
            for &key in &keys {
                let next = cubic.len() as u32;
                cubic.entry(sum + key).or_insert(next);
            }
        }
        let words = n.div_ceil(64);
        Some(Self {
            n,
            words,
            keys,
            heights: vec![0; n],
            fibre_of,
            starts,
            pairs,
            least: vec![NO_PAIR; lists.len()],
            tied: vec![false; lists.len()],
            doubled,
            adjacent: vec![0; n * words],
            standard: vec![0; cubic.len()],
            covered: 0,
            excess: 0,
            unused: n as i64,
            ties: 0,
            hash: 0,
            penalties: vec![0; cubic.len()],
            penalty: 0,
            hot: Vec::new(),
            direction: vec![0; n],
            cubic,
        })
    }

    /// Zero exactly if the excess is and no point or fibre is missing.
    fn score(&self) -> i64 {
        self.excess + MISSING * (self.standard.len() as i64 - self.covered + self.unused)
    }

    fn energy(&self) -> i64 {
        4 * self.score() + self.penalty
    }

    fn solved(&self) -> bool {
        self.score() == 0 && self.ties == 0
    }

    /// Raises the penalty of every degree-3 fibre in excess.
    fn penalize(&mut self) {
        for (&count, penalty) in self.standard.iter().zip(&mut self.penalties) {
            if count >= 2 {
                *penalty += 1;
                self.penalty += i64::from(count) - 1;
            }
        }
    }

    fn clear_penalties(&mut self) {
        self.penalties.fill(0);
        self.penalty = 0;
    }

    /// The common neighbours of two points, in the word `word`.
    fn common(&self, a: usize, b: usize, word: usize) -> u64 {
        self.adjacent[a * self.words + word] & self.adjacent[b * self.words + word]
    }

    fn list_hot(&mut self) {
        self.hot.clear();
        for a in 0..self.n {
            for b in a..self.n {
                if (self.adjacent[a * self.words + b / 64] >> (b % 64)) & 1 == 0 {
                    continue;
                }
                let key = self.keys[a] + self.keys[b];
                for word in b / 64..self.words {
                    let mut set = self.common(a, b, word);
                    while set != 0 {
                        let c = word * 64 + set.trailing_zeros() as usize;
                        set &= set - 1;
                        if c >= b && self.standard[self.cubic_fibre(key + self.keys[c])] >= 2 {
                            self.hot.push([a as u32, b as u32, c as u32]);
                        }
                    }
                }
            }
        }
    }

    fn cubic_fibre(&self, key: u64) -> usize {
        self.cubic[&key] as usize
    }

    /// Counts a multiset with this key as standard, or no longer.
    fn count(&mut self, key: u64, on: bool) {
        let f = self.cubic_fibre(key);
        let penalty = i64::from(self.penalties[f]);
        if on {
            if self.standard[f] == 0 {
                self.covered += 1;
            } else {
                self.excess += 1;
                self.penalty += penalty;
            }
            self.standard[f] += 1;
        } else {
            self.standard[f] -= 1;
            if self.standard[f] == 0 {
                self.covered -= 1;
            } else {
                self.excess -= 1;
                self.penalty -= penalty;
            }
        }
    }

    /// Adds or removes the edge or loop `{a, b}`.
    fn toggle(&mut self, a: usize, b: usize, on: bool) {
        let words = self.words;
        if on {
            self.adjacent[a * words + b / 64] |= 1 << (b % 64);
            self.adjacent[b * words + a / 64] |= 1 << (a % 64);
        }
        let key = self.keys[a] + self.keys[b];
        for word in 0..words {
            let mut set = self.common(a, b, word);
            while set != 0 {
                let c = word * 64 + set.trailing_zeros() as usize;
                set &= set - 1;
                self.count(key + self.keys[c], on);
            }
        }
        if !on {
            self.adjacent[a * words + b / 64] &= !(1 << (b % 64));
            self.adjacent[b * words + a / 64] &= !(1 << (a % 64));
        }
        self.hash ^= mix((a * self.n + b) as u64);
    }

    /// The pairs of a fibre as a range of positions.
    fn range(&self, f: usize) -> std::ops::Range<usize> {
        self.starts[f] as usize..self.starts[f + 1] as usize
    }

    fn pair(&self, position: usize) -> (usize, usize) {
        let (a, b) = self.pairs[position];
        (a as usize, b as usize)
    }

    /// Finds the least pair of a fibre again.
    fn update(&mut self, f: usize) {
        let range = self.range(f);
        let (mut least, mut position, mut tied) = (i64::MAX, range.start, false);
        for i in range {
            let (a, b) = self.pair(i);
            let sum = self.heights[a] + self.heights[b];
            if sum < least {
                (least, position, tied) = (sum, i, false);
            } else if sum == least {
                tied = true;
            }
        }
        if tied != self.tied[f] {
            self.ties += if tied { 1 } else { -1 };
            self.tied[f] = tied;
        }
        let old = self.least[f];
        if old == position as u32 {
            return;
        }
        if old != NO_PAIR {
            let (a, b) = self.pair(old as usize);
            self.toggle(a, b, false);
            self.unused += i64::from(self.doubled[f] == old);
        }
        let (a, b) = self.pair(position);
        self.toggle(a, b, true);
        self.unused -= i64::from(self.doubled[f] == position as u32);
        self.least[f] = position as u32;
    }

    /// Starts anew from these heights.
    fn reset(&mut self, heights: &[i64]) {
        self.clear_penalties();
        self.heights.copy_from_slice(heights);
        self.adjacent.fill(0);
        self.standard.fill(0);
        self.least.fill(NO_PAIR);
        self.tied.fill(false);
        self.covered = 0;
        self.excess = 0;
        self.unused = self.n as i64;
        self.ties = 0;
        self.hash = 0;
        for f in 0..self.least.len() {
            self.update(f);
        }
    }

    /// The smallest integer step along `direction`, which is nonzero on
    /// `support`, after which some fibre has a new least pair.
    fn next_region(&self, support: &[usize]) -> Option<i64> {
        let mut step: Option<i64> = None;
        for &p in support {
            for b in 0..self.n {
                let f = self.fibre_of[p * self.n + b] as usize;
                let (a, c) = self.pair(self.least[f] as usize);
                let least = self.heights[a] + self.heights[c];
                let slope = self.direction[a] + self.direction[c];
                for i in self.range(f) {
                    let (a, c) = self.pair(i);
                    let other = self.direction[a] + self.direction[c];
                    if other < slope {
                        let gap = self.heights[a] + self.heights[c] - least;
                        let t = gap / (slope - other) + 1;
                        step = Some(step.map_or(t, |s| s.min(t)));
                    }
                }
            }
        }
        step
    }

    /// Moves the heights by `step` times the direction.
    fn go(&mut self, support: &[usize], step: i64) {
        for &p in support {
            self.heights[p] += step * self.direction[p];
        }
        for &p in support {
            for b in 0..self.n {
                self.update(self.fibre_of[p * self.n + b] as usize);
            }
        }
    }

    /// One to four points, mostly from a multiset in excess.
    fn support(&self, random: &mut Random) -> Vec<usize> {
        let size = if random.percent(SINGLE) {
            1
        } else {
            2 + random.below(3)
        };
        let mut support = Vec::with_capacity(size);
        let mut add = |p: usize| {
            if support.len() < size && !support.contains(&p) {
                support.push(p);
            }
        };
        if !self.hot.is_empty() && random.percent(BIASED) {
            let multiset = self.hot[random.below(self.hot.len())];
            let first = random.below(3);
            for i in 0..3 {
                add(multiset[(i + first) % 3] as usize);
            }
        }
        for _ in 0..8 {
            add(random.below(self.n));
        }
        support
    }
}

/// The least and largest value of every coordinate.
fn ranges(points: &Matrix) -> Option<Vec<(i64, i64)>> {
    (0..points.columns())
        .map(|j| {
            let least = points.iter_rows().map(|p| p[j]).min()?;
            let largest = points.iter_rows().map(|p| p[j]).max()?;
            Some((least, largest))
        })
        .collect()
}

/// The start heights, scaled and with a random perturbation. Coordinates count
/// from the least one, which changes a quadratic form by an affine function
/// and so no comparison within a fibre.
fn start(points: &Matrix, kind: Start, random: &mut Random) -> Option<Vec<i64>> {
    let ranges = ranges(points)?;
    // Weighted squares of linear forms, besides the squared norm.
    let forms: Vec<(i64, Vec<i64>)> = match kind {
        Start::Norm => Vec::new(),
        Start::Forms => (0..2 * points.columns())
            .map(|_| {
                let weight = 1 + random.below(8) as i64;
                let form = ranges.iter().map(|_| random.below(3) as i64 - 1).collect();
                (weight, form)
            })
            .collect(),
    };
    points
        .iter_rows()
        .map(|point| {
            let mut value = 0i64;
            for (&x, &(least, _)) in point.iter().zip(&ranges) {
                let x = x.checked_sub(least)?;
                value = value.checked_add(x.checked_mul(x)?)?;
            }
            for (weight, form) in &forms {
                let mut sum = 0i64;
                for ((&x, &(least, _)), &c) in point.iter().zip(&ranges).zip(form) {
                    sum = sum.checked_add(x.checked_sub(least)?.checked_mul(c)?)?;
                }
                let square = sum.checked_mul(sum)?.checked_mul(*weight)?;
                value = value.checked_add(square)?;
            }
            let height = value.checked_mul(1 << 22)?;
            let height = height.checked_add(random.below(1 << 20) as i64)?;
            (height < START_LIMIT).then_some(height)
        })
        .collect()
}

/// The best move seen from one place.
struct Move {
    energy: i64,
    direction: Vec<(usize, i64)>,
    step: i64,
}

/// The state of [`descend`] besides the engine.
#[derive(Debug)]
struct Descent {
    /// The best score of the heights `best_heights`.
    best: i64,
    best_heights: Vec<i64>,
    /// Hashes of the last graphs, also in the order of the visits.
    visited: HashSet<u64>,
    order: VecDeque<u64>,
    /// Moves since the last new best.
    stall: usize,
    /// Rounds without a new best, and whether this one had any.
    idle: usize,
    gained: bool,
    /// Moves since the list of multisets in excess was made.
    age: usize,
    moves: u64,
}

impl Descent {
    fn new(engine: &Engine) -> Self {
        Self {
            best: engine.score(),
            best_heights: engine.heights.clone(),
            visited: HashSet::new(),
            order: VecDeque::new(),
            stall: 0,
            idle: 0,
            gained: false,
            age: 0,
            moves: 0,
        }
    }
}

/// Why [`descend`] returned.
#[derive(Debug, PartialEq, Eq)]
enum Pause {
    /// The heights have excess 0 and no ties; they are not certified.
    Solved,
    /// A fresh start is due.
    Stuck,
    /// Out of rays or stopped; the search can go on.
    Limit,
}

/// Searches from the heights of the engine.
fn descend(
    engine: &mut Engine,
    at: &mut Descent,
    random: &mut Random,
    rays: &mut u64,
    stop: &mut dyn FnMut() -> bool,
) -> Pause {
    while at.idle < ROUNDS {
        if engine.solved() {
            return Pause::Solved;
        }
        if *rays == 0 || stop() {
            return Pause::Limit;
        }
        at.moves += 1;
        if at.age >= HOT_AGE || engine.hot.is_empty() {
            engine.list_hot();
            at.age = 0;
        }
        let energy = engine.energy();
        let mut choice: Option<Move> = None;
        let mut improved = false;
        let batch = BATCH.min(*rays);
        for _ in 0..batch {
            *rays -= 1;
            let support = engine.support(random);
            for &p in &support {
                engine.direction[p] = if random.next().is_multiple_of(2) {
                    1
                } else {
                    -1
                };
            }
            let mut total = 0i64;
            for _ in 0..REGIONS {
                let Some(step) = engine.next_region(&support) else {
                    break;
                };
                if step > STEP_LIMIT || total + step > RAY_LIMIT {
                    break;
                }
                engine.go(&support, step);
                total += step;
                if engine.ties != 0
                    || engine.score() > at.best + ALLOWANCE
                    || at.visited.contains(&engine.hash)
                {
                    continue;
                }
                let reached = engine.energy();
                if reached < energy {
                    improved = true;
                    break;
                }
                if choice.as_ref().is_none_or(|c| reached < c.energy) {
                    choice = Some(Move {
                        energy: reached,
                        direction: support.iter().map(|&p| (p, engine.direction[p])).collect(),
                        step: total,
                    });
                }
            }
            if !improved {
                engine.go(&support, -total);
            }
            for &p in &support {
                engine.direction[p] = 0;
            }
            if improved {
                break;
            }
        }
        if !improved && let Some(choice) = &choice {
            let support: Vec<usize> = choice.direction.iter().map(|x| x.0).collect();
            for &(p, sign) in &choice.direction {
                engine.direction[p] = sign;
            }
            engine.go(&support, choice.step);
            for &p in &support {
                engine.direction[p] = 0;
            }
        }
        let moved = improved || choice.is_some();
        at.age += usize::from(moved);
        if !moved || at.moves.is_multiple_of(PENALTY_PERIOD) {
            engine.penalize();
        }
        if at.visited.insert(engine.hash) {
            at.order.push_back(engine.hash);
            if at.order.len() > TABU
                && let Some(oldest) = at.order.pop_front()
            {
                at.visited.remove(&oldest);
            }
        }
        if engine.heights.iter().any(|h| h.abs() > HEIGHT_LIMIT) {
            return Pause::Stuck;
        }
        if engine.score() < at.best && engine.ties == 0 {
            at.best = engine.score();
            at.best_heights.copy_from_slice(&engine.heights);
            at.stall = 0;
            at.gained = true;
        } else {
            at.stall += 1;
        }
        if at.stall > STALL {
            engine.reset(&at.best_heights);
            at.visited.clear();
            at.order.clear();
            at.stall = 0;
            at.idle = if at.gained { 0 } else { at.idle + 1 };
            at.gained = false;
        }
    }
    Pause::Stuck
}

#[cfg(test)]
mod tests;
