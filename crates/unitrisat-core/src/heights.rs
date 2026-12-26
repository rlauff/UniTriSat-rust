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
//! # Starts
//!
//! A search starts from a quadratic form plus a small random perturbation, and
//! starts again when it is stuck. [`Start::Norm`] takes the squared norm.
//! [`Start::Facets`] first looks for a better form among the sums
//! `c_1 (l_1 . x)^2 + ... + c_k (l_k . x)^2` with weights `c_i >= 0`, where the
//! linear forms `l_i` are the facet normals and sums and differences of them.
//! One change of a weight moves all translates of a circuit at once, where
//! the search over single heights would have to move them one by one. That
//! descent over the weights is not from the paper. It was measured on the
//! smooth reflexive polytopes of dimension 5 and 6, most of which it solves
//! without a change of a single height. Every fresh start of this kind doubles
//! the rounds of the descent and draws new weights and a new perturbation.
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
//! triangulation `T` ([`is_triangulation`](crate::front::is_triangulation))
//! that is strictly convex under `h` across every internal ridge
//! ([`regular_heights`](crate::front::regular_heights)). Then `T` is the regular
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

use crate::fibre::{Fibres, Graph, cliques_of_large};
use crate::front::convex_triangulation;
use crate::hull::Facet;
use crate::matrix::Matrix;

mod projection;

pub use projection::Projection;

/// More points than this are not tried: the tables grow with their square,
/// and the search was measured only up to 4836 points.
pub const MOST_POINTS: usize = 5000;

/// More points than this are tried only with [`Start::Facets`]. The other
/// starts were measured up to 424 points; on smooth polytopes of dimension 6
/// with more, they found nothing.
pub const MOST_POINTS_PLAIN: usize = 500;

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

/// Evaluations of a round of [`Forms`] without a new least score, per
/// dimension.
const PATIENCE: usize = 60;
/// Most linear forms of [`Forms`].
const POOL: usize = 1500;
/// Largest entry of a linear form that [`Forms`] adds during its descent.
const ENTRY: i64 = 6;
/// Largest weight that doubling gives a linear form.
const WEIGHT: i64 = 256;
/// Points per ray that one evaluation of [`Forms`] counts for.
const EVALUATION: u64 = 64;
/// The least number of rays for the search from the heights of [`Forms`];
/// otherwise as many as the descent over the forms counted for.
const POLISH: u64 = 4_000;
/// The rounds of [`Forms`] double with every fresh start, this often.
const DOUBLINGS: u32 = 20;

/// Bound of the start heights.
const START_LIMIT: i64 = 1 << 56;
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
    /// A sum of weighted squares of facet normals and of sums and differences
    /// of them, with weights from a descent of their own (see the module
    /// documentation): far better for smooth polytopes with hundreds of
    /// points or more, worse for most small point sets.
    Facets,
}

/// A search that can be interrupted and go on.
#[derive(Debug)]
pub struct Session<'a> {
    points: &'a Matrix,
    facets: &'a [Facet],
    start: Start,
    random: Random,
    /// The tables of the engine, if an interruption came before they were
    /// complete.
    tables: Option<Tables>,
    engine: Option<Engine>,
    /// The descent over forms of [`Start::Facets`] that makes the next start
    /// heights, if it was interrupted.
    forms: Option<Forms>,
    /// Fresh starts of [`Start::Facets`] so far.
    attempts: u32,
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
            tables: None,
            engine: None,
            forms: None,
            attempts: 0,
            descent: None,
            refused: 0,
            over: n == 0
                || points.columns() == 0
                || n > MOST_POINTS
                || (start != Start::Facets && n > MOST_POINTS_PLAIN),
        }
    }

    /// Whether further calls of [`Session::advance`] are useless: the input is
    /// too large for this start, a triangulation was found, or [`certify`]
    /// refused heights of excess 0 several times, as it does if the polytope
    /// has no unimodular triangulation.
    pub fn is_over(&self) -> bool {
        self.over
    }

    /// Goes on along at most `rays` rays and until `stop` returns true. The
    /// certificate has to fit into one call; the tables of the first calls
    /// are kept.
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
            let tables = match self.tables.take() {
                Some(tables) => Some(tables),
                None => Tables::new(self.points),
            };
            let Some(mut tables) = tables else {
                // The coordinates are too large.
                self.over = true;
                return None;
            };
            if !tables.fill(&mut stop) {
                self.tables = Some(tables);
                return None;
            }
            self.engine = Some(tables.engine());
        }
        let Some(engine) = &mut self.engine else {
            return None;
        };
        loop {
            let descent = match &mut self.descent {
                Some(descent) => descent,
                None if self.start == Start::Facets => {
                    let made = match self.forms.take() {
                        Some(forms) => Some(forms),
                        None => {
                            let rounds = 1u64 << self.attempts.min(DOUBLINGS);
                            self.attempts = self.attempts.saturating_add(1);
                            Forms::new(self.points, self.facets, rounds, &mut self.random)
                        }
                    };
                    let Some(mut forms) = made else {
                        self.over = true;
                        return None;
                    };
                    if !forms.advance(engine, &mut self.random, &mut rays, &mut stop) {
                        self.forms = Some(forms);
                        return None;
                    }
                    if forms.best_heights.len() != engine.n {
                        // The numbers are too large for every form.
                        self.over = true;
                        return None;
                    }
                    engine.reset(&forms.best_heights);
                    self.descent
                        .insert(Descent::new(engine, forms.spent.max(POLISH)))
                }
                None => {
                    for _ in 0..20 {
                        let Some(heights) = norm(self.points, &mut self.random) else {
                            self.over = true;
                            return None;
                        };
                        engine.reset(&heights);
                        if engine.ties == 0 {
                            break;
                        }
                    }
                    self.descent.insert(Descent::new(engine, u64::MAX))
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
    let simplices = clique_simplices(&graph, points.columns() + 1, stop)?;
    if stop() {
        return None;
    }
    let levels = [heights.to_vec()];
    let heights = convex_triangulation(points, facets, &simplices, &levels, stop).ok()??;
    Some(Found { simplices, heights })
}

/// The maximal cliques of `graph`, sorted, each with increasing labels, if
/// every one has `width` vertices: only then are they the simplices of a flag
/// complex of that dimension. `None` otherwise or if `stop` returned true.
fn clique_simplices(
    graph: &Graph,
    width: usize,
    stop: &mut dyn FnMut() -> bool,
) -> Option<Vec<u32>> {
    /// Cliques between two polls of `stop`.
    const POLL: usize = 1024;
    let mut simplices: Vec<u32> = Vec::new();
    let mut count = 0usize;
    let complete = cliques_of_large(graph, &mut |clique| {
        if clique.len() != width || (count.is_multiple_of(POLL) && stop()) {
            return Ok(false);
        }
        count += 1;
        let start = simplices.len();
        simplices.extend(clique.iter().map(|&x| x as u32));
        simplices[start..].sort_unstable();
        Ok(true)
    });
    if !complete.ok()? {
        return None;
    }
    let mut sorted: Vec<&[u32]> = simplices.chunks_exact(width).collect();
    sorted.sort_unstable();
    Some(sorted.concat())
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
    ray: Ray,
}

/// The current ray: the fibres whose least pair can change along it, each
/// once, with the number of steps from its start until the next change, so
/// that only fibres that change are scanned again.
#[derive(Debug, Default)]
struct Ray {
    fibres: Vec<u32>,
    changes: Vec<i64>,
    /// Steps made.
    at: i64,
    /// Fibres updated.
    touched: Vec<u32>,
    /// The number of the last ray through every fibre, and of this one.
    last: Vec<u32>,
    number: u32,
}

/// An [`Engine`] whose numbers of the degree-3 fibres are being made: for
/// thousands of points that takes seconds, so it can be interrupted.
#[derive(Debug)]
struct Tables {
    /// Complete but for `cubic`, `standard` and `penalties`.
    engine: Engine,
    /// The keys of the degree-2 fibres, and how many of them are done.
    sums: Vec<u64>,
    done: usize,
}

impl Tables {
    /// Goes on until `stop` returns true, which gives `false`.
    fn fill(&mut self, stop: &mut dyn FnMut() -> bool) -> bool {
        while let Some(&sum) = self.sums.get(self.done) {
            if stop() {
                return false;
            }
            for &key in &self.engine.keys {
                let next = self.engine.cubic.len() as u32;
                self.engine.cubic.entry(sum + key).or_insert(next);
            }
            self.done += 1;
        }
        true
    }

    /// The engine, after [`Self::fill`] returned true.
    fn engine(mut self) -> Engine {
        self.engine.standard = vec![0; self.engine.cubic.len()];
        self.engine.penalties = vec![0; self.engine.cubic.len()];
        self.engine
    }

    /// `None` if the coordinates are too large.
    fn new(points: &Matrix) -> Option<Self> {
        Self::refining(points, None)
    }

    /// Only the pairs of least `omega` in their fibre compete, so that a
    /// triangulation refines the subdivision of `omega`.
    fn refining(points: &Matrix, omega: Option<&[i64]>) -> Option<Self> {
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
        if let Some(omega) = omega {
            for list in &mut lists {
                let sum = |p: &(u32, u32)| omega[p.0 as usize] + omega[p.1 as usize];
                let least = list.iter().map(sum).min()?;
                list.retain(|p| sum(p) == least);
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
        let words = n.div_ceil(64);
        let engine = Engine {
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
            standard: Vec::new(),
            covered: 0,
            excess: 0,
            unused: n as i64,
            ties: 0,
            hash: 0,
            penalties: Vec::new(),
            penalty: 0,
            hot: Vec::new(),
            direction: vec![0; n],
            ray: Ray {
                last: vec![0; lists.len()],
                ..Ray::default()
            },
            cubic: Numbers::default(),
        };
        Some(Self {
            engine,
            sums,
            done: 0,
        })
    }
}

impl Engine {
    /// `None` if the coordinates are too large or `stop` returned true.
    #[cfg(test)]
    fn new(points: &Matrix, stop: &mut dyn FnMut() -> bool) -> Option<Self> {
        let mut tables = Tables::new(points)?;
        tables.fill(stop).then(|| tables.engine())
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

    /// Steps along `direction` until the fibre has a new least pair;
    /// `i64::MAX` if it never has.
    fn change(&self, f: usize) -> i64 {
        let (a, c) = self.pair(self.least[f] as usize);
        let least = self.heights[a] + self.heights[c];
        let slope = self.direction[a] + self.direction[c];
        let mut step = i64::MAX;
        for i in self.range(f) {
            let (a, c) = self.pair(i);
            let other = self.direction[a] + self.direction[c];
            if other < slope {
                let gap = self.heights[a] + self.heights[c] - least;
                step = step.min(gap / (slope - other) + 1);
            }
        }
        step
    }

    /// Starts a ray along `direction`, which is nonzero on `support`.
    fn begin_ray(&mut self, support: &[usize]) {
        let mut ray = std::mem::take(&mut self.ray);
        ray.fibres.clear();
        ray.changes.clear();
        ray.touched.clear();
        ray.at = 0;
        ray.number = ray.number.wrapping_add(1);
        if ray.number == 0 {
            ray.last.fill(0);
            ray.number = 1;
        }
        for &p in support {
            for b in 0..self.n {
                let f = self.fibre_of[p * self.n + b];
                if ray.last[f as usize] != ray.number {
                    ray.last[f as usize] = ray.number;
                    let change = self.change(f as usize);
                    if change != i64::MAX || self.tied[f as usize] {
                        ray.fibres.push(f);
                        ray.changes.push(change);
                    }
                }
            }
        }
        self.ray = ray;
    }

    /// Goes to the next point of the ray where some fibre has a new least
    /// pair; `false` if there is none within the bounds of a ray.
    fn next_region(&mut self, support: &[usize]) -> bool {
        let mut ray = std::mem::take(&mut self.ray);
        let next = ray.changes.iter().copied().min().unwrap_or(i64::MAX);
        let found = next <= RAY_LIMIT && next - ray.at <= STEP_LIMIT;
        if found {
            for &p in support {
                self.heights[p] += (next - ray.at) * self.direction[p];
            }
            ray.at = next;
            for (&f, change) in ray.fibres.iter().zip(&mut ray.changes) {
                // A pair is tied one step before it is the only least one.
                let f = f as usize;
                if *change <= next + 1 || self.tied[f] {
                    self.update(f);
                    ray.touched.push(f as u32);
                    *change = self.change(f).saturating_add(next);
                }
            }
        }
        self.ray = ray;
        found
    }

    /// Back to the start of the ray.
    fn undo_ray(&mut self, support: &[usize]) {
        let ray = std::mem::take(&mut self.ray);
        for &p in support {
            self.heights[p] -= ray.at * self.direction[p];
        }
        for &f in &ray.touched {
            self.update(f as usize);
        }
        self.ray = ray;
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

/// The start heights of [`Start::Norm`], scaled and with a random perturbation.
/// Coordinates count from the least one, which changes a quadratic form by an
/// affine function and so no comparison within a fibre.
fn norm(points: &Matrix, random: &mut Random) -> Option<Vec<i64>> {
    let ranges = ranges(points)?;
    points
        .iter_rows()
        .map(|point| {
            let mut value = 0i64;
            for (&x, &(least, _)) in point.iter().zip(&ranges) {
                let x = x.checked_sub(least)?;
                value = value.checked_add(x.checked_mul(x)?)?;
            }
            let height = value.checked_mul(1 << 22)?;
            let height = height.checked_add(random.below(1 << 20) as i64)?;
            (height < START_LIMIT).then_some(height)
        })
        .collect()
}

/// The descent over quadratic forms of [`Start::Facets`]: it changes the
/// weights `c` of heights `sum c (l . x)^2` over linear forms `l`, in rounds
/// that start from new weights or from the best ones with some drawn again,
/// and it adds sums and differences of the forms in use.
#[derive(Debug)]
struct Forms {
    /// The linear forms, first entry positive: `base` facet normals, then
    /// sums and differences.
    pool: Vec<Vec<i64>>,
    known: HashSet<Vec<i64>>,
    base: usize,
    /// The points, every coordinate counted from its least value.
    shifted: Vec<Vec<i64>>,
    /// `(l . x)^2` for every form `l` and every point `x`.
    squares: Vec<Vec<i64>>,
    /// The perturbation of the heights.
    noise: Vec<i64>,
    /// The least score seen, with its heights and weights.
    best: i64,
    best_heights: Vec<i64>,
    best_weights: Vec<i64>,
    /// Rounds begun, and how many there may be.
    rounds: u64,
    limit: u64,
    /// The round that was interrupted.
    round: Option<Round>,
    /// Evaluations of a round without a new least score.
    patience: usize,
    /// Rays that one evaluation counts for, and all of them so far.
    cost: u64,
    spent: u64,
}

/// One round of [`Forms`].
#[derive(Debug)]
struct Round {
    /// One weight per form of the pool.
    weights: Vec<i64>,
    /// The form at every point.
    values: Vec<i64>,
    score: i64,
    /// The least score of this round.
    low: i64,
    /// Evaluations since it was reached.
    idle: usize,
}

impl Forms {
    /// `None` if there are no facets or the numbers are too large.
    fn new(points: &Matrix, facets: &[Facet], rounds: u64, random: &mut Random) -> Option<Self> {
        let ranges = ranges(points)?;
        let shifted = points
            .iter_rows()
            .map(|point| {
                let shifted = point.iter().zip(&ranges);
                shifted
                    .map(|(&x, &(least, _))| x.checked_sub(least))
                    .collect()
            })
            .collect::<Option<Vec<Vec<i64>>>>()?;
        let n = shifted.len();
        let mut forms = Self {
            pool: Vec::new(),
            known: HashSet::new(),
            base: 0,
            shifted,
            squares: Vec::new(),
            noise: Vec::new(),
            best: i64::MAX,
            best_heights: Vec::new(),
            best_weights: Vec::new(),
            rounds: 0,
            limit: rounds,
            round: None,
            patience: PATIENCE.saturating_mul(points.columns()),
            cost: n as u64 / EVALUATION + 1,
            spent: 0,
        };
        for facet in facets.iter().take(POOL) {
            forms.add(facet.normal.clone());
        }
        forms.base = forms.pool.len();
        if forms.base == 0 {
            return None;
        }
        'pairs: for (a, first) in facets.iter().enumerate() {
            for second in facets.iter().take(a) {
                for sign in [1, -1] {
                    if forms.pool.len() >= POOL {
                        break 'pairs;
                    }
                    if let Some(sum) = combine(&first.normal, &second.normal, sign) {
                        forms.add(sum);
                    }
                }
            }
        }
        forms.noise = (0..n).map(|_| random.below(1 << 20) as i64).collect();
        Some(forms)
    }

    /// Adds a linear form to the pool, if it is new, not zero, and its
    /// squares at the points fit.
    fn add(&mut self, mut form: Vec<i64>) -> bool {
        if form.iter().find(|&&x| x != 0).is_some_and(|&x| x < 0) {
            for x in &mut form {
                let Some(negative) = x.checked_neg() else {
                    return false;
                };
                *x = negative;
            }
        }
        if form.iter().all(|&x| x == 0) || self.known.contains(&form) {
            return false;
        }
        let squares = self
            .shifted
            .iter()
            .map(|point| {
                let mut sum = 0i64;
                for (&x, &c) in point.iter().zip(&form) {
                    sum = sum.checked_add(x.checked_mul(c)?)?;
                }
                sum.checked_mul(sum)
            })
            .collect::<Option<Vec<i64>>>();
        let Some(squares) = squares else {
            return false;
        };
        self.known.insert(form.clone());
        self.pool.push(form);
        self.squares.push(squares);
        true
    }

    /// The heights of the form with these values at the points, if they are
    /// within the bound of the start heights.
    fn heights(&self, values: &[i64]) -> Option<Vec<i64>> {
        let heights = values.iter().zip(&self.noise).map(|(&value, &noise)| {
            let height = value.checked_mul(1 << 22)?.checked_add(noise)?;
            (height < START_LIMIT).then_some(height)
        });
        heights.collect()
    }

    /// The form with these weights at every point, and its heights.
    fn values(&self, weights: &[i64]) -> Option<(Vec<i64>, Vec<i64>)> {
        let mut values = vec![0i64; self.shifted.len()];
        for (&weight, squares) in weights.iter().zip(&self.squares) {
            if weight == 0 {
                continue;
            }
            for (value, &square) in values.iter_mut().zip(squares) {
                *value = value.checked_add(square.checked_mul(weight)?)?;
            }
        }
        let heights = self.heights(&values)?;
        Some((values, heights))
    }

    /// The score of these heights; ties count as well.
    fn evaluate(&mut self, engine: &mut Engine, heights: &[i64], rays: &mut u64) -> i64 {
        engine.reset(heights);
        *rays = rays.saturating_sub(self.cost);
        self.spent = self.spent.saturating_add(self.cost);
        engine.score() + engine.ties
    }

    /// The weights of a new round.
    fn weights(&self, random: &mut Random) -> Vec<i64> {
        let mut weights = self.best_weights.clone();
        weights.resize(self.pool.len(), 0);
        let again = !self.rounds.is_multiple_of(3);
        if again {
            for weight in weights.iter_mut().filter(|weight| **weight > 0) {
                if random.below(5) == 0 {
                    *weight = random.below(65) as i64;
                }
            }
        }
        if !again || weights.iter().all(|&weight| weight == 0) {
            for (i, weight) in weights.iter_mut().enumerate() {
                *weight = if i < self.base {
                    32 + random.below(33) as i64
                } else {
                    0
                };
            }
        }
        weights
    }

    /// Goes on until `rays` are used up or `stop` returns true, which gives
    /// `false`. Otherwise the descent is over: `best_heights` are its result,
    /// or empty if the numbers were too large in every round.
    fn advance(
        &mut self,
        engine: &mut Engine,
        random: &mut Random,
        rays: &mut u64,
        stop: &mut dyn FnMut() -> bool,
    ) -> bool {
        while self.best > 0 {
            let mut round = match self.round.take() {
                Some(round) => round,
                None => {
                    if self.rounds >= self.limit {
                        break;
                    }
                    if *rays == 0 || stop() {
                        return false;
                    }
                    let weights = self.weights(random);
                    self.rounds += 1;
                    let Some((values, heights)) = self.values(&weights) else {
                        continue;
                    };
                    let score = self.evaluate(engine, &heights, rays);
                    if score < self.best {
                        self.best = score;
                        self.best_heights = heights;
                        self.best_weights.clone_from(&weights);
                    }
                    Round {
                        weights,
                        values,
                        score,
                        low: score,
                        idle: 0,
                    }
                }
            };
            if !self.steps(&mut round, engine, random, rays, stop) {
                self.round = Some(round);
                return false;
            }
        }
        true
    }

    /// The evaluations of a round; `false` if `rays` or `stop` ended them
    /// before the round was over.
    fn steps(
        &mut self,
        round: &mut Round,
        engine: &mut Engine,
        random: &mut Random,
        rays: &mut u64,
        stop: &mut dyn FnMut() -> bool,
    ) -> bool {
        while self.best > 0 && round.idle < self.patience {
            if *rays == 0 || stop() {
                return false;
            }
            round.idle += 1;
            // Some weight is positive: a round without one is over.
            let active: Vec<usize> = (0..round.weights.len())
                .filter(|&i| round.weights[i] > 0)
                .collect();
            if active.is_empty() {
                return true;
            }
            if self.pool.len() < POOL && random.below(4) == 0 {
                let first = active[random.below(active.len())];
                let second = active[random.below(active.len())];
                let sign = if random.below(2) == 0 { 1 } else { -1 };
                if let Some(sum) = combine(&self.pool[first], &self.pool[second], sign)
                    && sum.iter().all(|x| (-ENTRY..=ENTRY).contains(x))
                    && self.add(sum)
                {
                    round.weights.push(0);
                }
            }
            let size = self.pool.len();
            let mut changes: Vec<(usize, i64)> = Vec::new();
            for _ in 0..1 + random.below(3) {
                let i = match random.below(4) {
                    0 => random.below(self.base),
                    1 => size - 1 - random.below(size.min(40)),
                    2 => random.below(size),
                    _ => active[random.below(active.len())],
                };
                if changes.iter().any(|change| change.0 == i) {
                    continue;
                }
                let old = round.weights[i];
                let new = match random.below(5) {
                    0 => 0,
                    1 => old / 2,
                    2 => (2 * old).min(WEIGHT),
                    3 => 1 + random.below(8) as i64,
                    _ => 1 + random.below(96) as i64,
                };
                if new != old {
                    changes.push((i, new - old));
                }
            }
            if changes.is_empty() {
                continue;
            }
            let values = (0..round.values.len())
                .map(|j| {
                    let mut value = round.values[j];
                    for &(i, change) in &changes {
                        value = value.checked_add(change.checked_mul(self.squares[i][j])?)?;
                    }
                    Some(value)
                })
                .collect::<Option<Vec<i64>>>();
            // A form that is too large is not tried.
            let moved = values.and_then(|values| {
                let heights = self.heights(&values)?;
                Some((values, heights))
            });
            let Some((values, heights)) = moved else {
                continue;
            };
            let score = self.evaluate(engine, &heights, rays);
            // Now and then a small step up.
            let slack = if random.below(16) == 0 {
                (round.score / 100).max(1)
            } else {
                0
            };
            if score > round.score + slack {
                continue;
            }
            round.score = score;
            round.values = values;
            for (i, change) in changes {
                round.weights[i] += change;
            }
            if round.weights.iter().all(|&weight| weight == 0) {
                return true;
            }
            if score < round.low {
                round.low = score;
                round.idle = 0;
            }
            if score < self.best {
                self.best = score;
                self.best_heights = heights;
                self.best_weights.clone_from(&round.weights);
            }
        }
        true
    }
}

/// `first + sign * second`, entry by entry.
fn combine(first: &[i64], second: &[i64], sign: i64) -> Option<Vec<i64>> {
    let sums = first.iter().zip(second);
    sums.map(|(&x, &y)| x.checked_add(y.checked_mul(sign)?))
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
    /// Rays left before a fresh start.
    left: u64,
}

impl Descent {
    fn new(engine: &Engine, left: u64) -> Self {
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
            left,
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
    while at.idle < ROUNDS && at.left > 0 {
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
            at.left = at.left.saturating_sub(1);
            let support = engine.support(random);
            for &p in &support {
                engine.direction[p] = if random.next().is_multiple_of(2) {
                    1
                } else {
                    -1
                };
            }
            engine.begin_ray(&support);
            for _ in 0..REGIONS {
                if !engine.next_region(&support) {
                    break;
                }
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
                        step: engine.ray.at,
                    });
                }
            }
            if !improved {
                engine.undo_ray(&support);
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
