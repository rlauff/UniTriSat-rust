//! Flag and quadratic (regular and flag) unimodular triangulations by a SAT
//! search over the *edges* only, both to find one and to show that there is none.
//!
//! The simplices of a flag triangulation are the cliques of its edge graph, so
//! the edges carry everything. Let `A` be the lattice points of the polytope.
//! The *fibre* of a point `q` in degree `k` is the set of multisets of `k`
//! points of `A` with sum `q`. Looking at triangulations through their fibres
//! is taken from J. A. De Loera, L. Ferroni, A. H. Morales, J. Rambau (arXiv
//! 2606.11014) and D. Corey, S. Payne (arXiv 2612.09770); the first of these
//! also refutes quadratic triangulations of matroid polytopes with a SAT
//! solver and symmetry breaking.
//!
//! # What every flag unimodular triangulation `T` satisfies
//!
//! 1. *Fibres.* `q / k` lies in the relative interior of exactly one face
//!    `F` of `T`, and since the cone over `F` is unimodular, `q` is a unique
//!    nonnegative integer combination of the vertices of `F`. So exactly one
//!    multiset of the fibre of `q` is supported on a face, that is, on a
//!    clique. For `k = 2`: exactly one pair of the fibre of `a + b` is an
//!    edge, and none if the sum is `2e` for a point `e`. For `k = 3`: exactly
//!    one multiset is supported on a clique.
//! 2. *Geometry.* Every clique is a face, hence unimodular; every clique lies
//!    in a clique of `d + 1` points; two simplices on a common ridge lie on
//!    different sides; a ridge with points beyond it has a simplex there.
//! 3. *Regularity.* If heights `w` induce `T`, then `w_a + w_b < w_c + w_d`
//!    for the edge `{a, b}` and every other pair of its fibre, and
//!    `2 w_e < w_c + w_d` for `c + d = 2e`: the lower hull over the midpoint
//!    is reached on the face of `T` that contains it and only there.
//!
//! All learned clauses are instances of 2, or say that a set of edges is
//! impossible because the inequalities of 3 for these edges, with those for
//! doubled points, have no solution (checked exactly). So for the
//! corresponding goal every clause is a necessary condition, and an
//! unsatisfiable formula proves that there is no such triangulation. An affine
//! symmetry of `A` maps triangulations to triangulations and keeps both goals,
//! so the image of a valid clause is valid.
//!
//! # When a model is a triangulation
//!
//! Conditions 1 to 3 do not suffice in general, so every model is checked:
//! [`is_triangulation`] certifies the maximal
//! cliques. A triangulation that passes is flag: its edges are edges of the
//! graph, the graph has no others (every clique of two is in a maximal one),
//! and its cliques are faces. If the heights satisfy 3, it is also the
//! regular triangulation of `w`: two points `c`, `d` of a cell of the regular
//! subdivision form an edge, as otherwise the edge `{a, b}` of their fibre, or
//! the point `e` with `2e = c + d`, would lie strictly below the cell over the
//! midpoint; so the points of a cell are a clique, the cell is a face of `T`,
//! and two triangulations with one refining the other are equal.
//!
//! A model that fails some check without a smaller reason is excluded by
//! forbidding its edges together. That is exact: by 1 no other model of the
//! degree-2 constraints contains the same edges. Each round excludes a model,
//! so the search ends.
//!
//! # Breaking symmetries
//!
//! The triangulations sought form a set closed under the symmetries, so one
//! may ask for one that is lexicographically largest in its orbit, as an
//! incidence vector over the edges in some fixed order; every symmetry gives
//! one lexicographic constraint, and any subset of them, and any prefix of the
//! order, is sound. Since every clause above holds for *all* triangulations
//! sought, the learned clauses may still be used with all their images. This
//! helps refutations and hurts finding.
//!
//! # Order variables and facets
//!
//! With [`Options::order`], a search for a regular triangulation has a
//! variable for `w(P) < w(Q)` for every two multisets `P`, `Q` of a degree-2
//! fibre, where `w(P)` is the sum of the heights of `P`. By 3, a chosen edge is
//! below the rest of its fibre, a doubled point is below every pair, and the
//! least pair is chosen. If heights induce `T`, so do all heights near them,
//! so some heights that induce `T` decide every comparison strictly. For these,
//! three signed comparison vectors `1_P - 1_Q` with sum zero are neither all
//! negative nor all positive. These three-term relations are listed once, at
//! the start. On small inputs they exclude nearly every model that the LP would
//! reject, which speeds up refutations a lot, and finding where triangulations
//! are rarely regular; elsewhere they can make finding much slower. The
//! relations are closed under the symmetries, so the images of learned clauses
//! stay valid.
//!
//! With [`Options::faces`], the facets are searched too. The restriction of a
//! triangulation sought to a facet is one of the facet: its simplices are faces
//! of unimodular simplices, so unimodular in the lattice of the affine hull; a
//! clique of the restriction is a face of `T`; and restricted heights induce
//! it. So a facet without one refutes. One facet per orbit suffices.
//!
//! # Size
//!
//! Degree-2 fibres take `O(n^2)` memory. Degree-3 conditions are added at once
//! only for small inputs, and otherwise when a model violates them, which only
//! needs the triangles of the model and the list of the sums.

use std::borrow::Cow;
use std::collections::{HashMap, HashSet, VecDeque};
use std::sync::{Arc, atomic::AtomicBool, atomic::Ordering};
use std::time::{Duration, Instant};

use rug::Integer;
use unitrisat_cadical::{Control, Literal, Solver, Status, Value};

use crate::front::{FrontError, barycentric, is_triangulation, simplex_inverse};
use crate::hull::{self, Facet};
use crate::lattice;
use crate::matrix::Matrix;

mod cone;
mod group;

use cone::{Row, Verdict, decide};

/// Failure of [`search`].
#[derive(Debug, thiserror::Error)]
pub enum FibreError {
    /// The coordinates or the number of points are too large.
    #[error("the points are too large for the fibre search")]
    Size,
    /// The points or facets are not those of a full-dimensional polytope.
    #[error("the points and facets are not those of a full-dimensional polytope")]
    Input,
    /// The SAT solver failed.
    #[error(transparent)]
    Solver(#[from] unitrisat_cadical::Error),
    /// A literal is out of range.
    #[error(transparent)]
    Literal(#[from] unitrisat_cadical::LiteralError),
    /// The exact LP failed.
    #[error(transparent)]
    Lp(#[from] unitrisat_cdd::CddError),
    /// The exact LP returned a wrong or impossible answer.
    #[error("the exact LP gave no valid certificate")]
    Certificate,
    /// The geometric check failed.
    #[error(transparent)]
    Geometry(#[from] FrontError),
    /// A broken invariant.
    #[error("internal error in the fibre search")]
    Internal,
}

/// How symmetries restrict the search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Break {
    /// Not at all: best for finding.
    None,
    /// Lexicographic constraints on this many leading edges: for refutations.
    Lex(usize),
}

/// Options of [`search`]. No choice changes whether a triangulation exists.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Options {
    /// Ask for a regular triangulation.
    pub regular: bool,
    /// Symmetry breaking.
    pub symmetry: Break,
    /// Most symmetries used, for images of clauses and for breaking.
    pub symmetries: usize,
    /// Most height conflicts learned from one model.
    pub conflicts: usize,
    /// Degree-3 conditions are all added at the start if there are at most
    /// this many multisets of three points.
    pub eager: usize,
    /// Let the solver try the short edge of every fibre first.
    pub prefer_short: bool,
    /// Seed of the variable and clause order.
    pub seed: u64,
    /// Enumerate: count every triangulation sought in [`Stats::found`] and
    /// exclude it, until none is left; the answer is then [`Answer::None`].
    /// With [`Break::None`] the count is exact (a test of the clauses).
    pub all: bool,
    /// In a search for a regular triangulation, use order variables with all
    /// three-term relations (see the module documentation), unless listing
    /// these takes too long. Without effect if [`Options::regular`] is not set.
    pub order: bool,
    /// Search the facets too, in turns with the polytope.
    pub faces: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            regular: true,
            symmetry: Break::None,
            symmetries: 1000,
            conflicts: 8,
            eager: 200_000,
            prefer_short: true,
            seed: 0,
            all: false,
            order: false,
            faces: false,
        }
    }
}

/// A flag unimodular triangulation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Found {
    /// The simplices, `d + 1` increasing labels each.
    pub simplices: Vec<u32>,
    /// Heights that induce it, if a regular one was asked for.
    pub heights: Option<Vec<Integer>>,
}

/// A row `w_a + w_b < w_c + w_d` of a height certificate with its multiplier
/// (`None` if cddlib showed the infeasibility instead).
pub type CertificateRow = ([usize; 2], [usize; 2], Option<i64>);

/// What [`search_with`] reports while it runs.
#[derive(Clone, Copy, Debug)]
pub enum Event<'e> {
    /// A clause over edges `(a, b, sign)` was learned (it is used with all its
    /// images); for a height conflict, the rows that are infeasible together.
    Learned {
        /// The literals: edge `{a, b}` used (`true`) or not.
        clause: &'e [(usize, usize, bool)],
        /// The rows of a height conflict, empty for a geometric clause.
        certificate: &'e [CertificateRow],
    },
    /// A model was examined.
    Model(&'e Stats),
}

/// Result of [`search`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Answer {
    /// A triangulation that passed the exact checks.
    Found(Found),
    /// There is none.
    None,
    /// Stopped or timed out.
    Unknown,
}

/// Counters of a [`search`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stats {
    /// Symmetries used.
    pub symmetries: usize,
    /// Models of the SAT solver.
    pub models: u64,
    /// Clauses at the start.
    pub base_clauses: u64,
    /// All clauses.
    pub clauses: u64,
    /// Degree-3 conditions added for a violating model.
    pub cubic: u64,
    /// Height conflicts, without images.
    pub conflicts: u64,
    /// Edges in them.
    pub conflict_edges: u64,
    /// Geometric conflicts, without images.
    pub geometric: u64,
    /// LPs that needed exact arithmetic beyond checking integers.
    pub fallbacks: u64,
    /// Triangulations found (all of them if [`Options::all`]).
    pub found: u64,
    /// Seconds in the SAT solver.
    pub sat_seconds: f64,
    /// Seconds in the LPs.
    pub lp_seconds: f64,
    /// Order variables.
    pub orders: u64,
    /// Three-term relations among them.
    pub relations: u64,
    /// Facets that turned out to have a triangulation of the kind sought.
    pub faces: u64,
    /// Whether the answer is due to a facet that has none.
    pub refuted_by_facet: bool,
}

/// Splitmix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn shuffle<T>(&mut self, list: &mut [T]) {
        for i in (1..list.len()).rev() {
            let j = self
                .next()
                .checked_rem((i as u64).saturating_add(1))
                .unwrap_or(0);
            list.swap(i, j as usize);
        }
    }
}

/// `v[i]`, or an internal error.
fn at<T: Copy>(v: &[T], i: usize) -> Result<T, FibreError> {
    v.get(i).copied().ok_or(FibreError::Internal)
}

/// The number of the edge `{a, b}`, `a != b`: colexicographic.
fn edge(a: usize, b: usize) -> usize {
    let (a, b) = (a.min(b), a.max(b));
    (b.saturating_mul(b.saturating_sub(1)) >> 1).saturating_add(a)
}

/// The graph of a model as bit rows.
pub(crate) struct Graph {
    words: usize,
    rows: Vec<Vec<u64>>,
}

impl Graph {
    pub(crate) fn new(n: usize) -> Self {
        let words = n.div_ceil(64);
        Self {
            words,
            rows: vec![vec![0; words]; n],
        }
    }

    pub(crate) fn insert(&mut self, a: usize, b: usize) {
        for (a, b) in [(a, b), (b, a)] {
            if let Some(word) = self.rows.get_mut(a).and_then(|r| r.get_mut(b >> 6)) {
                *word |= 1 << (b & 63);
            }
        }
    }

    fn has(&self, a: usize, b: usize) -> bool {
        self.rows.get(a).is_some_and(|r| contains(r, b))
    }

    fn row(&self, a: usize) -> &[u64] {
        self.rows.get(a).map_or(&[], Vec::as_slice)
    }
}

fn contains(set: &[u64], x: usize) -> bool {
    set.get(x >> 6).is_some_and(|w| w >> (x & 63) & 1 == 1)
}

fn members(set: &[u64]) -> Vec<usize> {
    let mut out = Vec::new();
    for (k, &word) in set.iter().enumerate() {
        let mut word = word;
        while word != 0 {
            out.push((k << 6) | word.trailing_zeros() as usize);
            word &= word.wrapping_sub(1);
        }
    }
    out
}

fn meet(a: &[u64], b: &[u64]) -> Vec<u64> {
    a.iter().zip(b).map(|(x, y)| x & y).collect()
}

/// The point set with its fibres.
pub(crate) struct Fibres {
    /// Additive keys of the points: equal sums of three keys, equal sums of points.
    keys: Vec<u128>,
    /// The pairs `a <= b` by the key of their sum.
    pairs: Vec<(u128, usize, usize)>,
    /// The range of each fibre in `pairs`.
    ranges: Vec<std::ops::Range<usize>>,
    /// The fibre of a key.
    by_key: HashMap<u128, usize>,
    /// For every edge, whether its midpoint is not a lattice point.
    possible: Vec<bool>,
}

impl Fibres {
    pub(crate) fn new(points: &Matrix) -> Result<Self, FibreError> {
        let n = points.rows();
        let mut keys = vec![0u128; n];
        let mut radix = 1u128;
        for column in 0..points.columns() {
            let values: Vec<i128> = points
                .iter_rows()
                .filter_map(|p| p.get(column).map(|&v| i128::from(v)))
                .collect();
            let least = values.iter().copied().min().ok_or(FibreError::Size)?;
            let mut largest = 0u128;
            for (key, v) in keys.iter_mut().zip(&values) {
                let v = v.checked_sub(least).ok_or(FibreError::Size)?.unsigned_abs();
                largest = largest.max(v);
                *key = v
                    .checked_mul(radix)
                    .and_then(|v| key.checked_add(v))
                    .ok_or(FibreError::Size)?;
            }
            radix = largest
                .checked_mul(3)
                .and_then(|v| v.checked_add(1))
                .and_then(|v| radix.checked_mul(v))
                .ok_or(FibreError::Size)?;
        }
        let mut pairs = Vec::new();
        for (b, &kb) in keys.iter().enumerate() {
            for (a, &ka) in keys.iter().enumerate().take(b.saturating_add(1)) {
                // Below `radix`, which fits.
                pairs.push((ka.wrapping_add(kb), a, b));
            }
        }
        pairs.sort_unstable();
        let mut ranges = Vec::new();
        let mut by_key = HashMap::new();
        let mut possible = vec![true; edge(0, n)];
        let mut start = 0usize;
        for fibre in pairs.chunk_by(|x, y| x.0 == y.0) {
            let end = start.saturating_add(fibre.len());
            if let Some(first) = fibre.first() {
                by_key.insert(first.0, ranges.len());
            }
            ranges.push(start..end);
            start = end;
            if fibre.iter().any(|p| p.1 == p.2) {
                for &(_, a, b) in fibre.iter().filter(|p| p.1 != p.2) {
                    *possible.get_mut(edge(a, b)).ok_or(FibreError::Internal)? = false;
                }
            }
        }
        Ok(Self {
            keys,
            pairs,
            ranges,
            by_key,
            possible,
        })
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = &[(u128, usize, usize)]> {
        self.ranges
            .iter()
            .map(|r| self.pairs.get(r.clone()).unwrap_or(&[]))
    }

    fn can(&self, a: usize, b: usize) -> bool {
        a == b || self.possible.get(edge(a, b)).copied().unwrap_or(false)
    }

    /// The multisets `a <= b <= c` of a degree-3 fibre whose pairs are possible edges.
    fn triples(&self, key: u128) -> Vec<[usize; 3]> {
        let mut out = Vec::new();
        for (a, &ka) in self.keys.iter().enumerate() {
            let Some(rest) = key.checked_sub(ka) else {
                continue;
            };
            let Some(range) = self.by_key.get(&rest).and_then(|&f| self.ranges.get(f)) else {
                continue;
            };
            for &(_, b, c) in self.pairs.get(range.clone()).unwrap_or(&[]) {
                if a <= b && self.can(a, b) && self.can(b, c) && self.can(a, c) {
                    out.push([a, b, c]);
                }
            }
        }
        out
    }

    /// Pairs of comparisons within degree-2 fibres that share a point: what
    /// listing the three-term relations takes.
    fn meeting_comparisons(&self) -> u64 {
        let mut at_point = vec![0u64; self.keys.len()];
        for fibre in self.iter() {
            // The members are disjoint, so each point is in one of them.
            for &(_, a, b) in fibre {
                for x in [Some(a), (a != b).then_some(b)].into_iter().flatten() {
                    if let Some(count) = at_point.get_mut(x) {
                        *count = count.saturating_add(fibre.len() as u64).saturating_sub(1);
                    }
                }
            }
        }
        let squares = at_point.iter().map(|&m| m.saturating_mul(m) >> 1);
        squares.fold(0, u64::saturating_add)
    }

    /// The keys of all sums of three points, sorted.
    fn cubic_keys(&self) -> Vec<u128> {
        let mut out = Vec::new();
        let sums: Vec<u128> = self.iter().filter_map(|f| f.first().map(|p| p.0)).collect();
        for &k in &self.keys {
            out.extend(sums.iter().map(|&s| s.wrapping_add(k)));
            if out.len() > 50_000_000 {
                out.sort_unstable();
                out.dedup();
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// The edges of a multiset of three points.
fn support(t: [usize; 3]) -> Vec<usize> {
    let [a, b, c] = t;
    let mut out: Vec<usize> = [(a, b), (a, c), (b, c)]
        .into_iter()
        .filter(|(x, y)| x != y)
        .map(|(x, y)| edge(x, y))
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// The solver with the variables of the edges.
struct Formula {
    solver: Solver,
    /// The literal that says that an edge is used.
    literals: Vec<i32>,
    variables: i32,
    clauses: u64,
}

impl Formula {
    fn fresh(&mut self) -> Result<i32, FibreError> {
        self.variables = self.variables.checked_add(1).ok_or(FibreError::Size)?;
        Ok(self.variables)
    }

    fn add(&mut self, clause: &[i32]) -> Result<(), FibreError> {
        let mut out = Vec::with_capacity(clause.len());
        for &l in clause {
            out.push(Literal::try_from(l)?);
        }
        self.solver.add_clause(&out)?;
        self.clauses = self.clauses.saturating_add(1);
        Ok(())
    }

    fn literal(&self, e: usize, sign: bool) -> Result<i32, FibreError> {
        let l = at(&self.literals, e)?;
        Ok(if sign { l } else { l.wrapping_neg() })
    }

    /// At most one of the literals; auxiliary variables split long lists.
    fn at_most_one(&mut self, literals: &[i32]) -> Result<(), FibreError> {
        let mut rest = literals.to_vec();
        while rest.len() > 5 {
            let tail = rest.split_off(3);
            let link = self.fresh()?;
            rest.push(link);
            self.pairwise(&rest)?;
            rest = tail;
            rest.push(link.wrapping_neg());
        }
        self.pairwise(&rest)
    }

    fn pairwise(&mut self, literals: &[i32]) -> Result<(), FibreError> {
        for (i, x) in literals.iter().enumerate() {
            for y in literals.iter().take(i) {
                self.add(&[x.wrapping_neg(), y.wrapping_neg()])?;
            }
        }
        Ok(())
    }

    /// Not both multisets of a degree-3 fibre are supported on cliques.
    fn exclude(&mut self, x: [usize; 3], y: [usize; 3]) -> Result<(), FibreError> {
        let mut edges = support(x);
        edges.extend(support(y));
        edges.sort_unstable();
        edges.dedup();
        let clause: Result<Vec<i32>, _> = edges.iter().map(|&e| self.literal(e, false)).collect();
        self.add(&clause?)
    }

    /// Some multiset of a degree-3 fibre is supported on a clique.
    fn cover(&mut self, triples: &[[usize; 3]]) -> Result<(), FibreError> {
        let mut some = Vec::with_capacity(triples.len());
        for &t in triples {
            let edges = support(t);
            match edges.as_slice() {
                // A tripled point is always a face.
                [] => return Ok(()),
                [e] => some.push(self.literal(*e, true)?),
                _ => {
                    let clique = self.fresh()?;
                    for &e in &edges {
                        let l = self.literal(e, true)?;
                        self.add(&[clique.wrapping_neg(), l])?;
                    }
                    some.push(clique);
                }
            }
        }
        self.add(&some)
    }
}

/// Most pairs of comparisons looked at for three-term relations: a few seconds.
const MEETING_COMPARISONS: u64 = 50_000_000;

/// Multisets `P < Q` of one degree-2 fibre.
type Comparison = ([usize; 2], [usize; 2]);

/// A comparison vector `1_P - 1_Q`: its nonzero entries by point.
type Sparse = Vec<(usize, i32)>;

/// `1_P - 1_Q`.
fn vector((p, q): Comparison) -> Sparse {
    let mut v: Sparse = Vec::with_capacity(4);
    for (x, s) in [(p[0], 1), (p[1], 1), (q[0], -1), (q[1], -1)] {
        match v.iter_mut().find(|e| e.0 == x) {
            Some(e) => e.1 = e.1.saturating_add(s),
            None => v.push((x, s)),
        }
    }
    v.retain(|e| e.1 != 0);
    v.sort_unstable();
    v
}

/// The listing of the three-term relations, which can be interrupted.
struct Relations {
    /// The variable of `w(P) < w(Q)` for each comparison.
    variables: Vec<i32>,
    /// `1_P - 1_Q` for each comparison.
    vectors: Vec<Sparse>,
    /// The comparison with a given vector.
    index: HashMap<Sparse, usize>,
    /// The comparisons whose vectors are not zero at a point.
    at_point: Vec<Vec<usize>>,
    /// The last comparison that met each one.
    stamp: Vec<usize>,
    /// The first comparison whose relations with later ones are not listed.
    next: usize,
}

struct Run<'a> {
    points: Cow<'a, Matrix>,
    facets: Cow<'a, [Facet]>,
    options: Options,
    fibres: Fibres,
    symmetries: Vec<Vec<usize>>,
    formula: Formula,
    learned: HashSet<Vec<i32>>,
    stats: Stats,
    rng: Rng,
    certificate: Vec<CertificateRow>,
    sink: Box<dyn FnMut(Event<'_>) + 'a>,
    /// The keys of the degree-3 fibres.
    cubic: Vec<u128>,
    /// How far the clauses of the start are added.
    stage: Stage,
    /// The relations not yet added.
    relations: Option<Relations>,
}

/// What [`Run::start`] adds next.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stage {
    /// Degree-2 fibres and order variables.
    Fibres,
    /// The remaining three-term relations.
    Relations,
    /// The degree-3 fibres from this one on.
    Cubic(usize),
    /// Nothing.
    Done,
}

/// Refuses points that do not span the space, and inequalities that are not
/// facets of their hull. Ranks modulo a prime are at most the true ones, so
/// what passes is right.
fn check_input(points: &Matrix, facets: &[Facet]) -> Result<(), FibreError> {
    let d = points.columns();
    if d == 0 || points.rows() == 0 {
        return Ok(());
    }
    if affine_rank(points.iter_rows(), d) != d.saturating_add(1) || facets.len() <= d {
        return Err(FibreError::Input);
    }
    for facet in facets {
        if facet.normal.len() != d {
            return Err(FibreError::Input);
        }
        let slack = |point: &[i64]| {
            let products = facet.normal.iter().zip(point);
            products
                .map(|(&a, &x)| i128::from(a).checked_mul(i128::from(x)))
                .try_fold(i128::from(facet.bound), |sum, x| sum.checked_sub(x?))
                .ok_or(FibreError::Size)
        };
        let mut tight = Vec::new();
        for point in points.iter_rows() {
            match slack(point)? {
                0 => tight.push(point),
                s if s < 0 => return Err(FibreError::Input),
                _ => {}
            }
        }
        if affine_rank(tight.into_iter(), d) != d {
            return Err(FibreError::Input);
        }
    }
    Ok(())
}

/// The rank of the rows `(point, 1)` modulo the prime `2^61 - 1`.
#[allow(
    clippy::arithmetic_side_effects,
    reason = "all values are reduced modulo a prime below 2^61, and their products fit 128 bits"
)]
fn affine_rank<'a>(rows: impl Iterator<Item = &'a [i64]>, d: usize) -> usize {
    const PRIME: i128 = (1 << 61) - 1;
    let inverse = |x: i128| {
        let (mut power, mut result, mut left) = (x, 1, PRIME - 2);
        while left > 0 {
            if left % 2 == 1 {
                result = result * power % PRIME;
            }
            power = power * power % PRIME;
            left /= 2;
        }
        result
    };
    // Reduced rows with a leading 1, each with its position.
    let mut basis: Vec<(usize, Vec<i128>)> = Vec::new();
    for row in rows {
        let mut row: Vec<i128> = row.iter().map(|&x| i128::from(x)).chain([1]).collect();
        for x in &mut row {
            *x = x.rem_euclid(PRIME);
        }
        for (lead, other) in &basis {
            let factor = row.get(*lead).copied().unwrap_or(0);
            for (x, &y) in row.iter_mut().zip(other) {
                *x = (*x - factor * y % PRIME).rem_euclid(PRIME);
            }
        }
        if let Some((lead, &x)) = row.iter().enumerate().find(|(_, x)| **x != 0) {
            let factor = inverse(x);
            for x in &mut row {
                *x = *x * factor % PRIME;
            }
            basis.push((lead, row));
            if basis.len() > d {
                break;
            }
        }
    }
    basis.len()
}

/// Searches for a flag unimodular triangulation, regular if the options say
/// so, of the full-dimensional polytope with these `facets` whose lattice
/// points are exactly `points`.
///
/// [`Answer::None`] means that there is none; the module documentation has the
/// argument, which needs all lattice points and all facets. A point set of
/// lower dimension and inequalities that are not facets are errors; missing
/// points or facets are not noticed and make the answer worthless. `stop` and
/// `deadline` are polled by the solver and between LPs.
pub fn search(
    points: &Matrix,
    facets: &[Facet],
    options: &Options,
    stop: &Arc<AtomicBool>,
    deadline: Option<Instant>,
) -> Result<(Answer, Stats), FibreError> {
    search_with(points, facets, options, stop, deadline, &[], &mut |_| {})
}

/// [`search`] that starts with the clauses `known` (from [`Event::Learned`] of
/// an earlier run on the same points, so that a run can be resumed) and
/// reports to `sink`. A clause that names no edge pair of distinct points
/// below `points.rows()` is an error.
pub fn search_with(
    points: &Matrix,
    facets: &[Facet],
    options: &Options,
    stop: &Arc<AtomicBool>,
    deadline: Option<Instant>,
    known: &[Vec<(usize, usize, bool)>],
    sink: &mut dyn FnMut(Event<'_>),
) -> Result<(Answer, Stats), FibreError> {
    let sink = Box::new(sink);
    let (points, facets) = (Cow::Borrowed(points), Cow::Borrowed(facets));
    let mut session = Session::with_sink(points, facets, options, known, sink)?;
    let answer = session.advance(stop, deadline)?;
    Ok((answer, session.stats()))
}

/// A [`search`] in slices of time: every call of [`Session::advance`] goes on
/// where the last one was interrupted, with all clauses learned so far.
pub struct Session<'a> {
    run: Run<'a>,
    /// The time the search on the whole polytope took.
    time: Duration,
    faces: Faces,
}

/// The searches on the facets, one per orbit.
#[derive(Default)]
struct Faces {
    /// The points of the facets not searched yet.
    waiting: Vec<Vec<usize>>,
    /// The interrupted searches.
    open: VecDeque<Session<'static>>,
    /// The time they took.
    time: Duration,
}

impl Faces {
    /// The points on one facet per orbit.
    fn new(points: &Matrix, facets: &[Facet], symmetries: &[Vec<usize>]) -> Self {
        let mut faces = Self::default();
        // Lattice segments have a triangulation of every kind.
        if points.columns() < 3 {
            return faces;
        }
        let mut seen: HashSet<Vec<usize>> = HashSet::new();
        for facet in facets {
            let on: Vec<usize> = points
                .iter_rows()
                .enumerate()
                .filter(|(_, p)| {
                    let products = facet.normal.iter().zip(p.iter());
                    products.fold(0i128, |sum, (&a, &x)| {
                        sum.saturating_add(i128::from(a).saturating_mul(i128::from(x)))
                    }) == i128::from(facet.bound)
                })
                .map(|(k, _)| k)
                .collect();
            let least = symmetries
                .iter()
                .map(|g| {
                    let mut image: Vec<usize> =
                        on.iter().filter_map(|&x| g.get(x).copied()).collect();
                    image.sort_unstable();
                    image
                })
                .min();
            if seen.insert(least.unwrap_or_else(|| on.clone())) {
                faces.waiting.push(on);
            }
        }
        faces.waiting.reverse();
        faces
    }

    fn is_empty(&self) -> bool {
        self.waiting.is_empty() && self.open.is_empty()
    }

    /// Goes on with the next facet. Failures only mean that it says nothing.
    fn advance(
        &mut self,
        points: &Matrix,
        options: &Options,
        stop: &Arc<AtomicBool>,
        deadline: Option<Instant>,
    ) -> Answer {
        let session = match self.waiting.pop() {
            Some(labels) => facet_session(points, &labels, options),
            None => self.open.pop_front(),
        };
        let Some(mut session) = session else {
            return Answer::Unknown;
        };
        let answer = session.advance(stop, deadline);
        if matches!(answer, Ok(Answer::Unknown)) {
            self.open.push_back(session);
        }
        answer.unwrap_or(Answer::Unknown)
    }
}

/// The search on the facet with these points, in the lattice of its affine
/// hull.
fn facet_session(points: &Matrix, labels: &[usize], options: &Options) -> Option<Session<'static>> {
    let mut values = Vec::with_capacity(labels.len().saturating_mul(points.columns()));
    for &x in labels {
        values.extend_from_slice(points.iter_rows().nth(x)?);
    }
    let points = Matrix::new(points.columns(), values).ok()?;
    let points = lattice::project_to_full_dimension(&points).ok()??;
    let facets = hull::facets(&points).ok()?;
    let options = Options {
        faces: false,
        all: false,
        ..*options
    };
    let (points, facets) = (Cow::Owned(points), Cow::Owned(facets));
    Session::with_sink(points, facets, &options, &[], Box::new(|_| {})).ok()
}

impl<'a> Session<'a> {
    /// Prepares the search with these options; the arguments are those of
    /// [`search`]. The first [`Session::advance`] adds the clauses.
    pub fn new(
        points: &'a Matrix,
        facets: &'a [Facet],
        options: &Options,
    ) -> Result<Self, FibreError> {
        let (points, facets) = (Cow::Borrowed(points), Cow::Borrowed(facets));
        Self::with_sink(points, facets, options, &[], Box::new(|_| {}))
    }

    fn with_sink(
        points: Cow<'a, Matrix>,
        facets: Cow<'a, [Facet]>,
        options: &Options,
        known: &[Vec<(usize, usize, bool)>],
        sink: Box<dyn FnMut(Event<'_>) + 'a>,
    ) -> Result<Self, FibreError> {
        let n = points.rows();
        if n > 20_000 {
            return Err(FibreError::Size);
        }
        check_input(&points, &facets)?;
        let fibres = Fibres::new(&points)?;
        let mut rng = Rng(options.seed);
        let edges = fibres.possible.len();
        let mut names: Vec<i32> = Vec::with_capacity(edges);
        for v in 1..=edges {
            names.push(i32::try_from(v).map_err(|_| FibreError::Size)?);
        }
        if options.seed != 0 {
            rng.shuffle(&mut names);
        }
        let formula = Formula {
            solver: Solver::new()?,
            variables: i32::try_from(edges).map_err(|_| FibreError::Size)?,
            literals: names,
            clauses: 0,
        };
        let symmetries = group::symmetries(&points, options.symmetries.max(1));
        let faces = if options.faces {
            Faces::new(&points, &facets, &symmetries)
        } else {
            Faces::default()
        };
        let cubic = fibres.cubic_keys();
        let mut options = *options;
        options.order &= options.regular && fibres.meeting_comparisons() <= MEETING_COMPARISONS;
        let mut run = Run {
            points,
            facets,
            options,
            fibres,
            stats: Stats {
                symmetries: symmetries.len(),
                ..Stats::default()
            },
            symmetries,
            formula,
            learned: HashSet::new(),
            rng,
            certificate: Vec::new(),
            sink,
            cubic,
            stage: Stage::Fibres,
            relations: None,
        };
        for clause in known {
            if clause.iter().any(|&(a, b, _)| a == b || a >= n || b >= n) {
                return Err(FibreError::Internal);
            }
        }
        if options.prefer_short {
            run.prefer_short()?;
        }
        // Each is a necessary condition, so their order does not matter.
        for clause in known {
            run.learn(clause)?;
        }
        Ok(Self {
            run,
            time: Duration::ZERO,
            faces,
        })
    }

    /// Searches until there is an answer, `stop` is set or `deadline` passes.
    /// After [`Answer::Unknown`] the search can go on with another call; after
    /// any other answer or an error it is over.
    ///
    /// The first calls add the clauses of the start, which both can interrupt
    /// too, except for those of the degree-2 fibres and of the symmetries. The
    /// facets take turns with the polytope: facets first, for three times as
    /// long, as most have an answer soon.
    pub fn advance(
        &mut self,
        stop: &Arc<AtomicBool>,
        deadline: Option<Instant>,
    ) -> Result<Answer, FibreError> {
        /// Least time of a turn while facets are left. The turns grow with
        /// the time used, as the solver starts again after an interruption.
        const TURN: Duration = Duration::from_millis(200);
        let ended =
            || stop.load(Ordering::Relaxed) || deadline.is_some_and(|d| Instant::now() >= d);
        while !self.faces.is_empty() {
            let start = Instant::now();
            let used = self.time.saturating_add(self.faces.time);
            let turn = TURN.max(used.checked_div(8).unwrap_or_default());
            let turn = match (start.checked_add(turn), deadline) {
                (Some(turn), Some(deadline)) => Some(turn.min(deadline)),
                (turn, deadline) => turn.or(deadline),
            };
            if self.faces.time <= self.time.saturating_mul(3) {
                let (points, options) = (&self.run.points, &self.run.options);
                match self.faces.advance(points, options, stop, turn) {
                    Answer::None => {
                        self.run.stats.refuted_by_facet = true;
                        return Ok(Answer::None);
                    }
                    Answer::Found(_) => {
                        self.run.stats.faces = self.run.stats.faces.saturating_add(1);
                    }
                    Answer::Unknown => {}
                }
                self.faces.time = self.faces.time.saturating_add(start.elapsed());
            } else {
                let answer = self.run.advance(stop, turn)?;
                self.time = self.time.saturating_add(start.elapsed());
                if answer != Answer::Unknown {
                    return Ok(answer);
                }
            }
            if ended() {
                return Ok(Answer::Unknown);
            }
        }
        self.run.advance(stop, deadline)
    }

    /// Whether the search has order variables ([`Options::order`]).
    pub fn has_order(&self) -> bool {
        self.run.options.order
    }

    /// The counters so far.
    pub fn stats(&self) -> Stats {
        self.run.stats
    }
}

impl Run<'_> {
    /// Goes on until there is an answer, `stop` is set or `deadline` passes.
    fn advance(
        &mut self,
        stop: &Arc<AtomicBool>,
        deadline: Option<Instant>,
    ) -> Result<Answer, FibreError> {
        let ended =
            || stop.load(Ordering::Relaxed) || deadline.is_some_and(|d| Instant::now() >= d);
        if !self.start(&ended)? {
            return Ok(Answer::Unknown);
        }
        let control = Control::new(Arc::clone(stop), deadline);
        let answer = self.run(&control, &ended);
        self.stats.clauses = self.formula.clauses;
        answer
    }

    /// Adds the clauses that do not depend on models. False if `ended` said
    /// so; the next call then goes on.
    fn start(&mut self, ended: &dyn Fn() -> bool) -> Result<bool, FibreError> {
        if self.stage == Stage::Fibres {
            self.quadratic_fibres()?;
            if self.options.order {
                self.relations = Some(self.orders()?);
            }
            self.stage = Stage::Relations;
        }
        if self.stage == Stage::Relations {
            if let Some(mut relations) = self.relations.take()
                && !self.add_relations(&mut relations, ended)?
            {
                self.relations = Some(relations);
                return Ok(false);
            }
            self.stage = Stage::Cubic(0);
        }
        if let Stage::Cubic(mut next) = self.stage {
            let n = self.points.rows();
            let multisets = n
                .saturating_mul(n.saturating_add(1))
                .saturating_mul(n.saturating_add(2))
                .checked_div(6)
                .unwrap_or(usize::MAX);
            while multisets <= self.options.eager
                && let Some(&key) = self.cubic.get(next)
            {
                self.cubic_fibre(key)?;
                next = next.saturating_add(1);
                self.stage = Stage::Cubic(next);
                if ended() {
                    return Ok(false);
                }
            }
            if let Break::Lex(length) = self.options.symmetry {
                self.break_symmetries(length)?;
            }
            self.stats.base_clauses = self.formula.clauses;
            self.stage = Stage::Done;
        }
        Ok(true)
    }

    fn run(&mut self, control: &Control, ended: &dyn Fn() -> bool) -> Result<Answer, FibreError> {
        let n = self.points.rows();
        loop {
            let start = Instant::now();
            let outcome = self.formula.solver.solve(&[], control)?;
            self.stats.sat_seconds += start.elapsed().as_secs_f64();
            match outcome.status {
                Status::Unsat => return Ok(Answer::None),
                Status::Unknown => return Ok(Answer::Unknown),
                Status::Sat => {}
            }
            self.stats.models = self.stats.models.saturating_add(1);
            self.stats.clauses = self.formula.clauses;
            (self.sink)(Event::Model(&self.stats));
            let mut graph = Graph::new(n);
            let mut edges = Vec::new();
            for b in 0..n {
                for a in 0..b {
                    let e = edge(a, b);
                    let literal = Literal::try_from(self.formula.literal(e, true)?)?;
                    if self.fibres.can(a, b) && self.formula.solver.value(literal)? == Value::True {
                        graph.insert(a, b);
                        edges.push((a, b));
                    }
                }
            }
            if ended() {
                return Ok(Answer::Unknown);
            }
            if self.check_cubic(&graph, &edges)? {
                continue;
            }
            let mut heights = None;
            if self.options.regular {
                let start = Instant::now();
                heights = self.check_heights(&graph, ended)?;
                self.stats.lp_seconds += start.elapsed().as_secs_f64();
                if heights.is_none() {
                    if ended() {
                        return Ok(Answer::Unknown);
                    }
                    continue;
                }
            }
            if let Some(simplices) = self.check_geometry(&graph, &edges)? {
                self.stats.found = self.stats.found.saturating_add(1);
                if !self.options.all {
                    return Ok(Answer::Found(Found { simplices, heights }));
                }
                // By the degree-2 constraints no other model has these edges.
                let mut clause = Vec::with_capacity(edges.len());
                for &(a, b) in &edges {
                    clause.push(self.formula.literal(edge(a, b), false)?);
                }
                self.formula.add(&clause)?;
            }
        }
    }

    /// Names the literals so that the solver, which first tries to set a
    /// variable true, starts from the short edge of every fibre, with length
    /// `sum_F a_F(x)^2` over the facet normals `a_F`. This only renames.
    fn prefer_short(&mut self) -> Result<(), FibreError> {
        let rows: Vec<&[i64]> = self.points.iter_rows().collect();
        let facets = &self.facets;
        let length = |a: usize, b: usize| -> f64 {
            let (Some(p), Some(q)) = (rows.get(a), rows.get(b)) else {
                return 0.0;
            };
            facets
                .iter()
                .map(|f| {
                    let v: f64 = f
                        .normal
                        .iter()
                        .zip(p.iter().zip(q.iter()))
                        .map(|(&n, (&x, &y))| n as f64 * (x as f64 - y as f64))
                        .sum();
                    v * v
                })
                .sum()
        };
        let mut negated = Vec::new();
        for fibre in self.fibres.iter() {
            let mut list: Vec<(f64, usize)> = fibre
                .iter()
                .filter(|p| p.1 != p.2)
                .map(|&(_, a, b)| (length(a, b), edge(a, b)))
                .collect();
            self.rng.shuffle(&mut list);
            let best = list
                .iter()
                .copied()
                .fold(
                    (f64::INFINITY, usize::MAX),
                    |x, y| if y.0 < x.0 { y } else { x },
                );
            negated.extend(list.iter().map(|x| x.1).filter(|&e| e != best.1));
        }
        for e in negated {
            if let Some(l) = self.formula.literals.get_mut(e) {
                *l = l.wrapping_neg();
            }
        }
        Ok(())
    }

    /// Adds the order variables with the clauses that tie them to the edges.
    /// The result lists the relations among them.
    fn orders(&mut self) -> Result<Relations, FibreError> {
        let fibres: Vec<Vec<[usize; 2]>> = self
            .fibres
            .iter()
            .filter(|f| f.len() > 1)
            .map(|f| f.iter().map(|p| [p.1, p.2]).collect())
            .collect();
        let mut list: Vec<Comparison> = Vec::new();
        for members in &fibres {
            for (i, &q) in members.iter().enumerate() {
                list.extend(members.iter().take(i).map(|&p| (p, q)));
            }
        }
        let mut variables = Vec::with_capacity(list.len());
        let mut names: HashMap<Comparison, i32> = HashMap::with_capacity(list.len());
        for &c in &list {
            let v = self.formula.fresh()?;
            names.insert(c, v);
            variables.push(v);
        }
        self.stats.orders = list.len() as u64;
        // The literal of `w(p) < w(q)`; the members of a fibre are increasing.
        let compare = |p: [usize; 2], q: [usize; 2]| {
            let literal = if p < q {
                names.get(&(p, q)).copied()
            } else {
                names.get(&(q, p)).map(|v| v.wrapping_neg())
            };
            literal.ok_or(FibreError::Internal)
        };
        for members in &fibres {
            let doubled = members.iter().any(|p| p[0] == p[1]);
            for &p in members {
                let others = members.iter().filter(|&&q| q != p);
                let below = others
                    .map(|&q| compare(p, q))
                    .collect::<Result<Vec<i32>, _>>()?;
                if p[0] == p[1] {
                    for &l in &below {
                        self.formula.add(&[l])?;
                    }
                } else if !doubled {
                    let x = self.formula.literal(edge(p[0], p[1]), true)?;
                    for &l in &below {
                        self.formula.add(&[x.wrapping_neg(), l])?;
                    }
                    let mut least: Vec<i32> = below.iter().map(|l| l.wrapping_neg()).collect();
                    least.push(x);
                    self.formula.add(&least)?;
                }
            }
        }
        let vectors: Vec<Sparse> = list.into_iter().map(vector).collect();
        let index = vectors
            .iter()
            .enumerate()
            .map(|(k, v)| (v.clone(), k))
            .collect();
        let mut at_point: Vec<Vec<usize>> = vec![Vec::new(); self.points.rows()];
        for (k, v) in vectors.iter().enumerate() {
            for &(x, _) in v {
                at_point.get_mut(x).ok_or(FibreError::Internal)?.push(k);
            }
        }
        Ok(Relations {
            stamp: vec![usize::MAX; vectors.len()],
            variables,
            vectors,
            index,
            at_point,
            next: 0,
        })
    }

    /// Adds the three-term relations `v_i + s v_j = sigma v_k`, `i < j < k`,
    /// `s`, `sigma` in `{1, -1}`, between comparison vectors: the comparisons
    /// `v_i`, `s v_j` and `-sigma v_k` do not all hold, nor do their
    /// opposites. False if `ended` said so before all are added.
    ///
    /// As `v_k` has at most four entries, `v_i` and `v_j` share a point unless
    /// a doubled point is in one of them; such relations are left out.
    fn add_relations(
        &mut self,
        relations: &mut Relations,
        ended: &dyn Fn() -> bool,
    ) -> Result<bool, FibreError> {
        let mut sum: Sparse = Vec::new();
        while let Some(first) = relations.vectors.get(relations.next) {
            let i = relations.next;
            relations.next = i.saturating_add(1);
            for &(x, _) in first {
                for &j in relations.at_point.get(x).ok_or(FibreError::Internal)? {
                    let stamp = relations.stamp.get_mut(j).ok_or(FibreError::Internal)?;
                    if j <= i || *stamp == i {
                        continue;
                    }
                    *stamp = i;
                    let second = relations.vectors.get(j).ok_or(FibreError::Internal)?;
                    for s in [1i32, -1] {
                        sum.clear();
                        sum.extend_from_slice(first);
                        for &(y, c) in second {
                            let c = s.saturating_mul(c);
                            match sum.iter_mut().find(|e| e.0 == y) {
                                Some(e) => e.1 = e.1.saturating_add(c),
                                None => sum.push((y, c)),
                            }
                        }
                        sum.retain(|e| e.1 != 0);
                        if sum.len() > 4 {
                            continue;
                        }
                        sum.sort_unstable();
                        let mut sigma = 1i32;
                        let mut third = relations.index.get(&sum);
                        if third.is_none() {
                            for e in &mut sum {
                                e.1 = e.1.saturating_neg();
                            }
                            sigma = -1;
                            third = relations.index.get(&sum);
                        }
                        let Some(&k) = third.filter(|&&k| k > j) else {
                            continue;
                        };
                        let variable = |c| at(&relations.variables, c);
                        let relation = [
                            variable(i)?.wrapping_neg(),
                            s.saturating_mul(variable(j)?).wrapping_neg(),
                            sigma.saturating_mul(variable(k)?),
                        ];
                        self.formula.add(&relation)?;
                        self.formula.add(&relation.map(i32::wrapping_neg))?;
                        self.stats.relations = self.stats.relations.saturating_add(1);
                    }
                }
            }
            if ended() {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Exactly one pair of every degree-2 fibre.
    fn quadratic_fibres(&mut self) -> Result<(), FibreError> {
        let mut order: Vec<usize> = (0..self.fibres.ranges.len()).collect();
        if self.options.seed != 0 {
            self.rng.shuffle(&mut order);
        }
        for f in order {
            let range = self.fibres.ranges.get(f).ok_or(FibreError::Internal)?;
            let fibre = self.fibres.pairs.get(range.clone()).unwrap_or(&[]);
            let doubled = fibre.iter().any(|p| p.1 == p.2);
            let mut literals = Vec::with_capacity(fibre.len());
            for &(_, a, b) in fibre.iter().filter(|p| p.1 != p.2) {
                literals.push(self.formula.literal(edge(a, b), true)?);
            }
            if doubled {
                for l in literals {
                    self.formula.add(&[l.wrapping_neg()])?;
                }
            } else {
                self.formula.add(&literals)?;
                self.formula.at_most_one(&literals)?;
            }
        }
        Ok(())
    }

    /// Exactly one multiset of a degree-3 fibre. Multisets that share a point
    /// need no clause: without it they are two pairs of one degree-2 fibre.
    fn cubic_fibre(&mut self, key: u128) -> Result<(), FibreError> {
        let triples = self.fibres.triples(key);
        self.formula.cover(&triples)?;
        for (i, x) in triples.iter().enumerate() {
            for y in triples.iter().take(i) {
                if !x.iter().any(|v| y.contains(v)) {
                    self.formula.exclude(*x, *y)?;
                }
            }
        }
        Ok(())
    }

    /// Lexicographic constraints: the incidence vector of the edges, in the
    /// order of the fibres by decreasing size, is not below its image.
    fn break_symmetries(&mut self, length: usize) -> Result<(), FibreError> {
        let mut fibres: Vec<&[(u128, usize, usize)]> = self
            .fibres
            .iter()
            .filter(|f| f.len() > 1 && f.iter().all(|p| p.1 != p.2))
            .collect();
        fibres.sort_by_key(|f| std::cmp::Reverse(f.len()));
        let order: Vec<(usize, usize)> = fibres
            .iter()
            .flat_map(|f| f.iter().map(|p| (p.1, p.2)))
            .take(length)
            .collect();
        for g in self.symmetries.iter().skip(1) {
            // `equal`: the vectors agree so far (None: nothing compared yet).
            let mut equal: Option<i32> = None;
            for &(a, b) in &order {
                let x = self.formula.literal(edge(a, b), true)?;
                let y = self.formula.literal(edge(at(g, a)?, at(g, b)?), true)?;
                if x == y {
                    continue;
                }
                let next = self.formula.fresh()?;
                let base: Vec<i32> = equal.iter().map(|e| e.wrapping_neg()).collect();
                for rest in [[x, y.wrapping_neg()], [y.wrapping_neg(), next], [x, next]] {
                    let mut clause = base.clone();
                    clause.extend(rest);
                    self.formula.add(&clause)?;
                }
                equal = Some(next);
            }
        }
        Ok(())
    }

    /// Adds a learned clause with its images and reports it with the
    /// certificate of the last height conflict, which is then cleared.
    fn report(&mut self, clause: &[(usize, usize, bool)]) -> Result<(), FibreError> {
        if self.learn(clause)? {
            (self.sink)(Event::Learned {
                clause,
                certificate: &self.certificate,
            });
        }
        self.certificate.clear();
        Ok(())
    }

    /// Adds a clause over edges with its images. False if it was known.
    fn learn(&mut self, clause: &[(usize, usize, bool)]) -> Result<bool, FibreError> {
        let mut new = false;
        for g in &self.symmetries {
            let mut image: Vec<i32> = Vec::with_capacity(clause.len());
            for &(a, b, sign) in clause {
                image.push(self.formula.literal(edge(at(g, a)?, at(g, b)?), sign)?);
            }
            image.sort_unstable();
            image.dedup();
            if self.learned.insert(image.clone()) {
                self.formula.add(&image)?;
                new = true;
            }
        }
        Ok(new)
    }

    /// Adds the degree-3 conditions the model violates; whether there were any.
    fn check_cubic(&mut self, graph: &Graph, edges: &[(usize, usize)]) -> Result<bool, FibreError> {
        let cubic = &self.cubic;
        let mut seen: HashMap<u128, [usize; 3]> = HashMap::with_capacity(cubic.len());
        let mut clashes = Vec::new();
        let keys = &self.fibres.keys;
        let mut visit = |t: [usize; 3]| -> Result<(), FibreError> {
            let mut key = 0u128;
            for v in t {
                key = key.wrapping_add(at(keys, v)?);
            }
            if let Some(&other) = seen.get(&key) {
                clashes.push((t, other));
            } else {
                seen.insert(key, t);
            }
            Ok(())
        };
        for a in 0..graph.rows.len() {
            visit([a, a, a])?;
        }
        for &(a, b) in edges {
            visit([a, a, b])?;
            visit([a, b, b])?;
            for c in members(&meet(graph.row(a), graph.row(b))) {
                if c > b {
                    visit([a, b, c])?;
                }
            }
        }
        let missing: Vec<u128> = if seen.len() < cubic.len() {
            cubic
                .iter()
                .copied()
                .filter(|k| !seen.contains_key(k))
                .collect()
        } else {
            Vec::new()
        };
        let violated = !(clashes.is_empty() && missing.is_empty());
        for (x, y) in clashes {
            self.formula.exclude(x, y)?;
            self.stats.cubic = self.stats.cubic.saturating_add(1);
        }
        for key in missing {
            let triples = self.fibres.triples(key);
            self.formula.cover(&triples)?;
            self.stats.cubic = self.stats.cubic.saturating_add(1);
        }
        Ok(violated)
    }

    /// Heights for the model, or `None` after learning conflicts (or `ended`).
    fn check_heights(
        &mut self,
        graph: &Graph,
        ended: &dyn Fn() -> bool,
    ) -> Result<Option<Vec<Integer>>, FibreError> {
        let n = graph.rows.len();
        // The rows with the edge they come from; none for a doubled point.
        let mut rows: Vec<(Row, Option<(usize, usize)>)> = Vec::new();
        for fibre in self.fibres.iter() {
            if fibre.len() < 2 {
                continue;
            }
            let chosen = fibre
                .iter()
                .find(|p| p.1 == p.2)
                .or_else(|| fibre.iter().find(|p| graph.has(p.1, p.2)));
            let &(_, a, b) = chosen.ok_or(FibreError::Internal)?;
            for &(_, c, d) in fibre.iter().filter(|p| (p.1, p.2) != (a, b)) {
                let row = Row {
                    low: [a, b],
                    high: [c, d],
                };
                rows.push((row, (a != b).then_some((a, b))));
            }
        }
        for round in 0..self.options.conflicts.max(1) {
            let plain: Vec<Row> = rows.iter().map(|r| r.0).collect();
            let found = match decide(&plain, n, &mut self.stats.fallbacks)? {
                Verdict::Heights(w) => return Ok((round == 0).then_some(w)),
                Verdict::Conflict(used, multipliers) => (used, multipliers),
            };
            let conflict = self.minimise(&rows, found, n)?;
            self.stats.conflicts = self.stats.conflicts.saturating_add(1);
            self.stats.conflict_edges = self
                .stats
                .conflict_edges
                .saturating_add(conflict.len() as u64);
            let clause: Vec<_> = conflict.iter().map(|&(a, b)| (a, b, false)).collect();
            self.report(&clause)?;
            if conflict.is_empty() || ended() {
                return Ok(None);
            }
            // The next conflict shall be disjoint from this one.
            rows.retain(|r| r.1.is_none_or(|e| !conflict.contains(&e)));
        }
        Ok(None)
    }

    /// The edges of a conflict, minimal under deletion; its rows go to
    /// `self.certificate`.
    fn minimise(
        &mut self,
        rows: &[(Row, Option<(usize, usize)>)],
        found: (Vec<usize>, Option<Vec<i64>>),
        n: usize,
    ) -> Result<Vec<(usize, usize)>, FibreError> {
        let certify = |list: &[(Row, Option<(usize, usize)>)],
                       (used, multipliers): (Vec<usize>, Option<Vec<i64>>)| {
            used.iter()
                .enumerate()
                .filter_map(|(k, &j)| {
                    let row = list.get(j)?.0;
                    Some((
                        row.low,
                        row.high,
                        multipliers.as_ref().and_then(|m| m.get(k).copied()),
                    ))
                })
                .collect::<Vec<CertificateRow>>()
        };
        let used = found.0.clone();
        let mut certificate = certify(rows, found);
        let owners = |list: &[(Row, Option<(usize, usize)>)], used: &[usize]| {
            let mut out: Vec<(usize, usize)> = used
                .iter()
                .filter_map(|&j| list.get(j).and_then(|r| r.1))
                .collect();
            out.sort_unstable();
            out.dedup();
            out
        };
        let mut edges = owners(rows, &used);
        let mut order = edges.clone();
        self.rng.shuffle(&mut order);
        for e in order {
            if !edges.contains(&e) {
                continue;
            }
            let rest: Vec<_> = rows
                .iter()
                .copied()
                .filter(|r| r.1.is_none_or(|o| o != e && edges.contains(&o)))
                .collect();
            let plain: Vec<Row> = rest.iter().map(|r| r.0).collect();
            if let Verdict::Conflict(used, multipliers) =
                decide(&plain, n, &mut self.stats.fallbacks)?
            {
                edges = owners(&rest, &used);
                certificate = certify(&rest, (used, multipliers));
            }
        }
        self.certificate = certificate;
        Ok(edges)
    }

    /// The simplices if the maximal cliques are a triangulation, else `None`
    /// after learning why not.
    fn check_geometry(
        &mut self,
        graph: &Graph,
        edges: &[(usize, usize)],
    ) -> Result<Option<Vec<u32>>, FibreError> {
        /// Most geometric conflicts per model.
        const MOST: usize = 64;
        let width = self.points.columns().saturating_add(1);
        let rows: Vec<&[i64]> = self.points.iter_rows().collect();
        let mut clauses: Vec<Vec<(usize, usize, bool)>> = Vec::new();
        let mut simplices: Vec<Vec<usize>> = Vec::new();
        cliques(graph, &mut |clique| {
            let mut clique = clique.to_vec();
            clique.sort_unstable();
            if !unimodular(&rows, &clique).ok_or(FibreError::Size)? {
                // Supersets of a bad clique are bad: drop points while it stays bad.
                let mut k = 0usize;
                while k < clique.len() {
                    let mut fewer = clique.clone();
                    fewer.remove(k);
                    if unimodular(&rows, &fewer).ok_or(FibreError::Size)? {
                        k = k.saturating_add(1);
                    } else {
                        clique = fewer;
                    }
                }
                clauses.push(forbid(&clique));
            } else if clique.len() < width {
                let mut clause = forbid(&clique);
                for x in (0..rows.len()).filter(|x| !clique.contains(x)) {
                    extension(graph, &self.fibres, &clique, x, &mut clause);
                }
                clauses.push(clause);
            } else {
                simplices.push(clique);
            }
            Ok(clauses.len() < MOST)
        })?;
        if clauses.is_empty() {
            self.check_ridges(graph, &rows, &simplices, MOST, &mut clauses)?;
        }
        if clauses.is_empty() {
            simplices.sort_unstable();
            let flat: Vec<u32> = simplices.iter().flatten().map(|&x| x as u32).collect();
            if is_triangulation(&self.points, &self.facets, &flat)? {
                return Ok(Some(flat));
            }
            clauses.push(edges.iter().map(|&(a, b)| (a, b, false)).collect());
        }
        for clause in clauses {
            self.report(&clause)?;
            self.stats.geometric = self.stats.geometric.saturating_add(1);
        }
        Ok(None)
    }

    /// Clauses for ridges with two simplices on one side, or none on a side
    /// with points.
    fn check_ridges(
        &self,
        graph: &Graph,
        rows: &[&[i64]],
        simplices: &[Vec<usize>],
        most: usize,
        clauses: &mut Vec<Vec<(usize, usize, bool)>>,
    ) -> Result<(), FibreError> {
        // Ridge -> (apex, points at distance one beyond the ridge, whether any point is beyond it).
        type Side = (usize, Vec<usize>, bool);
        let mut ridges: HashMap<Vec<usize>, Vec<Side>> = HashMap::new();
        let mut lambda = Vec::new();
        for simplex in simplices {
            let labels: Vec<u32> = simplex.iter().map(|&x| x as u32).collect();
            let inverse = simplex_inverse(&self.points, &labels)?.ok_or(FibreError::Internal)?;
            let mut beyond: Vec<(Vec<usize>, bool)> = vec![(Vec::new(), false); simplex.len()];
            for (x, row) in rows.iter().enumerate() {
                barycentric(&inverse, row, &mut lambda)?;
                for (&l, side) in lambda.iter().zip(&mut beyond) {
                    if l == -1 {
                        side.0.push(x);
                    }
                    side.1 |= l < 0;
                }
            }
            for (slot, ((near, any), &apex)) in beyond.into_iter().zip(simplex).enumerate() {
                let mut ridge = simplex.clone();
                ridge.remove(slot);
                ridges.entry(ridge).or_default().push((apex, near, any));
            }
        }
        let mut ridges: Vec<_> = ridges.into_iter().collect();
        ridges.sort_unstable();
        for (ridge, sides) in ridges {
            if clauses.len() >= most {
                break;
            }
            let Some((first, near, any)) = sides.first() else {
                continue;
            };
            let mut across: Option<usize> = None;
            for (apex, _, _) in sides.iter().skip(1) {
                let same = if near.contains(apex) {
                    across.replace(*apex)
                } else {
                    Some(*first)
                };
                if let Some(other) = same {
                    let mut clause = forbid(&ridge);
                    for &r in &ridge {
                        clause.push((r, other, false));
                        clause.push((r, *apex, false));
                    }
                    clauses.push(clause);
                }
            }
            if *any && across.is_none() {
                let mut clause = forbid(&ridge);
                for &x in near {
                    extension(graph, &self.fibres, &ridge, x, &mut clause);
                }
                clauses.push(clause);
            }
        }
        Ok(())
    }
}

/// The clause that says that these points are no clique.
fn forbid(clique: &[usize]) -> Vec<(usize, usize, bool)> {
    let mut out = Vec::new();
    for (i, &b) in clique.iter().enumerate() {
        out.extend(clique.iter().take(i).map(|&a| (a, b, false)));
    }
    out
}

/// Adds an edge missing between `x` and the clique, unless one is impossible:
/// then `x` can never join the clique.
fn extension(
    graph: &Graph,
    fibres: &Fibres,
    clique: &[usize],
    x: usize,
    clause: &mut Vec<(usize, usize, bool)>,
) {
    if clique.iter().all(|&y| fibres.can(x, y))
        && let Some(&y) = clique.iter().find(|&&y| !graph.has(x, y))
    {
        clause.push((x, y, true));
    }
}

/// Whether the points are affinely independent and generate a saturated
/// lattice: integer column operations bring their differences to triangular
/// form, whose diagonal must consist of units. `None` on overflow.
fn unimodular(rows: &[&[i64]], points: &[usize]) -> Option<bool> {
    let (&first, rest) = points.split_first()?;
    let origin = rows.get(first)?;
    // Column `c` of the matrix of differences, as a list over the points.
    let mut columns: Vec<Vec<i128>> = Vec::with_capacity(origin.len());
    for (c, &o) in origin.iter().enumerate() {
        let mut column = Vec::with_capacity(rest.len());
        for &x in rest {
            column.push(i128::from(*rows.get(x)?.get(c)?).checked_sub(i128::from(o))?);
        }
        columns.push(column);
    }
    for r in 0..rest.len() {
        // Reduce row `r` over the columns from `r` on to one nonzero entry.
        loop {
            let pivot = columns
                .iter()
                .enumerate()
                .skip(r)
                .filter_map(|(c, column)| Some((column.get(r)?.unsigned_abs(), c)))
                .filter(|p| p.0 != 0)
                .min();
            let Some((_, c)) = pivot else {
                return Some(false);
            };
            columns.swap(r, c);
            let pivot = columns.get(r)?.clone();
            let p = *pivot.get(r)?;
            let mut done = true;
            for column in columns.iter_mut().skip(r.saturating_add(1)) {
                let q = column.get(r)?.checked_div(p)?;
                if q != 0 {
                    for (v, &w) in column.iter_mut().zip(&pivot) {
                        *v = v.checked_sub(q.checked_mul(w)?)?;
                    }
                }
                done &= *column.get(r)? == 0;
            }
            if done {
                if p.unsigned_abs() != 1 {
                    return Some(false);
                }
                break;
            }
        }
    }
    Some(true)
}

/// Calls `report` for every maximal clique of the graph until it returns
/// false. The result is false if stopped.
pub(crate) fn cliques(
    graph: &Graph,
    report: &mut dyn FnMut(&[usize]) -> Result<bool, FibreError>,
) -> Result<bool, FibreError> {
    let mut everything = vec![0u64; graph.words];
    for x in 0..graph.rows.len() {
        if let Some(word) = everything.get_mut(x >> 6) {
            *word |= 1 << (x & 63);
        }
    }
    let nothing = vec![0; graph.words];
    cliques_within(graph, &mut Vec::new(), everything, nothing, report)
}

/// The same as [`cliques`] in another order, for large sparse graphs: every
/// clique is found from its first vertex in the order of the degrees,
/// within the graph on the neighbours of that vertex, whose sets are far
/// smaller than those of a graph with thousands of vertices.
pub(crate) fn cliques_of_large(
    graph: &Graph,
    report: &mut dyn FnMut(&[usize]) -> Result<bool, FibreError>,
) -> Result<bool, FibreError> {
    let n = graph.rows.len();
    let near: Vec<Vec<usize>> = graph.rows.iter().map(|row| members(row)).collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&x| near.get(x).map_or(0, Vec::len));
    let mut done = vec![false; n];
    // Where a neighbour of the current vertex is in its list.
    let mut place = vec![0; n];
    let mut clique = Vec::new();
    for x in order {
        let near_x = near.get(x).map_or(&[][..], Vec::as_slice);
        let mut local = Graph::new(near_x.len());
        let mut candidates = vec![0u64; local.words];
        let mut excluded = vec![0u64; local.words];
        for (i, &y) in near_x.iter().enumerate() {
            let set = if done.get(y) == Some(&true) {
                &mut excluded
            } else {
                &mut candidates
            };
            if let Some(word) = set.get_mut(i >> 6) {
                *word |= 1 << (i & 63);
            }
            if let Some(place) = place.get_mut(y) {
                *place = i;
            }
        }
        if let Some(done) = done.get_mut(x) {
            *done = true;
        }
        if !near_x.is_empty() && candidates.iter().all(|&w| w == 0) {
            continue;
        }
        for (i, &y) in near_x.iter().enumerate() {
            for z in members(&meet(graph.row(y), graph.row(x))) {
                local.insert(i, place.get(z).copied().unwrap_or_default());
            }
        }
        let go = cliques_within(
            &local,
            &mut Vec::new(),
            candidates,
            excluded,
            &mut |found| {
                clique.clear();
                clique.push(x);
                clique.extend(found.iter().filter_map(|&i| near_x.get(i)));
                report(&clique)
            },
        )?;
        if !go {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Bron-Kerbosch with pivoting: [`cliques`] for the maximal cliques that
/// contain `clique` and otherwise only `candidates`, none of `excluded`.
fn cliques_within(
    graph: &Graph,
    clique: &mut Vec<usize>,
    mut candidates: Vec<u64>,
    mut excluded: Vec<u64>,
    report: &mut dyn FnMut(&[usize]) -> Result<bool, FibreError>,
) -> Result<bool, FibreError> {
    let empty = |s: &[u64]| s.iter().all(|&w| w == 0);
    if empty(&candidates) {
        return if empty(&excluded) {
            report(clique)
        } else {
            Ok(true)
        };
    }
    let mut pivot = (0u32, None);
    for x in members(&candidates).into_iter().chain(members(&excluded)) {
        let count: u32 = graph
            .row(x)
            .iter()
            .zip(&candidates)
            .map(|(a, b)| (a & b).count_ones())
            .sum();
        if pivot.1.is_none() || count > pivot.0 {
            pivot = (count, Some(x));
        }
    }
    let near = pivot.1.map_or(&[][..], |x| graph.row(x));
    for x in members(&candidates) {
        if contains(near, x) {
            continue;
        }
        clique.push(x);
        let go = cliques_within(
            graph,
            clique,
            meet(&candidates, graph.row(x)),
            meet(&excluded, graph.row(x)),
            report,
        )?;
        clique.pop();
        if !go {
            return Ok(false);
        }
        if let (Some(c), Some(e)) = (candidates.get_mut(x >> 6), excluded.get_mut(x >> 6)) {
            *c &= !(1 << (x & 63));
            *e |= 1 << (x & 63);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
