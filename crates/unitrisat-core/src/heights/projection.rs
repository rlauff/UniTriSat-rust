//! Quadratic triangulations by repeated projection.
//!
//! Let `w` be a primitive lattice vector with `|a . w| <= 1` for every facet
//! normal `a` of a polytope `P`. Above every lattice point of the image `Q`
//! of `P` along `w` lies a segment with lattice points as ends, and a
//! quadratic triangulation of `Q` lifts to one of `P` if it refines the
//! *pushforward subdivision*, on whose cells both ends are affine functions
//! (C. Haase, A. Paffenholz, L. Piechnik and F. Santos, "Existence of
//! unimodular triangulations", Theorems 2.8 and 2.10; D. Corey and S. Payne,
//! arXiv 2612.09770, Section 2.2). `Q` is projected in the same way, now
//! with its subdivision, until its dimension is 1 or no direction is left.
//! Smooth reflexive polytopes nearly always get to dimension 1, where nothing
//! has to be searched for; otherwise the search over single heights looks for
//! a triangulation of the last polytope that refines its subdivision.
//!
//! # Subdivisions
//!
//! The subdivision of a level is given by a convex function `omega` on its
//! lattice points, 0 on `P`: the cells are the regions where it is affine.
//! On the image it is the sum over `s` of the least value of
//! `2 omega(x) - s t(x)` over the points `x` above, where `t` is the
//! coordinate along `w` and `s / 2` runs through one number between any two
//! neighbouring slopes of `omega` along `w` and one beyond each end. For such
//! an `s` the least value is at one break point of `omega` on the fibre, so
//! the sum is affine exactly where all break points, their values and both
//! ends are. A triangulation refines the subdivision if its edges are pairs of
//! least `omega` in their degree-2 fibres.
//!
//! A direction is taken if every sum of two points of the level is one of two
//! points above a pair of least `omega` of the image. This is necessary for a
//! lift, and is a test of all conditions on the direction at once. If no
//! direction passes in dimension 5 or more, every second round takes the one
//! that misses the fewest sums, if these are few. The lift is then only the
//! start of a search over single heights on that level, which often has nothing
//! left to do: so for the polytope of 3 x 4 transportation matrices.
//!
//! # Lift
//!
//! Above a simplex of the image, the simplices are read off the segments
//! above its vertices: from their lower ends on, always the vertex moves up
//! whose next step has the least slope, by `omega`, then by `t^2` plus a small
//! random number.
//!
//! None of this has to be right for the result: the heights of all levels, in
//! lexicographic order, are the heights of the certificate
//! ([`convex_triangulation`]), and if a quadratic triangulation is asked for,
//! the simplices must be all maximal cliques of their graph.

use super::{
    BuildHasherDefault, Descent, Found, HashMap, HashSet, KeyHasher, Pause, REFUSALS, Random,
    Tables, clique_simplices, descend, mix,
};
use crate::fibre::{Graph, cliques_of_large};
use crate::front::convex_triangulation;
use crate::hull::Facet;
use crate::matrix::Matrix;

/// Most lattice points: the pairs of them are listed several times.
const MOST_POINTS: usize = 50_000;
/// Most simplices of a lift. The certificate needs about 0.5 kB for each.
const MOST_SIMPLICES: usize = if cfg!(target_pointer_width = "32") {
    4_000_000
} else {
    40_000_000
};
/// Rays for the last polytope in the first round. They double in every round.
const RAYS: u64 = 4_000;
/// The number of doublings.
const DOUBLINGS: u32 = 20;
/// The search after an inexact lift may take this many times the rays of the
/// last polytope.
const REPAIR: u64 = 16;
/// Polytopes up to this dimension are searched rather than projected with
/// misses.
const SEARCHED: usize = 4;
/// A direction may miss one in this many sums.
const MISSES: usize = 50;
/// Most linear forms for the start heights of the last polytope.
const FORMS: usize = 300;
/// Bound of the coordinates and facet normals.
const COORDINATE_LIMIT: i64 = 1 << 20;

type Keyed<T> = HashMap<u64, T, BuildHasherDefault<KeyHasher>>;
type Point = Vec<i64>;
/// The changes `x_j -= k x_i` of coordinates, as `(j, i, k)`.
type Steps = Vec<(usize, usize, i64)>;

/// A polytope with a subdivision, and how it is projected.
#[derive(Clone, Debug, Default)]
struct Level {
    points: Vec<Point>,
    omega: Vec<i64>,
    /// The directions of the polytope that may be tried.
    directions: Vec<Point>,
    /// Linear forms for start heights: at first the facet normals.
    forms: Vec<Point>,
    /// Every point's coordinate along the direction of the projection, and
    /// the points above every point of the next level in this order.
    along: Vec<i64>,
    above: Vec<Vec<u32>>,
    /// Whether the projection missed some sums.
    inexact: bool,
}

/// The search. It can be interrupted and goes on.
#[derive(Debug)]
pub struct Projection<'a> {
    points: &'a Matrix,
    facets: &'a [Facet],
    seed: u64,
    /// The polytope, and the least `omega` of every sum of two points: made
    /// first.
    top: Option<(Level, Keyed<i64>)>,
    /// Rounds begun: every one projects in another way.
    round: u32,
    /// The levels of this round and the search in the last one.
    last: Option<(Vec<Level>, Last)>,
    refused: usize,
    over: bool,
}

/// The search for a triangulation of the last polytope.
#[derive(Debug)]
struct Last {
    engine: super::Engine,
    descent: Option<Descent>,
    random: Random,
    /// Rays left in this round.
    rays: u64,
    starts: u32,
}

impl<'a> Projection<'a> {
    /// For the full-dimensional polytope with these `facets` whose lattice
    /// points are exactly `points`.
    pub fn new(points: &'a Matrix, facets: &'a [Facet], seed: u64) -> Self {
        let small = |x: &i64| (-COORDINATE_LIMIT..=COORDINATE_LIMIT).contains(x);
        let fits =
            points.values().iter().all(small) && facets.iter().all(|f| f.normal.iter().all(small));
        Self {
            points,
            facets,
            seed,
            top: None,
            round: 0,
            last: None,
            refused: 0,
            over: !fits || points.columns() < 2 || points.rows() > MOST_POINTS,
        }
    }

    /// Whether further calls of [`Self::advance`] are useless: no direction
    /// satisfies the conditions, the input is too large, a triangulation was
    /// found, or the certificate refused several.
    pub fn is_over(&self) -> bool {
        self.over
    }

    /// Goes on along at most `rays` rays in the last polytopes and until `stop`
    /// returns true. Without rays, only a last polytope that needs no search
    /// is lifted. The projections and the certificate have to fit into one
    /// call. The result is a regular unimodular
    /// triangulation, and a flag one as well if `quadratic`; that check takes
    /// a part of the time.
    pub fn advance(
        &mut self,
        quadratic: bool,
        mut rays: u64,
        stop: &mut dyn FnMut() -> bool,
    ) -> Option<Found> {
        while !self.over && !stop() {
            let top = match self.top.take() {
                Some(top) => top,
                None => top(self.points, self.facets, stop)?,
            };
            let made = match self.last.take() {
                Some(last) => Some(last),
                None => {
                    let random = Random(mix(self.seed ^ mix(u64::from(self.round))));
                    project(&top, self.round, random, stop)
                }
            };
            self.top = Some(top);
            let Some((levels, mut last)) = made else {
                // Other rounds have the same directions of the polytope or fewer.
                self.over = !stop();
                return None;
            };
            let solved = last.advance(&levels, &mut rays, stop);
            if solved == Pause::Limit && last.rays > 0 {
                self.last = Some((levels, last));
                return None;
            }
            if solved == Pause::Solved {
                let random = Random(mix(self.seed));
                let limit = (RAYS * REPAIR) << self.round.min(DOUBLINGS);
                let lifted = lift(&levels, &last.engine, random, rays.min(limit), stop);
                let lost = lifted.is_none();
                let found = lifted.and_then(|(simplices, heights)| {
                    self.certify(simplices, &heights, quadratic, stop)
                });
                if found.is_none() && stop() {
                    self.last = Some((levels, last));
                    return None;
                }
                self.refused += usize::from(!lost);
                self.over = found.is_some() || self.refused >= REFUSALS;
                if found.is_some() {
                    return found;
                }
                if lost && rays == 0 {
                    // Again with the rays of the next call.
                    self.last = Some((levels, last));
                    return None;
                }
            }
            self.round = self.round.saturating_add(1);
        }
        None
    }

    fn certify(
        &self,
        simplices: Vec<u32>,
        heights: &[Vec<i64>],
        quadratic: bool,
        stop: &mut dyn FnMut() -> bool,
    ) -> Option<Found> {
        let (points, facets) = (self.points, self.facets);
        if quadratic && !is_clique_complex(&simplices, points.rows(), points.columns() + 1, stop) {
            return None;
        }
        let heights = convex_triangulation(points, facets, &simplices, heights, stop).ok()??;
        Some(Found { simplices, heights })
    }
}

/// Whether the simplices, `width` labels each and no two the same, are all
/// maximal cliques of the graph of their edges. `false` also if `stop`
/// returned true.
fn is_clique_complex(
    simplices: &[u32],
    n: usize,
    width: usize,
    stop: &mut dyn FnMut() -> bool,
) -> bool {
    /// Cliques between two polls of `stop`.
    const POLL: usize = 1024;
    let mut graph = Graph::new(n);
    for simplex in simplices.chunks_exact(width) {
        for (i, &a) in simplex.iter().enumerate() {
            for &b in &simplex[..i] {
                graph.insert(a as usize, b as usize);
            }
        }
    }
    let mut count = 0;
    // The simplices are cliques, so as many cliques of their size, if there
    // are no others, are the simplices.
    let complete = cliques_of_large(&graph, &mut |clique| {
        count += 1;
        Ok(clique.len() == width && !(count % POLL == 0 && stop()))
    });
    matches!(complete, Ok(true)) && count * width == simplices.len()
}

/// The polytope itself with all directions, and the sums of two points.
/// `None` if `stop` returned true or the numbers are too large.
fn top(
    points: &Matrix,
    facets: &[Facet],
    stop: &mut dyn FnMut() -> bool,
) -> Option<(Level, Keyed<i64>)> {
    let points: Vec<Point> = points.iter_rows().map(<[i64]>::to_vec).collect();
    let forms: Vec<Point> = facets.iter().map(|f| f.normal.clone()).collect();
    let values: Vec<Vec<i64>> = points
        .iter()
        .map(|p| forms.iter().map(|a| dot(a, p)).collect())
        .collect();
    // A direction without two points on a common line would gain nothing.
    let mut directions = Vec::new();
    let mut known = HashSet::new();
    for (p, first) in values.iter().enumerate() {
        if stop() {
            return None;
        }
        for (q, second) in values[..p].iter().enumerate() {
            if first.iter().zip(second).all(|(x, y)| (x - y).abs() <= 1) {
                let w = positive(points[p].iter().zip(&points[q]).map(|(x, y)| x - y));
                if known.insert(w.clone()) {
                    directions.push(w);
                }
            }
        }
    }
    let omega = vec![0; points.len()];
    let sums = least_sums(&keys(&points)?, &omega, stop)?;
    let level = Level {
        points,
        omega,
        directions,
        forms,
        ..Level::default()
    };
    Some((level, sums))
}

/// Projects as often as possible. `None` if there is no direction, or if
/// `stop` returned true.
fn project(
    (top, sums): &(Level, Keyed<i64>),
    round: u32,
    mut random: Random,
    stop: &mut dyn FnMut() -> bool,
) -> Option<(Vec<Level>, Last)> {
    let mut levels = Vec::new();
    let mut level = top.clone();
    let mut sums = Some(sums);
    let mut own;
    while level.points[0].len() > 1 {
        let keys = keys(&level.points)?;
        let sums = match sums.take() {
            Some(sums) => sums,
            None => {
                own = least_sums(&keys, &level.omega, stop)?;
                &own
            }
        };
        let Some(next) = next_level(&mut level, &keys, sums, round, &mut random, stop) else {
            break;
        };
        levels.push(std::mem::replace(&mut level, next));
    }
    if levels.is_empty() || stop() {
        return None;
    }
    let engine = engine_of(&level, stop)?;
    levels.push(level);
    let last = Last {
        engine,
        descent: None,
        random,
        rays: RAYS << round.min(DOUBLINGS),
        starts: 0,
    };
    Some((levels, last))
}

/// The image of `level` along the first direction that passes the test, those
/// with the smallest image first; later rounds deviate from this order.
fn next_level(
    level: &mut Level,
    keys: &[u64],
    sums: &Keyed<i64>,
    round: u32,
    random: &mut Random,
    stop: &mut dyn FnMut() -> bool,
) -> Option<Level> {
    let known: HashSet<u64, BuildHasherDefault<KeyHasher>> = keys.iter().copied().collect();
    let places = places(&level.points)?;
    let mut order: Vec<(usize, usize)> = Vec::new();
    for (i, w) in level.directions.iter().enumerate() {
        // The image has one point less for every two neighbours along `w`.
        let step = places
            .iter()
            .zip(w)
            .fold(0u64, |sum, (&(_, _, place), &x)| {
                sum.wrapping_add(place.wrapping_mul(x as u64))
            });
        let inside = |p: &Point| {
            let mut both = p.iter().zip(w).zip(&places);
            both.all(|((x, y), &(low, high, _))| (low..=high).contains(&(x + y)))
        };
        let pairs = level.points.iter().zip(keys);
        let pairs = pairs.filter(|(p, key)| inside(p) && known.contains(&key.wrapping_add(step)));
        let size = level.points.len() - pairs.count();
        let noise = random.below(20 * round.min(10) as usize + 1);
        order.push((size * (100 + noise), i));
    }
    order.sort_unstable();
    let mut best: Option<(usize, usize)> = None;
    for (_, i) in order {
        if stop() {
            return None;
        }
        let Some((next, along)) = image(level, i) else {
            continue;
        };
        match misses(level, &next, keys, sums, stop) {
            Some(0) => return Some(take(level, next, along, false)),
            Some(some) if best.is_none_or(|(least, _)| some < least) => best = Some((some, i)),
            _ => {}
        }
    }
    let (least, i) = best?;
    let low = level.points[0].len() <= SEARCHED;
    if low || round % 2 == 1 || least > sums.len() / MISSES {
        return None;
    }
    let (next, along) = image(level, i)?;
    Some(take(level, next, along, true))
}

/// Stores a projection in `level`; the result is the next one.
fn take(level: &mut Level, mut next: Level, along: Vec<i64>, inexact: bool) -> Level {
    level.along = along;
    level.above = std::mem::take(&mut next.above);
    level.inexact = inexact;
    next
}

/// The image of `level` along its direction `i`, with the points above every
/// point in `above` for the moment, and the coordinate along the direction.
fn image(level: &Level, i: usize) -> Option<(Level, Vec<i64>)> {
    let (steps, axis) = straighten(&level.directions[i])?;
    let mut next = Level::default();
    let mut along = Vec::with_capacity(level.points.len());
    let mut numbers: HashMap<Point, usize> = HashMap::new();
    for (p, x) in (0u32..).zip(&level.points) {
        let mut x = x.clone();
        for &(j, i, k) in &steps {
            x[j] = x[j].checked_sub(k.checked_mul(x[i])?)?;
        }
        along.push(x.remove(axis));
        let number = *numbers.entry(x).or_insert_with_key(|x| {
            next.points.push(x.clone());
            next.above.push(Vec::new());
            next.points.len() - 1
        });
        next.above[number].push(p);
    }
    let mut slopes: Vec<i64> = Vec::new();
    for fibre in &mut next.above {
        fibre.sort_unstable_by_key(|&p| along[p as usize]);
        for pair in fibre.windows(2) {
            let (a, b) = (pair[0] as usize, pair[1] as usize);
            if along[b] - along[a] != 1 {
                return None;
            }
            let slope = level.omega[b].checked_sub(level.omega[a])?;
            if let Err(place) = slopes.binary_search(&slope) {
                slopes.insert(place, slope);
            }
        }
    }
    let (first, last) = (*slopes.first()?, *slopes.last()?);
    let mut between: Vec<i64> = slopes.windows(2).map(|s| s[0] + s[1]).collect();
    between.extend([2 * first - 1, 2 * last + 1]);
    let value = |fibre: &Vec<u32>, s: i64| {
        let mut least = i64::MAX;
        for &p in fibre {
            let shift = s.checked_mul(along[p as usize])?;
            least = least.min(level.omega[p as usize].checked_mul(2)?.checked_sub(shift)?);
        }
        Some(least)
    };
    for fibre in &next.above {
        let sum = between
            .iter()
            .try_fold(0i64, |sum, &s| sum.checked_add(value(fibre, s)?))?;
        // Room for the sums of these.
        next.omega.push((sum.abs() < 1 << 56).then_some(sum)?);
    }
    let low = next.omega.iter().copied().min()?;
    let divisor = next.omega.iter().fold(0, |g, x| gcd(g, x - low)).max(1);
    for x in &mut next.omega {
        *x = (*x - low) / divisor;
    }
    // Directions map like points, linear forms inversely; those that vanish on
    // the direction are forms on the image.
    let mut known = HashSet::new();
    for w in &level.directions {
        let mut w = w.clone();
        for &(j, i, k) in &steps {
            w[j] = w[j].checked_sub(k.checked_mul(w[i])?)?;
        }
        w.remove(axis);
        let w = positive(w.into_iter());
        if w.iter().any(|&x| x != 0) && known.insert(w.clone()) {
            next.directions.push(w);
        }
    }
    let mut forms = level.forms.clone();
    for form in &mut forms {
        for &(j, i, k) in &steps {
            form[i] = form[i].checked_add(k.checked_mul(form[j])?)?;
        }
    }
    known.clear();
    'forms: for (n, form) in forms.iter().enumerate() {
        for other in std::iter::once(None).chain(forms[..n].iter().map(Some)) {
            let mut sum = match other {
                None => form.clone(),
                Some(other) if form[axis] != 0 && form[axis].abs() == other[axis].abs() => {
                    let sign = -form[axis] / other[axis];
                    form.iter().zip(other).map(|(x, y)| x + sign * y).collect()
                }
                Some(_) => continue,
            };
            if sum.remove(axis) != 0 {
                continue;
            }
            let sum = positive(sum.into_iter());
            if next.forms.len() == FORMS {
                break 'forms;
            }
            if sum.iter().any(|&x| x != 0) && known.insert(sum.clone()) {
                next.forms.push(sum);
            }
        }
    }
    Some((next, along))
}

/// How many sums of two points of the level, with their least `omega`, are not
/// those of two points above a pair of least `omega` of the image. `None` if
/// `stop` returned true or the numbers are too large.
fn misses(
    level: &Level,
    next: &Level,
    above: &[u64],
    sums: &Keyed<i64>,
    stop: &mut dyn FnMut() -> bool,
) -> Option<usize> {
    let keys = keys(&next.points)?;
    let mut pairs: Keyed<(i64, usize, usize)> = Keyed::default();
    for a in 0..keys.len() {
        if stop() {
            return None;
        }
        for b in 0..=a {
            let pair = (next.omega[a] + next.omega[b], a, b);
            let least = pairs.entry(keys[a] + keys[b]).or_insert(pair);
            *least = pair.min(*least);
        }
    }
    let mut hit = 0;
    for &(_, a, b) in pairs.values() {
        let (first, second) = (&next.above[a], &next.above[b]);
        for s in 0..first.len() + second.len() - 1 {
            let (mut least, mut key) = (i64::MAX, 0);
            for t in s.saturating_sub(second.len() - 1)..=s.min(first.len() - 1) {
                let (p, q) = (first[t] as usize, second[s - t] as usize);
                least = least.min(level.omega[p] + level.omega[q]);
                key = above[p] + above[q];
            }
            hit += usize::from(sums.get(&key) == Some(&least));
        }
    }
    sums.len().checked_sub(hit)
}

impl Last {
    /// Goes on with the search in the last of the `levels`.
    fn advance(
        &mut self,
        levels: &[Level],
        rays: &mut u64,
        stop: &mut dyn FnMut() -> bool,
    ) -> Pause {
        let Some(level) = levels.last() else {
            return Pause::Stuck;
        };
        loop {
            if self.descent.is_none() {
                if self.starts >= 20 && self.engine.ties > 0 {
                    return Pause::Stuck;
                }
                let Some(heights) = start(level, self.starts, &mut self.random) else {
                    return Pause::Stuck;
                };
                self.starts += 1;
                self.engine.reset(&heights);
                if self.engine.ties > 0 && self.starts < 20 {
                    continue;
                }
                self.descent = Some(Descent::new(&self.engine, u64::MAX));
            }
            let Some(descent) = &mut self.descent else {
                continue;
            };
            let given = self.rays.min(*rays);
            let mut left = given;
            let pause = descend(&mut self.engine, descent, &mut self.random, &mut left, stop);
            self.rays -= given - left;
            *rays -= given - left;
            match pause {
                Pause::Stuck => self.descent = None,
                pause => return pause,
            }
        }
    }
}

/// Start heights: a sum of weighted squares of the forms, in turn with the
/// squared norm, plus a small random number.
fn start(level: &Level, starts: u32, random: &mut Random) -> Option<Vec<i64>> {
    let places = places(&level.points)?;
    let weights: Vec<i64> = level
        .forms
        .iter()
        .map(|_| 1 + random.below(8) as i64)
        .collect();
    let heights = level.points.iter().map(|p| {
        let x: Point = p
            .iter()
            .zip(&places)
            .map(|(x, place)| x - place.0)
            .collect();
        let mut sum = 0i64;
        if starts % 2 == 1 || level.forms.is_empty() {
            for y in x {
                sum = sum.checked_add(y.checked_mul(y)?)?;
            }
        } else {
            for (form, &weight) in level.forms.iter().zip(&weights) {
                let mut value = 0i64;
                for (&a, &y) in form.iter().zip(&x) {
                    value = value.checked_add(a.checked_mul(y)?)?;
                }
                sum = sum.checked_add(value.checked_mul(value)?.checked_mul(weight)?)?;
            }
        }
        let height = sum
            .checked_mul(1 << 12)?
            .checked_add(random.below(1 << 10) as i64)?;
        (height < super::START_LIMIT).then_some(height)
    });
    heights.collect()
}

/// The simplices of the first level, sorted, and the heights by which they are
/// a regular triangulation, the most important ones first. `None` if the last
/// level is not triangulated, there are too many simplices, `stop` returned
/// true, or an inexact lift is not repaired along `rays` rays.
fn lift(
    levels: &[Level],
    engine: &super::Engine,
    mut random: Random,
    mut rays: u64,
    stop: &mut dyn FnMut() -> bool,
) -> Option<(Vec<u32>, Vec<Vec<i64>>)> {
    let mut width = levels.last()?.points[0].len() + 1;
    let mut simplices = clique_simplices(&graph(engine), width, stop)?;
    let mut heights = vec![engine.heights.clone()];
    for pair in levels.windows(2).rev() {
        let (level, next) = (&pair[0], &pair[1]);
        heights.insert(0, next.omega.clone());
        let mut image = vec![0; level.points.len()];
        for (q, fibre) in level.above.iter().enumerate() {
            for &p in fibre {
                image[p as usize] = q;
            }
        }
        for heights in &mut heights {
            *heights = image.iter().map(|&q| heights[q]).collect();
        }
        let low = level.along.iter().copied().min()?;
        let own = level.along.iter().map(|t| {
            let square = t.checked_sub(low)?.checked_pow(2)?;
            square
                .checked_mul(1 << 24)?
                .checked_add(random.below(1 << 23) as i64)
        });
        let own = own.collect::<Option<Vec<i64>>>()?;
        let long = |q: &u32| level.above[*q as usize].len() - 1;
        let count = simplices.iter().map(long).sum::<usize>();
        if count > MOST_SIMPLICES || stop() {
            return None;
        }
        let mut lifted = Vec::with_capacity(count * (width + 1));
        let mut steps = Vec::new();
        for simplex in simplices.chunks_exact(width) {
            let mut at: Vec<u32> = Vec::with_capacity(width);
            steps.clear();
            for (i, &q) in simplex.iter().enumerate() {
                let fibre = &level.above[q as usize];
                at.push(fibre[0]);
                for step in fibre.windows(2) {
                    let (p, q) = (step[0] as usize, step[1] as usize);
                    steps.push((level.omega[q] - level.omega[p], own[q] - own[p], i, step[1]));
                }
            }
            steps.sort_unstable();
            for &(_, _, i, p) in &steps {
                lifted.extend_from_slice(&at);
                lifted.push(p);
                at[i] = p;
            }
        }
        heights.push(own);
        simplices = lifted;
        width += 1;
        if level.inexact {
            let mut engine = engine_of(level, stop)?;
            engine.reset(&pack(&heights)?);
            let mut descent = Descent::new(&engine, u64::MAX);
            if descend(&mut engine, &mut descent, &mut random, &mut rays, stop) != Pause::Solved {
                return None;
            }
            simplices = clique_simplices(&graph(&engine), width, stop)?;
            heights = vec![engine.heights];
        }
    }
    for simplex in simplices.chunks_exact_mut(width) {
        simplex.sort_unstable();
    }
    let mut sorted: Vec<&[u32]> = simplices.chunks_exact(width).collect();
    sorted.sort_unstable();
    Some((sorted.concat(), heights))
}

/// The least pairs of an engine.
fn graph(engine: &super::Engine) -> Graph {
    let mut graph = Graph::new(engine.n);
    for &least in &engine.least {
        let (a, b) = engine.pair(least as usize);
        if a != b {
            graph.insert(a, b);
        }
    }
    graph
}

/// An engine for triangulations that refine the subdivision of the level.
/// `None` if `stop` returned true or there are too many points.
fn engine_of(level: &Level, stop: &mut dyn FnMut() -> bool) -> Option<super::Engine> {
    if level.points.len() > super::MOST_POINTS {
        return None;
    }
    let points = Matrix::new(level.points[0].len(), level.points.concat()).ok()?;
    let mut tables = Tables::refining(&points, Some(&level.omega))?;
    tables.fill(stop).then(|| tables.engine())
}

/// One height per point that orders the sums of two points like the heights of
/// [`lift`], but for the lower bits of the random numbers.
fn pack(heights: &[Vec<i64>]) -> Option<Vec<i64>> {
    let mut packed = vec![0i64; heights.first()?.len()];
    for (k, level) in heights.iter().enumerate() {
        // The second half are squares with random numbers.
        let shift = if k > heights.len() / 2 { 14 } else { 0 };
        let low = *level.iter().min()?;
        let range = level.iter().max()?.checked_sub(low)? >> shift;
        let base = range.checked_mul(2)?.checked_add(1)?;
        for (sum, height) in packed.iter_mut().zip(level) {
            *sum = sum
                .checked_mul(base)?
                .checked_add((height - low) >> shift)?;
        }
    }
    let fits = packed.iter().all(|&x| x < super::START_LIMIT);
    fits.then_some(packed)
}

/// Coordinates in which `w` is a basis vector: the changes `x_j -= k x_i`,
/// and the index of `w`. `None` if it is not primitive.
fn straighten(w: &[i64]) -> Option<(Steps, usize)> {
    let mut w = w.to_vec();
    let mut steps = Vec::new();
    loop {
        let nonzero = (0..w.len()).filter(|&i| w[i] != 0);
        let i = nonzero.min_by_key(|&i| w[i].abs())?;
        if w.iter().enumerate().all(|(j, &x)| j == i || x == 0) {
            return (w[i].abs() == 1).then_some((steps, i));
        }
        for j in 0..w.len() {
            let k = w[j] / w[i];
            if j != i && k != 0 {
                w[j] -= k * w[i];
                steps.push((j, i, k));
            }
        }
    }
}

/// The least and largest value of every coordinate, and its factor in
/// [`keys`].
fn places(points: &[Point]) -> Option<Vec<(i64, i64, u64)>> {
    let mut place = 1u64;
    (0..points.first()?.len())
        .map(|j| {
            let low = points.iter().map(|p| p[j]).min()?;
            let high = points.iter().map(|p| p[j]).max()?;
            let this = place;
            let spread = u64::try_from(high.checked_sub(low)?).ok()?;
            // Every sum of three keys is below the next place.
            place = place.checked_mul(spread.checked_mul(3)?.checked_add(1)?)?;
            Some((low, high, this))
        })
        .collect()
}

/// Additive keys of the points: equal sums of two keys, equal sums of points.
fn keys(points: &[Point]) -> Option<Vec<u64>> {
    let places = places(points)?;
    let key = |p: &Point| {
        let digits = p.iter().zip(&places);
        digits
            .map(|(x, &(low, _, place))| (x - low) as u64 * place)
            .sum()
    };
    Some(points.iter().map(key).collect())
}

/// The least sum of `omega` for every sum of two points.
fn least_sums(keys: &[u64], omega: &[i64], stop: &mut dyn FnMut() -> bool) -> Option<Keyed<i64>> {
    let mut sums: Keyed<i64> = Keyed::default();
    for a in 0..keys.len() {
        if stop() {
            return None;
        }
        for b in 0..=a {
            let sum = omega[a] + omega[b];
            let least = sums.entry(keys[a] + keys[b]).or_insert(sum);
            *least = sum.min(*least);
        }
    }
    Some(sums)
}

fn dot(a: &[i64], b: &[i64]) -> i64 {
    // At most `COORDINATE_LIMIT^2` times the dimension.
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The vector or its negative, with the first nonzero entry positive.
fn positive(w: impl Iterator<Item = i64>) -> Point {
    let mut w: Point = w.collect();
    if w.iter().find(|&&x| x != 0).is_some_and(|&x| x < 0) {
        for x in &mut w {
            *x = -*x;
        }
    }
    w
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

#[cfg(test)]
mod tests;
