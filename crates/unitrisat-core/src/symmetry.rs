//! Bounded, exact discovery of some affine lattice symmetries.
//!
//! Only coordinate reflections, signed exchanges of two coordinates, and
//! central reflection of the bounding box are tried. This is deliberately
//! incomplete, particularly after a lattice projection changes coordinates.
//! Every retained transformation is checked on the entire point set and
//! candidate simplex set. Its linear part is a signed permutation matrix,
//! so it preserves the lattice, intersections, volumes, flagness and regularity.

use crate::matrix::Matrix;
use std::collections::{BTreeSet, HashMap};

const MAX_INPUT_ENTRIES: usize = 1_000_000;
const MAX_MAPPING_STEPS: usize = 4_000_000;
const MAX_CANDIDATES: usize = 256;
const MAX_SYMMETRIES: usize = 32;
const MAX_COMPARISONS: usize = 16_384;
const MAX_PREFIX: usize = 4_096;

/// Invalid input to [`detect`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, thiserror::Error)]
pub enum SymmetryError {
    /// Labels must describe whole, nonempty simplices.
    #[error("{labels} labels do not describe simplices of width {width}")]
    Shape {
        /// Supplied labels.
        labels: usize,
        /// Vertices per simplex.
        width: usize,
    },
    /// A label does not name a point.
    #[error("simplex vertex {0} does not name a lattice point")]
    Point(u32),
    /// A simplex repeats a vertex.
    #[error("simplex repeats vertex {0}")]
    RepeatedPoint(u32),
    /// Point rows must be distinct.
    #[error("lattice point rows are not distinct")]
    DuplicatePoint,
    /// Candidate simplices must be distinct as vertex sets.
    #[error("candidate simplices are not distinct")]
    DuplicateSimplex,
    /// The simplex index does not fit the SAT variable range.
    #[error("{0} simplices exceed the SAT variable limit")]
    TooManySimplices(usize),
}

/// Verified transformations, represented by bounded lexicographic prefixes.
///
/// These constraints retain every orbit's lexicographically least simplex
/// assignment, but need not retain exactly one assignment per orbit. Resource
/// limits safely weaken the reduction; a limit can produce an empty result.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Symmetries {
    pub(crate) simplices: u32,
    pub(crate) comparisons: Vec<Vec<(u32, u32)>>,
}

impl Symmetries {
    /// Number of distinct, useful transformation prefixes discovered.
    pub fn len(&self) -> usize {
        self.comparisons.len()
    }

    /// Whether discovery produced no symmetry constraints.
    pub fn is_empty(&self) -> bool {
        self.comparisons.is_empty()
    }
}

#[derive(Clone, Copy)]
enum Transform {
    Central,
    Reflect(usize),
    Exchange(usize, usize, bool, bool),
}

impl Transform {
    fn source(self, axis: usize) -> (usize, bool) {
        match self {
            Self::Central => (axis, true),
            Self::Reflect(a) => (axis, axis == a),
            Self::Exchange(a, b, reflect_a, _) if axis == a => (b, reflect_a),
            Self::Exchange(a, b, _, reflect_b) if axis == b => (a, reflect_b),
            _ => (axis, false),
        }
    }
}

/// Finds a bounded collection of exact affine symmetries of `points` and
/// `labels`. Each simplex has `width` distinct vertex labels. Vertex order
/// within a simplex is immaterial. All point rows and simplices must be distinct.
///
/// Discovery allocates lookup tables only for at most 1,000,000 coordinate
/// and label entries and attempts at most 256 transformations with at most
/// 4,000,000 mapped entries in total. It retains at most 32 prefixes, each
/// with at most 4,096 nonfixed comparisons, and at most 16,384 comparisons
/// overall. Larger inputs return no constraints after basic shape/range
/// validation; duplicate checks are only performed within the discovery budget.
/// The limits affect speed and strength, never satisfiability.
pub fn detect(points: &Matrix, labels: &[u32], width: usize) -> Result<Symmetries, SymmetryError> {
    if width == 0 || labels.len().checked_rem(width) != Some(0) {
        return Err(SymmetryError::Shape {
            labels: labels.len(),
            width,
        });
    }
    let count = labels.len().checked_div(width).unwrap_or(0);
    let simplices = u32::try_from(count)
        .ok()
        .filter(|&n| n <= crate::solve::MAX_VARIABLES)
        .ok_or(SymmetryError::TooManySimplices(count))?;
    for &label in labels {
        if label as usize >= points.rows() {
            return Err(SymmetryError::Point(label));
        }
    }
    let mut result = Symmetries {
        simplices,
        comparisons: Vec::new(),
    };
    let entries = points.values().len().saturating_add(labels.len());
    if entries > MAX_INPUT_ENTRIES || labels.is_empty() {
        return Ok(result);
    }
    let point_lookup: HashMap<&[i64], u32> = points.iter_rows().zip(0_u32..).collect();
    if point_lookup.len() != points.rows() {
        return Err(SymmetryError::DuplicatePoint);
    }
    let mut simplex_lookup = HashMap::with_capacity(count);
    for (vertices, simplex) in labels.chunks_exact(width).zip(0_u32..) {
        let mut key = vertices.to_vec();
        key.sort_unstable();
        if let Some(pair) = key.windows(2).find(|pair| pair.first() == pair.last()) {
            return Err(SymmetryError::RepeatedPoint(
                pair.first().copied().unwrap_or(0),
            ));
        }
        if simplex_lookup.insert(key, simplex).is_some() {
            return Err(SymmetryError::DuplicateSimplex);
        }
    }
    let mut bounds = vec![(i64::MAX, i64::MIN); points.columns()];
    for row in points.iter_rows() {
        for ((min, max), &x) in bounds.iter_mut().zip(row) {
            *min = (*min).min(x);
            *max = (*max).max(x);
        }
    }
    let axes = 0..points.columns();
    let exchanges = axes.clone().flat_map(|a| {
        (a.saturating_add(1)..points.columns()).flat_map(move |b| {
            [(false, false), (true, false), (false, true), (true, true)]
                .into_iter()
                .map(move |(ra, rb)| Transform::Exchange(a, b, ra, rb))
        })
    });
    let candidates = std::iter::once(Transform::Central)
        .chain(axes.map(Transform::Reflect))
        .chain(exchanges);
    let attempts = MAX_MAPPING_STEPS
        .checked_div(entries)
        .unwrap_or(0)
        .min(MAX_CANDIDATES);
    let mut remaining = MAX_COMPARISONS;
    let mut distinct = BTreeSet::new();
    for transform in candidates.take(attempts) {
        let Some(comparisons) = verify(
            points,
            labels,
            width,
            &bounds,
            &point_lookup,
            &simplex_lookup,
            transform,
            remaining.min(MAX_PREFIX),
        ) else {
            continue;
        };
        if comparisons.is_empty() || !distinct.insert(comparisons.clone()) {
            continue;
        }
        remaining = remaining.saturating_sub(comparisons.len());
        result.comparisons.push(comparisons);
        if result.len() == MAX_SYMMETRIES || remaining == 0 {
            break;
        }
    }
    Ok(result)
}

/// Signed permutations are injective; mapping every element back into each
/// finite set establishes bijectivity without storing a second full image set.
#[allow(clippy::too_many_arguments)]
fn verify(
    points: &Matrix,
    labels: &[u32],
    width: usize,
    bounds: &[(i64, i64)],
    point_lookup: &HashMap<&[i64], u32>,
    simplex_lookup: &HashMap<Vec<u32>, u32>,
    transform: Transform,
    prefix_limit: usize,
) -> Option<Vec<(u32, u32)>> {
    let mut point_map = Vec::with_capacity(points.rows());
    let mut image = Vec::with_capacity(points.columns());
    for row in points.iter_rows() {
        image.clear();
        for (axis, &(target_min, _)) in bounds.iter().enumerate() {
            let (source, negative) = transform.source(axis);
            let &(source_min, source_max) = bounds.get(source)?;
            let coordinate = i128::from(*row.get(source)?);
            // The sum/difference of three i64 values fits i128, including
            // reflection of bounding boxes containing i64::MIN or MAX.
            let shifted = if negative {
                i128::from(target_min)
                    .checked_add(i128::from(source_max))?
                    .checked_sub(coordinate)?
            } else {
                i128::from(target_min)
                    .checked_sub(i128::from(source_min))?
                    .checked_add(coordinate)?
            };
            image.push(i64::try_from(shifted).ok()?);
        }
        point_map.push(*point_lookup.get(image.as_slice())?);
    }
    let mut comparisons = Vec::new();
    let mut simplex_image = Vec::with_capacity(width);
    for (vertices, simplex) in labels.chunks_exact(width).zip(0_u32..) {
        simplex_image.clear();
        for &vertex in vertices {
            simplex_image.push(*point_map.get(vertex as usize)?);
        }
        simplex_image.sort_unstable();
        let &mapped = simplex_lookup.get(simplex_image.as_slice())?;
        if simplex != mapped && comparisons.len() < prefix_limit {
            comparisons.push((simplex, mapped));
        }
    }
    Some(comparisons)
}

#[cfg(test)]
mod tests;
