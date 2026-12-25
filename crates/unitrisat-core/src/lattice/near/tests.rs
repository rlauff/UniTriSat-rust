use super::*;
use crate::{
    families, hull,
    lattice::{Restriction, lattice_points, simplices},
};
use proptest::prelude::*;
use std::sync::atomic::{AtomicUsize, Ordering};

const ALWAYS: &(dyn Fn() -> bool + Sync) = &|| false;

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

fn lattice(vertices: &Matrix) -> (Matrix, Vec<Facet>) {
    let facets = hull::facets(vertices).unwrap();
    (lattice_points(vertices, &facets).unwrap(), facets)
}

/// The length of an edge from its definition.
fn length(facets: &[Facet], p: &[i64], q: &[i64]) -> i128 {
    facets
        .iter()
        .map(|facet| {
            let value: i128 = (facet.normal.iter().zip(p).zip(q))
                .map(|((&a, &x), &y)| i128::from(a) * (i128::from(y) - i128::from(x)))
                .sum();
            value * value
        })
        .sum()
}

/// `Near::simplices` by filtering all unimodular simplices.
fn filtered(points: &Matrix, facets: &[Facet], edges: usize) -> NearSimplices {
    let rows: Vec<&[i64]> = points.iter_rows().collect();
    let mut lengths = Vec::new();
    for (i, p) in rows.iter().enumerate() {
        for q in &rows[i + 1..] {
            if primitive(p, q) {
                lengths.push(length(facets, p, q));
            }
        }
    }
    lengths.sort_unstable();
    let radius = lengths.get(edges - 1).copied().unwrap_or(i128::MAX);
    let short = |s: &&[u32]| {
        s.iter().all(|&a| {
            s.iter()
                .all(|&b| length(facets, rows[a as usize], rows[b as usize]) <= radius)
        })
    };
    let all = simplices(points, Restriction::Unimodular).unwrap();
    let used = lengths.iter().filter(|&&l| l <= radius).count();
    NearSimplices {
        labels: all
            .chunks_exact(points.columns() + 1)
            .filter(short)
            .flatten()
            .copied()
            .collect(),
        edges: used,
        complete: used == lengths.len(),
    }
}

/// Compares with the filtered complete list for several numbers of edges.
fn check(vertices: &Matrix) {
    let (points, facets) = lattice(vertices);
    let near = Near::new(&points, &facets).unwrap();
    let all = near.simplices(usize::MAX, ALWAYS).unwrap().unwrap();
    assert!(all.complete);
    assert_eq!(
        all.labels,
        simplices(&points, Restriction::Unimodular).unwrap()
    );
    let mut edges = 1;
    loop {
        let found = near.simplices(edges, ALWAYS).unwrap().unwrap();
        assert_eq!(found, filtered(&points, &facets, edges), "{edges} edges");
        if found.complete {
            assert_eq!(found, all);
            return;
        }
        assert!(found.edges >= edges);
        edges = found.edges + 1 + found.edges / 2;
    }
}

#[test]
fn matches_the_filtered_complete_list_on_fixtures() {
    for d in 1..=4 {
        check(&families::hypercube(d).unwrap());
    }
    for (d, scale) in [(1, 5), (2, 4), (3, 3), (4, 2), (5, 2)] {
        check(&families::scaled_simplex(d, scale).unwrap());
    }
    for d in 2..=5 {
        check(&families::cross_polytope(d).unwrap());
    }
    // A segment pair product, a thin triangle and an empty Reeve
    // tetrahedron, which has no unimodular simplex.
    check(&matrix(2, &[0, 0, 7, 0, 0, 1, 7, 1]));
    check(&matrix(2, &[0, 0, 5, 1, 13, 4]));
    check(&matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]));
}

#[test]
fn supports_the_largest_dimension() {
    let (points, facets) = lattice(&families::scaled_simplex(10, 1).unwrap());
    let near = Near::new(&points, &facets).unwrap();
    let all = near.simplices(1, ALWAYS).unwrap().unwrap();
    assert_eq!(all.labels, (0..11).collect::<Vec<u32>>());
    assert!(all.complete, "all edges of the simplex have one length");
}

#[test]
fn does_not_depend_on_lattice_coordinates_or_threads() {
    let (points, facets) = lattice(&families::scaled_simplex(3, 4).unwrap());
    let expected = Near::new(&points, &facets)
        .unwrap()
        .simplices(120, ALWAYS)
        .unwrap()
        .unwrap();
    assert!(!expected.complete && !expected.labels.is_empty());
    // The shear (x, y, z) -> (x + 9 y - 40 z, y + 7 z, z), points in the
    // same order.
    let shear = |p: &[i64]| vec![p[0] + 9 * p[1] - 40 * p[2], p[1] + 7 * p[2], p[2]];
    let sheared = matrix(3, &points.iter_rows().flat_map(shear).collect::<Vec<i64>>());
    let facets = hull::facets(&sheared).unwrap();
    let near = Near::new(&sheared, &facets).unwrap();
    for threads in [1, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let found = pool.install(|| near.simplices(120, ALWAYS));
        assert_eq!(found.unwrap().unwrap(), expected);
    }
}

#[test]
fn interruptions_end_every_stage() {
    let (points, facets) = lattice(&families::scaled_simplex(3, 3).unwrap());
    let near = Near::new(&points, &facets).unwrap();
    let calls = AtomicUsize::new(0);
    let count = || {
        calls.fetch_add(1, Ordering::SeqCst);
        false
    };
    let full = near.simplices(60, &count).unwrap();
    assert!(full.is_some());
    let total = calls.load(Ordering::SeqCst);
    // Two passes over the points, and more than once per point of the walk.
    assert!(total > 3 * points.rows());
    for stop in [0, 1, points.rows() + 1, 2 * points.rows() + 1, total - 1] {
        let calls = AtomicUsize::new(0);
        let interrupted = || calls.fetch_add(1, Ordering::SeqCst) >= stop;
        assert_eq!(near.simplices(60, &interrupted).unwrap(), None, "{stop}");
    }
}

#[test]
fn coordinates_out_of_range_are_an_error() {
    let big = 1_i64 << 40;
    // A unimodular triangle far from round, and one at the edge of i64.
    for points in [
        matrix(2, &[0, 0, 1, 0, big, 1]),
        matrix(2, &[i64::MIN, 0, i64::MAX, 0, 0, 1]),
    ] {
        let facets = [Facet {
            normal: vec![1, -big],
            bound: 1,
        }];
        assert_eq!(Near::new(&points, &facets).err(), Some(NearError::Overflow));
    }
    let short = [Facet {
        normal: vec![1],
        bound: 1,
    }];
    assert_eq!(
        Near::new(&matrix(2, &[0, 0, 1, 0, 0, 1]), &short).err(),
        Some(NearError::Dimension {
            expected: 2,
            found: 1
        })
    );
    // The walk checks its own arithmetic.
    let mut basis = vec![i64::MAX, 0, 0, 1];
    assert!(vanish(&mut basis, &[2, 1], &[0, 0]).is_err());
}

#[test]
fn shortest_keeps_an_order_statistic() {
    let lengths = [9_i64, 1, 8, 2, 2, 7, 3, 3, 3, 0];
    let mut sorted = lengths;
    sorted.sort_unstable();
    for keep in 1..=12 {
        let mut parts = [Shortest::new(keep), Shortest::new(keep)];
        for (i, &length) in lengths.iter().enumerate() {
            if length < parts[i % 2].bound {
                parts[i % 2].push(length);
            }
        }
        let [a, b] = parts;
        let expected = sorted.get(keep - 1).copied().unwrap_or(i64::MAX);
        assert_eq!(a.merge(b).radius(), expected, "{keep}");
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn matches_the_filtered_complete_list(
        d in 2_usize..=4,
        values in prop::collection::vec(-2_i64..=2, 28),
    ) {
        let vertices = matrix(d, &values[..7 * d]);
        prop_assume!(super::super::affine_rank(&vertices) == d);
        check(&vertices);
    }
}
