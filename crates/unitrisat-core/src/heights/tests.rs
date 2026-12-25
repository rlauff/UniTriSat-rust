use super::*;
use crate::{families, hull, lattice};

fn polytope(vertices: &Matrix) -> (Matrix, Vec<Facet>) {
    let facets = hull::facets(vertices).unwrap();
    let points = lattice::lattice_points(vertices, &facets).unwrap();
    (points, facets)
}

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

#[test]
fn finds_and_certifies() {
    for (vertices, volume) in [
        (families::hypercube(3).unwrap(), 6),
        (families::hypercube(4).unwrap(), 24),
        (families::scaled_simplex(3, 4).unwrap(), 64),
        (families::cross_polytope(4).unwrap(), 16),
        (matrix(1, &[-2, 3]), 5),
    ] {
        let (points, facets) = polytope(&vertices);
        for seed in 0..3 {
            let found = search(&points, &facets, 100_000, seed, &mut || false).unwrap();
            let width = points.columns() + 1;
            assert_eq!(found.simplices.len(), volume * width);
            assert_eq!(found.heights.len(), points.rows());
            // The heights alone give the same triangulation.
            let heights: Vec<i64> = found.heights.iter().map(|h| h.to_i64().unwrap()).collect();
            let again = certify(&points, &facets, &heights, &mut || false);
            assert_eq!(again, Some(found));
        }
    }
}

#[test]
fn excess_zero_alone_is_refused() {
    // An empty tetrahedron of volume 2: every fibre has one element.
    let (points, facets) = polytope(&matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]));
    assert!(candidate(&points, 10, 1, &mut || false).is_some());
    assert_eq!(search(&points, &facets, 1000, 1, &mut || false), None);
}

#[test]
fn certificate_refuses_ties_and_missing_faces() {
    let (points, facets) = polytope(&families::hypercube(2).unwrap());
    assert_eq!(certify(&points, &facets, &[0; 4], &mut || false), None);
    assert!(certify(&points, &facets, &[0, 0, 0, 1], &mut || false).is_some());
    assert_eq!(certify(&points, &facets, &[0, 0, 0], &mut || false), None);
    // A stop is no answer.
    let stopped = certify(&points, &facets, &[0, 0, 0, 1], &mut || true);
    assert_eq!(stopped, None);
    // The only unimodular triangulation of this triangle joins the interior
    // point to the vertices. It is regular, but the boundary is an empty
    // triangle.
    let (points, facets) = polytope(&matrix(2, &[0, 0, 2, 1, 1, 2]));
    let heights: Vec<i64> = points
        .iter_rows()
        .map(|p| i64::from(p != [1, 1].as_slice()))
        .collect();
    assert_eq!(certify(&points, &facets, &heights, &mut || false), None);
    assert_eq!(search(&points, &facets, 1000, 1, &mut || false), None);
}

#[test]
fn limits_end_the_search() {
    let (points, facets) = polytope(&families::hypercube(4).unwrap());
    assert_eq!(search(&points, &facets, 1000, 1, &mut || true), None);
    // No quadratic triangulation, so every ray is spent.
    let (points, facets) = polytope(&matrix(2, &[0, 0, 2, 1, 1, 2]));
    let mut polls = 0u64;
    let found = search(&points, &facets, 10 * BATCH, 1, &mut || {
        polls += 1;
        false
    });
    assert_eq!(found, None);
    assert!(polls >= 10);
}

#[test]
fn large_coordinates_are_not_found_instead_of_wrong() {
    for big in [1_i64 << 20, 1 << 31, 1 << 40, i64::MAX / 4] {
        let vertices = matrix(2, &[0, 0, 1, 0, big, 1, big + 1, 1]);
        let facets = hull::facets(&vertices).unwrap();
        if let Some(found) = search(&vertices, &facets, 1000, 1, &mut || false) {
            assert_eq!(found.simplices.len(), 6);
        }
    }
}

#[test]
fn updates_agree_with_a_fresh_start() {
    let (points, _) = polytope(&families::scaled_simplex(3, 3).unwrap());
    let mut random = Random(7);
    let mut engine = Engine::new(&points, &mut || false).unwrap();
    let mut fresh = Engine::new(&points, &mut || false).unwrap();
    engine.reset(&start(&points, &mut random).unwrap());
    for _ in 0..300 {
        let support = engine.support(&mut random);
        for &p in &support {
            engine.direction[p] = if random.percent(50) { 1 } else { -1 };
        }
        if let Some(step) = engine.next_region(&support) {
            let before = engine.hash;
            // One step less changes nothing but ties.
            engine.go(&support, step - 1);
            if engine.ties == 0 {
                assert_eq!(engine.hash, before);
            }
            engine.go(&support, 1);
        }
        for &p in &support {
            engine.direction[p] = 0;
        }
        if engine.ties != 0 {
            // Tied pairs may be chosen differently.
            continue;
        }
        fresh.reset(&engine.heights.clone());
        assert_eq!(engine.adjacent, fresh.adjacent);
        assert_eq!(engine.standard, fresh.standard);
        assert_eq!((engine.score(), engine.hash), (fresh.score(), fresh.hash));
    }
}
