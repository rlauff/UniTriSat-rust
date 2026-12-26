use super::*;
use crate::{families, flag::Flag, front, hull, lattice};

fn polytope(vertices: &Matrix) -> (Matrix, Vec<Facet>) {
    let facets = hull::facets(vertices).unwrap();
    let points = lattice::lattice_points(vertices, &facets).unwrap();
    (points, facets)
}

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

/// The 3 x 4 matrices of nonnegative integers with these sums of rows and of
/// columns: six free entries, and one facet for every entry.
fn transportation(rows: [i64; 3], columns: [i64; 4]) -> (Matrix, Vec<Facet>) {
    let mut facets = Vec::new();
    for i in 0..3 {
        for j in 0..4 {
            // Entry (i, j) is `bound` minus the normal times the free entries.
            let normal = (0..6).map(|k| {
                let (row, column) = (k / 3, k % 3);
                let inside = |fixed: bool, same: bool| if fixed { -1 } else { i64::from(same) };
                -inside(i == 2, row == i) * inside(j == 3, column == j)
            });
            let bound = match (i, j) {
                (2, 3) => rows[2] - columns[..3].iter().sum::<i64>(),
                (2, _) => columns[j],
                (_, 3) => rows[i],
                _ => 0,
            };
            facets.push(Facet {
                normal: normal.collect(),
                bound,
            });
        }
    }
    let mut points = Vec::new();
    for code in 0..7i64.pow(6) {
        let point: Vec<i64> = (0..6).map(|k| code / 7i64.pow(k) % 7).collect();
        if facets.iter().all(|f| dot(&f.normal, &point) <= f.bound) {
            points.extend(point);
        }
    }
    (matrix(6, &points), facets)
}

/// Checks a result by code that has no part in the search.
fn check(points: &Matrix, facets: &[Facet], found: &Found, quadratic: bool) {
    let width = points.columns() + 1;
    assert!(front::is_triangulation(points, facets, &found.simplices).unwrap());
    let all: Vec<u32> = (0..(found.simplices.len() / width) as u32).collect();
    let flag = Flag::new(&found.simplices, width, points.rows()).unwrap();
    assert!(!quadratic || flag.is_flag(&all).unwrap());
    if let Some(heights) = found.heights.iter().map(rug::Integer::to_i64).collect() {
        let again = front::regular_heights(points, &found.simplices, &[heights]).unwrap();
        assert!(again.is_some());
    }
}

#[test]
fn projections_to_a_segment_need_no_search() {
    for (vertices, volume) in [
        (families::hypercube(3).unwrap(), 6),
        (families::hypercube(5).unwrap(), 120),
        (families::scaled_simplex(3, 4).unwrap(), 64),
        (families::scaled_simplex(5, 3).unwrap(), 243),
        (families::cross_polytope(4).unwrap(), 16),
    ] {
        let (points, facets) = polytope(&vertices);
        for (seed, quadratic) in [(1, true), (2, true), (3, false)] {
            let mut search = Projection::new(&points, &facets, seed);
            let found = search.advance(quadratic, 0, &mut || false).unwrap();
            assert!(search.is_over());
            assert_eq!(found.simplices.len(), volume * (points.columns() + 1));
            check(&points, &facets, &found, quadratic);
        }
    }
}

#[test]
fn inexact_projections_are_repaired() {
    for (rows, columns, size) in [([3, 4, 5], [3; 4], 364), ([4; 3], [3; 4], 415)] {
        let (points, facets) = transportation(rows, columns);
        assert_eq!(points.rows(), size);
        let mut search = Projection::new(&points, &facets, 1);
        let found = search.advance(true, 100_000, &mut || false).unwrap();
        check(&points, &facets, &found, true);
    }
}

#[test]
fn an_interrupted_search_makes_the_same_steps() {
    let (points, facets) = polytope(&families::scaled_simplex(4, 3).unwrap());
    let mut polls = 0usize;
    let whole = Projection::new(&points, &facets, 1).advance(true, 0, &mut || {
        polls += 1;
        false
    });
    assert!(whole.is_some() && polls > 50);
    for allowed in 0..polls {
        let mut search = Projection::new(&points, &facets, 1);
        let mut left = allowed;
        let none = search.advance(true, 0, &mut || {
            let stop = left == 0;
            left = left.saturating_sub(1);
            stop
        });
        assert!(none.is_none() && !search.is_over());
        assert_eq!(search.advance(true, 0, &mut || false), whole);
        assert_eq!(search.round, 0);
    }
}

#[test]
fn polytopes_without_a_triangulation_or_direction_end_the_search() {
    for vertices in [
        // Empty tetrahedra of volume 2 and 3.
        matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]),
        matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 3]),
        // No two lattice points of a segment are close enough.
        matrix(2, &[0, 0, 1, 5, 7, 2]),
        // Too large, and of dimension 1.
        matrix(2, &[0, 0, 1, 0, 1 << 40, 1, (1 << 40) + 1, 1]),
        matrix(1, &[0, 5]),
    ] {
        let facets = hull::facets(&vertices).unwrap();
        let mut search = Projection::new(&vertices, &facets, 1);
        assert_eq!(search.advance(true, 1000, &mut || false), None);
        assert!(search.is_over());
    }
}

#[test]
fn only_clique_complexes_are_quadratic() {
    let test = |simplices: &[u32], n| is_clique_complex(simplices, n, 3, &mut || false);
    assert!(test(&[0, 1, 2, 1, 2, 3], 4));
    // The triangle 0, 1, 2 is not a simplex.
    assert!(!test(&[0, 1, 3, 0, 2, 3, 1, 2, 3], 4));
    // It is one but its edges lie in larger ones: the cliques are fewer.
    assert!(!test(&[0, 1, 2, 0, 1, 2], 3));
    // Six triangles and six cliques: one has four points, one is no triangle.
    let four = [0, 1, 2, 0, 1, 3, 2, 3, 4];
    let hollow = [5, 6, 8, 6, 7, 9, 5, 7, 10];
    assert!(!test(&[four, hollow].concat(), 11));
    // Four points with all edges.
    assert!(!test(&[0, 1, 2, 0, 1, 3, 0, 2, 3, 1, 2, 3], 4));
    assert!(!is_clique_complex(&[0, 1, 2], 1 << 12, 2, &mut || true));
}

#[test]
fn quadratic_triangulations_are_flag() {
    // The only triangulation of a triangle with one point inside: all four
    // points are pairwise neighbours.
    let (points, facets) = polytope(&matrix(2, &[1, 0, 0, 1, -1, -1]));
    let inside = points.iter_rows().position(|p| p == [0, 0]).unwrap() as u32;
    let others: Vec<u32> = (0..4).filter(|&p| p != inside).collect();
    let mut simplices = Vec::new();
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        let mut simplex = [others[a], others[b], inside];
        simplex.sort_unstable();
        simplices.extend(simplex);
    }
    let heights = [(0..4).map(|p| i64::from(p != inside)).collect()];
    let search = Projection::new(&points, &facets, 1);
    let certify = |quadratic| {
        let found = search.certify(simplices.clone(), &heights, quadratic, &mut || false);
        found.is_some()
    };
    assert!(certify(false) && !certify(true));
}

#[test]
fn the_function_of_an_image_has_the_break_points_of_the_fibres() {
    // Above the segment from 0 to 4 lie fibres of length 1, 2, 3, 2, 1 of a
    // hexagon-like polygon: the only break is at 2.
    let vertices = matrix(2, &[0, 0, 0, 1, 2, 3, 4, 1, 4, 0]);
    let (points, facets) = polytope(&vertices);
    let (top, sums) = top(&points, &facets, &mut || false).unwrap();
    let i = top.directions.iter().position(|w| w == &[0, 1]).unwrap();
    let (next, along) = image(&top, i).unwrap();
    let mut omega: Vec<(i64, i64)> = next
        .points
        .iter()
        .map(|p| p[0])
        .zip(next.omega.clone())
        .collect();
    omega.sort_unstable();
    let least = omega[2].1;
    let shifted: Vec<i64> = omega.iter().map(|x| x.1 - least).collect();
    assert_eq!(shifted, [2, 1, 0, 1, 2]);
    assert_eq!(along.len(), points.rows());
    let keys = keys(&top.points).unwrap();
    assert_eq!(misses(&top, &next, &keys, &sums, &mut || false), Some(0));
    // With the wrong function, some sums are missed.
    let wrong = Level {
        omega: next.omega.iter().map(|x| -x).collect(),
        ..next
    };
    assert!(misses(&top, &wrong, &keys, &sums, &mut || false).unwrap() > 0);
}

#[test]
fn straightening_makes_a_direction_a_basis_vector() {
    for w in [
        vec![1, 0],
        vec![0, -1, 3],
        vec![6, 10, 15],
        vec![-7, 5, 0, 2],
    ] {
        let (steps, axis) = straighten(&w).unwrap();
        let mut x = w.clone();
        for (j, i, k) in steps {
            x[j] -= k * x[i];
        }
        assert_eq!(x[axis].abs(), 1);
        assert_eq!(x.iter().filter(|&&x| x != 0).count(), 1);
    }
    assert!(straighten(&[2, 4]).is_none() && straighten(&[0, 0]).is_none());
}
