use super::*;
use crate::front::is_triangulation;
use crate::{families, hull, lattice};

fn polytope(d: usize, vertices: &[i64]) -> (Matrix, Vec<Facet>) {
    let vertices = Matrix::new(d, vertices.to_vec()).unwrap();
    let facets = hull::facets(&vertices).unwrap();
    let points = lattice::lattice_points(&vertices, &facets).unwrap();
    (points, facets)
}

fn random(seed: u64) -> impl FnMut(usize) -> usize {
    let mut state = seed;
    move |k| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) as usize) % k.max(1)
    }
}

/// The product of the 0/1 vectors that increase along `relations`, `k` times.
fn order_polytope(d: usize, relations: &[(usize, usize)], k: i64) -> Vec<i64> {
    (0..1usize << d)
        .filter(|set| relations.iter().all(|&(a, b)| set >> a & 1 <= set >> b & 1))
        .flat_map(|set| (0..d).map(move |i| if set >> i & 1 == 1 { k } else { 0 }))
        .collect()
}

/// Boxes, dilated simplices and order polytopes, and a polytope whose facet
/// normals are those of the regular matroid R10, which is neither graphic nor
/// cographic.
fn unimodular() -> Vec<(Matrix, Vec<Facet>)> {
    let r10 = [
        [-1, 1, 0, 0, 1],
        [1, -1, 1, 0, 0],
        [0, 1, -1, 1, 0],
        [0, 0, 1, -1, 1],
        [1, 0, 0, 1, -1],
    ];
    let all = (0..243usize).map(|x| [1, 3, 9, 27, 81].map(|p| (x / p % 3) as i64 - 1));
    let inside = all.filter(|x| {
        r10.iter().all(|row| {
            let value: i64 = row.iter().zip(x).map(|(a, x)| a * x).sum();
            value.abs() <= 1
        })
    });
    vec![
        polytope(3, families::hypercube(3).unwrap().values()),
        polytope(3, families::scaled_simplex(3, 4).unwrap().values()),
        polytope(1, &[-2, 5]),
        polytope(4, &order_polytope(4, &[(0, 2), (1, 2), (1, 3)], 2)),
        polytope(6, &order_polytope(6, &[(0, 1), (2, 3), (3, 4), (0, 5)], 1)),
        polytope(5, &inside.flatten().collect::<Vec<_>>()),
    ]
}

#[test]
fn unimodular_normals_give_a_triangulation_at_once() {
    for (points, facets) in unimodular() {
        for seed in 0..5 {
            let mut choose = random(seed);
            assert!(may_be_unimodular(&facets, &mut choose));
            let found =
                regular_triangulation(&points, &facets, 1 << 20, &mut choose, &mut || false);
            let found = found.unwrap().unwrap();
            assert_eq!(found.heights.len(), points.rows());
            assert!(is_triangulation(&points, &facets, &found.simplices).unwrap());
        }
    }
}

#[test]
fn the_constructed_simplex_is_a_cell_of_the_lifting() {
    for (points, facets) in unimodular() {
        let mut choose = random(9);
        let (levels, order) = lifting(&points, &facets, &mut choose).unwrap().unwrap();
        let seeds: Vec<_> = (0..20)
            .filter_map(|_| seed(&points, &facets, &order, &mut choose).unwrap())
            .collect();
        assert!(seeds.len() >= 10);
        let whole = front(&points, &levels, &seeds[0], 0, 1 << 20, false, &mut || {
            false
        })
        .unwrap();
        assert_eq!(whole.defects, 0);
        let width = points.columns() + 1;
        for seed in seeds {
            assert!(whole.simplices.chunks(width).any(|simplex| simplex == seed));
        }
    }
}

#[test]
fn normals_that_are_not_unimodular_are_refused() {
    // The octahedron, the empty Reeve tetrahedron, and all sums and
    // differences of two coordinates.
    let differences = [
        [2, 0, 0],
        [0, 2, 0],
        [0, 0, 2],
        [-2, 0, 0],
        [0, -2, 0],
        [0, 0, -2],
        [1, 1, 1],
        [-1, 1, 1],
        [1, -1, 1],
        [1, 1, -1],
        [-1, -1, 1],
        [-1, 1, -1],
        [1, -1, -1],
        [-1, -1, -1],
    ];
    for (points, facets) in [
        polytope(3, families::cross_polytope(3).unwrap().values()),
        polytope(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]),
        polytope(3, differences.as_flattened()),
    ] {
        for seed in 0..10 {
            let mut choose = random(seed);
            assert!(!may_be_unimodular(&facets, &mut choose));
            let found = regular_triangulation(&points, &facets, 1000, &mut choose, &mut || false);
            assert_eq!(found, Ok(None));
        }
    }
}

#[test]
fn other_bases_than_the_first_are_tried() {
    // All entries are 0 or 1, but the last three have determinant 2.
    let normals = [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [0, 1, 1],
        [1, 0, 1],
    ];
    let facets = normals.map(|normal| Facet {
        normal: normal.to_vec(),
        bound: 1,
    });
    for seed in 0..20 {
        assert!(!may_be_unimodular(&facets, &mut random(seed)));
        assert!(may_be_unimodular(&facets[..5], &mut random(seed)));
    }
}

#[test]
fn limits_end_the_construction() {
    let (points, facets) = polytope(3, families::scaled_simplex(3, 4).unwrap().values());
    let mut choose = random(1);
    let stopped = regular_triangulation(&points, &facets, 1000, &mut choose, &mut || true);
    assert_eq!(stopped, Ok(None));
    let capped = regular_triangulation(&points, &facets, 10, &mut choose, &mut || false);
    assert_eq!(capped, Ok(None));
}
