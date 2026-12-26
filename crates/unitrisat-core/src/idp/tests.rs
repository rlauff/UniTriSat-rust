use super::*;
use crate::{families, hull, lattice, oracle::Oracle};
use proptest::prelude::*;

const ALL: u64 = u64::MAX;

fn polytope(d: usize, vertices: &[i64]) -> (Matrix, Vec<Facet>) {
    let vertices = Matrix::new(d, vertices.to_vec()).unwrap();
    let facets = hull::facets(&vertices).unwrap();
    let points = lattice::lattice_points(&vertices, &facets).unwrap();
    (points, facets)
}

fn find(points: &Matrix, facets: &[Facet], work: u64) -> Option<Undecomposable> {
    undecomposable(points, facets, work, &|| false)
}

/// The simplex of the origin, `d - 1` unit vectors and `(1, ..., 1, q)`.
fn reeve(d: usize, q: i64) -> Vec<i64> {
    let mut values = vec![0; d * d];
    for i in 0..d - 1 {
        values[(i + 1) * d + i] = 1;
    }
    values.extend(vec![1; d - 1]);
    values.push(q);
    values
}

/// The lowest multiple with a lattice point that is no sum, by listing all
/// sums and all lattice points.
fn defect(points: &Matrix) -> Option<usize> {
    let d = points.columns();
    let base: Vec<Vec<i64>> = points.iter_rows().map(<[i64]>::to_vec).collect();
    let mut sums: HashSet<Vec<i64>> = base.iter().cloned().collect();
    (2..d).find(|&k| {
        sums = sums
            .iter()
            .flat_map(|z| {
                base.iter()
                    .map(|a| z.iter().zip(a).map(|(x, y)| x + y).collect())
            })
            .collect();
        let k = k as i64;
        let scale = |values: &[i64]| values.iter().map(|x| k * x).collect();
        let multiple = Matrix::new(d, scale(points.values())).unwrap();
        let facets = hull::facets(&multiple).unwrap();
        lattice::lattice_points(&multiple, &facets).unwrap().rows() != sums.len()
    })
}

#[test]
fn reeve_simplices_have_a_point_that_is_no_sum() {
    for (d, q, degree) in [
        (3, 2, 2),
        (3, 7, 2),
        (4, 3, 2),
        (5, 2, 3),
        (6, 2, 3),
        (7, 2, 4),
    ] {
        let (points, facets) = polytope(d, &reeve(d, q));
        assert_eq!(points.rows(), d + 1);
        let found = find(&points, &facets, ALL).unwrap();
        assert_eq!(found.degree, degree, "{d} {q}");
        assert!(is_undecomposable(&points, &facets, &found, &|| false));
        // The same with a segment, which adds points and unimodular simplices.
        let product: Vec<i64> = [0, 3]
            .iter()
            .flat_map(|&x| {
                reeve(d, q)
                    .chunks(d)
                    .flat_map(|v| [v, &[x]].concat())
                    .collect::<Vec<_>>()
            })
            .collect();
        let (points, facets) = polytope(d + 1, &product);
        assert_eq!(find(&points, &facets, ALL).unwrap().degree, degree);
    }
}

#[test]
fn polytopes_with_a_unimodular_triangulation_have_none() {
    for vertices in [
        families::hypercube(3).unwrap(),
        families::hypercube(5).unwrap(),
        families::scaled_simplex(3, 4).unwrap(),
        families::cross_polytope(4).unwrap(),
        families::scaled_simplex(2, 5).unwrap(),
        Matrix::new(1, vec![0, 5]).unwrap(),
    ] {
        let (points, facets) = polytope(vertices.columns(), vertices.values());
        assert_eq!(find(&points, &facets, ALL), None);
    }
}

#[test]
fn a_polytope_without_triangulation_may_have_the_property() {
    // W. Bruns and J. Gubeladze, "Normality and covering properties of affine
    // semigroups" (1999): ten points with the property that are not even
    // covered by unimodular simplices.
    let (points, facets) = polytope(
        5,
        &[
            [0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0],
            [0, 0, 1, 0, 0],
            [0, 0, 0, 1, 0],
            [0, 0, 0, 0, 1],
            [1, 0, 2, 1, 1],
            [1, 2, 0, 2, 1],
            [1, 1, 2, 0, 2],
            [1, 1, 1, 2, 0],
            [1, 2, 1, 1, 2],
        ]
        .concat(),
    );
    assert_eq!(points.rows(), 10);
    assert_eq!(defect(&points), None);
    assert_eq!(find(&points, &facets, ALL), None);
    let oracle = Oracle::new(points.values(), 5);
    assert!(oracle.triangulations(true).is_empty());
}

#[test]
fn long_coordinates_cost_little() {
    // A Reeve simplex times a square, sheared: the box around its double has
    // some 10^20 points.
    let square: Vec<i64> = [[0, 0], [2, 0], [0, 2], [2, 2]]
        .iter()
        .flat_map(|x| {
            reeve(3, 3)
                .chunks(3)
                .flat_map(|v| [v, x].concat())
                .collect::<Vec<_>>()
        })
        .collect();
    let (points, facets) = polytope(5, &square);
    let mut steps = Vec::new();
    for round in 0..4i64 {
        steps.extend((0..5).map(|i| (i, (i + 1) % 5, 5 + round)));
    }
    let shear = |x: &[i64]| {
        let mut x = x.to_vec();
        steps.iter().for_each(|&(i, j, s)| x[i] += s * x[j]);
        x
    };
    let long = Matrix::new(5, points.iter_rows().flat_map(shear).collect()).unwrap();
    let normals = facets.iter().map(|f| {
        let mut normal = f.normal.clone();
        steps
            .iter()
            .for_each(|&(i, j, s)| normal[j] -= s * normal[i]);
        Facet {
            normal,
            bound: f.bound,
        }
    });
    let normals: Vec<Facet> = normals.collect();
    let found = find(&long, &normals, 1 << 20).unwrap();
    assert!(is_undecomposable(&long, &normals, &found, &|| false));
}

#[test]
fn limits_end_the_search_without_an_answer() {
    let (points, facets) = polytope(4, &reeve(4, 3));
    assert!(find(&points, &facets, ALL).is_some());
    assert_eq!(find(&points, &facets, 0), None);
    assert_eq!(find(&points, &facets, 40), None);
    let (cube, sides) = polytope(4, families::hypercube(4).unwrap().values());
    assert_eq!(undecomposable(&cube, &sides, ALL, &|| true), None);
    // Coordinates whose multiples may not fit.
    let far: Vec<i64> = reeve(4, 3).iter().map(|x| x + (1 << 62)).collect();
    let far = Matrix::new(4, far).unwrap();
    assert_eq!(find(&far, &facets, ALL), None);
}

#[test]
fn the_check_refuses_wrong_claims() {
    let (points, facets) = polytope(3, &reeve(3, 2));
    let check = |degree, point: &[i64]| {
        let claim = Undecomposable {
            degree,
            point: point.to_vec(),
        };
        is_undecomposable(&points, &facets, &claim, &|| false)
    };
    let found = find(&points, &facets, ALL).unwrap();
    assert_eq!((found.degree, &found.point[..]), (2, &[1, 1, 1][..]));
    assert!(check(2, &[1, 1, 1]));
    // A sum, a point outside, other degrees and dimensions.
    assert!(!check(2, &[1, 1, 0]));
    assert!(!check(2, &[1, 1, 3]));
    assert!(!check(1, &[1, 1, 1]));
    assert!(!check(0, &[1, 1, 1]));
    assert!(!check(2, &[1, 1]));
    // The point plus a vertex is no sum of three either, but twice it is one
    // of four.
    assert!(check(3, &[2, 1, 1]));
    assert!(!check(4, &[2, 2, 2]));
    let claim = Undecomposable {
        degree: 2,
        point: vec![1, 1, 1],
    };
    assert!(!is_undecomposable(&points, &facets, &claim, &|| true));
}

fn vertices(d: usize, top: i64, most: usize) -> impl Strategy<Value = Vec<i64>> {
    prop::collection::vec(prop::collection::vec(0..=top, d), d + 1..=most)
        .prop_map(|rows| rows.concat())
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(300))]

    #[test]
    fn agrees_with_the_list_of_all_sums(
        (d, values) in prop_oneof![
            vertices(3, 4, 7).prop_map(|v| (3, v)),
            vertices(4, 2, 7).prop_map(|v| (4, v)),
            vertices(5, 1, 9).prop_map(|v| (5, v)),
        ]
    ) {
        let vertices = Matrix::new(d, values).unwrap();
        prop_assume!(lattice::affine_rank(&vertices) == d);
        let (points, facets) = polytope(d, vertices.values());
        let found = find(&points, &facets, ALL);
        prop_assert_eq!(found.as_ref().map(|f| f.degree), defect(&points));
    }
}
