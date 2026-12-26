use super::*;
use crate::families::{cross_polytope, hypercube, scaled_simplex};
use crate::hull::facets;
use crate::lattice::{Restriction, lattice_points, simplices};

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

/// Points, facets and simplices of the polytope with these vertices.
fn pipeline(vertices: &Matrix, restriction: Restriction) -> (Matrix, Vec<Facet>, Vec<u32>) {
    let facets = facets(vertices).unwrap();
    let points = lattice_points(vertices, &facets).unwrap();
    let simplices = simplices(&points, restriction).unwrap();
    (points, facets, simplices)
}

/// Julia's `internal_faces` test for one point set: no facet has every
/// point on its hyperplane.
fn reference_internal(points: &Matrix, facets: &[Facet], face: &[u32]) -> bool {
    let rows: Vec<&[i64]> = points.iter_rows().collect();
    !facets.iter().any(|f| {
        face.iter().all(|&l| {
            let dot: i128 = f
                .normal
                .iter()
                .zip(rows[l as usize])
                .map(|(&a, &x)| i128::from(a) * i128::from(x))
                .sum();
            dot == i128::from(f.bound)
        })
    })
}

/// Checks `faces` against Julia's quadratic definitions.
fn check_against_reference(points: &Matrix, facets: &[Facet], labels: &[u32]) {
    let d = points.columns();
    let faces = faces(points, facets, labels).unwrap();
    let simplices: Vec<&[u32]> = labels.chunks(d + 1).collect();
    // Faces are distinct, in lexicographic order, each with increasing
    // labels and increasing, nonempty containing simplices.
    let all: Vec<Face<'_>> = faces.iter().collect();
    assert_eq!(all.len(), faces.len());
    assert!(all.windows(2).all(|w| w[0].labels < w[1].labels));
    for face in &all {
        assert_eq!(face.labels.len(), d);
        assert!(face.labels.windows(2).all(|w| w[0] < w[1]));
        assert!(!face.simplices.is_empty());
        assert!(face.simplices.windows(2).all(|w| w[0] < w[1]));
    }
    let incidences: usize = all.iter().map(|f| f.simplices.len()).sum();
    assert_eq!(incidences, labels.len());
    let mut used = vec![false; faces.len()];
    for (s, simplex) in simplices.iter().enumerate() {
        let slots = faces.of_simplex(s as u32).unwrap();
        assert_eq!(slots.len(), d + 1);
        for (k, &f) in slots.iter().enumerate() {
            used[f as usize] = true;
            let face = faces.get(f).unwrap();
            let expected: Vec<u32> = simplex
                .iter()
                .enumerate()
                .filter(|&(i, _)| i != k)
                .map(|(_, &l)| l)
                .collect();
            assert_eq!(face.labels, expected);
            assert_eq!(face.internal, reference_internal(points, facets, &expected));
            // Julia's coverer scan, including the simplex itself.
            let containing: Vec<u32> = simplices
                .iter()
                .enumerate()
                .filter(|(_, t)| expected.iter().all(|l| t.contains(l)))
                .map(|(t, _)| t as u32)
                .collect();
            assert_eq!(face.simplices, containing);
        }
    }
    assert!(used.iter().all(|&u| u));
    assert!(faces.of_simplex(simplices.len() as u32).is_none());
    assert!(faces.get(faces.len() as u32).is_none());
}

#[test]
fn unit_square() {
    let (points, facets, labels) = pipeline(&hypercube(2).unwrap(), Restriction::Unimodular);
    assert_eq!(points.values(), [0, 0, 1, 0, 0, 1, 1, 1]);
    assert_eq!(labels, [0, 1, 2, 0, 1, 3, 0, 2, 3, 1, 2, 3]);
    let faces = faces(&points, &facets, &labels).unwrap();
    let listed: Vec<(Vec<u32>, bool, Vec<u32>)> = faces
        .iter()
        .map(|f| (f.labels.to_vec(), f.internal, f.simplices.to_vec()))
        .collect();
    assert_eq!(
        listed,
        [
            (vec![0, 1], false, vec![0, 1]),
            (vec![0, 2], false, vec![0, 2]),
            (vec![0, 3], true, vec![1, 2]),
            (vec![1, 2], true, vec![0, 3]),
            (vec![1, 3], false, vec![1, 3]),
            (vec![2, 3], false, vec![2, 3]),
        ]
    );
    // Simplex 0 = {0, 1, 2}: opposite vertex 0 is {1, 2} (face 3), then
    // {0, 2} (face 1), then {0, 1} (face 0).
    assert_eq!(faces.of_simplex(0).unwrap(), [3, 1, 0]);
    assert_eq!(faces.of_simplex(3).unwrap(), [5, 4, 3]);
    check_against_reference(&points, &facets, &labels);
}

#[test]
fn families_match_julia_definitions() {
    let polytopes = [
        hypercube(2).unwrap(),
        hypercube(3).unwrap(),
        hypercube(4).unwrap(),
        cross_polytope(3).unwrap(),
        cross_polytope(4).unwrap(),
        scaled_simplex(2, 3).unwrap(),
        scaled_simplex(3, 2).unwrap(),
        scaled_simplex(4, 2).unwrap(),
        // A lattice octahedron-like 3D polytope with non-unit facet normals.
        matrix(3, &[0, 0, 0, 3, 1, 0, 1, 3, 0, 0, 1, 2, 2, 2, 2]),
        // A 3D polytope with an interior point and lattice points inside
        // facets.
        matrix(3, &[0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 2, 2, 1]),
    ];
    for vertices in &polytopes {
        for restriction in [Restriction::Unimodular, Restriction::Nondegenerate] {
            let (points, facets, labels) = pipeline(vertices, restriction);
            check_against_reference(&points, &facets, &labels);
        }
    }
}

#[test]
fn many_facets_use_several_words() {
    let (points, facets, labels) = pipeline(&hypercube(2).unwrap(), Restriction::Nondegenerate);
    let expected = faces(&points, &facets, &labels).unwrap();
    // 70 loose inequalities first, so the real facets sit in the second word.
    let loose = Facet {
        normal: vec![1, 0],
        bound: 5,
    };
    let mut padded = vec![loose; 70];
    padded.extend(facets.iter().cloned());
    assert_eq!(faces(&points, &padded, &labels).unwrap(), expected);
    check_against_reference(&points, &padded, &labels);
}

#[test]
fn no_facets_make_every_face_internal() {
    let (points, _, labels) = pipeline(&hypercube(2).unwrap(), Restriction::Unimodular);
    let faces = faces(&points, &[], &labels).unwrap();
    assert_eq!(faces.len(), 6);
    assert!(faces.iter().all(|f| f.internal));
}

#[test]
fn no_simplices_give_no_faces() {
    let (points, facets, _) = pipeline(&hypercube(2).unwrap(), Restriction::Unimodular);
    let faces = faces(&points, &facets, &[]).unwrap();
    assert!(faces.is_empty());
    assert_eq!(faces.len(), 0);
    assert_eq!(faces.iter().count(), 0);
    assert!(faces.get(0).is_none());
    assert!(faces.of_simplex(0).is_none());
}

#[test]
fn rejects_malformed_input() {
    let (points, facets, labels) = pipeline(&hypercube(2).unwrap(), Restriction::Unimodular);
    let wrong = Facet {
        normal: vec![1, 0, 0],
        bound: 1,
    };
    assert_eq!(
        faces(&points, &[wrong], &labels),
        Err(FacesError::Dimension {
            expected: 2,
            found: 3
        })
    );
    assert_eq!(
        faces(&points, &facets, &labels[..4]),
        Err(FacesError::Shape { len: 4, width: 3 })
    );
    assert_eq!(
        faces(&points, &facets, &[0, 1, 4]),
        Err(FacesError::UnknownPoint(4))
    );
}

#[test]
fn reports_overflow() {
    // (-2^63)^2 + (-2^63)^2 = 2^127 does not fit i128.
    let points = matrix(2, &[i64::MIN, i64::MIN, 0, 0, 1, 0]);
    let huge = Facet {
        normal: vec![i64::MIN, i64::MIN],
        bound: 0,
    };
    assert_eq!(
        faces(&points, &[huge], &[0, 1, 2]),
        Err(FacesError::Overflow)
    );
}

#[test]
fn keys_and_slices_give_the_same_order() {
    // Pseudo-random simplices of 4 labels below 100, with repeated faces.
    let mut x = 12345u64;
    let mut labels = Vec::new();
    for _ in 0..500 {
        let mut simplex: Vec<u32> = (0..4)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((x >> 33) % 7) as u32 * 14 + ((x >> 20) % 3) as u32
            })
            .collect();
        simplex.sort_unstable();
        labels.extend(simplex);
    }
    let slots = Slots {
        simplices: &labels,
        per_simplex: 4,
    };
    let count = 2000;
    let face = |s: u32| slots.get(s).unwrap().1.collect::<Vec<u32>>();
    let mut expected: Vec<u32> = (0..count).collect();
    expected.sort_by_key(|&s| (face(s), s));
    assert_eq!(slots.order(count), expected);
    let low = |k: Option<(u64, u32)>| k.unwrap().1;
    let narrow: Vec<u64> = slots.keys(7, 11, &|| false).unwrap().unwrap();
    assert_eq!(
        narrow.iter().map(|k| low(k.split(11))).collect::<Vec<_>>(),
        expected
    );
    let wide: Vec<u128> = slots.keys(30, 32, &|| false).unwrap().unwrap();
    assert_eq!(
        wide.iter()
            .map(|k| k.split(32).unwrap().1)
            .collect::<Vec<_>>(),
        expected
    );
}

#[test]
fn slots_on_demand_equal_the_faces_without_each_vertex() {
    // Increasing labels fill the slots on demand, others at once.
    let points = Matrix::new(2, vec![0, 0, 0, 1, 1, 0, 1, 1]).unwrap();
    let facets = crate::hull::facets(&points).unwrap();
    for simplices in [[0u32, 1, 2, 1, 2, 3], [2, 0, 1, 3, 1, 2]] {
        let faces = faces(&points, &facets, &simplices).unwrap();
        assert_eq!(faces.simplex_count(), 2);
        for (s, simplex) in simplices.chunks(3).enumerate() {
            let slots = faces.of_simplex(s as u32).unwrap();
            for (k, &f) in slots.iter().enumerate() {
                let mut expected = simplex.to_vec();
                expected.remove(k);
                assert_eq!(faces.get(f).unwrap().labels, expected);
            }
        }
    }
}

#[test]
fn interrupted_faces_are_none() {
    let points = Matrix::new(2, vec![0, 0, 0, 1, 1, 0, 1, 1]).unwrap();
    let facets = crate::hull::facets(&points).unwrap();
    let simplices = [0u32, 1, 2, 1, 2, 3];
    for allowed in 0..2 {
        let asked = std::sync::atomic::AtomicUsize::new(0);
        let after = || asked.fetch_add(1, std::sync::atomic::Ordering::SeqCst) >= allowed;
        assert_eq!(faces_until(&points, &facets, &simplices, &after), Ok(None));
    }
    assert_eq!(
        faces_until(&points, &facets, &simplices, &|| false),
        faces(&points, &facets, &simplices).map(Some)
    );
}

#[test]
fn a_long_sort_is_a_sort_and_can_be_interrupted_everywhere() {
    let mut state = 1u64;
    let mut random = || {
        state = state.wrapping_mul(0x5851_F42D_4C95_7F2D).wrapping_add(1);
        state >> 32
    };
    for (count, bits) in [
        (0usize, 4),
        (63, 4),
        (64, 12),
        (5000, 12),
        (5000, 3),
        (3000, 1),
    ] {
        // Uneven parts, distinct keys: the low 16 bits are the position.
        let keys: Vec<u64> = (0..count as u64)
            .map(|i| {
                let digit = (random() % (1 << bits)).min(random() % (1 << bits));
                (digit << 32) | ((random() & 0xffff) << 16) | i
            })
            .collect();
        let mut expected = keys.clone();
        expected.sort_unstable();
        let polls = std::sync::atomic::AtomicUsize::new(0);
        let mut limit = 0;
        loop {
            polls.store(0, std::sync::atomic::Ordering::Relaxed);
            let stop = || polls.fetch_add(1, std::sync::atomic::Ordering::Relaxed) == limit;
            let mut sorted = keys.clone();
            if sort_until(&mut sorted, 32, bits, &stop) {
                assert_eq!(sorted, expected);
                let wide: Vec<u128> = keys.iter().map(|&k| u128::from(k) << 60).collect();
                let mut sorted = wide.clone();
                assert!(sort_until(&mut sorted, 92, bits, &|| false));
                assert!(sorted.iter().map(|k| (k >> 60) as u64).eq(expected));
                break;
            }
            limit += 1;
        }
        assert_eq!(limit > 0, count >= 64);
    }
}
