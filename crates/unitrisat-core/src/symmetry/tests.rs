use super::*;

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

#[test]
fn square_has_verified_nontrivial_simplex_actions() {
    let points = matrix(2, &[0, 0, 0, 1, 1, 0, 1, 1]);
    let labels = [0, 1, 2, 0, 1, 3, 0, 2, 3, 1, 2, 3];
    let symmetries = detect(&points, &labels, 3).unwrap();
    assert!(symmetries.len() >= 3);
    for comparisons in &symmetries.comparisons {
        assert!(comparisons.windows(2).all(|pair| pair[0].0 < pair[1].0));
        assert!(comparisons.iter().all(|&(a, b)| a != b && a < 4 && b < 4));
    }
    assert_eq!(symmetries, detect(&points, &labels, 3).unwrap());
}

#[test]
fn asymmetric_points_and_incomplete_candidate_sets_are_not_assumed_symmetric() {
    let asymmetric = matrix(2, &[0, 0, 1, 0, 0, 2]);
    assert!(detect(&asymmetric, &[0, 1, 2], 1).unwrap().is_empty());
    let square = matrix(2, &[0, 0, 0, 1, 1, 0, 1, 1]);
    // The single simplex can only map to itself; maps to omitted triangles
    // must be rejected even though the point set is symmetric.
    assert!(detect(&square, &[0, 1, 2], 3).unwrap().is_empty());
}

#[test]
fn reflects_full_i64_range_exactly_and_accepts_unsorted_labels() {
    let points = matrix(1, &[i64::MIN, i64::MAX]);
    let symmetries = detect(&points, &[1, 0], 1).unwrap();
    assert_eq!(symmetries.comparisons, vec![vec![(0, 1), (1, 0)]]);
    assert!(detect(&points, &[1, 0], 2).unwrap().is_empty());
}

#[test]
fn validates_shapes_indices_and_distinct_sets() {
    let points = matrix(1, &[0, 1]);
    assert!(matches!(
        detect(&points, &[], 0),
        Err(SymmetryError::Shape { .. })
    ));
    assert!(matches!(
        detect(&points, &[0], 2),
        Err(SymmetryError::Shape { .. })
    ));
    assert_eq!(detect(&points, &[2], 1), Err(SymmetryError::Point(2)));
    assert_eq!(
        detect(&points, &[0, 0], 2),
        Err(SymmetryError::RepeatedPoint(0))
    );
    assert_eq!(
        detect(&points, &[0, 1, 1, 0], 2),
        Err(SymmetryError::DuplicateSimplex)
    );
    assert_eq!(
        detect(&matrix(1, &[0, 0]), &[0], 1),
        Err(SymmetryError::DuplicatePoint)
    );
    assert!(detect(&points, &[], 1).unwrap().is_empty());
}

#[test]
fn large_input_skips_discovery_without_rejecting_existence() {
    let points = Matrix::new(1, (0..MAX_INPUT_ENTRIES as i64).collect()).unwrap();
    assert!(detect(&points, &[0], 1).unwrap().is_empty());
}

#[test]
fn comparison_prefix_is_bounded_while_full_candidate_map_is_verified() {
    let points = Matrix::new(1, (0..10_000).collect()).unwrap();
    let labels: Vec<u32> = (0..10_000).collect();
    let symmetries = detect(&points, &labels, 1).unwrap();
    assert_eq!(symmetries.len(), 1);
    assert_eq!(symmetries.comparisons[0].len(), MAX_PREFIX);
    // Missing only the last candidate defeats global reflection, even though
    // the missing image is beyond the retained comparison prefix.
    assert!(
        detect(&points, &labels[..labels.len() - 1], 1)
            .unwrap()
            .is_empty()
    );
}
