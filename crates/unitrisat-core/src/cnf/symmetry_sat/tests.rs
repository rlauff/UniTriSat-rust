use super::*;
use crate::solve::{Backend, Control, Solver, Status};

fn permutations(values: &mut [u32], from: usize, output: &mut Vec<Vec<u32>>) {
    if from == values.len() {
        output.push(values.to_vec());
    } else {
        for next in from..values.len() {
            values.swap(from, next);
            permutations(values, from + 1, output);
            values.swap(from, next);
        }
    }
}

#[test]
fn every_small_permutation_and_prefix_encodes_exact_lex_order() {
    let mut all = Vec::new();
    permutations(&mut [0, 1, 2, 3], 0, &mut all);
    for permutation in all {
        let moved: Vec<_> = (0_u32..)
            .zip(permutation.iter().copied())
            .filter(|(a, b)| a != b)
            .collect();
        for length in 0..=moved.len() {
            let pairs = moved[..length].to_vec();
            let symmetries = Symmetries {
                simplices: 4,
                comparisons: vec![pairs.clone()],
            };
            let cnf = with_symmetries(Cnf::test_clauses(4, &[]), &symmetries).unwrap();
            let mut solver = Solver::new(Backend::PicoSat, cnf.variables() as usize).unwrap();
            for clause in cnf.iter() {
                solver.add_clause(clause).unwrap();
            }
            for assignment in 0..16 {
                let selected = |s: u32| assignment & (1 << s) != 0;
                let left: Vec<_> = pairs.iter().map(|&(a, _)| selected(a)).collect();
                let right: Vec<_> = pairs.iter().map(|&(_, b)| selected(b)).collect();
                let assumptions: Vec<_> = (0..4)
                    .map(|s| {
                        if selected(s) {
                            s as i32 + 1
                        } else {
                            -(s as i32 + 1)
                        }
                    })
                    .collect();
                assert_eq!(
                    solver.solve(&assumptions, &Control::default()).unwrap() == Status::Sat,
                    left <= right,
                    "{permutation:?}, prefix={length}, mask={assignment}"
                );
            }
        }
    }
}

#[test]
fn appended_auxiliaries_preserve_existing_variables_and_have_unique_extensions() {
    let symmetries = Symmetries {
        simplices: 3,
        comparisons: vec![vec![(0, 1), (1, 2), (2, 0)]],
    };
    let mut base = Cnf::test_clauses(3, &[vec![4]]);
    base.variables = 4;
    let cnf = with_symmetries(base, &symmetries).unwrap();
    assert_eq!(cnf.simplex_variables(), 3);
    assert_eq!(cnf.variables(), 6);
    for primary in 0..8 {
        let mut extensions = 0;
        for extra in 0..8 {
            let assignment = primary | (extra << 3);
            let satisfied = cnf.iter().all(|clause| {
                clause.iter().any(|&lit| {
                    let value = assignment & (1 << (lit.unsigned_abs() - 1)) != 0;
                    value == (lit > 0)
                })
            });
            extensions += usize::from(satisfied);
        }
        let x: Vec<_> = (0..3).map(|s| primary & (1 << s) != 0).collect();
        let image = vec![x[1], x[2], x[0]];
        assert_eq!(extensions, usize::from(x <= image));
    }
}

#[test]
fn validates_primary_count_and_auxiliary_limit() {
    let symmetries = Symmetries {
        simplices: 2,
        comparisons: vec![vec![(0, 1), (1, 0)]],
    };
    assert!(matches!(
        with_symmetries(Cnf::test_clauses(1, &[]), &symmetries),
        Err(CnfError::SymmetryShape { .. })
    ));
    let mut full = Cnf::test_clauses(2, &[]);
    full.variables = MAX_VARIABLES;
    assert!(matches!(
        with_symmetries(full, &symmetries),
        Err(CnfError::TooManyVariables(_))
    ));
}
