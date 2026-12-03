use super::*;
use crate::solve::{Backend, Control, Solver, Status};

fn solver(cnf: &Cnf, backend: Backend) -> Solver {
    let mut solver = Solver::new(backend, cnf.variables() as usize).unwrap();
    for clause in cnf.iter() {
        solver.add_clause(clause).unwrap();
    }
    solver
}

/// Independent reference: ordered Cartesian products (not nondecreasing
/// multisets), with supports deduplicated only after the sums are formed.
fn reference_fibers(points: &Matrix, level: usize) -> Vec<BTreeSet<Vec<usize>>> {
    let rows: Vec<_> = points.iter_rows().collect();
    let mut groups: BTreeMap<Vec<i128>, BTreeSet<Vec<usize>>> = BTreeMap::new();
    let count = rows.len().pow(level as u32);
    for mut code in 0..count {
        let mut support = Vec::new();
        let mut sum = vec![0_i128; points.columns()];
        for _ in 0..level {
            let vertex = code % rows.len();
            code /= rows.len();
            support.push(vertex);
            for (entry, &value) in sum.iter_mut().zip(rows[vertex]) {
                *entry += i128::from(value);
            }
        }
        support.sort_unstable();
        support.dedup();
        groups.entry(sum).or_default().insert(support);
    }
    groups.into_values().collect()
}

#[test]
fn carrier_formula_matches_brute_support_rule_for_every_assignment() {
    for (points, labels, width) in [
        (
            Matrix::new(1, vec![0, 1, 2]).unwrap(),
            vec![0, 1, 0, 2, 1, 2],
            2,
        ),
        (
            Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1]).unwrap(),
            vec![0, 1, 0, 2, 0, 3, 1, 2, 1, 3, 2, 3],
            2,
        ),
        (
            Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1]).unwrap(),
            vec![2, 1, 0, 0, 1, 3, 0, 2, 3, 1, 2, 3],
            3,
        ),
        (
            Matrix::new(1, vec![i64::MIN, -1, 0, 1, i64::MAX]).unwrap(),
            vec![0, 1, 0, 2, 0, 3, 0, 4, 1, 2, 1, 3, 1, 4, 2, 3, 2, 4, 3, 4],
            2,
        ),
    ] {
        let count = labels.len() / width;
        let base = Cnf::test_clauses(count as u32, &[]);
        let cnf = with_flag_carriers(base.clone(), &labels, width, &points).unwrap();
        assert_eq!(cnf.simplex_variables() as usize, count);
        assert_eq!(
            cnf,
            with_flag_carriers(base, &labels, width, &points).unwrap()
        );
        let fibers: Vec<_> = [2, 3]
            .into_iter()
            .flat_map(|level| reference_fibers(&points, level))
            .collect();
        for backend in [Backend::PicoSat, Backend::Cadical] {
            let mut solver = solver(&cnf, backend);
            for mask in 0_usize..1 << count {
                let edge = |a: usize, b: usize| {
                    labels
                        .chunks_exact(width)
                        .enumerate()
                        .any(|(index, vertices)| {
                            mask & (1 << index) != 0
                                && vertices.contains(&(a as u32))
                                && vertices.contains(&(b as u32))
                        })
                };
                let expected = fibers.iter().all(|supports| {
                    supports
                        .iter()
                        .filter(|support| {
                            support
                                .iter()
                                .enumerate()
                                .all(|(i, &a)| support.iter().skip(i + 1).all(|&b| edge(a, b)))
                        })
                        .count()
                        == 1
                });
                let assumptions: Vec<_> = (0..count)
                    .map(|index| {
                        let literal = (index + 1) as i32;
                        if mask & (1 << index) != 0 {
                            literal
                        } else {
                            -literal
                        }
                    })
                    .collect();
                assert_eq!(
                    solver.solve(&assumptions, &Control::default()).unwrap() == Status::Sat,
                    expected,
                    "{backend:?}, width={width}, mask={mask}, points={points:?}"
                );
            }
        }
    }
}

#[test]
fn exactly_one_handles_constants_aliases_and_large_fibers() {
    for carriers in [
        vec![],
        vec![Truth::Constant(false)],
        vec![Truth::Constant(true)],
        vec![Truth::Constant(true), Truth::Constant(true)],
        vec![Truth::Literal(1), Truth::Literal(1), Truth::Literal(2)],
        vec![Truth::Constant(true), Truth::Literal(1), Truth::Literal(2)],
        (1..=6).map(Truth::Literal).collect(),
        vec![
            Truth::Literal(1),
            Truth::Literal(2),
            Truth::Literal(3),
            Truth::Literal(4),
            Truth::Literal(1),
            Truth::Literal(5),
        ],
    ] {
        let mut cnf = Cnf::test_clauses(6, &[]);
        exactly_one(&mut cnf, &carriers).unwrap();
        for backend in [Backend::PicoSat, Backend::Cadical] {
            let mut solver = solver(&cnf, backend);
            for mask in 0..64 {
                let expected = carriers
                    .iter()
                    .filter(|truth| match truth {
                        Truth::Constant(value) => *value,
                        Truth::Literal(literal) => mask & (1 << (literal - 1)) != 0,
                    })
                    .count()
                    == 1;
                let assumptions: Vec<_> = (1..=6)
                    .map(|literal| {
                        if mask & (1 << (literal - 1)) != 0 {
                            literal
                        } else {
                            -literal
                        }
                    })
                    .collect();
                assert_eq!(
                    solver.solve(&assumptions, &Control::default()).unwrap() == Status::Sat,
                    expected,
                    "{backend:?}, {carriers:?}, {mask}"
                );
            }
        }
    }
}

#[test]
fn singleton_support_blocks_an_edge_over_an_interior_lattice_point() {
    let points = Matrix::new(1, vec![0, 1, 2]).unwrap();
    let cnf =
        with_flag_carriers(Cnf::test_clauses(3, &[]), &[0, 1, 0, 2, 1, 2], 2, &points).unwrap();
    let mut solver = solver(&cnf, Backend::PicoSat);
    assert_eq!(
        solver.solve(&[2], &Control::default()).unwrap(),
        Status::Unsat
    );
    assert_eq!(
        solver.solve(&[1, -2, 3], &Control::default()).unwrap(),
        Status::Sat
    );
}

#[test]
fn square_fiber_chooses_exactly_one_diagonal() {
    let points = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1]).unwrap();
    let cnf = with_flag_carriers(
        Cnf::test_clauses(6, &[]),
        &[0, 1, 0, 2, 0, 3, 1, 2, 1, 3, 2, 3],
        2,
        &points,
    )
    .unwrap();
    let mut solver = solver(&cnf, Backend::PicoSat);
    for (diagonals, expected) in [
        ([3, 4], Status::Unsat),
        ([-3, -4], Status::Unsat),
        ([3, -4], Status::Sat),
        ([-3, 4], Status::Sat),
    ] {
        assert_eq!(
            solver.solve(&diagonals, &Control::default()).unwrap(),
            expected
        );
    }
}

#[test]
fn unimodular_tetrahedron_star_passes_carriers_but_fails_exact_flagness() {
    let points = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, -1, -1, -1]).unwrap();
    let hull = crate::hull::facets(&points).unwrap();
    assert_eq!(
        crate::lattice::lattice_points(&points, &hull)
            .unwrap()
            .rows(),
        5
    );
    let labels =
        crate::lattice::simplices(&points, crate::lattice::Restriction::Unimodular).unwrap();
    assert_eq!(labels.len(), 16);
    let faces = crate::lattice::faces(&points, &hull, &labels).unwrap();
    let pairs = crate::intersect::intersecting_pairs(points.values(), 3, &labels).unwrap();
    let base = crate::cnf::formula(4, &pairs, &faces).unwrap();
    let cnf = with_flag_carriers(base.clone(), &labels, 4, &points).unwrap();
    let mut solver = solver(&cnf, Backend::PicoSat);
    assert_eq!(solver.solve(&[], &Control::default()).unwrap(), Status::Sat);
    let mut selected = Vec::new();
    solver
        .model_prefix(cnf.simplex_variables(), &mut selected)
        .unwrap();
    assert_eq!(selected, vec![1, 2, 3, 4]);
    let flag = crate::flag::Flag::new(&labels, 4, 5).unwrap();
    assert!(!flag.is_flag(&[0, 1, 2, 3]).unwrap());
    let exact = crate::cnf::with_flag(base, &labels, 4, 5).unwrap();
    assert_eq!(
        super::tests::solver(&exact, Backend::PicoSat)
            .solve(&[], &Control::default())
            .unwrap(),
        Status::Unsat
    );
}

#[test]
fn validation_and_resource_limits_are_explicit() {
    let points = Matrix::new(1, vec![0, 1]).unwrap();
    let base = || Cnf::test_clauses(1, &[]);
    assert!(matches!(
        with_flag_carriers(base(), &[], 0, &points),
        Err(CnfError::FlagShape { .. })
    ));
    assert!(matches!(
        with_flag_carriers(base(), &[0], 2, &points),
        Err(CnfError::FlagShape { .. })
    ));
    assert_eq!(
        with_flag_carriers(base(), &[1, 1], 2, &points),
        Err(CnfError::RepeatedPoint(1))
    );
    assert!(matches!(
        with_flag_carriers(base(), &[0, 2], 2, &points),
        Err(CnfError::FlagPoint { .. })
    ));
    let repeated = Matrix::new(1, vec![0, 0]).unwrap();
    assert_eq!(
        with_flag_carriers(base(), &[0, 1], 2, &repeated),
        Err(CnfError::DuplicateCarrierPoint {
            first: 0,
            second: 1
        })
    );
    let large = Matrix::new(1, (0..200).collect()).unwrap();
    assert!(matches!(
        with_flag_carriers(base(), &[0, 1], 2, &large),
        Err(CnfError::CarrierResourceLimit {
            resource: "multisets",
            ..
        })
    ));
    assert!(matches!(
        check_resources(150, 8, 2, 2),
        Err(CnfError::CarrierResourceLimit {
            resource: "sum coordinates",
            ..
        })
    ));
    assert!(matches!(
        check_resources(5, 3, MAX_EDGE_INCIDENCES, 4),
        Err(CnfError::CarrierResourceLimit {
            resource: "simplex-edge incidences",
            ..
        })
    ));
    assert!(matches!(
        check_resources(usize::MAX, 1, 0, 1),
        Err(CnfError::CarrierResourceLimit { .. })
    ));
    let mut cnf = Cnf::test_clauses(MAX_VARIABLES, &[]);
    assert_eq!(
        fresh(&mut cnf),
        Err(CnfError::TooManyVariables(MAX_VARIABLES as usize + 1))
    );
}
