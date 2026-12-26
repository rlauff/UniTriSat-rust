use super::*;
use crate::families::{cross_polytope, hypercube, scaled_simplex};
use crate::hull::{Facet, facets};
use crate::lattice::{Restriction, central, faces, lattice_points, simplices};
use crate::matrix::Matrix;
use crate::oracle::Oracle;
use crate::solve::{Backend, Control, Solver, Status};
use std::collections::BTreeSet;

/// Everything that is computed before the formula.
struct Pipeline {
    points: Matrix,
    facets: Vec<Facet>,
    labels: Vec<u32>,
}

impl Pipeline {
    fn new(vertices: &Matrix, restriction: Restriction) -> Self {
        let facets = facets(vertices).unwrap();
        let points = lattice_points(vertices, &facets).unwrap();
        let labels = simplices(&points, restriction).unwrap();
        Self {
            points,
            facets,
            labels,
        }
    }

    fn simplex_count(&self) -> usize {
        self.labels.len() / (self.points.columns() + 1)
    }

    fn compact(&self) -> Result<Cnf, CnfError> {
        let faces = faces(&self.points, &self.facets, &self.labels).unwrap();
        let central = central(&self.points, &self.labels, &faces).unwrap();
        compact(self.simplex_count(), &faces, &central)
    }
}

fn literal(simplex: usize) -> i32 {
    i32::try_from(simplex + 1).unwrap()
}

fn matrix(columns: usize, values: &[i64]) -> Matrix {
    Matrix::new(columns, values.to_vec()).unwrap()
}

/// The test polytopes: small families in dimensions 2 and 3.
fn polytopes() -> Vec<(&'static str, Matrix)> {
    vec![
        ("square", hypercube(2).unwrap()),
        ("2-simplex x3", scaled_simplex(2, 3).unwrap()),
        ("3-cube", hypercube(3).unwrap()),
        ("octahedron", cross_polytope(3).unwrap()),
        ("3-simplex x2", scaled_simplex(3, 2).unwrap()),
        (
            "3D v8 record",
            matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 6, 7, 8]),
        ),
    ]
}

/// Unimodular triangulation counts from Julia (72 for
/// the 3-cube, 192 for the twice-dilated 3-simplex) and the square's two.
#[test]
fn models_are_julia_triangulations() {
    let cases = [
        (hypercube(2).unwrap(), 2),
        (hypercube(3).unwrap(), 72),
        (scaled_simplex(3, 2).unwrap(), 192),
    ];
    for (vertices, triangulations) in cases {
        let cnf = Pipeline::new(&vertices, Restriction::Unimodular)
            .compact()
            .unwrap();
        for backend in [Backend::PicoSat, Backend::Cadical] {
            let models = prefix_models(backend, &cnf);
            assert_eq!(models.len(), triangulations, "{backend:?}");
        }
    }
}

#[test]
fn no_simplices_have_no_model() {
    let mut p = Pipeline::new(&hypercube(2).unwrap(), Restriction::Unimodular);
    p.labels.clear();
    let cnf = p.compact().unwrap();
    assert_eq!(cnf.simplex_variables(), 0);
    for backend in [Backend::PicoSat, Backend::Cadical] {
        assert!(prefix_models(backend, &cnf).is_empty(), "{backend:?}");
    }
}

#[test]
fn rejects_faces_of_other_simplices() {
    let p = Pipeline::new(&hypercube(3).unwrap(), Restriction::Unimodular);
    let n = p.simplex_count();
    let faces = faces(&p.points, &p.facets, &p.labels).unwrap();
    let central = central(&p.points, &p.labels, &faces).unwrap();
    for wrong in [0, n - 1, n + 1] {
        assert_eq!(
            compact(wrong, &faces, &central),
            Err(CnfError::Faces(wrong))
        );
    }
    for limit in [usize::MAX, MAX_VARIABLES as usize + 1] {
        assert_eq!(
            compact(limit, &faces, &central),
            Err(CnfError::TooManySimplices(limit))
        );
    }
}

#[test]
fn flag_sat_exhaustively_matches_checker_and_clique_definition() {
    for (points, width) in [(3_usize, 1_usize), (4, 2), (5, 3), (5, 4)] {
        let facets: Vec<Vec<u32>> = (0_u32..1 << points)
            .filter(|mask| mask.count_ones() as usize == width)
            .map(|mask| {
                (0..points as u32)
                    .filter(|v| mask & (1 << v) != 0)
                    .collect()
            })
            .collect();
        let labels: Vec<u32> = facets.iter().flatten().copied().collect();
        let base = Cnf::test_clauses(facets.len() as u32, &[]);
        let cnf = with_flag(base, &labels, width, points).unwrap();
        assert_eq!(cnf.simplex_variables() as usize, facets.len());
        let checker = crate::flag::Flag::new(&labels, width, points).unwrap();
        for backend in [Backend::PicoSat, Backend::Cadical] {
            let mut solver = Solver::new(backend, cnf.variables() as usize).unwrap();
            for clause in cnf.iter() {
                solver.add_clause(clause).unwrap();
            }
            for selected in 0_u32..1 << facets.len() {
                let chosen: Vec<u32> = (0..facets.len() as u32)
                    .filter(|s| selected & (1 << s) != 0)
                    .collect();
                let is_face = |mask: u32| {
                    chosen.iter().any(|&s| {
                        (0..points as u32)
                            .all(|v| mask & (1 << v) == 0 || facets[s as usize].contains(&v))
                    })
                };
                let brute = (0_u32..1 << points)
                    .filter(|mask| mask.count_ones() >= 3)
                    .all(|mask| {
                        let vertices: Vec<u32> = (0..points as u32)
                            .filter(|v| mask & (1 << v) != 0)
                            .collect();
                        let clique = vertices.iter().enumerate().all(|(i, &u)| {
                            vertices
                                .iter()
                                .skip(i + 1)
                                .all(|&v| is_face((1 << u) | (1 << v)))
                        });
                        !clique || is_face(mask)
                    });
                assert_eq!(checker.is_flag(&chosen).unwrap(), brute);
                let assumptions: Vec<i32> = (0..facets.len())
                    .map(|s| {
                        if selected & (1 << s) != 0 {
                            literal(s)
                        } else {
                            -literal(s)
                        }
                    })
                    .collect();
                assert_eq!(
                    solver.solve(&assumptions, &Control::default()).unwrap() == Status::Sat,
                    brute,
                    "{backend:?}, points={points}, width={width}, selected={chosen:?}"
                );
            }
        }
    }
}

#[test]
fn flag_sat_validates_labels_and_handles_sparse_and_unsorted_vertices() {
    let fixture = || Cnf::test_clauses(1, &[]);
    assert!(matches!(
        with_flag(fixture(), &[], 0, 0),
        Err(CnfError::FlagShape { .. })
    ));
    assert!(matches!(
        with_flag(fixture(), &[0], 2, 2),
        Err(CnfError::FlagShape { .. })
    ));
    assert!(matches!(
        with_flag(fixture(), &[0, 2], 2, 2),
        Err(CnfError::FlagPoint { .. })
    ));
    assert_eq!(
        with_flag(fixture(), &[1, 1], 2, 2),
        Err(CnfError::RepeatedPoint(1))
    );
    let empty = with_flag(Cnf::test_clauses(0, &[]), &[], 3, 100).unwrap();
    assert_eq!(empty.variables(), 0);
    let sparse = with_flag(fixture(), &[100, 2, 50], 3, 101).unwrap();
    assert_eq!(
        sparse.variables(),
        1,
        "single-support faces reuse their facet literal"
    );
    assert!(sparse.is_empty(), "one facet always gives a flag complex");
}

#[test]
fn symmetry_lex_constraints_preserve_geometric_orbit_representatives() {
    for vertices in [hypercube(2).unwrap(), hypercube(3).unwrap()] {
        for restriction in [Restriction::Unimodular, Restriction::Nondegenerate] {
            let p = Pipeline::new(&vertices, restriction);
            let symmetries =
                crate::symmetry::detect(&p.points, &p.labels, p.points.columns() + 1).unwrap();
            assert!(!symmetries.is_empty());
            let base = p.compact().unwrap();
            for flag in [false, true] {
                let base = if flag {
                    with_flag(
                        base.clone(),
                        &p.labels,
                        p.points.columns() + 1,
                        p.points.rows(),
                    )
                    .unwrap()
                } else {
                    base.clone()
                };
                let original = primary_models(&base);
                let reduced = with_symmetries(base, &symmetries).unwrap();
                let actual = primary_models(&reduced);
                let expected: BTreeSet<_> = original
                    .iter()
                    .filter(|model| {
                        symmetries.comparisons.iter().all(|pairs| {
                            let a: Vec<_> =
                                pairs.iter().map(|&(a, _)| model.contains(&a)).collect();
                            let b: Vec<_> =
                                pairs.iter().map(|&(_, b)| model.contains(&b)).collect();
                            a <= b
                        })
                    })
                    .cloned()
                    .collect();
                assert_eq!(actual, expected);
                assert!(!actual.is_empty());
                assert!(actual.len() < original.len());
                // Every full transformation maps models to models, even
                // for the generic-point formula and flag clauses.
                for model in &original {
                    for pairs in &symmetries.comparisons {
                        let mut image: Vec<_> = model
                            .iter()
                            .map(|&simplex| {
                                pairs
                                    .iter()
                                    .find(|&&(a, _)| a == simplex)
                                    .map_or(simplex, |&(_, b)| b)
                            })
                            .collect();
                        image.sort_unstable();
                        assert!(original.contains(&image));
                    }
                }
            }
        }
    }
}

fn primary_models(cnf: &Cnf) -> BTreeSet<Vec<u32>> {
    let mut solver = Solver::new(Backend::PicoSat, cnf.variables() as usize).unwrap();
    for clause in cnf.iter() {
        solver.add_clause(clause).unwrap();
    }
    let mut found = BTreeSet::new();
    let mut model = Vec::new();
    while solver.solve(&[], &Control::default()).unwrap() == Status::Sat {
        solver
            .model_prefix(cnf.simplex_variables(), &mut model)
            .unwrap();
        solver.block(&model).unwrap();
        // Solver models use one-based variable IDs; geometric simplex IDs
        // and symmetry actions are zero-based. Block before converting.
        assert!(found.insert(model.iter().map(|&variable| variable - 1).collect()));
    }
    found
}

/// The distinct models restricted to the simplex variables.
fn prefix_models(backend: Backend, cnf: &Cnf) -> BTreeSet<Vec<u32>> {
    let mut solver = Solver::new(backend, cnf.variables() as usize).unwrap();
    for clause in cnf.iter() {
        solver.add_clause(clause).unwrap();
    }
    let mut model = Vec::new();
    let mut found = BTreeSet::new();
    while solver.solve(&[], &Control::default()).unwrap() == Status::Sat {
        solver
            .model_prefix(cnf.simplex_variables(), &mut model)
            .unwrap();
        solver.block(&model).unwrap();
        assert!(found.insert(model.clone()));
    }
    found
}

/// Checks [`compact`] against the triangulations by definition and returns
/// their number.
fn check_compact(name: &str, vertices: &Matrix, restriction: Restriction) -> usize {
    let p = Pipeline::new(vertices, restriction);
    let compact = p.compact().unwrap();
    assert_eq!(compact.simplex_variables() as usize, p.simplex_count());
    let n = i32::try_from(compact.variables()).unwrap();
    assert!(
        compact.iter().flatten().all(|&l| l != 0 && l.abs() <= n),
        "{name}"
    );
    assert_eq!(compact.len(), compact.iter().count());
    let expected: BTreeSet<Vec<u32>> = Oracle::new(p.points.values(), p.points.columns())
        .indexed(&p.labels, restriction == Restriction::Unimodular)
        .into_iter()
        .map(|t| t.into_iter().map(|s| s + 1).collect())
        .collect();
    for backend in [Backend::PicoSat, Backend::Cadical] {
        assert_eq!(
            prefix_models(backend, &compact),
            expected,
            "{name}, {restriction:?}, {backend:?}, {:?}",
            p.points
        );
    }
    expected.len()
}

#[test]
fn compact_formula_has_exactly_the_triangulations() {
    let mut cases = polytopes();
    cases.push(("4-cross-polytope", cross_polytope(4).unwrap()));
    cases.push((
        "4D two simplices",
        matrix(
            4,
            &[
                0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 1, 1, 1,
            ],
        ),
    ));
    // No unimodular triangulation.
    cases.push((
        "Reeve tetrahedron",
        matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]),
    ));
    for (name, vertices) in cases {
        for restriction in [Restriction::Unimodular, Restriction::Nondegenerate] {
            check_compact(name, &vertices, restriction);
        }
    }
}

#[test]
fn compact_formula_has_exactly_the_triangulations_of_random_polytopes() {
    let mut state = 1u64;
    let mut below = |n: i64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        i64::try_from(state >> 33).unwrap() % n
    };
    let (mut checked, mut without, mut several) = (0, 0, 0);
    while checked < 120 {
        let d = 2 + usize::try_from(below(3)).unwrap();
        let range = if d == 2 { 4 } else { 3 };
        let count = d + 1 + usize::try_from(below(3)).unwrap();
        let values: Vec<i64> = (0..count * d).map(|_| below(range)).collect();
        let vertices = matrix(d, &values);
        // Flat point sets and repeated points have no facets here.
        let Ok(facets) = facets(&vertices) else {
            continue;
        };
        if lattice_points(&vertices, &facets).unwrap().rows() > 9 {
            continue;
        }
        for restriction in [Restriction::Unimodular, Restriction::Nondegenerate] {
            let triangulations = check_compact("random", &vertices, restriction);
            without += usize::from(triangulations == 0);
            several += usize::from(triangulations > 1);
        }
        checked += 1;
    }
    assert!(without > 5 && several > 50, "{without} {several}");
}

#[test]
fn the_flag_clauses_can_be_interrupted_at_every_step() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let base = || Cnf::test_clauses(2, &[]);
    let labels = [0, 1, 2, 1, 2, 3];
    let mut polls = 0;
    loop {
        let asked = AtomicUsize::new(0);
        let interrupted = || asked.fetch_add(1, Ordering::Relaxed) == polls;
        let found = with_flag_until(base(), &labels, 3, 4, &interrupted).unwrap();
        if let Some(cnf) = found {
            let whole = with_flag(base(), &labels, 3, 4).unwrap();
            assert!(cnf.iter().eq(whole.iter()));
            break;
        }
        polls += 1;
    }
    assert_eq!(polls, 2);
}
