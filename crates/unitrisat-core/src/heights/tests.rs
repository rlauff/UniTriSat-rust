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
    // Empty tetrahedra of volume 2 and 3, where every fibre has one element,
    // and a polytope of dimension 5: no unimodular triangulation, but excess 0.
    for vertices in [
        matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 2]),
        matrix(3, &[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 3]),
        matrix(
            5,
            &[
                0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0,
                1, 0, 0, 0, 0, 0, 1, 0, 2, -1, 1, 1,
            ],
        ),
    ] {
        let (points, facets) = polytope(&vertices);
        for start in [Start::Norm, Start::Facets] {
            let mut session = Session::new(&points, &facets, start, 1);
            assert_eq!(session.advance(1000, &mut || false), None);
            let engine = session.engine.as_ref().unwrap();
            assert!(engine.solved());
            assert!(session.is_over() && session.refused == REFUSALS);
            let refused = certify(&points, &facets, &engine.heights, &mut || false);
            assert_eq!(refused, None);
        }
    }
}

#[test]
fn certificate_refuses_ties_and_missing_faces() {
    let (points, facets) = polytope(&families::hypercube(2).unwrap());
    assert_eq!(certify(&points, &facets, &[0; 4], &mut || false), None);
    assert!(certify(&points, &facets, &[0, 0, 0, 1], &mut || false).is_some());
    assert_eq!(certify(&points, &facets, &[0, 0, 0], &mut || false), None);
    // The boundary must lie on the facets, so that nothing is left uncovered.
    assert_eq!(
        certify(&points, &facets[1..], &[0, 0, 0, 1], &mut || false),
        None
    );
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
        let mut session = Session::new(&vertices, &facets, Start::Facets, 1);
        if let Some(found) = session.advance(1000, &mut || false) {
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
    engine.reset(&norm(&points, &mut random).unwrap());
    for _ in 0..300 {
        let support = engine.support(&mut random);
        for &p in &support {
            engine.direction[p] = if random.percent(50) { 1 } else { -1 };
        }
        let start = (engine.heights.clone(), engine.hash);
        engine.begin_ray(&support);
        for _ in 0..REGIONS {
            let (before, last) = (engine.hash, engine.ray.at);
            if !engine.next_region(&support) {
                break;
            }
            // One step less changes nothing but ties.
            let step = engine.ray.at - last;
            fresh.reset(&engine.heights.clone());
            fresh.direction.copy_from_slice(&engine.direction);
            assert_eq!((engine.ties, engine.hash), (fresh.ties, fresh.hash));
            fresh.go(&support, -1);
            if fresh.ties == 0 && step > 1 {
                assert_eq!(fresh.hash, before);
            }
        }
        if random.percent(50) {
            engine.undo_ray(&support);
            assert_eq!((engine.heights.clone(), engine.hash), start);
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

#[test]
fn an_interrupted_session_makes_the_same_search() {
    let (points, facets) = polytope(&families::scaled_simplex(4, 3).unwrap());
    for start in [Start::Norm, Start::Facets] {
        for seed in 0..3 {
            let mut session = Session::new(&points, &facets, start, seed);
            let whole = session.advance(1_000_000, &mut || false);
            assert!(whole.is_some() && session.is_over());
            // Stopped at every poll in turn, also in the certificate.
            let mut session = Session::new(&points, &facets, start, seed);
            let (mut found, mut calls) = (None, 0u64);
            while found.is_none() {
                assert!(!session.is_over());
                let mut polls = 0;
                calls += 1;
                found = session.advance(1_000_000, &mut || {
                    polls += 1;
                    polls > 1 + calls / 4
                });
            }
            assert!(calls > 1);
            assert_eq!(found, whole);
        }
    }
}

#[test]
fn the_start_from_facets_finds_and_certifies() {
    for (vertices, volume) in [
        (families::hypercube(3).unwrap(), 6),
        (families::hypercube(4).unwrap(), 24),
        (families::scaled_simplex(3, 4).unwrap(), 64),
        (families::cross_polytope(4).unwrap(), 16),
        (matrix(1, &[-2, 3]), 5),
    ] {
        let (points, facets) = polytope(&vertices);
        for seed in 0..3 {
            let mut session = Session::new(&points, &facets, Start::Facets, seed);
            let found = session.advance(1_000_000, &mut || false).unwrap();
            assert_eq!(found.simplices.len(), volume * (points.columns() + 1));
            assert!(session.is_over());
            let heights: Vec<i64> = found.heights.iter().map(|h| h.to_i64().unwrap()).collect();
            // The other checker takes few points only.
            assert!(
                points.rows() > 20 || is_quadratic(&points, &found.simplices, &heights, volume)
            );
        }
    }
    // Without facets there are no forms.
    let (points, _) = polytope(&families::hypercube(3).unwrap());
    let mut session = Session::new(&points, &[], Start::Facets, 1);
    assert_eq!(session.advance(1000, &mut || false), None);
    assert!(session.is_over());
}

#[test]
fn the_forms_keep_their_pool_and_their_numbers_small() {
    let (points, facets) = polytope(&families::cross_polytope(4).unwrap());
    let mut random = Random(3);
    let mut forms = Forms::new(&points, &facets, 4, &mut random).unwrap();
    // The 16 facet normals up to sign, then sums and differences.
    assert_eq!(forms.base, 8);
    assert!(forms.pool.len() > forms.base && forms.pool.len() <= POOL);
    assert_eq!(forms.pool.len(), forms.known.len());
    assert!(
        forms
            .pool
            .iter()
            .all(|form| { form.iter().find(|&&x| x != 0).is_some_and(|&x| x > 0) })
    );
    // Known forms, zero and forms with squares beyond an `i64` are not added.
    let size = forms.pool.len();
    assert!(!forms.add(vec![-1, -1, -1, -1]));
    assert!(!forms.add(vec![0; 4]));
    assert!(!forms.add(vec![i64::MAX / 2, 1, 0, 0]));
    assert!(!forms.add(vec![i64::MIN, 0, 0, 0]));
    assert_eq!(forms.pool.len(), size);
    // Weights beyond the bound of the start heights give no heights.
    let mut weights = vec![0; size];
    weights[0] = START_LIMIT;
    assert!(forms.values(&weights).is_none());
    weights[0] = 1;
    let (values, heights) = forms.values(&weights).unwrap();
    assert_eq!(values, forms.squares[0]);
    assert!(heights.iter().zip(&values).all(|(h, v)| h >> 22 == *v));
    // The descent ends by its rounds, and counts what it used.
    let mut engine = Engine::new(&points, &mut || false).unwrap();
    let mut rays = u64::MAX;
    assert!(forms.advance(&mut engine, &mut random, &mut rays, &mut || false));
    assert!(forms.best == 0 || forms.rounds == 4);
    assert_eq!(u64::MAX - rays, forms.spent);
    assert_eq!(forms.best_heights.len(), points.rows());
}

/// The determinant, by fraction-free elimination.
fn determinant(mut m: Vec<Vec<i128>>) -> i128 {
    let n = m.len();
    let (mut sign, mut previous) = (1i128, 1i128);
    for k in 0..n {
        let Some(pivot) = (k..n).find(|&i| m[i][k] != 0) else {
            return 0;
        };
        if pivot != k {
            m.swap(pivot, k);
            sign = -sign;
        }
        for i in k + 1..n {
            for j in k + 1..n {
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) / previous;
            }
        }
        previous = m[k][k];
    }
    sign * m[n - 1][n - 1]
}

/// Whether `simplices` are a quadratic triangulation of volume `volume`
/// induced by `heights`, with nothing of the certificate: unimodular cells
/// with every other lifted point strictly above them, as many as the volume,
/// and every clique of their edges in a cell. For few points only.
fn is_quadratic(points: &Matrix, simplices: &[u32], heights: &[i64], volume: usize) -> bool {
    let rows: Vec<&[i64]> = points.iter_rows().collect();
    let n = rows.len();
    let mut cells: Vec<&[u32]> = simplices.chunks_exact(points.columns() + 1).collect();
    cells.sort_unstable();
    cells.dedup();
    if cells.len() != volume || heights.len() != n || n > 20 {
        return false;
    }
    let row = |x: usize, lifted: bool| {
        let mut row: Vec<i128> = vec![1];
        row.extend(rows[x].iter().map(|&c| i128::from(c)));
        if lifted {
            row.push(i128::from(heights[x]));
        }
        row
    };
    for cell in &cells {
        let base = determinant(cell.iter().map(|&x| row(x as usize, false)).collect());
        if base.abs() != 1 {
            return false;
        }
        for x in 0..n {
            if cell.contains(&(x as u32)) {
                continue;
            }
            let mut lifted: Vec<Vec<i128>> = cell.iter().map(|&v| row(v as usize, true)).collect();
            lifted.push(row(x, true));
            // The last height has the cofactor `base`.
            if determinant(lifted) * base <= 0 {
                return false;
            }
        }
    }
    let masks: Vec<u32> = cells
        .iter()
        .map(|cell| cell.iter().fold(0, |mask, &x| mask | 1 << x))
        .collect();
    let edge = |a: usize, b: usize| {
        let both = 1u32 << a | 1 << b;
        masks.iter().any(|&mask| mask & both == both)
    };
    (1u32..1 << n).all(|set| {
        let members: Vec<usize> = (0..n).filter(|&x| set >> x & 1 == 1).collect();
        let clique = members
            .iter()
            .all(|&a| members.iter().all(|&b| a == b || edge(a, b)));
        !clique || masks.iter().any(|&mask| mask & set == set)
    })
}

#[test]
fn changed_heights_are_refused_or_right() {
    for (vertices, volume) in [
        (families::hypercube(3).unwrap(), 6),
        (families::scaled_simplex(2, 3).unwrap(), 9),
        (families::scaled_simplex(3, 2).unwrap(), 8),
        (families::cross_polytope(3).unwrap(), 8),
    ] {
        let (points, facets) = polytope(&vertices);
        let found = search(&points, &facets, 100_000, 1, &mut || false).unwrap();
        let heights: Vec<i64> = found.heights.iter().map(|h| h.to_i64().unwrap()).collect();
        assert!(is_quadratic(&points, &found.simplices, &heights, volume));
        // The checker of this test refuses what is wrong.
        let mut wrong = found.simplices.clone();
        wrong.truncate(wrong.len() - points.columns() - 1);
        assert!(!is_quadratic(&points, &wrong, &heights, volume - 1));
        assert!(!is_quadratic(
            &points,
            &found.simplices,
            &vec![0; heights.len()],
            volume
        ));
        let mut random = Random(11);
        let (mut accepted, mut refused) = (0, 0);
        for _ in 0..500 {
            let mut changed = heights.clone();
            for _ in 0..1 + random.below(2) {
                let (a, b) = (random.below(changed.len()), random.below(changed.len()));
                if random.percent(50) {
                    changed.swap(a, b);
                } else {
                    changed[a] = changed[b] + random.below(5) as i64 - 2;
                }
            }
            match certify(&points, &facets, &changed, &mut || false) {
                Some(again) => {
                    accepted += 1;
                    assert!(is_quadratic(&points, &again.simplices, &changed, volume));
                    let own: Vec<i64> = again.heights.iter().map(|h| h.to_i64().unwrap()).collect();
                    assert!(is_quadratic(&points, &again.simplices, &own, volume));
                }
                None => refused += 1,
            }
        }
        assert!(accepted > 0 && refused > 0, "{accepted} {refused}");
    }
}

#[test]
fn only_the_start_from_facets_takes_many_points() {
    // A segment with more points than the other starts take.
    let (points, facets) = polytope(&matrix(1, &[0, MOST_POINTS_PLAIN as i64]));
    assert_eq!(points.rows(), MOST_POINTS_PLAIN + 1);
    assert!(Session::new(&points, &facets, Start::Norm, 1).is_over());
    assert_eq!(search(&points, &facets, 1000, 1, &mut || false), None);
    let mut session = Session::new(&points, &facets, Start::Facets, 1);
    let found = session.advance(1_000_000, &mut || false).unwrap();
    assert_eq!(found.simplices.len(), 2 * MOST_POINTS_PLAIN);
    let (points, facets) = polytope(&matrix(1, &[0, MOST_POINTS as i64]));
    assert!(Session::new(&points, &facets, Start::Facets, 1).is_over());
}

#[test]
fn interrupted_tables_are_kept() {
    let (points, facets) = polytope(&families::scaled_simplex(3, 4).unwrap());
    let whole = Engine::new(&points, &mut || false).unwrap();
    let mut tables = Tables::new(&points).unwrap();
    let mut calls = 0;
    // One degree-2 fibre per call.
    while !tables.fill(&mut || {
        calls += 1;
        calls % 2 == 0
    }) {}
    assert_eq!(tables.done, tables.sums.len());
    assert_eq!(calls + 1, 2 * tables.sums.len());
    let engine = tables.engine();
    assert_eq!(engine.cubic, whole.cubic);
    assert_eq!(engine.standard.len(), whole.standard.len());
    // A session that is stopped after a few polls gets there too: the
    // certificate polls four times.
    let mut session = Session::new(&points, &facets, Start::Norm, 1);
    let (mut found, mut calls) = (None, 0u64);
    while found.is_none() && calls < 100_000 {
        let mut polls = 0;
        calls += 1;
        found = session.advance(1000, &mut || {
            polls += 1;
            polls > 8
        });
    }
    assert!(found.is_some() && calls > 10);
}

#[test]
fn the_certificate_needs_convex_heights() {
    let (points, facets) = polytope(&families::hypercube(2).unwrap());
    let found = certify(&points, &facets, &[0, 0, 0, 1], &mut || false).unwrap();
    let simplices = &found.simplices;
    let levels = [vec![0, 0, 0, 1]];
    let convex = convex_triangulation(&points, &facets, simplices, &levels, &mut || false);
    assert!(matches!(convex, Ok(Some(_))));
    // A stop between the parts is no answer.
    let stopped = convex_triangulation(&points, &facets, simplices, &levels, &mut || true);
    assert!(matches!(stopped, Ok(None)));
    // Under these heights the other diagonal is the lower one.
    let levels = [vec![0, 0, 0, -1]];
    let other = convex_triangulation(&points, &facets, simplices, &levels, &mut || false);
    assert!(matches!(other, Ok(None)));
}

#[test]
fn cliques_of_another_size_are_no_simplices() {
    // A triangle with a pendant edge: the edge is a maximal clique of two.
    let mut graph = Graph::new(4);
    for (a, b) in [(0, 1), (0, 2), (1, 2), (2, 3)] {
        graph.insert(a, b);
    }
    assert_eq!(clique_simplices(&graph, 3, &mut || false), None);
    assert_eq!(clique_simplices(&graph, 2, &mut || false), None);
    // Without it the triangle is the one simplex; a stop is no answer.
    let mut graph = Graph::new(3);
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        graph.insert(a, b);
    }
    assert_eq!(
        clique_simplices(&graph, 3, &mut || false),
        Some(vec![0, 1, 2])
    );
    assert_eq!(clique_simplices(&graph, 3, &mut || true), None);
}
