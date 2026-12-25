use super::*;
use crate::{hull, lattice};

fn run(vertices: &[i64], columns: usize, options: &Options) -> (Answer, Stats, Matrix) {
    let vertices = Matrix::new(columns, vertices.to_vec()).unwrap();
    let facets = hull::facets(&vertices).unwrap();
    let points = lattice::lattice_points(&vertices, &facets).unwrap();
    let stop = Arc::new(AtomicBool::new(false));
    let (answer, stats) = search(&points, &facets, options, &stop, None).unwrap();
    (answer, stats, points)
}

const SQUARE: [i64; 8] = [0, 0, 1, 0, 0, 1, 1, 1];
const CUBE: [i64; 24] = [
    0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1,
];
const REEVE: [i64; 12] = [0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 3];

#[test]
fn edges_are_numbered_densely() {
    let mut seen = Vec::new();
    for b in 0..6 {
        for a in 0..b {
            seen.push(edge(a, b));
            assert_eq!(edge(a, b), edge(b, a));
        }
    }
    assert_eq!(seen, (0..15).collect::<Vec<_>>());
}

#[test]
fn unimodularity_of_cliques() {
    let rows: Vec<&[i64]> = vec![&[0, 0], &[1, 0], &[0, 1], &[1, 1], &[2, 1]];
    assert_eq!(unimodular(&rows, &[0, 1, 2]), Some(true));
    assert_eq!(unimodular(&rows, &[0, 3]), Some(true));
    assert_eq!(unimodular(&rows, &[0, 4]), Some(true));
    // Collinear points and a triangle of area 1 (normalised volume 2).
    assert_eq!(unimodular(&rows, &[0, 3, 0]), Some(false));
    assert_eq!(unimodular(&rows, &[1, 2, 4]), Some(false));
    assert_eq!(unimodular(&rows, &[0, 1, 4]), Some(true));
    assert_eq!(unimodular(&rows, &[0, 2, 4]), Some(false));
}

#[test]
fn symmetry_groups() {
    let square = Matrix::new(2, SQUARE.to_vec()).unwrap();
    assert_eq!(group::symmetries(&square, 1000).len(), 8);
    let cube = Matrix::new(3, CUBE.to_vec()).unwrap();
    assert_eq!(group::symmetries(&cube, 1000).len(), 48);
    // Affine but not a coordinate permutation: the triangle (0,0), (1,0), (0,1).
    let triangle = Matrix::new(2, vec![0, 0, 1, 0, 0, 1]).unwrap();
    assert_eq!(group::symmetries(&triangle, 1000).len(), 6);
    assert_eq!(group::symmetries(&cube, 5).len(), 5);
}

#[test]
fn finds_and_counts_on_the_cube() {
    for regular in [false, true] {
        let options = Options {
            regular,
            ..Options::default()
        };
        let (answer, _, points) = run(&CUBE, 3, &options);
        let Answer::Found(found) = answer else {
            panic!("no triangulation")
        };
        assert_eq!(found.simplices.len(), 6 * 4);
        assert_eq!(found.heights.is_some(), regular);
        assert!(
            is_triangulation(&points, &hull::facets(&points).unwrap(), &found.simplices).unwrap()
        );
        // 64 of the 74 triangulations of the cube are unimodular and flag; all are regular
        // (the count agrees with the serial enumeration in the differential test).
        let counting = Options {
            all: true,
            ..options
        };
        let (answer, stats, _) = run(&CUBE, 3, &counting);
        assert_eq!(answer, Answer::None);
        assert_eq!(stats.found, 64);
    }
}

#[test]
fn square_has_two() {
    let options = Options {
        all: true,
        ..Options::default()
    };
    let (_, stats, _) = run(&SQUARE, 2, &options);
    assert_eq!(stats.found, 2);
}

#[test]
fn refutes_without_unimodular_triangulation() {
    for symmetry in [Break::None, Break::Lex(10)] {
        let options = Options {
            symmetry,
            ..Options::default()
        };
        assert_eq!(run(&REEVE, 3, &options).0, Answer::None);
    }
}

#[test]
fn height_conflicts_are_found() {
    // Rows w0 + w1 < w2 + w3 and w2 + w3 < w0 + w1 contradict each other.
    let rows = [
        Row {
            low: [0, 1],
            high: [2, 3],
        },
        Row {
            low: [2, 3],
            high: [0, 1],
        },
    ];
    let mut fallbacks = 0;
    assert_eq!(
        decide(&rows, 4, &mut fallbacks).unwrap(),
        Verdict::Conflict(vec![0, 1], Some(vec![1, 1]))
    );
    let Verdict::Heights(w) = decide(&rows[..1], 4, &mut fallbacks).unwrap() else {
        panic!()
    };
    assert!(Integer::from(&w[0] + &w[1]) < Integer::from(&w[2] + &w[3]));
}

#[test]
fn a_session_goes_on_after_interruptions() {
    let vertices = Matrix::new(3, CUBE.to_vec()).unwrap();
    let facets = hull::facets(&vertices).unwrap();
    let points = lattice::lattice_points(&vertices, &facets).unwrap();
    let options = Options {
        all: true,
        ..Options::default()
    };
    let mut session = Session::new(&points, &facets, &options).unwrap();
    // Stopped before and after the clauses of the start.
    let stop = Arc::new(AtomicBool::new(true));
    assert_eq!(session.advance(&stop, None).unwrap(), Answer::Unknown);
    stop.store(false, Ordering::Relaxed);
    let past = Some(Instant::now());
    for _ in 0..3 {
        assert_eq!(session.advance(&stop, past).unwrap(), Answer::Unknown);
    }
    // Interruptions at arbitrary places keep the count exact.
    let mut slices = 0u64;
    loop {
        slices += 1;
        let end = Instant::now() + std::time::Duration::from_micros(50 * slices);
        match session.advance(&stop, Some(end)).unwrap() {
            Answer::Unknown => {}
            answer => {
                assert_eq!(answer, Answer::None);
                break;
            }
        }
    }
    assert_eq!(session.stats().found, 64);
}

#[test]
#[cfg_attr(debug_assertions, ignore = "too slow without optimization")]
fn counts_exclude_flag_triangulations_that_are_not_regular() {
    // The counts of a serial enumeration with exact checks. Only height
    // conflicts tell the two apart.
    for (regular, count) in [(false, 6180), (true, 6178)] {
        for symmetries in [1, 1000] {
            let options = Options {
                regular,
                symmetries,
                all: true,
                ..Options::default()
            };
            let (answer, stats, _) = run(&[0, 0, 4, 0, 0, 4], 2, &options);
            assert_eq!((answer, stats.found), (Answer::None, count));
            assert_eq!(stats.conflicts > 0, regular);
        }
    }
}

#[test]
fn inputs_that_would_get_a_wrong_answer_are_refused() {
    let options = Options::default();
    let run = |points: &Matrix, facets: &[Facet]| {
        search(points, facets, &options, &Arc::default(), None).map(|(answer, _)| answer)
    };
    let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1]).unwrap();
    let facets = crate::hull::facets(&square).unwrap();
    assert!(matches!(run(&square, &facets), Ok(Answer::Found(_))));
    // No facets, not enough, a face that is no facet, one cut off.
    let bad = |normal: [i64; 2], bound| {
        let mut all = facets.clone();
        all.push(Facet {
            normal: normal.to_vec(),
            bound,
        });
        all
    };
    for facets in [vec![], facets[..2].to_vec(), bad([1, 1], 2), bad([1, 1], 1)] {
        assert!(matches!(run(&square, &facets), Err(FibreError::Input)));
    }
    // A segment in the plane and a square in space.
    let segment = Matrix::new(2, vec![0, 0, 1, 0]).unwrap();
    let flat = Matrix::new(3, vec![0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0]).unwrap();
    for points in [segment, flat] {
        assert!(matches!(run(&points, &[]), Err(FibreError::Input)));
    }
}
