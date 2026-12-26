//! Complete enumerations compared with results of the search that this one
//! replaced: it solved another formula, with a clause for every pair of
//! simplices whose interiors meet. `data/triangulations.tsv` was written by its
//! last version (git tag `pairwise-formula`).
//!
//! A line has the number of columns, the vertices, the kind of simplices, the
//! goal, the number of targets and a hash of the sorted list of targets, each a
//! sorted list of simplices, which are lists of point indices.
#![allow(clippy::disallowed_macros, reason = "integration tests assert results")]

use unitrisat::{Goal, Matrix, Mode, Outcome, Retain, Search, Settings, Simplices, Solver};

fn hash(sorted: &[Vec<Vec<u32>>]) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    let mut add = |x: u32| hash = (hash ^ u64::from(x)).wrapping_mul(0x100_0000_01b3);
    for triangulation in sorted {
        for simplex in triangulation {
            simplex.iter().copied().for_each(&mut add);
            add(u32::MAX);
        }
        add(u32::MAX - 1);
    }
    hash
}

#[test]
fn enumerations_equal_those_of_the_pairwise_formula() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let (mut lines, mut nonempty) = (0, 0);
    for line in include_str!("data/triangulations.tsv").lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let [columns, vertices, kind, goal, count, expected] = fields[..] else {
            panic!("{line}");
        };
        let vertices = vertices.split(',').map(|x| x.parse().unwrap()).collect();
        let vertices = Matrix::new(columns.parse().unwrap(), vertices).unwrap();
        let settings = Settings::default()
            .with_goal(Goal::All)
            .with_simplices(match kind {
                "uni" => Simplices::Unimodular,
                _ => Simplices::Nondegenerate,
            })
            .with_regular(matches!(goal, "regular" | "quadratic"))
            .with_flag(matches!(goal, "flag" | "quadratic"));
        let count: usize = count.parse().unwrap();
        let expected = u64::from_str_radix(expected, 16).unwrap();
        lines += 1;
        nonempty += usize::from(count > 0);
        for (mode, solver) in [
            (Mode::Auto, Solver::PicoSat),
            (Mode::Split, Solver::Cadical),
            (Mode::Compact, Solver::Cadical),
        ] {
            let settings = settings.with_mode(mode).with_solver(solver);
            let report = pool
                .install(|| Search::new(&vertices, &settings).retain(Retain::All).run())
                .unwrap();
            assert_eq!(report.outcome, Outcome::Complete);
            let mut found: Vec<Vec<Vec<u32>>> = report
                .retained()
                .map(|t| {
                    let mut simplices: Vec<_> =
                        t.simplices().map(|s| s.points().to_vec()).collect();
                    simplices.sort();
                    simplices
                })
                .collect();
            found.sort();
            let context = format!("{mode:?} {solver:?} {line}");
            assert_eq!(found.len(), count, "{context}");
            assert_eq!(hash(&found), expected, "{context}");
        }
    }
    assert!(lines >= 500 && nonempty >= 300, "{lines} {nonempty}");
}
