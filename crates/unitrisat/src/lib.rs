//! Exact SAT-based search for unimodular, regular, flag and quadratic
//! triangulations of lattice polytopes.
//!
//! ```
//! use unitrisat::{Matrix, Retain, Search, Settings};
//!
//! // The unit square, one vertex per row.
//! let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
//! let report = Search::new(&square, &Settings::default())
//!     .retain(Retain::First)
//!     .run()?;
//! let triangulation = report.retained().next().ok_or("no triangulation")?;
//! assert_eq!(triangulation.simplices().len(), 2); // two unit triangles
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Overview
//!
//! UniTriSat decides whether a lattice polytope `P` has a triangulation of a
//! requested kind, finds one, or enumerates and counts all of them. It lists
//! the lattice points of `P` and every candidate simplex on them, encodes
//! "these simplices cover `P` without overlapping" as a SAT formula with one
//! variable per simplex, and hands it to a vendored SAT solver. Each solution
//! is a triangulation; the requested properties are then checked exactly, or
//! encoded in the formula itself.
//!
//! Every decision is exact: simplex intersections use bounded integer
//! arithmetic (`i64`, widened to `i128`), convex hulls and regularity linear
//! programs use GMP rationals through cddlib, and no floating-point result
//! decides an answer.
//!
//! Give the vertices as a [`Matrix`] (one vertex per row, any number of
//! columns; the vertices may span a lower-dimensional affine subspace, of
//! dimension 2 to 10), describe the target in [`Settings`], and run a
//! [`Search`]. The [`Report`]
//! says how the search ended ([`Outcome`]) and what it counted ([`Counts`]).
//!
//! ## What a target is
//!
//! A *triangulation* of `P` here is a set of lattice simplices with vertices
//! among the lattice points of `P` whose union is `P` and any two of which
//! meet in a common face (possibly empty). The [`Settings`] select which ones
//! are *targets*, the triangulations the search looks for and counts:
//!
//! - **Unimodular** ([`Simplices::Unimodular`], the default): every simplex
//!   has normalized volume 1, that is, its edge vectors from one vertex form
//!   a basis of the lattice of the affine hull of `P`.
//! - **Nondegenerate** ([`Simplices::Nondegenerate`]): any full-dimensional
//!   lattice simplex is allowed.
//! - **Regular** ([`Settings::regular`]): induced by a height function: lift
//!   each vertex `p` to `(p, h(p))`; the lower faces of the convex hull of the
//!   lifted points project onto the simplices of the triangulation.
//! - **Flag** ([`Settings::flag`]): every minimal non-face has two elements,
//!   so the triangulation is the clique complex of its edge graph.
//! - **Quadratic**: regular and flag (set both). Unimodular quadratic
//!   triangulations give squarefree quadratic initial ideals of the toric
//!   ideal of `P`.
//!
//! # Asking only for what you need
//!
//! A search computes and keeps only what the call asks for. By default a
//! [`Search`] stores no triangulation, runs no regularity LP and no flag
//! check, reports no progress and drops its geometry: the [`Report`] holds
//! counts and timings. Everything else is opt-in:
//!
//! | I want | Ask for | What it costs |
//! |---|---|---|
//! | to know whether a target exists | [`Search::run`] with [`Goal::First`] (default): [`Outcome::Found`] or [`Outcome::Complete`] with zero targets | stops at the first target |
//! | how many targets there are | [`Goal::All`] and [`Report::counts`] | full enumeration; nothing stored |
//! | one target, to look at | [`Search::retain`]`(`[`Retain::First`]`)`, then [`Report::retained`] | one triangulation and the geometry kept |
//! | every target in memory | [`Retain::All`], or [`triangulate`] | memory grows with the count |
//! | to process targets as they are found | [`Search::for_each_target`] | nothing stored; the callback borrows each one |
//! | to see non-targets too | [`Search::for_each_candidate`] | as above, for every triangulation encountered |
//! | a property the search did not check | [`Triangulation::is_regular`], [`Triangulation::is_flag`] on a visited or retained triangulation | one LP or one flag check, for that triangulation only |
//! | heights that prove regularity | [`Triangulation::regularity_witness`] | one LP, for that triangulation only |
//! | lattice points and simplices, no solving | [`Geometry::new`] | no SAT formula, no solver |
//! | several searches on one polytope | [`Geometry::new`] once, then [`Search::on`] for each | geometry computed once |
//! | to end a search early | [`Settings::max_solutions`], [`Settings::timeout`], a [`StopToken`], or [`ControlFlow::Break`](std::ops::ControlFlow::Break) from a visitor | counts become lower bounds |
//!
//! A visitor receives a [`Candidate`]: the triangulation plus what the search
//! already established about it ([`Candidate::is_target`],
//! [`Candidate::regular`], [`Candidate::flag`]). Read those first; call the
//! lazy checks only for what is still unknown.
//!
//! ```
//! use std::{ops::ControlFlow, sync::atomic::{AtomicU64, Ordering}};
//! use unitrisat::{Goal, Search, Settings, families};
//!
//! // Count the flag triangulations of the unit cube, and check regularity
//! // only for those: one LP each, none for the others.
//! let cube = families::hypercube(3)?;
//! let regular_flag = AtomicU64::new(0);
//! let settings = Settings::default().with_goal(Goal::All).with_flag(true);
//! let report = Search::new(&cube, &settings)
//!     .for_each_target(|candidate| {
//!         if matches!(candidate.triangulation().is_regular(), Ok(true)) {
//!             regular_flag.fetch_add(1, Ordering::Relaxed);
//!         }
//!         ControlFlow::Continue(())
//!     })
//!     .run()?;
//! assert!(report.outcome.is_exhaustive());
//! // Every triangulation of the 3-cube is regular.
//! assert_eq!(report.counts.flag, Some(regular_flag.load(Ordering::Relaxed)));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Runnable programs for each of these patterns are in the [`examples/`]
//! directory: `first_triangulation`, `count_regular`, `stream_quadratic`,
//! `geometry_only` and `progress_and_stop`.
//!
//! # Exactness and incomplete results
//!
//! The [`Outcome`] of a [`Report`] says what its [`Counts`] mean:
//!
//! - [`Outcome::Complete`]: the search was exhausted. The target count (the
//!   [`Counts`] field of the strictest requested property) is exact, and zero
//!   targets proves that none exists.
//! - [`Outcome::Found`]: a [`Goal::First`] search found a target and stopped.
//! - [`Outcome::Capped`], [`Outcome::TimedOut`], [`Outcome::Stopped`]: the
//!   search was cut short by [`Settings::max_solutions`],
//!   [`Settings::timeout`], or a [`StopToken`] or visitor. Every count is a
//!   lower bound, and a missing target proves nothing
//!   ([`Outcome::is_lower_bound`]).
//!
//! Some options trade complete counts for speed. Even after
//! [`Outcome::Complete`], these counts are lower bounds or describe a
//! restricted set:
//!
//! - With both `regular` and `flag`, non-flag triangulations are no longer
//!   tested for regularity once a regular one is seen, so
//!   [`Counts::regular`] is a lower bound. The flag and quadratic counts stay
//!   exact. [`Settings::max_regularity_tests`] caps those extra tests; if it
//!   skipped one before any regular triangulation was seen,
//!   [`Counts::regularity_limited`] is set.
//! - [`Settings::regular_learn`] skips every candidate that contains a
//!   learned nonregular configuration, so [`Counts::triangulations`] and
//!   [`Counts::flag`] cover only the triangulations encountered. The regular
//!   count is unaffected.
//! - [`Settings::flag_sat`] restricts the SAT search to flag
//!   triangulations, and [`Settings::flag_carrier`] excludes many non-flag
//!   ones: [`Counts::triangulations`] then counts only those that remain,
//!   and [`Counts::regular`] is `None` (regular flag triangulations are
//!   counted in [`Counts::quadratic`]).
//! - [`Settings::break_symmetries`] removes symmetric copies in
//!   first-target searches. It preserves whether a target exists; counts are
//!   lower bounds, not orbit counts.
//! - [`Settings::short_first`], on by default for the first unimodular
//!   target, restricts the candidate simplices of a first-target search.
//!   [`Outcome::Complete`] still means that no target exists, since the last
//!   set has all simplices; the counts are those of the last set searched. A
//!   search for a flag or quadratic triangulation can also be complete
//!   without any candidate set: all counts are then zero.
//!
//! Errors are separate from incomplete results: [`Search::run`] returns
//! `Err` only when a stage fails (see [`ErrorKind`]); stopping early is
//! `Ok`.
//!
//! # Solvers and modes
//!
//! [`Settings::solver`] picks the SAT solver; all three are compiled from
//! vendored sources:
//!
//! | [`Solver`] | Notes |
//! |---|---|
//! | [`Solver::PicoSat`] (default) | Supports every option. |
//! | [`Solver::Cadical`] | Supports every option. |
//! | [`Solver::Kissat`] | First-target searches without `regular`, `flag` or `flag_carrier`, in serial, split or compact mode: it cannot take clauses after its first solve. Not available on Windows. |
//!
//! [`Settings::mode`] picks how the formula is solved:
//!
//! | [`Mode`] | How |
//! |---|---|
//! | [`Mode::Auto`] (default) | [`Mode::Compact`], with [`Settings::short_first`] for the first unimodular target; with [`Goal::All`] on several threads mostly [`Mode::Split`]. |
//! | [`Mode::Serial`] | One solver on the full formula. |
//! | [`Mode::Split`] | The formula of [`Mode::Compact`], split by which simplex contains a fixed generic interior point: one solver per group of these simplices, on the rayon threads. |
//! | [`Mode::Incremental`] | One solver on a reduced formula; intersection clauses are computed on the other threads and added while it solves. |
//! | [`Mode::Compact`] | One solver on a formula linear in the number of simplices, with auxiliary variables and no intersection computation. [`Solver::Kissat`] is usually the fastest solver for the first triangulation of a large polytope. |
//!
//! [`Settings::flag_sat`] encodes flagness in the formula,
//! [`Settings::flag_carrier`] adds carrier constraints and an exact flag
//! check, and [`Settings::break_symmetries`] adds symmetry-breaking clauses.
//! With [`Settings::short_first`], the default for the first unimodular
//! target, a search first tries to build a regular triangulation directly
//! (then [`Report::heights`] proves its regularity) and searches growing sets
//! of simplices with short edges, instead of listing all simplices first. This
//! can find a triangulation where the complete formula does not fit in memory.
//! Before that, a search for a flag or quadratic triangulation tries two
//! methods that need no simplices: the height search of D. Corey and S. Payne
//! ([arXiv 2612.09770](https://arxiv.org/abs/2612.09770)), and a SAT search
//! over the edges and the sums of two and three lattice points, a view taken
//! from them and from J. A. De Loera, L. Ferroni, A. H. Morales and J. Rambau
//! ([arXiv 2606.11014](https://arxiv.org/abs/2606.11014)), which can also show
//! that there is none.
//! The background, measurements and trade-offs are documented on GitHub:
//! [performance], [flag encoding], [carrier filtering], [symmetry breaking],
//! [regularity learning] and [incremental solving].
//!
//! # Threads and progress
//!
//! A search runs on the threads of the current [rayon] pool (in incremental
//! mode, on as many threads as it has): the global pool by default, or your
//! own when the search is built and run inside `pool.install`. A [`Search`]
//! stays on the thread that built it (it is not `Send`); its [`Report`] and
//! [`Error`] can go anywhere. Visitors may run concurrently on several
//! threads, so they must be `Sync`.
//!
//! ```
//! use unitrisat::{Outcome, Search, Settings, families};
//!
//! let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build()?;
//! let cube = families::hypercube(3)?;
//! let report = pool.install(|| Search::new(&cube, &Settings::default()).run())?;
//! assert_eq!(report.outcome, Outcome::Found);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`Search::progress`] receives [`Progress`] events: stage transitions and,
//! while classifying with a regularity or flag check, live counts about every
//! 100 ms. The callback always
//! runs on the thread that called [`Search::run`].
//!
//! # Crate features
//!
//! | Feature | Default | Effect |
//! |---|---|---|
//! | `cuda` | off | [`IntersectionBackend::Gpu`] computes simplex intersections with CUDA. The driver and NVRTC are loaded at run time, so building needs no CUDA toolkit. Without the feature, or when no usable device is found, the search falls back to the exact CPU path. |
//! | `unstable` | off | Enables `low_level`, the pipeline stages behind [`Search`]. **No stability promise:** it may change in any release, including patch releases. |
//!
//! # Building
//!
//! The first build compiles GMP (through `gmp-mpfr-sys`) and the vendored
//! solvers from source, which takes several minutes. It needs:
//!
//! - a C and a C++ compiler, `make` and `m4` (for GMP);
//! - libclang, for the Kissat bindings generated by bindgen (not on Windows).
//!
//! On Debian or Ubuntu: `sudo apt install build-essential m4 libclang-dev`.
//! No system GMP, SAT solver or cddlib is used.
//!
//! **Linking:** the vendored PicoSAT, CaDiCaL and cddlib are linked
//! statically and export their C and C++ symbols without a prefix. A binary
//! that uses `unitrisat` therefore cannot also link another copy of one of
//! these libraries, for example through `rustsat-cadical` or another `-sys`
//! crate: the link fails with duplicate symbols, or the copies are mixed
//! silently.
//!
//! # Platform support
//!
//! Linux (x86_64) is the main platform. CI also builds and tests macOS on
//! Apple Silicon and Windows with the GNU toolchain under MSYS2. Windows with
//! MSVC is not supported, because GMP does not build with it. Kissat is
//! unavailable on Windows ([`SettingsError::KissatUnavailable`]).
//!
//! # Minimum supported Rust version
//!
//! Rust 1.97. A higher minimum version is noted in the changelog and released
//! as a minor version.
//!
//! # Command-line tool
//!
//! The `unitrisat` command runs searches on text files of polytopes, with
//! parallel processing, live progress, TSV output and resumable runs:
//!
//! ```sh
//! cargo install --locked --git https://github.com/rlauff/UniTriSat-rust unitrisat-cli
//! ```
//!
//! See the [repository README] for its options.
//!
//! # Citing
//!
//! If you use UniTriSat in research, please cite it as described in
//! [`CITATION.cff`].
//!
//! # License
//!
//! GPL-3.0-only. The bundled solvers keep their licenses: PicoSAT and
//! CaDiCaL are MIT, cddlib is GPL-2.0-or-later, Kissat (through
//! `rustsat-kissat`) is MIT and GMP (through `gmp-mpfr-sys`) is
//! LGPL-3.0-or-later.
//!
//! [`examples/`]: https://github.com/rlauff/UniTriSat-rust/tree/main/crates/unitrisat/examples
//! [performance]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/PERFORMANCE.md
//! [flag encoding]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/FLAG_SAT.md
//! [carrier filtering]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/FLAG_CARRIER.md
//! [symmetry breaking]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/SYMMETRY.md
//! [regularity learning]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/REGULAR_LEARNING.md
//! [incremental solving]: https://github.com/rlauff/UniTriSat-rust/blob/main/docs/INCREMENTAL.md
//! [rayon]: https://docs.rs/rayon
//! [repository README]: https://github.com/rlauff/UniTriSat-rust#readme
//! [`CITATION.cff`]: https://github.com/rlauff/UniTriSat-rust/blob/main/CITATION.cff

#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![cfg_attr(
    not(test),
    deny(
        clippy::unwrap_used,
        clippy::expect_used,
        clippy::panic,
        clippy::todo,
        clippy::unimplemented,
        clippy::unreachable,
        clippy::disallowed_macros,
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        clippy::panic_in_result_fn,
        clippy::assertions_on_constants
    )
)]
#![cfg_attr(
    test,
    allow(
        clippy::disallowed_macros,
        reason = "tests may assert; production code may not"
    )
)]
#![deny(unused_crate_dependencies)]

pub use unitrisat_core::matrix::{MAX_VALUES, Matrix, ShapeError};

/// Vertex sets of standard polytope families, as [`Matrix`] values.
///
/// Each function returns one vertex per row, ready for [`Search::new`] or
/// [`Geometry::new`]. They fail with [`FamilyError`](families::FamilyError)
/// for dimension 0, for more than [`MAX_VALUES`] coordinates, or when a
/// coordinate does not fit `i64`.
///
/// ```
/// use unitrisat::families;
///
/// let square = families::hypercube(2)?; // (0,0), (1,0), (0,1), (1,1)
/// assert_eq!((square.rows(), square.columns()), (4, 2));
/// let octahedron = families::cross_polytope(3)?;
/// assert_eq!(octahedron.rows(), 6);
/// let triangle = families::scaled_simplex(2, 3)?; // 3·e1, 3·e2, origin
/// assert_eq!(triangle.values(), &[3, 0, 0, 3, 0, 0]);
/// let cyclic = families::cyclic(2, 4)?; // (i, i²) for i = 0..4
/// assert_eq!(cyclic.rows(), 4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub mod families {
    pub use unitrisat_core::families::{
        FamilyError, cross_polytope, cyclic, hypercube, scaled_simplex,
    };
}

/// Reading polytopes from text, in the format of the command-line tool.
///
/// A file is a sequence of polytopes (records), each a list of vertices.
/// Two syntaxes may be mixed:
///
/// - **Whitespace blocks:** consecutive lines of blank-separated integers,
///   one vertex per line. A blank line, a comment line or a nested-array
///   line ends the block.
/// - **Nested arrays:** one whole polytope on a line, `[[0,0],[1,0],[0,1]]`.
///
/// Lines whose first non-blank character is `#` are comments. Coordinates
/// must fit `i64`, and all vertices of one polytope need the same number of
/// coordinates. Malformed input is an [`InputError`](input::InputError) with
/// its line number, never skipped.
///
/// [`open_points`](input::open_points) reads a file;
/// [`PointRecords::new`](input::PointRecords::new) reads any
/// [`BufRead`](std::io::BufRead):
///
/// ```
/// use unitrisat::input::PointRecords;
///
/// let text = "# a square and a triangle\n0 0\n1 0\n0 1\n1 1\n\n[[0,0],[2,0],[0,2]]\n";
/// let polytopes = PointRecords::new(text.as_bytes()).collect::<Result<Vec<_>, _>>()?;
/// assert_eq!(polytopes.len(), 2);
/// assert_eq!(polytopes[0].line, 2); // one-based line where it starts
/// assert_eq!(polytopes[1].vertices.rows(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub mod input {
    pub use unitrisat_core::input::{InputError, PointRecord, PointRecords, open_points};
    pub use unitrisat_core::io::LineError;
}

/// Implements `ALL`, `as_str`, `FromStr` and `Display` for a unit-variant enum.
macro_rules! vocabulary {
    ($name:ident, $what:literal, [$($variant:ident => $text:literal),+ $(,)?]) => {
        impl $name {
            /// Every value, in declaration order.
            pub const ALL: &'static [Self] = &[$(Self::$variant),+];

            /// The stable lowercase spelling, as accepted by
            /// [`FromStr`](std::str::FromStr).
            #[must_use]
            pub const fn as_str(self) -> &'static str {
                match self {
                    $(Self::$variant => $text,)+
                }
            }
        }

        impl ::std::str::FromStr for $name {
            type Err = $crate::ParseValueError;

            fn from_str(text: &str) -> Result<Self, Self::Err> {
                Self::ALL
                    .iter()
                    .copied()
                    .find(|value| value.as_str() == text)
                    .ok_or_else(|| $crate::ParseValueError {
                        what: $what,
                        value: text.to_owned(),
                        expected: &[$($text),+],
                    })
            }
        }

        impl ::std::fmt::Display for $name {
            fn fmt(&self, f: &mut ::std::fmt::Formatter<'_>) -> ::std::fmt::Result {
                f.write_str(self.as_str())
            }
        }
    };
}

mod error;
mod geometry;
#[cfg(feature = "unstable")]
#[cfg_attr(docsrs, doc(cfg(feature = "unstable")))]
pub mod low_level;
mod search;
mod settings;

pub use error::{Error, ErrorKind};
pub use geometry::{Geometry, Heights, Simplex, Triangulation};
pub use search::{
    Candidate, Counts, Outcome, Progress, Report, Retain, Search, StageTimes, StopToken,
};
pub use settings::{
    Goal, IntersectionBackend, KissatConflict, Mode, ParseValueError, Settings, SettingsError,
    Simplices, Solver,
};

/// Searches the polytope with these vertices and retains every target found.
///
/// A shorthand for `Search::new(vertices, settings).retain(Retain::All).run()`:
/// the [`Report`] holds the targets in [`Report::triangulations`] (sorted)
/// and the geometry to read them with ([`Report::retained`]). With
/// [`Goal::First`] (the default) that is at most one triangulation. To count
/// without storing, or to stream targets, use [`Search`] directly.
///
/// # Errors
///
/// As [`Search::run`]: incompatible settings
/// ([`ErrorKind::Settings`]) or the failure of a stage.
///
/// # Examples
///
/// ```
/// use unitrisat::{Goal, Settings, families, triangulate};
/// let cube = families::hypercube(3)?;
/// let report = triangulate(&cube, &Settings::default().with_goal(Goal::All))?;
/// assert_eq!(report.triangulations.len(), 72);
/// for t in report.retained() {
///     assert_eq!(t.simplices().len(), 6);
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn triangulate(vertices: &Matrix, settings: &Settings) -> Result<Report, Error> {
    Search::new(vertices, settings).retain(Retain::All).run()
}
