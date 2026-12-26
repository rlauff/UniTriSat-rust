# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
The crates of this workspace are released together under one version.

## [0.1.0] - Unreleased

First release on crates.io: `unitrisat` (library), its implementation crates
`unitrisat-core`, `unitrisat-picosat`, `unitrisat-cadical`
and `unitrisat-cdd`, and the command-line tool `unitrisat-cli` (installed from
git; binary `unitrisat`). This is a Rust port of the Julia package
[UniTriSat](https://github.com/krhuang/UniTriSat).

### Added

- Exact SAT-based search for unimodular triangulations of lattice polytopes
  of any dimension, or for triangulations into any full-dimensional simplices
  (`--simplices=nondegenerate`). First solution by default; `--all`
  enumerates all triangulations of the requested type.
- The compact formula, linear in the number of simplices, for finding
  triangulations of large polytopes (`--mode=compact`: with one solver).
  Without `--mode` (`Mode::Auto`), all searches use it, so the first
  triangulation returned can differ from that of earlier versions. Runs resumed
  from a snapshot keep their saved mode.
- `--mode=split` splits the compact formula over the threads of the current
  rayon pool. Without `--mode`, `--all` searches do so by themselves when there
  are several threads, into so many parts that the solvers stay below some
  gigabytes. The set of triangulations and its count do not depend on the number
  of threads; with `--max-solutions`, which ones are counted does.
- Without `--mode`, searches for the first unimodular triangulation do not
  list all simplices unless smaller candidate sets have no solution. They
  first try to build a regular unimodular triangulation directly from random
  heights, verified by an exact certificate, then search growing sets of
  simplices with short edges. Not where
  the complete geometry or every candidate is asked for
  (`Search::keep_geometry`, `Search::for_each_candidate`); `--mode=compact`
  lists all simplices at once. With `Search::keep_last_geometry` or
  `Search::retain` alone, the geometry of such a report has only the simplices
  of the last candidate set (`Geometry::has_all_simplices`).
- `--solver=auto` (`Solver::Auto`), the default: PicoSAT, except in searches
  without `--mode` for the first unimodular triangulation without flag options.
  These solve large formulas with Kissat (not on Windows), and with `--regular`
  formulas of up to 30 million clauses with CaDiCaL, which needs about 2.5 times
  the memory. A solver that is named is used for every formula.
- The direct construction uses the threads of the current rayon pool and gives
  the same triangulation for every number of threads. A regular unimodular
  triangulation that its exact certificate accepts is returned without formula
  and SAT solver, unless the caller, a visitor or `Search::retain` sees the
  geometry. With `--parallel` each polytope has one thread.
- Without `--mode`, first-solution searches with `--flag` or `--flag-sat`
  start with two searches that list no simplices: a height
  search for quadratic triangulations (after Corey and Payne,
  arXiv 2612.09770), whose results are certified exactly, and for up to 100
  lattice points a SAT search over the edges (fibres after Corey and Payne and
  after De Loera, Ferroni, Morales and Rambau, arXiv 2606.11014), which can
  also show that there is no such triangulation. For quadratic triangulations it
  also uses variables for comparisons of heights (`fibre::Options::order`), and
  a facet without a triangulation of the requested type settles the polytope
  (`fibre::Options::faces`). If they have no early answer,
  they take growing turns with the search described above. They are not used with `--max-solutions`.
- The final summary of a first-solution search for flag or quadratic
  triangulations, in any mode, says "No unimodular flag triangulation" or "No
  quadratic triangulation", since such a search need not have looked at the
  others. Without `--mode`, a search for the first quadratic triangulation tests
  only flag triangulations for regularity, so its number of regular ones is a
  lower bound.
- The height search also starts from quadratic forms in the facet normals
  (`heights::Start::Facets`), with a descent over the weights of the forms
  before single heights change. It finds quadratic triangulations of smooth
  reflexive polytopes of dimension 5 and 6 with thousands of lattice points;
  the limit of the height search is now 5000 lattice points
  (`heights::MOST_POINTS`), was 500, and flag checks take up to 5120 points
  (`flag::MAX_POINTS`), was 1024. First-solution searches without any flag
  option try it once, in dimension 5 or more and for 100 lattice points or
  more, if no regular triangulation could be built directly, before they list
  simplices.
- Without `--mode`, searches for unimodular triangulations, also with `--all`,
  first look for a lattice point of a multiple `k P` that is no sum of `k`
  lattice points of the polytope `P` (`idp`). Such a point proves that there is
  no unimodular triangulation, is checked exactly, and ends the search without
  listing simplices. A bound on the work limits this to milliseconds, and to
  tenths of a second before steps that need more.
- First-solution searches without any flag option build a regular unimodular
  triangulation from the hyperplanes parallel to the facets if the random
  heights failed and the facet normals are unimodular, as for order, flow and
  transportation polytopes (`dicing`; after Haase, Paffenholz, Piechnik and
  Santos, arXiv 1405.1687). It passes the same exact certificate.
- Direct constructions in dimension 9 to 12 are faster: they use the test for
  points below a simplex that lower dimensions had.
- Repeated projection (`heights::Projection`; Haase, Paffenholz, Piechnik and
  Santos; Corey and Payne, arXiv 2612.09770, Section 2.2): polytopes are
  projected along lattice directions, down to a segment if possible, and a
  quadratic triangulation of the last polytope is lifted and certified exactly.
  Without `--mode`, searches for the first flag, quadratic, regular or any
  unimodular triangulation try this first, without flag options from 100 lattice
  points on. Most smooth reflexive polytopes need no search at all. It has no
  limit of 5000 lattice points, and a triangulation found by it or by the
  height search no longer goes through the flag check and its limit of 5120.
- Along a ray, the height search scans a sum of two points again only when its
  least pair changes (same results; 2 to 8 times as fast from the squared norm).
- `Report::heights`: integer heights that induce a triangulation built
  directly, which prove that it is regular.
- Timeouts and stop requests also end the listing of lattice points (thin
  polytopes with huge coordinates) and of simplices, the construction
  of the central simplices and of the `--flag-sat` clauses, and exact linear
  programs of the regularity test (`unitrisat_cdd::limited`), each of which
  could run on for minutes.
- Exact checks for regularity (`--regular`, exact linear programming with
  cddlib and GMP rationals) and flagness (`--flag`); quadratic (regular and
  flag) triangulations by combining them.
- SAT encoding of flagness (`--flag-sat`).
- SAT solvers PicoSAT (default), CaDiCaL and Kissat (first-solution searches,
  not on Windows); split and compact solving modes.
- Command-line tool for text files of polytopes: parallel processing of
  several polytopes (`--parallel`), per-polytope limits (`--max-solutions`,
  `--timeout`) reported as lower bounds, live
  progress with an estimated time remaining, and TSV output.
- `--print-triangulations` and `--out=FILE`: the found triangulations as one
  JSON line per polytope, in the input coordinates.
- Ctrl+C checkpoints to `.resume.json` snapshots; resuming keeps completed
  polytopes, writes each of them to `--out` once, and lets flags override the
  saved settings.
- Error messages that name the file or option at fault, with the place, the
  expected format or a next step on indented lines, and warnings for a file
  without polytopes, a checkpoint that could not be written or would replace a
  file, options without effect, and, after the run, the list
  of polytopes that failed or timed out. `NO_COLOR` is respected.
- A build for browsers: `web/build-web.sh` compiles the command-line tool to
  WebAssembly with a pinned Emscripten and writes `unitrisat.wasm`,
  `unitrisat.js` and `worker.js`, which run it in a web worker from static
  files (`web/CONTRACT.md`). One thread, at most 4 GB, without Kissat,
  `--parallel` and resuming. Where no thread can be started, the
  progress observer runs on the caller.
- Rust library `unitrisat` with a stable search API:
  - `Search` runs one search, from vertices (`Search::new`) or on a
    precomputed `Geometry` (`Search::on`), and returns a `Report` with an
    `Outcome` (complete, found, capped, timed out, stopped), `Counts` and
    stage timings. `triangulate` is the shorthand that retains every target.
  - Only what is asked for is computed or kept: `Search::retain` keeps no,
    the first or all targets; `for_each_target` and `for_each_candidate`
    stream triangulations to a callback without storing them, and a
    callback's `ControlFlow::Break` ends the search.
  - A visited `Candidate` carries what the search established (target,
    regular, flag); `Triangulation::is_regular`, `is_flag` and
    `regularity_witness` (exact integer `Heights`) compute the rest lazily,
    for one triangulation at a time.
  - `Geometry` computes the lattice points, candidate simplices and hull
    facets (`Geometry::facets`) without solving, and can be shared by
    several searches.
  - `StopToken` stops searches from any thread; it and `Settings::timeout`
    are checked between the stages that build the formula, and while
    solving. `Search::progress` receives
    `Progress` events and live counts.
  - `Settings` with `with_*` setters and vocabulary enums (`Goal`,
    `Simplices`, `Solver`, `Mode` and `Outcome`) that
    parse from and print as stable lowercase names; `Settings::validate`
    rejects incompatible options before any computation, naming a Kissat
    conflict with `KissatConflict`.
  - One `Error` type with an `ErrorKind` and the settings conflict
    (`Error::settings`). Its message names the failing stage and its
    `source()` gives the cause, so error reporters print each once.
  - `families` (hypercube, cross polytope, scaled simplex, cyclic polytope)
    and `input` (the text format of the command-line tool).
  - The pipeline stages, as `unitrisat::low_level` behind the `unstable`
    feature, without any stability promise.
- A Julia frontend (`bindings/julia`) that calls the Rust engine through a
  subprocess bridge.

### Changed

Breaking changes for code that used the library before this release, as a
path or git dependency, and for users of the command-line tool of that time.
The git tag `pairwise-formula` has the last version with the removed parts.

- The formula with one clause per intersecting pair of simplices is gone, and
  with it `Mode::Serial`, `--mode=serial`, and the stages
  `low_level::intersect` and `low_level::cnf::formula`. `--all` uses the
  compact formula, split over the threads when there are several; `--mode=compact`
  is the search with one solver. Enumeration now also works in dimension 1 and
  above 10 and with large coordinates. Some tiny polytopes take longer. Saved
  checkpoints with serial mode resume in compact mode, and
  `parallel_split_solving=false` in Julia means compact mode.
- Incremental mode is gone: `Mode::Incremental`, `Progress::Incremental`,
  `KissatConflict::Incremental` and `--mode=incremental`. The compact formula
  has no intersection clauses to add while solving. The tool says so, saved
  checkpoints with that mode resume in compact mode, and
  `incremental_solving=true` in Julia warns and has no effect. Julia's
  `parallel_split_solving` is now `nothing` by default (the library chooses).
- The GPU backend is gone: the crate `unitrisat-gpu`, the feature `cuda`,
  `IntersectionBackend`, `Settings::intersection_backend`, `low_level::gpu` and
  `--backend`. It computed the intersecting pairs, which the compact formula
  does not need. The tool says so, checkpoints ignore a saved backend, and
  `intersection_backend="gpu"` in Julia warns and has no effect.
- `--regular-learn` and `Settings::regular_learn` are gone, with
  `SettingsError::RegularLearnRequiresRegular` and, in the low-level stages,
  the conflicts of a `Classification`. A checkpoint with this option on is
  refused with a message that names the last version that can resume it.
- `--short-first` and `Settings::short_first` are gone: what it switched on is
  the default for the first unimodular triangulation, and `--mode=compact`
  replaces `--short-first=false`. `Settings::effective_short_first` is now
  `Settings::small_sets_first`; `Search::keep_last_geometry` replaces
  `short_first = Some(true)` with `Search::keep_geometry`. Old checkpoints
  resume.
- `--max-regularity-tests` and `Settings::max_regularity_tests` are gone, with
  `Counts::regularity_limited` and the row status `reglimit`. Checkpoints as
  above; such rows of an old checkpoint are read as `capped`.
- `--flag-carrier` and `Settings::flag_carrier` are gone, with the methods
  `Settings::checks_flag` (now the same as `flag`) and
  `Settings::restricts_to_flag` (now the same as `flag_sat`). Checkpoints as
  above.
- `--break-symmetries` and `Settings::break_symmetries` are gone, with the
  module `symmetry` of the low-level stages. Checkpoints as above.
- Also gone or changed in the low-level stages and `unitrisat-core`, which have
  no stability promise: the module `output` with its TSV writer and `TsvError`,
  and `heights::Start::Forms`; `enumerate::parallel_split` is now
  `enumerate::split` and takes the number of groups, and `Quadratic::new` takes
  no cap on regularity tests.
- The `job` module and `Detailed`/`JobError` are gone. Use `Search` and its
  `Report`, or `triangulate`, which now returns a `Report`; errors are
  `unitrisat::Error`. Resumable batch jobs moved into the command-line tool.
- The `cli` feature is removed; the command-line tool has its own `clap`
  value types.
- `Settings` is `#[non_exhaustive]`: build it from `Settings::default()`
  with the `with_*` setters or by assigning fields, not with a struct
  literal.
- The settings enums are defined in `unitrisat`: `Backend` is now `Solver`
  (field `solver`), `Restriction` is now `Simplices` (field `simplices`),
  `Goal` replaces `enumerate::Goal`, and `Mode` moved from
  `job` to the crate root.
- `unitrisat` no longer re-exports all of `unitrisat-core`. The stable
  surface is the explicit list of items at the crate root plus the listed
  items of `families` and `input`; the stages are in `low_level` (`unstable`
  feature).
- `input::open_points` takes any `AsRef<Path>`, `InputError::Open` holds a
  `PathBuf`, and `input::PointRecord` and the struct variants of
  `InputError` and `LineError` are `#[non_exhaustive]`.
- Error messages: the `Display` text of `unitrisat::Error` is the failing
  stage alone (for example `hull`); the cause is its `source()`.
- With `flag_sat`, `Counts::regular` is `None`: only flag
  triangulations are tested, and their regular ones are counted in
  `Counts::quadratic`. TSV output is unchanged.

### Fixed

- `--out` naming the checkpoint (or the input or snapshot) is refused even
  before that file exists, so an interrupted run can no longer replace the
  JSONL output with its checkpoint.
- `--timeout` (and a library `StopToken`) now also ends a polytope's search
  while its formula is computed, not only while solving.
- Error messages for a missing or malformed input file name the file;
  command-line conflict messages end with a newline.
- Julia: `triangulate(...; flag_SAT=true, plot=true)` plots polytopes that
  have triangulations but no flag triangulation instead of failing.

[0.1.0]: https://github.com/rlauff/UniTriSat-rust/releases/tag/v0.1.0
