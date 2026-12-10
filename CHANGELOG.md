# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
The crates of this workspace are released together under one version.

## [0.1.0] - Unreleased

First release on crates.io: `unitrisat` (library), its implementation crates
`unitrisat-core`, `unitrisat-gpu`, `unitrisat-picosat`, `unitrisat-cadical`
and `unitrisat-cdd`, and the command-line tool `unitrisat-cli` (installed from
git; binary `unitrisat`). This is a Rust port of the Julia package
[UniTriSat](https://github.com/krhuang/UniTriSat).

### Added

- Exact SAT-based search for unimodular triangulations of lattice polytopes in
  dimensions 2–10, or for triangulations into any full-dimensional simplices
  (`--simplices=nondegenerate`). First solution by default; `--all`
  enumerates all triangulations of the requested type.
- Exact checks for regularity (`--regular`, exact linear programming with
  cddlib and GMP rationals) and flagness (`--flag`); quadratic (regular and
  flag) triangulations by combining them.
- SAT encoding of flagness (`--flag-sat`) and exact regularity conflict
  learning (`--regular-learn`), both opt-in.
- Carrier constraints with exact flag checking (`--flag-carrier`) and
  optional symmetry breaking for first-solution searches
  (`--break-symmetries`).
- SAT solvers PicoSAT (default), CaDiCaL and Kissat (first-solution searches,
  not on Windows); serial, split and incremental solving modes.
- Exact bounded-integer intersection kernels (`i64`, widening to `i128`), and
  an optional CUDA backend (`--features cuda`, `--backend=gpu`) with automatic
  exact CPU fallback.
- Command-line tool for text files of polytopes: parallel processing of
  several polytopes (`--parallel`), per-polytope limits (`--max-solutions`,
  `--timeout`, `--max-regularity-tests`) reported as lower bounds, live
  progress with an estimated time remaining, and TSV output.
- `--print-triangulations` and `--out=FILE`: the found triangulations as one
  JSON line per polytope, in the input coordinates.
- Ctrl+C checkpoints to `.resume.json` snapshots; resuming keeps completed
  polytopes and lets flags override the saved settings.
- Rust library API (`unitrisat::triangulate`) and a Julia frontend
  (`bindings/julia`) that calls the Rust engine through a subprocess bridge.

[0.1.0]: https://github.com/rlauff/UniTriSat-rust/releases/tag/v0.1.0
