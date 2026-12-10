# unitrisat

[![crates.io](https://img.shields.io/crates/v/unitrisat.svg)](https://crates.io/crates/unitrisat)
[![docs.rs](https://img.shields.io/docsrs/unitrisat)](https://docs.rs/unitrisat)
[![CI](https://github.com/rlauff/UniTriSat-rust/actions/workflows/rust.yml/badge.svg)](https://github.com/rlauff/UniTriSat-rust/actions/workflows/rust.yml)
[![License: GPL-3.0-only](https://img.shields.io/crates/l/unitrisat.svg)](https://github.com/rlauff/UniTriSat-rust/blob/main/LICENSE)
![MSRV 1.97](https://img.shields.io/badge/rustc-1.97+-blue.svg)

Exact SAT-based search for unimodular, regular, flag and quadratic
triangulations of lattice polytopes.

UniTriSat encodes "these lattice simplices triangulate `P`" as a SAT formula,
solves it with a vendored solver (PicoSAT, CaDiCaL or Kissat), and checks
regularity and flagness exactly. It finds one triangulation, counts them, or
streams them to your code. Every decision uses exact arithmetic: integer
intersection tests and GMP-rational linear programs.

## Example

```rust
use unitrisat::{Goal, Matrix, Search, Settings};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // The unit square, one vertex per row.
    let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    let settings = Settings::default().with_goal(Goal::All).with_regular(true);
    let report = Search::new(&square, &settings).run()?;
    assert!(report.outcome.is_exhaustive());
    assert_eq!(report.counts.triangulations, 2);
    assert_eq!(report.counts.regular, Some(2));
    Ok(())
}
```

A search computes only what you ask for. By default it keeps no
triangulation and runs no extra check. Opt in as needed:

- retain the first or all targets;
- stream targets or all candidates to a callback;
- run regularity and flag checks lazily, per triangulation;
- compute only the lattice points and simplices (`Geometry`), without
  solving.

The [documentation](https://docs.rs/unitrisat) has a table of these options
and what each one costs.

## Installation

```sh
cargo add unitrisat
```

The first build compiles GMP and the vendored solvers from source, which
takes several minutes. It needs a C and a C++ compiler, `make`, `m4` and
libclang, except on Windows (on Debian/Ubuntu: `sudo apt install
build-essential m4 libclang-dev`). It works on Linux, on macOS (Apple Silicon) and on Windows
with the GNU toolchain (MSYS2); MSVC is not supported. The minimum Rust
version is 1.97. The vendored PicoSAT, CaDiCaL and cddlib are linked
statically with unprefixed symbols, so a binary using `unitrisat` cannot also
link another copy of them (for example through `rustsat-cadical`).

Optional features:

- `cuda`: GPU intersections, with an exact CPU fallback. The CUDA libraries
  are loaded at run time, so the build needs no toolkit.
- `unstable`: the low-level pipeline stages. They have no stability promise.

## Command-line tool

To run searches on text files of polytopes, install the `unitrisat` command:

```sh
cargo install --locked --git https://github.com/rlauff/UniTriSat-rust unitrisat-cli
```

See the [repository](https://github.com/rlauff/UniTriSat-rust) for its
options.

## Documentation

- API reference and guide: [docs.rs/unitrisat](https://docs.rs/unitrisat)
- Examples: [`examples/`](https://github.com/rlauff/UniTriSat-rust/tree/main/crates/unitrisat/examples)
- Background, performance and validation notes:
  [`docs/`](https://github.com/rlauff/UniTriSat-rust/tree/main/docs)
- Release notes: [CHANGELOG](https://github.com/rlauff/UniTriSat-rust/blob/main/CHANGELOG.md)

## Citing

If you use UniTriSat in research, please cite it as described in
[CITATION.cff](https://github.com/rlauff/UniTriSat-rust/blob/main/CITATION.cff).

## License

[GPL-3.0-only](https://github.com/rlauff/UniTriSat-rust/blob/main/LICENSE).
The bundled solvers keep their own licenses: PicoSAT and CaDiCaL are MIT,
cddlib is GPL-2.0-or-later, Kissat (through `rustsat-kissat`) is MIT, and GMP
(through `gmp-mpfr-sys`) is LGPL-3.0-or-later.
