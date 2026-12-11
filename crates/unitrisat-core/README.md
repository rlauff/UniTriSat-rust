# unitrisat-core

Exact pipeline stages (lattice points, intersections, CNF, regularity,
flagness) behind unitrisat.

> Implementation crate of [unitrisat](https://crates.io/crates/unitrisat). It
> has no stable API and may change in any release; use `unitrisat` instead.
> `unitrisat` re-exports the stable parts (`Matrix`, `families`, `input`)
> and, with its `unstable` feature, the stages themselves.

## What it provides

- Projection to full dimension, convex hulls, lattice points, unimodular or
  nondegenerate simplices and their faces.
- Exact simplex intersection tests (`i64`, widened to `i128`).
- The SAT encoding, solver drivers (PicoSAT, CaDiCaL, Kissat) and the
  serial, split and incremental enumerations.
- Exact regularity (cddlib LPs over GMP rationals) and flag checks, symmetry
  detection, and the input parser.

## Build requirements

A C and a C++ compiler, `make` and `m4` (GMP is built from source by
`gmp-mpfr-sys`), and libclang for the Kissat bindings (not on Windows, where
Kissat is unavailable).

## License

GPL-3.0-only.
