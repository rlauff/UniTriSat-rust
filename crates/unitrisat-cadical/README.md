# unitrisat-cadical

Safe wrapper over the vendored, patched CaDiCaL 2.2.1 SAT solver
(implementation crate of unitrisat).

> Implementation crate of [unitrisat](https://crates.io/crates/unitrisat). It
> has no stable API and may change in any release; use `unitrisat` instead.

## What it provides

- A `Solver` that owns one CaDiCaL instance and enforces its state machine in
  Rust: clauses are submitted whole, assumptions apply to the next solve
  only, and the model can be read only after a satisfiable solve. Misuse
  returns an error instead of reaching CaDiCaL's aborting checks.
- Incremental use: clauses may be added between solves.
- A `Control` handle to interrupt solving: a shared stop flag and an optional
  deadline, polled by CaDiCaL's terminator.

## Build requirements

A C++11 compiler; the sources are compiled in parallel through `cc`. The
vendored CaDiCaL 2.2.1 (`vendor/cadical`) carries two patches in
`vendor/patches`: they make process-wide state thread-local or immutable, so
several solvers can run in parallel threads, and stop CaDiCaL from reading
`CADICAL_*` environment variables. `vendor/PROVENANCE.json` records the
upstream commit, archive hash, patches and the upstream hash of every file;
`vendor/SHA256SUMS` lists the shipped files.

## Linking

CaDiCaL is compiled into a static library, and its C++ symbols (namespace
`CaDiCaL`) are exported without a prefix; only the bundled Kitten is
prefixed. A binary that uses this crate therefore cannot also link another
copy of CaDiCaL, for example through `rustsat-cadical` or another CaDiCaL
`-sys` crate: the link fails with duplicate symbols, or object files of two
CaDiCaL versions are mixed silently.

## License

`GPL-3.0-only AND MIT`: the Rust code and shim are GPL-3.0-only; the vendored
CaDiCaL is MIT (`vendor/cadical/LICENSE`).
