# unitrisat-picosat

Safe wrapper over the vendored PicoSAT 965 SAT solver (implementation crate
of unitrisat).

> Implementation crate of [unitrisat](https://crates.io/crates/unitrisat). It
> has no stable API and may change in any release; use `unitrisat` instead.

## What it provides

- A `Solver` that owns one PicoSAT instance and enforces its state machine in
  Rust: clauses are submitted whole, assumptions apply to the next solve
  only, and the model can be read only after a satisfiable solve. Misuse
  returns an error instead of aborting the process.
- A `Control` handle to interrupt solving: a shared stop flag and an optional
  deadline.

## Build requirements

A C compiler. The vendored sources (`vendor/`) are PicoSAT 965, taken from
the pycosat 0.6.6 distribution, with one small type adaptation
(`vendor/picosat-ptrdiff.patch`). Their origin and hashes are recorded in
`vendor/SOURCE_MANIFEST.json` and `vendor/origin.json`.

## Linking

PicoSAT is compiled into a static library, and its C symbols (`picosat_*`)
are exported without a prefix. A binary that uses this crate therefore cannot
also link another copy of PicoSAT, for example through another PicoSAT `-sys`
crate: the link fails with duplicate symbols, or the two copies are mixed
silently.

## License

`GPL-3.0-only AND MIT`: the Rust code is GPL-3.0-only; the vendored PicoSAT
is MIT (its notice is in the header of `vendor/picosat.c`; `vendor/LICENSE`
is the MIT notice of the pycosat distribution it was taken from).
