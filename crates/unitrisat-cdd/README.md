# unitrisat-cdd

Safe wrapper over the vendored cddlib 0.94n: exact LPs with GMP rationals
(implementation crate of unitrisat).

> Implementation crate of [unitrisat](https://crates.io/crates/unitrisat). It
> has no stable API and may change in any release; use `unitrisat` instead.

## What it provides

- `hull_inequalities`: the H-representation of the convex hull of integer
  points.
- `solve_lp`: an exact linear program.

Both use exact GMP rationals. Rows follow cddlib's convention:
`[b, a_1, ..., a_d]` stands for `b + a_1 x_1 + ... + a_d x_d >= 0`. Both may be
called from many threads at once.

## Build requirements

A C compiler. GMP comes from `gmp-mpfr-sys` (built from source, shared with
`rug`), so only one GMP is built. The vendored cddlib (`vendor/cddlib`)
carries two patches (`vendor/patches`): one makes LP statistics counters
thread-local, the other lets a caller end a running LP (`limited`). The floating-point variants in `vendor/cddlib/generated` were
produced by `vendor/generate_float_sources.py` from the upstream sources.
`vendor/PROVENANCE.json`, `vendor/PATCHES.json` and
`vendor/GENERATION_RECEIPT.json` record the origin and hashes;
`vendor/SHA256SUMS` lists the shipped files.

## Linking

cddlib is compiled into a static library, and its C symbols (`dd_*`, `ddf_*`
and generic names such as `set_addelem`) are exported without a prefix. A
binary that uses this crate therefore cannot also link another copy of
cddlib, for example through another cddlib `-sys` crate: the link fails with
duplicate symbols, or the two copies are mixed silently.

## License

`GPL-3.0-only AND GPL-2.0-or-later`: the Rust code and shim are
GPL-3.0-only; the vendored cddlib is GPL-2.0-or-later
(`vendor/cddlib/COPYING`).
