# UniTriSat

[![CI](https://github.com/rlauff/UniTriSat-rust/actions/workflows/rust.yml/badge.svg)](https://github.com/rlauff/UniTriSat-rust/actions/workflows/rust.yml)
[![crates.io](https://img.shields.io/crates/v/unitrisat.svg)](https://crates.io/crates/unitrisat)
[![docs.rs](https://img.shields.io/docsrs/unitrisat)](https://docs.rs/unitrisat)

Exact searches for unimodular, regular, flag and quadratic triangulations of
lattice polytopes. Use the command-line tool on a text file of polytopes, or
the [`unitrisat`](https://docs.rs/unitrisat) library from Rust.

## Install

Requirements: Rust 1.97 or newer (through rustup), a C/C++ compiler, `make`,
`m4` (GMP is built from bundled source) and libclang (bindgen for Kissat; not
needed on Windows). On
Debian/Ubuntu: `sudo apt install build-essential m4 libclang-dev`. The first
build compiles GMP and the vendored SAT solvers, which takes several minutes.

Install the command-line tool (the binary is called `unitrisat`):

```sh
cargo install --locked --git https://github.com/rlauff/UniTriSat-rust unitrisat-cli
unitrisat --help
```

`--locked` builds with the repository's `Cargo.lock`. Add `--bin unitrisat` to
skip the Julia bridge binary, or `--features cuda` for the GPU build below.
`cargo install` does not apply the repository's `rust-toolchain.toml`, so the
active toolchain must be 1.97 or newer.

## Build from source

A checkout selects Rust 1.97.0 automatically through rustup.

```sh
git clone https://github.com/rlauff/UniTriSat-rust.git
cd UniTriSat-rust
cargo build --release --locked -p unitrisat-cli --bin unitrisat
./target/release/unitrisat --help
```

The optional dataset submodule is not needed to build or run your own inputs.
CI builds and tests on Linux, macOS (Apple Silicon) and Windows with the GNU
toolchain under MSYS2. Windows with MSVC is not supported, because GMP does not
build with it; Kissat is unavailable on Windows.

## Input and first run

Create `polytopes.txt` with one vertex per line and blank lines between
polytopes. Coordinates are signed 64-bit integers:

```text
0 0
1 0
0 1
1 1

0 0 0
1 0 0
0 1 0
0 0 1
```

Alternatively, write one polytope per line as `[[0,0],[1,0],[0,1],[1,1]]`.
Lines starting with `#` are comments. Prepare subsets or chunks as separate files.

```sh
./target/release/unitrisat polytopes.txt
./target/release/unitrisat polytopes.txt --regular --flag-sat --parallel=4
```

The default searches for the first unimodular triangulation of each polytope.
For all but small polytopes it first tries to build a regular one directly,
without a SAT solver's search, and verifies it exactly; otherwise it uses
PicoSAT and a compact formula on growing sets of simplices, at last on all of
them. Live output shows worker progress, counts, elapsed time and an estimated
time remaining.

## Main options

| Option | Meaning |
| --- | --- |
| `--all` | Enumerate all triangulations of the requested type (alias `--find-all`). |
| `--regular` | Require regularity, checked with exact linear programming. |
| `--flag` | Check each candidate and reject non-flag triangulations (alias `--flag-triangulation`). |
| `--flag-sat` | Encode flagness directly in SAT. With `--regular`, search for quadratic (regular and flag) triangulations. |
| `--flag-carrier` | Add level-2/3 carrier SAT constraints and check every candidate for flagness exactly; unimodular only. See [carrier filtering](docs/FLAG_CARRIER.md). |
| `--break-symmetries` | Prune symmetric candidates in first-target searches (ignored with `--all`); existence results are preserved, other counts become lower bounds. See [symmetry breaking](docs/SYMMETRY.md). |
| `--short-first[=false]` | Before listing all simplices, try to build a regular triangulation directly, then search growing sets of simplices with short edges. With a flag option, first run two searches over heights and edges that list no simplices ([flag and quadratic triangulations](docs/PERFORMANCE.md#first-flag-and-quadratic-triangulations-2026-12-25)). Answers stay exact, but proving that there is none can take about twice as long. On by default for the first unimodular triangulation, unless `--mode` is given; `--short-first=false` turns it off. Not with `--all` or `--simplices=nondegenerate`. |
| `--regular-learn` | With `--regular`, learn clauses from nonregular candidates; optional and not always faster. |
| `--mode=auto\|serial\|split\|incremental\|compact` | Default `auto`: `compact`, with small candidate sets first (`--short-first`) for the first triangulation, and split over the threads with `--all`. `compact` solves a formula linear in the number of simplices with one solver, `split` shares one polytope's search among all threads; `serial` and `incremental` use the older formula with all intersecting pairs. |
| `--solver=picosat\|cadical\|kissat` | Choose the SAT solver. |
| `--parallel[=N]` | Process multiple polytopes concurrently; bare flag uses four workers. |
| `--backend=cpu\|gpu` | Choose intersection computation; GPU requires the CUDA build below (alias `--intersection-backend`). |
| `--simplices=nondegenerate` | Allow any full-dimensional simplex instead of only unimodular ones. |
| `--max-solutions N`, `--timeout SECONDS` | Limit work per polytope; incomplete counts are lower bounds. |
| `--max-regularity-tests N` | With `--regular --flag`: stop testing regularity on non-flag triangulations after N tests; the row is then `reglimit` if no regular triangulation was seen. |
| `--output-format=tsv --terminal-output=none` | Print machine-readable result rows without progress reports. |
| `--print-triangulations` | Print every triangulation of the requested type that was found (the counted ones), as one JSON line per polytope. |
| `--out=FILE` | Write the `--print-triangulations` lines to FILE instead of standard output; implies `--print-triangulations`. |

Kissat supports first-solution serial/split/compact searches, including `--flag-sat`,
but rejects `--all`, `--mode=incremental`, `--regular`, `--flag` and
`--flag-carrier`. Combining `--flag` and `--flag-sat` runs both checks and
warns that the extra check is redundant.

With `--flag-sat` or `--flag-carrier`, results show flag counts and, when
requested, quadratic counts; they do not establish general triangulability
counts. With `--regular-learn` or `--break-symmetries`, encountered
triangulation/flag counts can be lower bounds even after completion. See
`--help` for all options and limits.

`--print-triangulations` writes one line per completed polytope, in
completion order:

```text
{"index":1,"status":"ok","points":[[0,0],[1,0],[0,1],[1,1]],"triangulations":[[[0,1,3],[0,2,3]],[[0,1,2],[1,2,3]]]}
```

`index` is the input position, `points` the lattice points in the input
coordinates (also for lower-dimensional input), and each triangulation a list
of simplices of indices into `points`. The order of the triangulations is not
specified. If `--timeout` ends a search while the
lattice points are listed, `points` has only the given vertices. Lines are
written only when a polytope completes; failed polytopes get none. Both options are saved in resume
snapshots: a resumed run appends to the same `--out` file (dropping a line
torn by a crash) and does not repeat polytopes completed earlier.

## Interrupt and resume

Ctrl+C saves completed results, settings and elapsed time to
`polytopes.txt.resume.json` (choose another path with `--checkpoint FILE`).
Pass that snapshot directly to resume:

```sh
./target/release/unitrisat polytopes.txt.resume.json
./target/release/unitrisat polytopes.txt.resume.json --mode=incremental --solver=cadical
```

Keep the original input file available. Completed polytopes are retained;
interrupted polytopes restart. Omitted flags inherit saved settings, explicit
flags override them; use e.g. `--regular=false` to disable a saved option.
Changing the requested properties keeps previous results but warns about mixed
requests; those earlier results are excluded from the new request's counts.

A later run on the same input replaces that file if it is interrupted too; it
warns about this at the start.

## Messages and exit status

Errors and warnings go to standard error, so TSV and JSON on standard output
stay clean. The first line says what is wrong and names the file or option:

```text
error: polytopes.txt is not a valid polytope file
  line 3, byte 1: "abc" is not an integer
  expected: one point per line with integer coordinates and a blank line between polytopes,
            or one polytope per line as [[0,0],[1,0],[0,1]] (see --help)
```

A polytope that fails does not stop the run. At the end, one line lists the
polytopes that failed and one those that `--timeout` stopped; copy them to a new file
to rerun them. Colour is used only on a terminal and not if `NO_COLOR` is set.

| Exit status | Meaning |
| --- | --- |
| 0 | The run finished. Searches may have hit a limit (row status `capped` or `reglimit`). |
| 1 | A polytope failed, or the run could not go on. |
| 2 | Usage error: unknown, invalid or conflicting options. |
| 130 | Ctrl+C stopped the run and the results were saved. |

## Optional GPU build

```sh
cargo build --release --locked -p unitrisat-cli --bin unitrisat --features cuda
./target/release/unitrisat polytopes.txt --backend=gpu
```

GPU execution needs an NVIDIA driver and a loadable NVRTC runtime. When CUDA
is unavailable or an input is unsupported, the search falls back to the exact
CPU computation. See the [GPU notes](docs/GPU.md).

## Browser build

`web/build-web.sh` compiles the command-line tool to WebAssembly (it downloads
a pinned Emscripten SDK, about 1.6 GB, on first use) and writes
`unitrisat.wasm`, `unitrisat.js`, `worker.js` and `LICENSES.txt` to `web/dist`.
A page starts `worker.js` as a web worker and exchanges the messages described
in `web/CONTRACT.md`; the files are static. The browser version runs on one
thread with at most 4 GB of memory, without Kissat, the GPU backend,
`--parallel` and resuming.

## Rust library

The search engine is the `unitrisat` crate:

```sh
cargo add unitrisat
```

```rust
use unitrisat::{Goal, Matrix, Search, Settings};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let square = Matrix::new(2, vec![0, 0, 1, 0, 0, 1, 1, 1])?;
    let settings = Settings::default().with_goal(Goal::All).with_regular(true);
    let report = Search::new(&square, &settings).run()?;
    println!("{}: {:?}", report.outcome, report.counts);
    Ok(())
}
```

A search computes only what is asked for. It can count without storing,
retain the first or all triangulations, stream them to a callback, check
regularity or flagness lazily per triangulation, or compute the lattice points
and simplices alone. The API documentation is on
[docs.rs](https://docs.rs/unitrisat), and runnable programs are in
[`crates/unitrisat/examples`](crates/unitrisat/examples). The build
requirements above apply (compilers, `m4`, libclang).

## License and citing

Licensed under [GPL-3.0-only](LICENSE). The solver crates bundle PicoSAT and
CaDiCaL (MIT) and cddlib (GPL-2.0-or-later); their license texts ship in each
crate's `vendor/` directory. See [CHANGELOG.md](CHANGELOG.md) for release notes
and [CITATION.cff](CITATION.cff) for citing.
