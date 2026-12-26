# Performance

Measured on Linux with Rust 1.97.0 and Julia 1.10.11. Overall CPU runs are roughly **2×
faster** on the measured workloads. This is a descriptive estimate, not a
universal input-by-input guarantee. Compilation, cold startup, warm execution
and Julia subprocess overhead are distinct costs.

The sections dated before 2026-12-26 measured the older formula with one clause
per intersecting pair of simplices, which was removed with its serial,
incremental and GPU parts (git tag `pairwise-formula`). They remain for the
comparisons that do not depend on it.

## Kissat comparison (2026-10-21)

Kissat improved the SAT search stage on the two largest completed inputs, but
geometry dominated their total runtime. PicoSAT remains the default: Kissat
cannot serve full-enumeration or regular/flag searches, and smaller
cases showed regressions. No automatic solver-selection policy was added.

The table shows median prepared-formula search times, including solver creation,
clause loading and disposal. Speedup is the median of paired PicoSAT/Kissat
ratios, so it can differ from the ratio of the displayed medians.

| Input | Mode | PicoSAT ms | CaDiCaL ms | Kissat ms | Kissat speedup over PicoSAT |
|---|---|---:|---:|---:|---:|
| Unit 4-cube | Serial | 130.68 | 168.68 | 87.06 | 1.52× |
| Unit 4-cube | Split | 101.22 | 176.20 | 88.95 | 1.13× |
| 2×2×2 cube | Serial | 157.76 | 262.80 | 128.29 | 1.24× |
| 2×2×2 cube | Split | 145.79 | 264.89 | 129.79 | 1.14× |

These formulas contain 2,672 variables/1,593,617 clauses and 3,688 variables/
2,289,881 clauses, respectively. Kissat was roughly twice as fast as CaDiCaL
in these search-stage comparisons. Complete library-call gains over PicoSAT
were only about 0.7–2.1% by median paired ratios. For example, serial unit-4-cube
medians were 3.002 seconds with PicoSAT and 2.962 seconds with Kissat; serial
2×2×2-cube medians were 1.199 and 1.174 seconds. Only three balanced rounds
measured the full pipeline, so these small differences are exploratory.

The smaller unit 3-cube had median serial search times of 0.139/0.060 ms and
full-call times of 0.465/0.358 ms for PicoSAT/Kissat. Conversely, the unit square's
serial search took 3.10/3.59 microseconds, and the immediately unsatisfiable
Reeve tetrahedron took 0.66/1.90 microseconds. There is no universal speedup;
tiny-call rankings can reflect initialization overhead and measurement noise.

Ten inputs spanned 2D–6D, including scaled/unit cubes, retained fixtures and
unsatisfiable cases. First unfiltered searches used one Rayon thread for serial and four for
split, CPU intersections and no outer job parallelism. Each configuration had
a warmup followed by twelve balanced search rounds (tiny calls batched equally
across backends) and three balanced full-call rounds. All 900 measured batches,
containing 29,808 calls, completed without solver timeouts or errors. Every
returned model satisfied the independently prepared full CNF, and successful
SAT/UNSAT outcomes agreed across backends. Validation was outside timed regions;
different valid first triangulations were permitted. Full-call timings exclude
file parsing, process startup, terminal output and Julia transport.

The AMD Ryzen 7 260 laptop retained its `powersave` governor and `low-power`
platform profile. Other large computations were stopped; ordinary desktop
services and a transient package-cache update remained. No concurrent builds or
benchmarks ran. CPU frequency and temperature were not controlled. Process RSS
was recorded per whole case, not per solver, and cannot rank solver memory use.

Big3D's first record exceeded the 20-second pilot preparation limit before any
solver ran; it has no solver result in this comparison. `OhsugiHibiExample1`
was excluded because an unresolved merge marker in the input caused a parser
error. The unit-4-cube pilot exceeded its aggregate case limit, then completed
all final rounds under the larger 120-second case limit. Exclusions and partial
pilots were not treated as fast successes. Raw observations, spreads, harnesses,
source identities and reviews are preserved beside the repository in
`UniTriSat-kissat-benchmarks-2026-10-21`.

## CPU stages

Criterion recorded 168 measurements (84 identifiers at 1 and 16 threads,20 samples
each). All 56 matching historical Julia observations were slower than the upper
endpoint of Rust's 95% mean interval. Julia's historical observations were not
jointly sampled confidence bounds, and some stage boundaries differ: Rust's
face stage also constructs incidence information that Julia builds later.
These results do not imply every later input or isolated stage is faster.

## Julia frontend overhead

With five warmup pairs and 15 alternating measured pairs, public Julia calls
averaged 2.561ms for square 2 and 10.231ms for cube 3. Direct Julia bridge transport
averaged 2.535/9.478ms; both include JSON, temporary files and child startup.
Subtracting each public call's own Rust job time leaves mean overhead of
2.302/4.076ms. Package import is excluded, and first-observed calls share JIT
state; these are not independent cold-start measurements.

Use [the development guide](DEVELOPMENT.md) to reproduce current Criterion tests.
Windows/macOS performance has not been measured.

## Live output and checkpoints (2026-10-21)

Before live classification snapshots were added, optional stage callbacks were
compared with the silent library path using ten
warmups and 60 alternating paired samples, one thread, serial PicoSAT and full
enumeration. Square means were 93.832/93.707 microseconds (silent/progress);
3-cube means were 2.575/2.572 milliseconds. No mean regression was measurable
from the callbacks and stage clocks alone. These figures exclude terminal I/O.

A separate full-CLI comparison used three warmups and twelve alternating-order
samples per mode, one thread. The terminal case wrote human progress to a real
pseudo-terminal drained by the harness. The quiet case wrote TSV to `/dev/null`.
Both new modes include input snapshotting, validation and checkpoint bookkeeping.

| Batch | Previous CLI mean | New quiet mean | New live terminal mean |
|---|---:|---:|---:|
| 3,000 squares, enumerate all | 200.04 ms | 211.09 ms | 232.57 ms |
| 200 unit 3-cubes, enumerate all | 262.55 ms | 268.17 ms | 273.92 ms |

Live output added about 21.48 ms per square batch and 5.74 ms per cube batch
compared with the new quiet mode. Median paired relative overheads were 11.0%
and 1.9%, respectively. Very short jobs make display overhead visible; use
`--terminal-output=none` for throughput-sensitive batches. There are no
per-intersection or per-model progress callbacks. A stage update is flushed
before a potentially long solve; other updates are coalesced.

These are local observations, not universal bounds: timings showed process-to-
process drift, and a drained pseudo-terminal excludes the cost of an actual GUI
terminal renderer. Signal checkpoints serialize results only on interruption;
the per-polytope bookkeeping stays in memory. Resuming reads and validates a
snapshot before reusing results. The ordinary Rust library does not perform CLI
printing, file snapshotting, or checkpoint bookkeeping.

The following rejection-counter measurements predate the persistent execution
pool added with parallel file processing. They retain the cost of the earlier
implementation; current measurements appear below.

Live rejection counters add a worker only for observed regular/flag searches,
so snapshots can reach the calling thread even while SAT or classification is
busy. A separate paired library measurement used five warmups, 30 alternating
pairs, one thread, serial PicoSAT and full enumeration. Callbacks performed no
terminal I/O:

| Search | Silent mean | With classification snapshots |
|---|---:|---:|
| Square, flag | 0.047 ms | 0.190 ms |
| Square, regular | 0.088 ms | 0.300 ms |
| Unit 3-cube, flag | 1.230 ms | 2.051 ms |
| Unit 3-cube, regular | 8.671 ms | 9.716 ms |
| Unit 3-cube, regular and flag | 8.326 ms | 9.222 ms |

This overhead is substantial in percentage terms for tiny jobs: starting the
worker and initializing thread-local native state costs more than their short
searches. It is not a 100 ms delay: completion wakes the caller immediately.
Unfiltered searches retain the direct path (unit 3-cube: 0.950 ms with either
API). Quiet CLI output and the ordinary library APIs avoid this telemetry cost.
These measurements exclude terminal rendering and custom Rayon pool creation;
an observed filtered call from inside a Rayon worker preserves the configured
thread count through a private pool, rather than inheriting pool identity or
thread-local state.

A bounded follow-up used a 2×1×1 cube, stopped at 1,000 triangulations, with
two warmups and six alternating pairs per filter. Mean silent/live times were
69.92/70.38 ms (flag), 412.72/395.83 ms (regular), and 284.20/281.49 ms
(both). Median paired differences were +0.97%, +0.49%, and −1.46% respectively.
The negative differences reflect measurement variation, not an optimization.
Worker overhead was much less visible on these longer searches; six pairs do
not establish a universal bound or predict minute-long workloads.

## Parallel file processing (2026-10-21)

The optimizer compared sequential execution with 1, 2, 4 and 8 queued workers
on this 16-logical-CPU laptop. Each polytope used one internal Rayon thread,
PicoSAT, serial solving and full enumeration. Cases ran in shuffled interleaved
order after a warmup of each variant. Five measured samples were taken per
configuration, except the regular-square stress case, which used three.
Quiet runs emitted TSV; live runs also wrote progress to a drained
pseudo-terminal. Input validation, checkpoints' in-memory bookkeeping, process
startup and output were included.

| Batch | Four workers: quiet speedup | Four workers: live speedup |
|---|---:|---:|
| 3,000 squares | 3.63× | 3.86× |
| 200 unit 3-cubes | 2.56× | 3.64× |
| 50 unit 3-cubes, regular | 3.97× | 4.25× |
| 200 unit 3-cubes, flag | 3.67× | 4.41× |
| 50 unit 3-cubes, regular and flag | 3.19× | 3.13× |
| 500 squares, regular | 3.99× | 2.59× |

Ratios compare median times with the current sequential implementation. All
228,000 measured result rows matched after sorting by input index and excluding
elapsed time; no missing or duplicate indices were allowed. Eight workers
continued to improve throughput on this machine, but the short cases were noisy
and CPU power/temperature were not controlled. These observations do not predict
large individual polytopes, GPU workloads or other hardware. The drained PTY
also excludes graphical terminal rendering.

`--parallel=1` adds queue dispatch and worker handoff without concurrent jobs;
omit the flag for sequential throughput. Four workers remain the requested
default. No speculative numerical optimization or solver-default change was
needed. The queue and telemetry are bounded by the worker count; completed
checkpoint rows necessarily consume memory proportional to completed work.

Filtered progress now reuses native execution threads through one cached Rayon
pool per calling thread, replacing it if the requested thread count changes.
This avoids allocating native cddlib scratch on a new thread for every polytope.
Repeated real-LP tests verify stable execution-thread identities across modes
and solvers. Pools retain their workers until replaced or their caller exits;
concurrent library callers can each retain a pool. The CLI's parallel workers
request one thread per pool. Ordinary silent library calls remain unchanged.

## Size-aware ETA overhead (2026-10-21)

The live ETA now uses the remaining distribution of cheap input-size descriptors
and observed successful job timings. Descriptors combine ambient dimension,
vertex count and coordinate spans; they are not volume calculations or proofs
of SAT complexity. They are collected during the existing validation pass and
stored as two-byte bucket IDs per input. No hull, lattice, intersection or SAT
work is performed to estimate remaining time.

The estimator has 512 fixed buckets. Completion updates are constant work;
refreshes inspect those buckets plus active workers, never the remaining input
list. After the 2026-10-23 refinement, even one successful timing permits an
estimate marked `(low confidence)` immediately after the time. Comparable sizes
use observed means; unseen sizes use a usable fitted trend, then the nearest
observed size in the same dimension, then the run's overall mean. Two linear
bucket passes select nearest sizes. Unknown descriptors also contribute valid
timings to that overall mean. Distant smaller tails retain a heuristic floor,
not a guaranteed bound; numerically unusable or highly scattered trends fall
back to observed means.

Variable observations, censored jobs and overdue workers lower confidence
without automatically suppressing the number. Failed or capped jobs are never
treated as completed-duration samples. With no usable timing evidence the
field shows `learning`, or `unpredictable` after failures/censoring; numerical
failures also remain unpredictable. Active residual time grows with overdue age
using a heuristic quarter-age floor, and the largest remaining job prevents the
last parallel worker from being divided by the original worker count. These
confidence labels and residuals are heuristics, not calibrated probabilities
or completion bounds. Resumed jobs need a fresh successful timing; saved stage
tables and elapsed time still restore normally. With no work left, the estimate
is zero. When running output is disabled, descriptor collection and ETA updates
are skipped.

An optimized bookkeeping-only microcheck of the original 2026-10-21 estimator
recorded the following; these measurements predate the confidence refinement:

| Operation | Observed elapsed time |
|---|---:|
| Compute 100,000 four-vertex descriptors | 11.79 ms |
| Initialize estimator and retire 90,000 jobs | 1.30 ms |
| 1,000 refreshes with one populated bucket | 1.97 ms |
| 1,000 refreshes with all 512 buckets populated | 20.50 ms |

The dense refresh is about 20.5 microseconds, or roughly 0.021% of one CPU at
ten refreshes per second for this measured configuration. IDs occupied 200,000
bytes for 100,000 records, plus fixed estimator state. This was one bounded
measurement while another user computation heavily loaded the laptop; it is
not a controlled end-to-end benchmark or a universal overhead guarantee.

Deterministic tests use real scaled-shape descriptors with synthetic runtimes
to check ordering bias. In a wide large-first example, the old completed-job
average predicted 6,144 seconds for 172 seconds of remaining synthetic work;
the new deliberately rough estimate was 320 seconds. In a calibrated small-first
example, the old estimate was 740 seconds versus 4,096 seconds actual/new.
These demonstrate the intended model behavior, not measured solver forecasts.
Tests also cover mixed ordering, one-sample sorted cold buckets, unreliable
samples, unsupported descriptors, resumed runs, parallel stragglers and
numerically unusable extrapolation. Hard SAT instances can still depart widely
from a low-confidence estimate despite similar sizes.

Worker formatting aligns the existing inline fields without adding a header or
new labels. The stage column reserves nine characters across frames, preventing
`solving`, `simplices` and `completed` transitions from moving later columns;
numeric fields use the minimum shared padding needed in each frame.
Raw checks and review receipts are retained beside the repository in
`UniTriSat-eta-validation-2026-10-21`.

## Flag SAT (2026-10-23)

Flag SAT is opt-in: it helps some inputs and costs more on small controls. The
same runs compared a learning of exact nonregularity conflicts
(`--regular-learn`), which was never faster and up to 2.1× slower. It was removed
on 2026-12-26.

The release binary used CPU intersections, serial PicoSAT, one Rayon thread,
`--all`, and quiet TSV output. Benchmark children were pinned to CPU 10 on an
AMD Ryzen 7 260. Each of 32 fixture/option combinations had a warmup, then three
interleaved repeated runs; identical input batches amortized process startup.
The 96 measured runs plus warmups took about 62 seconds. Timings include input,
geometry, formula construction, SAT and LP work. Every output row completed and
matched its independently expected target count; separate core tests compare
exact accepted sets across modes and solvers.

Median milliseconds per polytope:

| Input | `--flag` | `--flag-sat` | `--regular` |
|---|---:|---:|---:|
| Unit 3-cube | 1.080 | 1.813 | 8.001 |
| 2 × standard 3-simplex | 2.955 | 4.795 | 36.590 |
| v16-r6 | 1.940 | 0.854 | 101.633 |
| v16-r16 | 13.498 | 12.476 | 817.866 |

Flag SAT was **2.27× faster** on v16-r6 and **1.08× faster** on v16-r16, but
**1.68× slower** on the cube and **1.62× slower** on the dilated simplex.
Its visited candidate counts changed respectively from 256 to 9, 998 to 654,
72 to 64, and 192 to 180; accepted flag counts agreed exactly.

These are small complete-enumeration cases, not hard first-solution searches.
Desktop background activity and CPU frequency were not isolated. Small
percentage differences should not be treated as established improvements.
All raw timings, commands, batch
sizes, CPU affinity, binary hashes, target checks and supplementary results are
retained outside the crate in
`UniTriSat-regular-learn-validation-2026-10-23/benchmark`.

## First flag and quadratic triangulations (2026-12-25)

A search for the first flag or quadratic (regular and flag) triangulation
without `--mode` starts with two searches that list no simplices:

- A height search for quadratic triangulations, after D. Corey and S. Payne,
  "Quadratic triangulations of smooth reflexive polytopes" (arXiv 2612.09770).
  It starts from the squared norm of the points or from a sum of weighted
  squares of facet normals and of their sums and differences, in alternation;
  the weights of the second start come from a descent of their own, which
  moves all translates of a circuit at once (up to 5000 lattice points). A result counts only after an exact check
  from its heights: a unimodular triangulation, regular, flag. It never shows
  that there is none.
- For up to 100 lattice points, a SAT search over the edges, with exactly one
  pair per sum of two points and one clique per sum of three, exact height
  conflicts and symmetry breaking. For quadratic triangulations, further variables
  say which of two pairs with equal sum has the smaller sum of heights, with a
  clause for every three such comparisons that contradict each other. Several
  solvers take turns: without symmetry breaking (better at finding), with it and
  with the facets searched as well (better at showing that there is none), and
  one without the comparisons, which make some inputs much harder. The view through these sums is that of Corey
  and Payne and of J. A. De Loera, L. Ferroni, A. H. Morales and J. Rambau
  (arXiv 2606.11014). Its "none" is complete for the requested type.

They start with one second for the heights and, up to 100 points, 30 seconds for
the SAT search (120 seconds for a quadratic triangulation), but at most half of
`--timeout`. Then they alternate with the
candidate sets of the default mode: these get turns of 2 seconds (30 seconds up to
100 points), 4 times that, and so on; the heights get 4 times the last
turn (up to 100 points, both searches together get the last turn once more). All
keep their state between turns, except that an interrupted SAT search in a candidate
set starts again. So an answer of either side is delayed by a bounded factor
instead of being lost at a fixed limit. By this schedule a candidate-set search
that needs a long time takes up to about 8 times as long above 100 points and
about 4 times up to 100, plus the start; no measured input came near that.

EPYC 7302, one thread, limit 300 s, PicoSAT, wall time of the whole program,
"before" being the build without these two searches. The 48 held-out inputs (11
to 260 points, dimension up to 5, of which 16 have neither a flag nor a quadratic
triangulation by all these runs)
were not used while developing the searches, but two of them showed that
small inputs must not skip them; each ran in three vertex orders.

| Options | Inputs | Answered runs, new | Answered runs, before | Sum of medians, new | Sum of medians, before | Slowest run, new |
| --- | --- | --- | --- | --- | --- | --- |
| `--regular --flag` | 48 | 144 of 144 | 109 of 120 | 2.4 s | 2179 s | 0.48 s |
| `--flag` | 48 | 144 of 144 | 105 of 125 | 2.3 s | 2036 s | 0.46 s |
| `--flag-sat` | 48 | 144 of 144 | 128 of 128 | 2.5 s | 107 s | 0.46 s |
| `--regular` (unchanged) | 10 | 30 of 30 | 26 of 26 | 0.4 s | 0.7 s | 0.26 s |
| none (unchanged) | 10 | 30 of 30 | 26 of 26 | 0.2 s | 0.3 s | 0.04 s |

Runs without an answer count as 300 s, so the sums before are lower bounds;
some runs of the old build were not made. No pair of answers disagreed, and
every triangulation passed a separate check (for the flag options also of
flagness). The largest loss of a median
was 0.19 s in an earlier run of the same comparison.

The Fano matroid polytope (28 points, dimension 6) has no quadratic
triangulation (De Loera et al.): `--regular --flag` says so in 3.4–5.5 s over
three orders of vertices and coordinates; before, it had no answer after 300 s.
A flag triangulation takes 0.1–2.2 s. Two 5-dimensional facets with 150 and 152
points, each in three orders, have a quadratic triangulation after 0.3–9.6 s;
with a fixed limit of one second for the heights, five of the six runs had no
answer in 300 s. With `--flag-sat` the turns can also cost time there: 5.4
instead of 0.7 s in the worst of four runs.

The table and the facets were measured before the comparison variables, the
facets and the growing turns of the SAT solvers were added. The new build and the
one before that change answer all 144 held-out runs each for `--regular --flag` and
`--flag` (sums of medians 1.5 instead of 2.1 s, and 2.2 instead of 2.1 s; slowest
run 1.9 s instead of 0.5 s for the former) and take the same time on the two
facets. They differ on matroid polytopes with 8 or 9 elements, below in three
orders each, with 6 GB of memory and a limit of 300 s:

| `--regular --flag` | New | Without the change |
| --- | --- | --- |
| Four matroids that extend the Fano matroid by one or two elements: none | 5.5–10.2 s, 12 of 12 runs | 0 of 12 runs |
| Six of rank 4 with 8 elements: found | 1.7–35.8 s, 18 of 18 runs | 4 of 18 runs, 0.8–77 s |
| One more of these: found | 1.6, 7.7, 24.3 s | 1.7, 2.6, 81.2 s |
| Another one: found | 27.6, 95.2 s, one run without answer | 0 of 3 runs |
| AG(2,3) without a point: found | 31.6, 115.6 s, one run without answer | 0 of 3 runs |

Runs without an answer ended when a candidate set needed more than the memory,
after 41–160 s, so with more memory either build might answer more of them. For
the first group a facet settles the question.

Two 6-dimensional polytopes (`--flag`, `--flag-sat`, `--regular --flag`) and two
other matroid polytopes with 8 elements (`--regular --flag`, out of memory with
6 GB, and with 14 GB before the change)
stay without an answer in 300 s, with the turns as without. On the
facets, the 6-dimensional inputs and these matroid polytopes, `--timeout`
5, 30 and 300 now ends the program at most 0.5, 0.5 and 1.2 s late; before, some
runs went on for more than 100 s.

## Direct construction on large polytopes (2026-12-25)

The direct construction of the default mode grows a regular triangulation from
random heights, simplex by simplex across its interior ridges, and then proves
it with an exact certificate. Since this section it looks for the next point
among the points sorted along the normal of the ridge, computes in `i64`
where a bound shows that nothing overflows, passes over all points only for the
first 4096 simplices and every 16th after (the certificate decides in any
case), and accepts a floating-point inverse only after an exact product check.
Front and certificate run on the threads of the current rayon pool, with the
same triangulation for every number of threads. A triangulation that the
certificate accepts is returned without formula and SAT solver. One front may
now have 40 million simplices instead of 3 million.

EPYC 7302, limit 300 s, PicoSAT, wall time of the whole program with `--out`,
one thread, median of three sheared copies of each input (a different vertex
order repeats the same run). "Before" is the build without these changes.

| Input | Points | Simplices | Before | New | Memory before, new |
| --- | --- | --- | --- | --- | --- |
| 6-dimensional smooth reflexive | 424 | 25.6k | 1.98 s | 0.42 s | 47, 26 MB |
| box 3^5 | 1024 | 29k | 2.94 s | 0.36 s | 45, 26 MB |
| box 8^4 | 6561 | 98k | 35.9 s | 1.28 s | 124, 45 MB |
| box 30^3 | 29791 | 162k | 189 s | 2.33 s | 158, 46 MB |
| 5 times the 8-simplex | 1287 | 391k | 94.3 s | 10.3 s | 888, 261 MB |
| box 3^6 | 4096 | 525k | 203 s | 12.6 s | 844, 258 MB |
| box 2^7 | 2187 | 645k | 189 s | 17.6 s | 1196, 236 MB |
| box 12^4 | 28561 | 498k | none | 14.9 s | –, 157 MB |
| box 6^5 | 16807 | 933k | none | 35.4 s | –, 266 MB |
| 6 times the 8-simplex | 3003 | 1.68M | none | 59.6 s | –, 901 MB |

Over 27 inputs in three copies each, every pair in which at least one build had
an answer was faster with the new one, by a factor of 2.9 at least; both builds
returned the same triangulation in all 384 pairs that both solved. Each result
passed a separate check in floating point (determinants, ridges paired on
opposite sides, random points covered once, the volume where it is known),
which does not test regularity. On 48 held-out inputs up to 260 points no run
lost more than 7 ms, except two inputs without a triangulation of the requested
type, which took 8 to 13 s and were 0.2 to 0.3 s slower.

Threads, one copy, wall time (CPU time) in seconds on 16 allocated cores:

| Input | 1 | 2 | 4 | 8 | 16 |
| --- | --- | --- | --- | --- | --- |
| box 3^6 | 12.2 (12) | 7.6 (14) | 4.6 (15) | 3.4 (18) | 2.8 (24) |
| box 2^7 | 18.2 (18) | 11.0 (20) | 7.0 (22) | 4.4 (23) | 4.3 (38) |
| 5 times the 8-simplex | 11.0 (11) | 6.7 (12) | 6.3 (19) | 4.9 (26) | 3.0 (23) |
| product of two 6-dimensional smooth reflexive | 70 (69) | 40 (73) | 22 (74) | 13.8 (83) | 9.5 (91) |

The box 2^8 (10.3 million simplices) took 84 to 135 s and 3.5 GB with 16
threads, and more than 300 s with one. Whether a front succeeds depends on the
random heights: the 8-dimensional T(3,5) (3391 points, 5,128,095 simplices) was
built in 96 and 113 s with 16 threads in two sheared copies, but not in its
original coordinates by an earlier build of these changes. Random 5-dimensional
polytopes of large volume still reach the cap or 20 GB.

## Quadratic triangulations of large smooth polytopes (2026-12-26)

The height search has a second start, `heights::Start::Facets`: a sum of
weighted squares of the facet normals and of their sums and differences, with a
descent over the weights before single heights change. It alternates with the
start from the squared norm up to 500 lattice points and runs alone up to 5000.

EPYC 7302, one thread, 6 GB, `--regular --flag`, wall time of the whole
program; random smooth reflexive polytopes in two sheared copies each, limit
60 s. "Before" is the build without this start.

| Inputs | Runs | Answered, new | Answered, before | Median, new | Median, before |
| --- | --- | --- | --- | --- | --- |
| 30 of dimension 5 | 60 | 60 | 52 | 0.69 s | 1.51 s |
| 30 of dimension 6 | 60 | 59 | 12 | 6.5 s | 60 s (limit) |
| 22 hard matroid polytopes on 8 elements, six copies each | 132 | 91 | 78 and 83 | 21.4 s | 23.3 and 21.7 s |

Of the 48 runs of dimension 6 without an answer before, 46 ended with an error:
the flag check took at most 1024 lattice points (now 5120), or the memory limit
was reached. On the matroid polytopes the start does not help; "before" has two
numbers there, from two builds with the same search, which shows the spread
between equal programs. For 115 random polytopes of dimension 5, 115 of
dimension 6 and 18 larger ones of dimension 6 (595 to 4292 lattice points), a
separate program that shares no code with the library rebuilt the triangulation
from the heights of the report and confirmed that it is unimodular, regular and
flag; of four more of the larger ones, three ran out of memory (12 GB) and one
had no answer in 900 s.

A search for the first unimodular or regular unimodular triangulation tries
this height search once, with at most 50,000 changes, if it could not build a
regular triangulation directly, in dimension 5 or more and from 100 lattice
points. On seven smooth polytopes of dimension 5 and 6 (182 to 2941 lattice
points, three copies each, limit 300 s) on which the direct construction
fails, 15 of 21 runs without options and 15 of 21 with `--regular` had an
answer, instead of 9 and 7 of 21; the other runs of both builds ended at the
limit or without memory. In dimension 3 the attempt cost 2.3 s on a polytope
whose candidate sets take 3.4 s, without finding anything, hence the limit to
dimension 5. Where neither helps, the search ends later: an 8-dimensional
input on which every direct construction failed ran to the limit of 300 s
instead of running out of memory after 63 s.

## Repeated projection (2026-12-26)

Before the other searches, polytopes are projected along lattice directions
`w` with `|a . w| <= 1` for all facet normals `a`, down to a segment if
possible, and a triangulation is lifted back (`heights::Projection`). There is
nothing to search for then: nearly all of the time goes into the exact
certificate.

EPYC 7302, one thread, 12 GB, limit 120 s, whole program; answered runs and
median seconds before and after, for the first quadratic triangulation
(`--regular --flag`) and the first one of any kind (no options).

| Inputs | Lattice points | Runs | Quadratic, before | after | Any, before | after |
| --- | --- | --- | --- | --- | --- | --- |
| Smooth reflexive, dimension 6 | 0-1000 | 32 | 31, 4.7 s | 32, 0.4 s | 32, 0.8 s | 32, 0.3 s |
| | 1000-2000 | 16 | 16, 8.3 s | 16, 0.6 s | 16, 1.7 s | 16, 0.5 s |
| | 2000-5000 | 16 | 12, 34 s | 16, 1.0 s | 16, 3.6 s | 16, 0.9 s |
| Smooth reflexive, dimension 7 | 1000-2000 | 6 | 4, 101 s | 6, 4.0 s | 6, 15 s | 6, 3.6 s |
| | 2000-5000 | 62 | 5, limit | 62, 7.4 s | 62, 36 s | 62, 6.8 s |
| | over 5000 | 12 | 0 | 12, 15 s | 8, 95 s | 12, 14 s |
| Smooth reflexive, dimension 8 | 4000-28,000 | 40 | 0 | 19, limit | 0 | 19, limit |
| Smooth reflexive, dimension 9 | 14,000-42,000 | 30 | 0 | 0 | 0 | 0 |

In dimension 8 there are up to 21 million simplices. The projections take 2 to
14 s, the rest is verification; with 900 s and 32 GB, four of the polytopes took
110 to 223 s. Polytopes of 3 x 4 transportation matrices need the search
after one inexact projection (0.3 s; before, none in 120 s). It does not help
for some larger transportation polytopes.

The search along a ray now computes when each fibre changes and rescans only
those that do. The states are the same; a fixed number of rays from the
squared norm takes 1.6 to 8.5 times less time. With both changes, the 132 runs
with matroid polytopes from above have 101 answers instead of 89 in 60 s, median
1.5 s instead of 21.4 s.

## Complete enumeration with the compact formula (2026-12-26)

`--all` used the formula with one clause per intersecting pair of simplices
(git tag `pairwise-formula`) and now uses the compact one, split over the
threads. Seconds on an AMD EPYC 7302 (one run each, whole program):

| Input | Solver | Old, 1 thread | New, 1 thread | 4 threads | 16 threads |
|---|---|---:|---:|---:|---:|
| 1000 polytopes of dimension 2 | PicoSAT | 3.08 | 3.08 | 1.06 | 0.74 |
| 1000 polytopes of dimension 3 | PicoSAT | 1.75 | 1.77 | 0.82 | 0.51 |
| 1000 polytopes of dimension 4 | PicoSAT | 1.14 | 0.60 | 0.51 | 0.39 |
| 1000 polytopes of dimension 5 | PicoSAT | 7.87 | 1.05 | 0.67 | 0.49 |
| 1000 polytopes of dimension 2 | CaDiCaL | 15.96 | 21.00 | 6.35 | 3.46 |
| 1000 polytopes of dimension 3 | CaDiCaL | 9.97 | 15.15 | 4.17 | 1.36 |
| 1000 polytopes of dimension 4 | CaDiCaL | 3.01 | 3.96 | 1.22 | 0.56 |
| 1000 polytopes of dimension 5 | CaDiCaL | 11.51 | 8.32 | 2.36 | 0.84 |
| `2dv24_5` | PicoSAT | 24.50 | 9.70 | 3.90 | 0.76 |
| `2dv24_5`, `--flag` | PicoSAT | 24.95 | 9.78 | 4.01 | 0.85 |
| `2dv30_1` | PicoSAT | 9.42 | 10.37 | 1.44 | 1.15 |

The small polytopes ran with `--max-solutions=2000`. With one thread CaDiCaL is
slower than before in dimensions 2 to 4.

Every part of a split search holds the whole formula. The largest formulas
measured have 2.2 million variables and 14.9 million clauses and take 0.8 GB
with PicoSAT or 1.2 GB with CaDiCaL for one part, 6.0 and 8.8 GB for eight.
Without `--mode` the number of parts therefore falls with the size of the
formula; `--mode=split` always uses all threads.

## Short proofs and unimodular facet normals (2026-12-26)

If a lattice polytope `P` has a unimodular triangulation, every lattice point of
`k P` is a sum of `k` lattice points of `P`, for all `k`. One point without such
a sum therefore proves that there is none, also with `--regular`, `--flag` and
`--all`. Searches without `--mode` look for such a point first, within a bound
on the work (2^20 evaluations of a facet at a point, 2^24 before steps that
need more), and check it again before it is used.

If all facet normals are unimodular, the hyperplanes parallel to the facets cut
`P` into cells with unimodular triangulations. A search for the first
unimodular or regular unimodular triangulation builds it from heights if the
random heights failed. It then passes the exact certificate of every directly
built triangulation.

EPYC 7302, one thread, 6 GB, limit 60 s; "before" is the build without both.

| Inputs | Options | Runs | Answered, new | Answered, before | Time, new | Time, before |
| --- | --- | --- | --- | --- | --- | --- |
| 226 polytopes, most without a unimodular triangulation | none | 226 | 226 | 181 | 10.0 s | 3340 s |
| the same | `--regular` | 226 | 225 | 173 | 69.7 s | 3834 s |
| the same | `--regular --flag` | 226 | 226 | 185 | 3.9 s | 2590 s |
| 348 with unimodular facet normals, dimension 6 to 10 | none | 348 | 281 | 248 | 5250 s | 6660 s |
| 48 held-out polytopes, three copies each | none | 144 | 144 | 144 | 1.2 s | 30.0 s |
| the same | `--regular` | 144 | 144 | 144 | 3.8 s | 60.5 s |

The first inputs are Reeve simplices, also dilated and in boxes, and random
simplices and polytopes of dimension 3 to 7; those of the fourth row are random
cographic, graphic, order and transportation polytopes. In all runs of the first
row without a unimodular triangulation (209 of 226) such a point was found, in
0.6 s or less; nearly always it is one of `2 P`. A polytope can have none of
these points and still no unimodular triangulation, and then the search goes on
as before. Hard simplices and matroid polytopes with a triangulation do not gain
either.

In the fourth row 34 polytopes gained an answer, 20 of them in less than a second
(for 19 of these the search ran out of memory before), and one lost it. In
dimension 9 to 12 all direct constructions now also use the fast test for
points below a simplex that was limited to dimension 8.

Losses: the facet normals can take longer than what the search did before. Of the
247 polytopes of the fourth row that both builds solve, 28 are faster and 14
slower, by a factor of at most 2.5. One of dimension 10 takes 70 s instead of
35 s and so misses the limit.
