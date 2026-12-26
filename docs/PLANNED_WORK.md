# Planned work

The default is PicoSAT, with Kissat or CaDiCaL for some first-solution searches. See
[the measurements](PERFORMANCE.md#kissat-comparison-2026-10-21). Change the
default only after repeatable gains of the whole program on representative
workloads, without material regressions hidden by an average. Every code change
and any change of default needs independent review; correctness comes before
speed.

A candidate solver must keep the guarantees of the current ones: thread safety,
termination, and clauses added after a model, which enumeration and the
regular and flag filters need. Kissat rejects such clauses, so it serves first,
unfiltered searches only. Required checks: exact counts and model sets, blocking
clauses, assumptions, both modes, deadlines and cancellation, and independent
concurrent instances. Record memory, solver time, end-to-end time and timeouts
with interleaved repeated measurements and no concurrent builds.

Sources: [Kissat API](https://github.com/arminbiere/kissat/blob/master/src/kissat.h),
[Kissat clause-add restrictions](https://github.com/arminbiere/kissat/blob/master/src/internal.c),
[rustsat-kissat bindings](https://github.com/chrjabs/rustsat/tree/main/kissat),
[CaDiCaL C API](https://github.com/arminbiere/cadical/blob/master/src/ccadical.h).
