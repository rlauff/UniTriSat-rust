# Incremental intersection clauses

Incremental mode solves the reduced formula while CPU or GPU workers produce
intersection clauses. There is no lifetime limit on injected clauses. Pair
production continues until it finishes or the solver search ends (including a
result, deadline, cancellation, or error). A reduced-formula model already is a
triangulation, so finishing before every intersection clause is injected is exact.

The bar for interrupting a solver call increases after actual interruptions:

- The waiting-clause threshold starts at 500,000 and doubles after each solver
  call returning `Stopped`, saturating at `usize::MAX`.
- The minimum solver slice starts at 0.5 seconds and doubles on the same events:
  1, 2, 4, 8, then 10 seconds for all subsequent interruptions.
- Merely requesting a pause, draining a batch, or returning SAT does not increase
  either bar. Each new solver call starts its own minimum slice.

The shared waiting queue holds at most 1,000,000 pairs. Workers wait when it is
full, preserving any remaining part of their current row. A full queue or a
finished producer with a nonempty final batch bypasses the clause threshold,
while still respecting the minimum solver slice. Thus a threshold larger than
the queue cannot prevent draining; at the default capacity, slice growth is the
remaining source of staggering after the first threshold doubling. Clauses are
also drained between ordinary solver calls without requesting an interruption.

The queue limit bounds shared pending pairs, not total memory: worker-local rows,
the batch being inserted, and clauses retained inside the solver use additional
memory. Removing the lifetime injection ceiling can increase solver memory use.
This policy trades fewer interruption opportunities for delayed clause delivery;
it does not imply a speedup for every input.

Stopping the solver search wakes blocked producers. Producer failures are joined
and reported even if the solver finished first. The same flow control applies to
CPU and injected GPU pair sources.
