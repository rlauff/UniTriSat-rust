# Carrier constraints with exact flag checking

`--flag-carrier` adds level-2 and level-3 carrier constraints to the existing
simplex SAT formula, then checks each candidate with the exact flag classifier.
The library setting is `unitrisat::Settings::flag_carrier`; it defaults to false. Passing
`--flag` is optional because the exact check is mandatory in carrier mode.

```sh
unitrisat points.txt --flag-carrier
unitrisat points.txt --flag-carrier --regular --all --solver=cadical
```

The option requires `--simplices=unimodular` and PicoSAT or CaDiCaL. Serial,
split and incremental modes, CPU/GPU intersections and parallel polytope jobs
are supported. Kissat is rejected because rejecting a non-flag model requires
blocking it and solving again. `--flag-sat` remains a separate, complete flag
encoding and may be combined with carrier constraints.

## Mathematical basis

The construction follows Jesús A. De Loera, Luis Ferroni, Santiago Morales
and Jörg Rambau, *There are matroid toric ideals without quadratic Gröbner
Bases*, Sections 4.1–4.2. Their carrier lemma implies that, for a unimodular
triangulation, each represented sum of `t` lattice points has exactly one
support that is a face. In a flag complex, a support is a face precisely when
it is a clique. Thus exactly one support in each sum fiber must be a clique.
Levels 2 and 3 give necessary conditions; they do not establish flagness or
geometric triangulation by themselves. [Paper and carrier encoding](https://arxiv.org/html/2606.11014v1#S4.SS2).

## Integration and correctness

UniTriSat retains its full simplex enumeration, geometric intersections and
coverage constraints. This is not a graph-only search engine. Carrier
preprocessing uses the complete projected lattice-point set, including interior
points, and all unordered pairs and triples with repetition. Coordinate sums
use exact `i128` arithmetic. Equal sums form fibers; repeated decompositions
with the same support are merged.

An edge variable is equivalent to the disjunction of selected simplices
containing that edge. A three-point support is a clique exactly when its three
edge variables hold. A singleton support is true, including an interior lattice
point. Every fiber receives an exactly-one constraint on its distinct supports.
The auxiliary variables are excluded from returned simplex indices and model
blocking, so they do not create duplicate triangulations.

Every unimodular flag triangulation satisfies the added conditions. Conversely,
levels 2 and 3 can leave non-flag candidates, such as a missing four-vertex face.
The mandatory exact checker rejects those candidates before they contribute to
flag or quadratic target counts. Hence the optimization preserves the requested
flag targets. With `--regular`, non-flag candidates skip regularity testing;
flag candidates receive the existing exact regularity test. This is not a
replacement of exact regularity by necessary height inequalities.

Symmetry breaking is compatible because lattice automorphisms transport point
sums, supports and their clique conditions. Its existing first-target-only
policy remains unchanged. Exact regularity conflict learning is also supported.

## Work and resource limits

For `n` lattice points, the preprocessing enumerates
`n(n+1)/2 + n(n+1)(n+2)/6` multisets, so the number of point sums is cubic in `n`.
Coordinate work scales with dimension, and ordered maps add lookup costs.
Simplex-edge linking contributes `S*w*(w-1)/2` incidences for `S` candidates of
width `w`. This does not avoid candidate-simplex enumeration or geometric work.

Construction is bounded to 1,000,000 multisets, 4,000,000 sum coordinates and
32,000,000 simplex-edge incidences. Exceeding a bound returns a resource-limit
error rather than silently dropping the requested encoding. SAT variable bounds
also apply. The limits bound preprocessing counts, not total process memory.
No universal speedup over `--flag` or `--flag-sat` is claimed.

## Counts, limits and resume

Human summaries and CLI TSV show measured flag counts, plus quadratic counts
when regularity is requested. They omit general triangulation and standalone
regular counts because carrier pruning and skipped non-flag regularity tests
cannot establish those totals. Internal library/checkpoint rows retain candidate
counts for diagnostics. Live non-flag counters include candidates rejected by
the exact checker; candidates excluded by SAT do not enter those counters.

An exhausted, successful search with zero measured flag candidates proves no
unimodular flag triangulation exists, even if carrier models were encountered
and rejected. It does not prove that no unimodular triangulation exists.
Capped, interrupted or timed-out searches do not prove absence. With `--regular`,
a complete search can instead find flags but no quadratic target.

`--all` enumerates all requested targets. Caps still limit encountered candidates,
including non-flag rejections. Symmetry breaking and regularity learning retain
their documented effects on observed counts. `--max-regularity-tests` is accepted
with `--regular --flag-carrier`, but has no effect: carrier mode already skips
all non-flag regularity tests, without setting `reglimit`.

Snapshots save and inherit the option. `--flag-carrier=false` explicitly disables
it, and older snapshots default to false. Changing carrier mode preserves saved
rows but treats their request as historical, with the usual mixed-request warning;
older results are never retroactively checked. This conservative policy also
applies when switching between carrier filtering and another flag mechanism.
