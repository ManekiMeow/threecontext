# Global tests for three ten-event contexts

## Status on 27 December 2026

**Open.** Neither a realization nor a universal exclusion is known here.
The minimum number of events remains between 30 and 33. The minimum
dimension remains 19 or 20. Dimension 19 requires (10,10,10), so excluding
these sizes in just that dimension would already settle the dimension
question. An exclusion in all dimensions would also remove 30 events.

Work with the positive events of a hypothetical realization. The graph
here records **nonorthogonality** between distinct contexts. It may be
completed to a maximal triangle-free graph, with some new contacts of
zero overlap. Low means one or two neighbours on at least one side.
The average is over labellings of a single realization. No symmetry or
uniform probability is assumed.

## Shortest route to the exact progress

* [The subcubic obstruction](../../exclusions/96-subcubic-independent.md)
  and [the minimum side degree obstruction](../../exclusions/31-minimum-side-degree.md)
  now have independent derivations. At least one low event and at least
  one side of size four or more are forced.
* [The averaged model](../../exclusions/103-whole.md) permits all
  [95 low-row patterns](../../exclusions/97-global-moments.md) and
  enforces the per-context unit budget for δᵢ=1−9pᵢ. The
  `--paired` refinement keeps the two-contact intermediate events separate.
  The [H33 tests](../../exclusions/31-minimum-side-degree.md) check the
  size-independent equations with contexts (9,12,12) and a positive
  refinement (10,20,21). Inequalities specific to three ten-event contexts
  are not applied to H33.
* With A,B,C the full context projections, Ψ the state projection, let
  S=2(A+B+C)−3I−3Ψ, E=S/2 on the state complement, and
  Q the sum of tr(AB) over six ordered pairs. The
  [rank certificate](../../exclusions/127-rank-two.md) excludes S³=S.
  [Stability](../../exclusions/133-stability.md) forces at least three
  magnitudes above 10⁻⁶ and one strictly between 10⁻⁶ and .999.
  At Q=20 in dimension 19 both signs occur at least twice.
* The [upper](../../exclusions/111-weighted-proof.md) and
  [lower](../../exclusions/115-lower-endpoint.md) dimension-19 endpoints
  are both excluded. See also [the upper gap](../../exclusions/119-upper-stability.md)
  and [the excess-span correction](../../exclusions/142-marked-cap.md).
* [The four-value theorem](../../exclusions/131-four-values.md)
  controls all even moments in dimension 19. The
  [common spectral range](../../exclusions/141-sign-range.md)
  couples both signs in all dimensions. The
  [star criterion](../../exclusions/143-global-star.md) turns a cyclic
  trace into a restriction on missing paths in all contexts at once.
* Two [rational probability tests](../../exclusions/22-ten-row-bound.md)
  exclude each of the 502 labelled benchmark supports, including the 26
  exceptions to the older fixed rule. These examples helped develop the
  tests. There is no exhaustiveness claim.

## What the numerical runs taught us

Historical Clarabel 0.11.1 runs used a common shift on normalized
inequalities and Gram diagonals. The following models all returned
`AlmostSolved`. Each failed strict integer replay. The recorded objective
is five times the shift. Residuals are those reported by the solver.
Models evolved between runs, so names identify snapshots, not current
command-line switches.

| Run | Restriction at the time | Variables | PSD blocks | Objective | Primal residual | Dual residual |
|---|---|---:|---:|---:|---:|---:|
| s19 | dimension 19, sign measures | 67,579 | 8,701 | 1.76e−7 | 3.27e−8 | 1.48e−5 |
| sl | all dimensions, sign measures and corrected angle bounds | 67,761 | 8,707 | 1.03e−7 | 2.49e−8 | 1.15e−5 |
| j19 | dimension 19, joint incidence and sign measures | 69,948 | 9,651 | 5.11e−7 | 1.25e−9 | 2.29e−7 |
| aln | exploratory aligned subspaces in dimension 19 | 50,769 | 6,534 | 1.31e−7 | 2.65e−8 | 5.98e−6 |

The all-dimension `sl` iterate assigned about 5.63 events to low types,
3.60 of them to (2,5). In `j19` those values were 4.39 and 3.14.
These are fractional populations in relaxed points. They do not predict
an integer count, prove a second low event or justify fixing the other
side degree to five. In particular neither run found a graph.

The [diagnostic table](../../exclusions/141-sign-range.md) gives a
reproducible obstruction to **these four points**. In each, both signs
have a larger seventh than sixth magnitude moment. That cannot happen
in a single realization. In contrast, the four coordinates (Q,W,R,D)
of several iterates lie inside a [convex hull of ordinary projection
triples](../../exclusions/139-robust-commutator.md). A better linear
combination of just those four coordinates based solely on ranks and
cyclic trace cannot separate those points.

For proof maintenance, use the corrected seventh-moment coefficients
of [note 124](../../exclusions/124-angle-line.md) at or after `9c30166`.
The original derivation dropped a spread term. A derivative in
[note 136](../../exclusions/136-four-all.md) was corrected in
`d9dd0a5` without changing that bound or its coefficients.

## Next decisive calculation

**Test a shared interval before restricting any further local patterns.**
Write u for the largest negative magnitude among the top eighteen
eigenvalues of S. Test the cover [0,1] and [1,3/2]. In the second
interval every positive value is at most one. This same choice is
imposed on all degrees, root words and bivariate spectral measures.
First try dimension 19. A sharper alternative there uses adjacent
Q intervals covering [19.9,20.25]. The singleton Q=20 tests a central
case, including higher rank and nonaligned projections.

From the repository root these commands **build** the models.

    python -S search/degree30/run_whole.py --dimension19 --negative-window 0 1
    python -S search/degree30/run_whole.py --dimension19 --negative-window 1 3/2
    python -S search/degree30/run_whole.py --dimension19 --q-window 20 20

Omit `--dimension19` for the two negative windows to target all
dimensions. The Q windows require it. Add `--joint` for the larger
incidence model. For a numerical trial, omit `-S` and add
`--solve --normalize --iterate point.npz --certificate proof.gz`.
Use a distinct output pair for each run. Historical spectral solves
took about 50–100 minutes each on this runner. A full numerical solve
of the new interval models has **not** been completed. An exclusion
requires a strictly separating integer certificate replayed with
`--verify proof.gz` for every interval of a cover.

The analytic alternative is to link individual contacts to the
non-star condition R>1/8 and W−16R/3<−2/7. The example in note 143
shows exactly why vanishing diagonal transfers alone cannot do this.
Even excluding non-stars would leave the star and antichain families.

## Exact checks

These use only the standard library. The large integer replays may
take several seconds and substantial memory.

    python -S search/degree30/audit_h33.py
    python -S search/degree30/verify_subcubic.py
    python -S search/degree30/verify_wide.py
    python -S search/degree30/verify_upper.py
    python -S search/degree30/verify_rank_two.py
    python -S search/degree30/audit_rank_two.py
    python -S search/degree30/check_small_spectrum.py
    python -S search/degree30/audit_sign_kernel.py
    python -S search/degree30/check_extremes.py
    python -S search/degree30/check_marked_cap.py
    python -S search/degree30/check_global_star.py
