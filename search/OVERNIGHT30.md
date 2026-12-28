# Overnight construction search: 4–5 November 2026

User-authorized objective: construct as many promising three-context GHZ support
graphs with context sizes (10,10,10) and weak or absent symmetry as possible,
and turn recurring failures into exact obstructions. Continue until **5 November
2026, 06:00 Europe/Copenhagen = 05:00 UTC**, then stop new searches and report.
The user has explicitly requested that **every commit be pushed automatically**.

## Repositories and persistence

- Code/results branch: `research/ghz-gaps-four-context` in
  `https://github.com/ManekiMeow/threecontext.git`.
- Dedicated experiment branch: `experiments/ghz30-20261104` in the same repository.
  This is a separate worktree so the background publisher cannot accidentally
  commit an agent's in-progress source edits.
- Original code workspace: `/workspace/threecontext`.
- Experiment worktree: `/workspace/ghz30-overnight`.
- Run directory within the experiment worktree:
  `search/overnight30_runs/2026-11-04/`.
- Python environment: `/workspace/threecontext-venv/bin/python`. If a scheduled
  run has a fresh environment, recreate a virtual environment and install
  `numpy scipy sympy networkx cvxpy python-sat`; use the repository's existing
  cloud network instructions and proxy configuration.
- Use `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, and `MKL_NUM_THREADS=1`.
  The current machine has a four-core CPU quota and 16 GiB RAM; the supervisor
  uses three worker processes, leaving capacity for verification and analysis.

The supervisor commits only experiment outputs in its dedicated worktree and
immediately pushes each commit. Never force-push. If a push fails, retain the
commit and resolve/retry it before making further automatic data commits.
At completion, merge the data branch into the code branch, resolve ordinary
documentation conflicts, verify and push. Do not discard unrelated user edits.

## Scientific baseline and priorities

**Superseded on 28 December 2026:** contexts (10,10,10) are impossible (RESULTS.md, Theorem 1.16), so `31 <= n_min <= 33` and
`d_min = 20`, and this campaign has no target any more. The text below is the state at the time of the campaign.

The current global bounds remain `30 <= n_min <= 33`, `19 <= d_min <= 20`.
Keep Claude's theorem numbering in `RESULTS.md`; Theorem 38 was the last result
at campaign setup. The latest numbered result is now Theorem 58. Results
39–58 cover contraction, orbit counting, moving cycles, large-orbit exclusions,
pair-component bridges, degree probability budgets, regular pair supports and
the excluded six-orbit quotient of the current C5 numerical leader, followed
by affine-plane mixed-action exclusions, iterated probability budgets, and
the exclusion of a nine-vertex symmetry orbit in any single context, global
pair-support matchings, disjoint-neighborhood probability budgets, and complete
phase exclusions for nine specified C5 quotients, and the exclusion of even
one isoclinic reduced pair in a uniform-probability dimension-19 realization,
followed by strict weighted-degree bounds, one-sided regularity restrictions,
and zero rectangles forced by two uniform contexts in every dimension, followed
by a closed-small-neighborhood obstruction with arbitrary probabilities and
angle-dependent probability/concentration bounds for one isoclinic pair.
Read Sections 1.10 and 2.1–2.3 before adding claims.

Already excluded and not worth repeating as standalone searches:

- The rotated-tail dimension-19 case (Theorem 35).
- Three pairwise-isoclinic reduced context spaces (Theorem 36).
- Even one isoclinic reduced pair in dimension 19 when all thirty event
  probabilities are 1/10 (Theorem 55). The nonuniform case is not covered.
- Regular unweighted Hoffman constructions on thirty events (Proposition 37).
- Identical copies of any linear 10_3 configuration (Theorem 38, exhaustive).
- Regular tri-Cayley families over groups of order at most twelve (earlier work).
- `c5_mixed`, with orbit patterns `(5,5)`, `(5,1,1,1,1,1)`, `(5,1,1,1,1,1)`
  (Corollary 40). Five fixed vertices cannot have distinct neighborhoods that
  are unions of only two orbits. SAT independently found the new constraints
  unsatisfiable, but the exclusion rests on this counting proof.
- A common orbit pattern `(m,1,...,1)` in all three contexts for m=7,8,9,
  for any context-preserving symmetry group (Theorem 42). No unitary symmetry
  or averaging assumption is used. Order-7 and order-9 color-preserving
  automorphisms are excluded. Mixed order-eight actions involving a two-cycle
  are **not** excluded by that theorem.
- The six-orbit quotient in Proposition 46, including all cyclic shifts of
  the current 95-edge C5-double leader. The averaging argument there may
  increase rank; it is an event-number exclusion in every dimension.
- Two `(9,1)` context orbits with any fixed vertex in the third context
  (Theorem 47). This includes all C3×C3 RRT actions.
- C3×C3 RTT actions with three distinct kernel lines in both T contexts
  (Theorem 48). An exact structural reduction leaves three canonical graphs,
  all excluded by rational theta duals.
- Both two-kernel RTT cases (Theorem 50). Opposed multiplicities reduce to
  at most 27 canonical supports with exact duals. Aligned multiplicities have
  a complete finite proof: 299 structural certificates, 65 assignments covered
  by 14 rational duals, and an independently checked 222-step LRAT proof.
- Any context-preserving group with a nine-vertex orbit in even one context
  (Theorem 51). A transitive degree-nine group contains a regular C9 or C3²
  subgroup; every resulting action is now excluded. This does not imply that
  the full automorphism group has order indivisible by nine.
- The 150 C5 quotient classes selected in the 23:00 review, now all exactly
  excluded. This does not exhaust the C5-double family. Theorem 53 adds ten
  probability certificates; Theorem 54 covers every phase of the final nine
  quotients with 1,328 exact graph certificates.

Search directions, allowing nonuniform event probabilities and unequal overlap
weights unless a run explicitly records a narrower ansatz:

1. Weak C2, C3 and C5 actions with multiple orbits and fixed points, including
   different orbit decompositions in the three contexts. These are not the
   previously exhausted regular tri-Cayley actions. The initial eleven families
   include one transposition per context (only six moved vertices), two
   transpositions per context, and one three-cycle per context.
2. Asymmetric tripartite triangle-free graphs: population search, neighbourhood
   replacements, multi-edge moves, crossovers and independent restarts. Start
   from the strongest existing graphs, not only the incidence constructions.
3. Apply exact combinatorial screens and mine surviving graph patterns for a
   new obstruction. In particular, a thirty-event GHZ graph must be connected,
   have no nonadjacent false twins, and every proper three-colouring must have
   classes (10,10,10). Every same-context pair must also have a length-three
   path through the other contexts (Proposition 39). In the one-transposition
   per context family, the six moved vertices must induce C6. These are exact
   exclusions, not numerical score heuristics.
   Theorem 43 additionally requires enough third-context bridges for every
   pair component, and every event must bridge some component. Theorem 44
   requires the strict rational degree-probability budget to exceed one in
   every context. Proposition 49 propagates strict probability intervals for
   three rounds. Theorem 52 makes Hall-deficient pair supports globally
   impossible. Theorem 53 adds exact budgets for partitions into subsets whose
   cross-neighborhoods are pairwise disjoint. These are in the workers' exact
   screening/cut pipeline.
4. Promote promising supports to full Lovasz SDP checks. Preserve candidates
   near theta=3 and their numerical matrices. Seek exact rational primal
   certificates; if a valid example is found, investigate its realization rank
   and dimension 19 separately. A rational-certificate failure is not an
   exclusion, especially on a rank-deficient face.

Pair-support connectivity is necessary in dimension 19, but is NOT a universal
event-minimality filter for all dimensions. Uniform-probability degree restrictions
must likewise not be applied to unrestricted candidates. For thirty positive
events, the general bounds c_i<1/9 and neighbourhood orthogonality imply total
degree at most ten; weak-symmetry workers may use this necessary pruning rule.
Theorem 43 is a global restriction on disconnected pair supports, but does not
require full pair connectivity. Its common component vector need not belong
to the third context span; the proof uses its projection there.

## 22:00 continuation findings and next priorities

The immutable review is `search/overnight30_reviews/2026-11-04T2200/`: 69,112
scored records, 68,486 distinct labeled supports, and 18 representatives after
exact isomorphism checks within a selected set of 89. The C5-double leader
has numerical theta 2.9134341612 and exact dual upper bound 1821/625. Proposition
46 now also excludes its whole quotient class by forced averaged probabilities
and inconsistent saturated-edge overlaps. No global bound has changed.

The workers load `overnight30_shared_seeds.json` on every asymmetric chunk;
injection history prevents repeats. Conflict-clearing switches replace the
previously stalled two-edge switches. All seeds remain construction guides,
including those with known individual exclusions. The earlier asymmetric
2.8876788 seed is now excluded by the exact degree budget 313/315, and the C2
2.8797224 seed by empty component bridges; their metadata records these facts.

C5-double scoring uses the exact Fourier reduction in `overnight30_c5.py`.
The worker learns at most 100 new rational-dual subgraph cuts per chunk, with
gzip certificates verified on discovery and resume by `overnight30_fast_dual.py`.
A 20-second smoke produced 397 scores and 90 certificates. Numerical failure
never creates a cut. The full SDP remains a fallback.

## 23:00 continuation findings and next priorities

The immutable review `search/overnight30_reviews/2026-11-04T2300/` adds 107,777
labeled supports, including 93,632 newly scored labels, against the preceding
completed pool. Selected 169 labels give 125 representatives relative to this
selection and previously selected classes. Thirty-three received exact
exclusions. The strongest new selected support is asymmetric, theta about
2.9130510892, with exact upper bound 29141/10000. The overall historical leader
is unchanged. All 36 certificates, 44 isomorphism mappings and input hashes
verify with the review's `verify.py --inputs`. Two substantive numerical
failures were independently excluded; deadline endings remain ordinary bounded
search outcomes. The global bounds are unchanged.

Asymmetric chunks now use bounded, checkpointed hot excursions with clustered
partial rewires; the resume control accepted four downhill transitions and
preserved best/pool. The shared inbox has eight diverse mutation seeds.

The exact probability propagation helper is `event30_probability_propagation.py`.
Three rounds add 16 exclusions among the selected 125 representatives, including
theta 2.90776942 via budget 993319/1000000. Proofs and timing controls are in
`overnight30_probability_reviews/2026-11-04T2300/`. Rounding is upward and all
certificate replay uses rational arithmetic; no numerical bound is trusted.

The C5 quotient review in `overnight30_quotient_reviews/2026-11-04T2300/`
examines 150 of 5,273 published quotient classes and excludes 126 with exact
orbit-probability Farkas certificates. `event30_probability_lp.py` separates
numerical discovery from exact verification. `overnight30_quotient.py` verifies
this catalog and Proposition 46, and also checks regular pair supports from
Theorem 45. A separate saturation catalog in
`overnight30_saturation_reviews/2026-11-04T2300/` supplies five exact equality
transcripts, one reproducing Proposition 46 and four excluding additional
classes. The combined 131/150 selected classes expand to 5,756 forbidden
context/orbit signatures. `event30_quotient_saturation.py` uses exact affine
elimination and saturated-edge consistency; nineteen selected classes remain
unresolved. The asymmetric worker also applies this shared verified catalog.
The 60 new base auxiliaries preserve replay by rebasing legacy path cuts. The former
C5 leader is retired as a live best (historical evidence remains), and a
2.899889 guide outside the catalog is loaded. Numerical score reduction after
retiring an excluded best is expected, not lost progress.

The affine-plane investigation now completely excludes every C3² action with
a regular nine-orbit in any context. Theorem 51 extends this to any transitive
nine-orbit of any context-preserving group. The aligned proof bundle is
`event30_c3square_aligned_certificates/`; run
`python search/overnight30_c3square_search.py --verify-coverage search/event30_c3square_aligned_certificates`
for standard-library replay, adding `--rebuild-base` in the research environment
to regenerate the reviewed CNF with python-sat 1.9.dev20. Opposed and three-kernel
proofs have their own helpers and exact duals. The global event and dimension
bounds remain unchanged.

The broader auxiliary two-kernel experiment (16,973 assignment records before
the refined finite proof) is archived as a 1.7 MB tar.gz under host chunk
`00053_asymmetric/auxiliary_c3square_review/`. This immutable archive was handed
to the existing supervisor publisher without changing its Git index or control
state and was published on the experiment branch in commit `92f8064`.
It is auxiliary research data; do not count its records as new distinct
labels without deduplication against the main pools. The host chunk's normal
search remains separate and unchanged.

Next useful research steps, preserving the running supervisor:

- The nineteen residual selected quotients are now excluded by Theorems 53–54.
  Explore further published quotients or unclassified asymmetric supports.
  Preserve the actual group-action requirement and verify every new class
  certificate. Existing derivation formats and immutable proof catalogs must
  retain reproducible verification.
- If pursuing C3² further, use only three-orbit/fixed-point actions:
  `T=(3,3,3,1)` and `D=(3,3,1,1,1,1)` with faithful kernel-line sets. All actions
  involving `R=(9,1)` are excluded. General asymmetric and weak C2/C3/C5
  constructions remain the main search priority.
- If changing runner configuration, skip `c5_mixed` without reassigning family
  seeds, and consider favoring C5-double after reviewing progress. Preserve
  diversity and the absolute deadline. Source commits capture dependency
  versions; expanding per-job hashes to the Fourier/screen/seed dependencies
  would improve provenance at the next runner restart.

## 00:00 continuation findings (5 November)

The immutable review `overnight30_reviews/2026-11-05T0000/`, pinned to data
commit `5484ce3`, adds 311,477 labeled supports and 60,905 newly scored labels.
Among 130 selected leaders, 92 are new representatives relative to this
selection and earlier reviewed classes; 38 explicit mappings identify the
others. Twenty-two selected representatives have exact exclusions. The new
asymmetric leader has theta about 2.9162207091 and exact upper bound 2.9173.
The four strongest selected supports have trivial context-preserving automorphism
groups. The review verifies 24 local certificates, 14 referenced proofs,
isomorphism mappings and immutable input hashes with `verify.py --inputs`.
One numerical timeout is exactly excluded; eight deadline endings are ordinary
bounded outcomes. Global event and dimension bounds remain unchanged.

Theorem 52 upgrades the pair Hall condition to every dimension. Its certificate
method is `pair_hall`; historical `pair_hall_d19` certificates still replay.
Pair disconnection remains dimension-specific. `event30_hall.py` checks the
new filter, a genuine 8-to-7 witness, boundary cases and dominance-cut replay.

Theorem 53 uses a 3-by-3 and 4-by-4 moment relaxation to bound total probability
on subsets with disjoint neighborhoods in another context. The certificates
are rational and their trivial dual matrices are positive definite, so the
bounds are strict. In particular, five events have total mass below 15/32.
`event30_disjoint_partition.py` searches context partitions by an integer
subset DP; equality budgets are accepted only with independently verified
strictness. The ten additional quotient Farkas certificates and independent
principal-minor audit are in `overnight30_disjoint_reviews/2026-11-05T0000/`.

Theorem 54 completely covers the other nine selected quotient classes.
Singleton-tree and general proper-subset-tree translation gauges reduce their
phase constructions to 5,300 normalized assignments and 1,328 representatives
under common units. Every representative has an exact theta upper bound below
three. Proof bundles and independent gauge/enumeration checks are in
`overnight30_phase_reviews/2026-11-05T0000/` and
`overnight30_general_phase_reviews/2026-11-05T0000/`. All 150 selected classes
are now excluded; this is not an exhaustive classification of C5-double graphs.

The asymmetric worker preserves full best records across chunk resumes and
rechecks active records against new filters, retiring newly excluded records
while retaining historical graphs and scores. A targeted finite recombination
of four asymmetric leaders scored twenty previously unscored labels; the best
was about 2.91470491, below the current leader. The auxiliary archive is in
host chunk `00066_asymmetric/auxiliary_asymmetric_review/`, published in data
commit `992cbf1`. It must not be counted as twenty globally new
isomorphism classes. Numerical optimizer ranks are not realization dimensions.

The remaining C3² actions using only T=(3,3,3,1) and D=(3,3,1,1,1,1) reduce to
seven action types, checked by `event30_td_actions.py`. The saved 99-edge DDD
prism passes the earlier local screens but has exact theta bound 6383/2500.
It is an excluded individual control, not a family-wide DDD obstruction.

Theorem 55 strengthens the dimension-19 exclusion under uniform probabilities:
even one reduced isoclinic pair is impossible. Its overlap matrix would have
only three or four entries per row/column. Counting single intersections and
using exact norm identities forces four-regular support of one of two types.
One type has Petersen intersection parameters and no required 3-by-3 zero
rectangle; the other forces a cubic graph on ten vertices to decompose into
K4 components. Both are impossible. The complete analytic proof and exact
real/complex two-context positive controls are in `event30_isoclinic_uniform.py`.
Independent proof review passed. This does not assume an actual graph symmetry,
and it does not exclude nonuniform realizations with an isoclinic pair.

Theorem 56 proves strict weighted degree between two and five in every
oriented context pair. A side with constant degree must therefore have degree
three or four; the opposite side need not be regular. Every pair support has
at least twenty edges. `event30_one_sided_regular.py` verifies the Jensen,
projection and common-neighbor arguments. The global certificate method
`one_sided_regular` preserves the older `regular_pair` certificate format.

The separate bounded expansion `overnight30_quotient_expansion/2026-11-05T0000/`
uses four published C5 pools containing 5,503 quotient classes. In sixty seconds
it reviews 3,560 further classes and exactly excludes 3,378 (502 sector LP,
1,299 saturation, 1,577 disjoint-moment LP). Combined with the earlier 150,
3,528 published classes are excluded; 182 reviewed classes remain inconclusive
and 1,793 were not reached. Proofs and representative metadata are compressed
JSONL, and all exact certificates and actual C5 actions replay in standard
Python. This remains a published-pool review, not a full family classification.

The expanded catalog has 163,348 permuted signatures and 72 exact-count
auxiliaries. Startup benchmarks measured about four seconds for the new proof
catalog and under one second for CNF generation/solver bootstrap. Replaying
47,691 historical C5 models and 11,070 cuts took about 69 seconds and exhausted
a short smoke budget before new models; this is setup cost, not a solver
failure. A fresh twenty-second control generated 336 models and 81 scores.
Its only error record was a deadline-before-solve skip, with no substantive
solver failure. The raw fresh/resume controls and logs are archived under
chunk `00076_asymmetric/auxiliary_quotient_expansion_benchmarks/`, published
in experiment commit `a40db76`; the source stores only proof and benchmark
summaries.
Legacy cut rebasing from the earlier 60 auxiliaries was verified. The refreshed
2.8894779990 C5 guide has an unexcluded quotient, but its individual graph has
an exact bound below three and is explicitly marked as a mutation guide.

The 01:00 continuation below completes this published quotient census and
supersedes these residual counts. The nonuniform dimension-19 case and the
uniform case with all three pairs non-isoclinic remain open. Do not repeat the
completed 150-class phase review or weaken the actual-group-action requirement.

## 01:00 continuation findings (5 November)

The immutable review `overnight30_reviews/2026-11-05T0100/` is pinned to data
commit `5a2b454` and adds 421,977 labeled supports and 46,053 newly scored
labels. Among 128 selected leaders, 111 are new representatives relative to
that selection and previously reviewed classes, with seventeen explicit
isomorphism mappings. Twenty selected representatives have exact exclusions.
The verifier checks twenty-three certificates including supplemental checks,
five referenced proofs, input hashes and the persisted historical graph.

The historical numerical leader improved to 2.9166384145, but is now directly
excluded by a disjoint-neighborhood partition budget 15/16. Its full
automorphism group has order two; only the context-preserving group is trivial.
The active guide at this cutoff is fully asymmetric, theta about 2.9073614218,
and has an individual exact theta upper bound 2.9084. The worker correctly
retired the historical graph without losing its graph, score or certificate.
One substantive numerical timeout is exactly excluded; seven deadline skips
are ordinary budget endings. No global event or dimension bound changed.

Theorem 57 proves that two uniform ten-event contexts must have a 3-by-3 zero
rectangle in their allowed pair support, in every dimension. Otherwise the
third context becomes uniform with saturated degree types (2,4)/(4,2).
Opposite types have impossible integer intersection equations; one type alone
would require too many disjoint two-element neighborhoods. This proof is
analytic and needs no moment certificate. Related uniform restrictions allow
only one saturated type per context, at most one (4,4) event, and at most three
degree-two events (the latter uses Theorem 53's strict four-event bound).

Corollary 57a excludes an isoclinic pair with allowed closed-Petersen support
in every dimension, initially allowing nonuniform probabilities. The pair's
Gram identities force both contexts uniform, contradicting the zero-rectangle
theorem. `event30_uniform_rectangle.py` contains the reviewed proof and exact
controls. These statements do not exclude arbitrary nonuniform graphs or
arbitrary isoclinic pair supports, and no unrestricted worker filter was added.

Corollary 57b does give a global filter without uniformity. A subset S containing
an entire context is impossible if every vertex of S has a whole allowed
neighborhood of size at most two, in another context, contained in S. The maximum
probability in S obeys M≤h(2M), hence M≤1/10; the contained context becomes uniform
and weighted saturation compatibility forces impossible disjoint pairs. A
deterministic peeling procedure finds the maximal such subset. All degrees and
neighborhoods refer to the ORIGINAL support, never the graph induced after
peeling. In particular, every realization has an event with at least three
neighbors in both other contexts, giving a 3-by-3 zero rectangle in at least one
pair. This does not extend Theorem 57 to every specified nonuniform pair.
The helper `event30_degree_two_cover.py` supplies exact `degree_two_closure`
certificates in the existing global format. Both workers use the filter;
symmetry runs also save and replay compact dominance cuts, with a separate
rejection counter compatible with old checkpoints. Controls cover a full
30-vertex closure, a proper 20-vertex closure, an altered graph with empty
closure, false witnesses and exact H33/H36 positive primals. No new numerical
search was needed to establish this obstruction.

The new quotient expansion reviews all 1,879 previously unexamined classes in
the pinned published pool: 34,721 scored records give 5,589 quotient classes.
It certifies 1,843 additional exclusions (534 sector LP, 502 saturation,
807 disjoint-moment LP), leaving 218 combined residual classes. The five
highest-scoring residual classes selected from the midnight expansion are
then excluded by complete phase enumeration: 9,062 normalized assignments,
2,269 unit representatives, largest exact upper bound 2.967026795602. The
combined catalogs exclude 5,376 of 5,589 classes, leaving 213 unresolved.
Every published class was reviewed; the full C5-double family was not enumerated.
The new immutable catalogs are `overnight30_quotient_expansion/2026-11-05T0100/`
and `overnight30_phase_reviews/2026-11-05T0100/`. Their verifiers check input
bindings, exact certificates and independent fixed-order phase coverage.

The worker catalog now has 248,946 permuted signatures, 251,250 SAT clauses
and 72 count auxiliaries. Cold verification measured 17.7 seconds and CNF
construction 3.3 seconds. The old 2.889477999 C5 guide's entire quotient is
now excluded. The replacement guide scores 2.8521658155 and comes from pinned
chunk 55, record 45891; it passes current screens but is numerical only.
The separate `event30_strict_probability_lp.py` checks exact strict Farkas
identities, including zero-margin contradictions. A bounded trial on all 218
pre-phase residuals produced no new certificates. Keep this as research
infrastructure; no feasibility conclusion follows from its failure to certify.

A witness-guided asymmetric repair batch adds shared neighbors to break the
retired leader's disjoint-partition certificate, minimally clearing each new
triangle. It processes 223 previously unscored labels: 118 exact pre-score
exclusions and 105 scores, with 55 isomorphism classes within this batch and
50 explicit mappings. The best graph is fully asymmetric, theta 2.9092320745,
with exact individual upper bound 29103/10000. It is injected once as an
excluded mutation guide. The worker attempts a retained partition-witness
repair every 128 ordinary proposals, without changing other proposal weights,
screening or acceptance. Exact rejection replay and 32 deterministic repair
controls passed; natural chunk 88 execution confirmed valid proposals and
accepted moves. The source summary is `overnight30_asymmetric_reviews/2026-11-05T0100/`.
Raw repair and phase logs are immutable auxiliary archives in chunk 88,
`auxiliary_asymmetric_repair_0100/`, `auxiliary_asymmetric_repair_singleton_0100/`
and `auxiliary_phase_review_0100/`, published in experiment commit `434f719`.
The singleton archive adds 32 controls for a real 5+4+1 partition certificate.
Do not count auxiliary records as main-worker coverage.

Next priorities are the 213 remaining published quotient classes, new weakly
symmetric/asymmetric supports, and structural restrictions on nonuniform
dimension-19 realizations. Inspect the repair move's natural performance
before changing its cadence. Do not rerun the completed published-pool census.

## 02:00 continuation findings (5 November)

The immutable review `overnight30_reviews/2026-11-05T0200/`, pinned to experiment
commit `3536304`, covers completed chunks 80–98. It adds 270,430 labeled supports
and 46,181 newly scored labels against all prior completed main-worker pools.
The bounded selection contains 127 labels and 124 new representatives relative
to that selection and previously reviewed classes, with three explicit mappings.
Nineteen selected representatives have exact exclusions. Standard Python
`verify.py --inputs` checks 21 certificates, two referenced proofs, history,
input bindings and all 281 natural closure-filter cuts.

The active asymmetric guide improves to theta 2.9156526869, with exact upper
bound 29167/10000. Both its full and context-preserving automorphism groups
are trivial. The historical maximum remains 2.9166384145, already excluded by
the 15/16 partition bound. Both substantive numerical failures in the new
chunks are exactly excluded; six deadline skips are normal budget endings.
Corollary 57b's 281 cuts include 241 proper closed subsets of 23–29 vertices,
demonstrating use of the stronger closure criterion. These are cut counts,
not independent isomorphism classes. Global bounds remain unchanged.

Theorem 58 supplies necessary conditions for one nonuniform isoclinic reduced
pair in every ambient dimension. With cosine u, t=u(1−u), q=t/(2+t), every
opposite-context probability satisfies 1−9q<c≤q and 1/3<u<2/3. The upper bound
is strict at u=1/2 by Corollary 32. The angle interval was already established
in dimension 19; its arbitrary-dimension extension and individual bounds are
new. At either endpoint, spectral equality puts the entire realization in
dimension 19 with three isoclinic pairs, contradicting Theorem 36.

For the reduced third-context projection, its negative/positive/extra-zero
spectral traces a,b,r satisfy a+b+r=9 and
`b+(1−u)r/2=9(1−u)/2−1/u`. Consequently b≤9/2−3√2, r≤1 and a≥8. In dimension
19, r=0, giving an exact positive trace and squared Frobenius distance at most
9−6√2 from the negative eigenspace. These are not rank bounds. The helper
`event30_isoclinic_probability.py` contains the independently reviewed proof
and exact controls. No numerical search or unrestricted graph filter is added;
the general nonuniform isoclinic case remains open.

The new `event30_vertex_probability_lp.py` uses thirty singleton orbits and
therefore needs no symmetry. Its exact Farkas checker combines sector,
weighted-degree, disjoint-subset and closed-subset bounds. Singleton lower
bounds are zero, never the five-orbit value 4/45. A 35.56-second bounded trial
processes all 124 selected representatives: three already fail fast screens,
93 of 121 LP attempts produce exact scalar certificates, and 28 are inconclusive.
Eleven certificates overlap the earlier audit, adding 82 exclusions and giving
101/124 certified selected representatives. The proofs actually use sector,
disjoint-subset and 1/9 rows. They are postprocessing, not a new automatic LP
worker filter. The frozen bundle is `overnight30_probability_reviews/2026-11-05T0200/`.

Eleven further complete C5 phase classes cover 11,730 normalized assignments
and 2,935 exact duals. Independent fixed-order enumeration and 528 catalog/SAT
replays pass, with eleven false-artifact controls rejected. The fixed earlier
5,589-class pool now has 5,387 exclusions and 202 residuals. Incremental chunk
87 adds 34 new quotient classes, so the current pinned published pool has
5,623 classes, 5,387 excluded and 236 unresolved. The new 34 classes have not
received the previous analytic review. See `overnight30_phase_reviews/2026-11-05T0200/`
and its separate `verify_pool.py`. The catalog now has 249,390 permuted
signatures, 251,694 clauses and the same 72 auxiliaries.

The new C5 guide is the highest surviving representative in the complete pinned
pool, theta 2.8549236048 from chunk 71, index 50212 (source line 2521), with
verified individual upper bound 57298781491/20000000000. Earlier residual lists
did not refresh representatives of already-reviewed quotients, so the previous
2.8521658155 guide was not the full-pool maximum. This correction changes no
certificate or class count. Do not rank candidates by their exact upper bounds:
the largest current phase bound 2.970481016859 belongs to numerical theta about
2.64945, and the older bound 2.991515946933 belongs to about 2.73287. The highest
numerical phase score inspected across 6,532 records is only 2.8998893052.

Natural asymmetric repairs made 258 valid proposals and 67 acceptances across
four completed chunks, with 106 scored records and 71 labels new to the earlier
asymmetric scored pools. The improved leaders were directly logged as edge
kicks/crossovers, so do not attribute their ancestry to repair without evidence.
Eighty distinct repairs retain a 5+4+1 obstruction of budget 1411/1440. This
motivated matched nonnumerical single/paired repair controls: 55 versus 119
screen admissions and 91 versus 127 distinct labels from 128 proposals each.
The worker alternates single and paired attempts at the same 128 cadence,
protects sharing edges, bounds retries and preserves old checkpoint/RNG behavior.
No fitness improvement was claimed or measured. The frozen review and controls
are `overnight30_asymmetric_reviews/2026-11-05T0200/`.

For fixed A–B closed-Petersen support, `event30_petersen_templates.py` verifies
110 maximal C-neighborhood templates: ten each of (1,6)/(6,1), fifteen each of
(2,4)/(4,2), and thirty each of (2,3)/(3,2). Selecting ten distinct templates
covers every possible extension. The valid relaxed scalar cap for (2,4) is
14/135, not 4/39; two singleton templates are excluded by budget 44/45, but one
is not. A bounded support pilot gives 469 representatives; a separate pilot
with explicit perfect matchings gives 280. All 749 are individually excluded
and distinct under the declared 240-element action, with no family-exhaustion
or arbitrary-isomorphism claim. The source bundle is
`overnight30_petersen_reviews/2026-11-05T0200/`.

Raw paired-repair, phase and both Petersen pilot archives were handed to the
supervisor in chunk 104 under `auxiliary_asymmetric_paired_control_0200/`,
`auxiliary_phase_review_0200/`, `auxiliary_petersen_template_0200/` and
`auxiliary_petersen_matching_0200/`. All four were published in experiment commit
`7dcd1a9`. They are auxiliary records, not part of the main-worker coverage counts.

The separate `overnight30_probability_transfer/2026-11-05T0200/` freezes a
120-label sample from chunk 98, excluding all earlier saved review labels.
Six already fail structural checks; exact transfer of 48 prior coefficient
templates excludes 52 of the remaining 114 labels, with eight nonzero residual
corrections. Four previous LP-inconclusive controls stay unresolved. Transfer
uses context normalization and strict 1/9 bounds to cancel new residual
coefficients, then replays each resulting ordinary Farkas proof exactly.
The full trial takes 1.794 seconds without LP/SDP calls. An independent timing
replay measures about 2.8 ms incremental exact work per fast-screen survivor.

`event30_probability_transfer.py` supplies an asymmetric-only cached prefilter.
It hashes and verifies the immutable source catalog once per process, uses no
numerical solver, and verifies every emitted target proof. The new global
`vertex_probability` wrapper checks the exact inner/outer graph binding and
replays without the catalog. Existing symmetry discovery is unchanged. The
asymmetric worker retains the highest partition-witness parent separately,
including through older checkpoint recovery, so a higher score with another
exclusion method cannot disable single/paired repairs. Proposal cadence and
acceptance rules are preserved; checkpoint/RNG replay remains deterministic.

A later published checkpoint improves the population leader to theta
2.920238739653219, graph `097316a813a1e997f5f6`, with exact upper 29213/10000.
Both automorphism groups are trivial. It comes from chunk 101, iteration
287180, source line 6874, direct move `population_crossover`, and is bound to
experiment commit `d35f5ef`. The snapshot carried by active chunk 108 is byte
identical. The template filter does not exclude it; its individual theta dual
does. The immutable supplemental review is `overnight30_reviews/2026-11-05T0225_leader/`.
Do not attribute this improvement to paired repairs. Its numerical discovery
was already published; only one 3.52-second bounded dual certification was added.

Next priorities are the 236 residual published quotients (including 34 new
classes), natural performance of exact template reuse and paired repairs,
and the nonuniform isoclinic/generic dimension-19 gaps.
Avoid repeating the completed phase classes or bounded template pilots without
a stronger constraint or a new construction move.

## Operation and scheduled continuation

`overnight30_supervisor.py` runs bounded worker chunks, publishes checkpoints,
and enforces the absolute deadline. It has an exclusive lock and a status
heartbeat in the run directory. The workers are:

- `overnight30_symmetry.py`: weak-action SAT generation and full theta scoring.
- `overnight30_asymmetric.py`: adaptive asymmetric construction search.
- `overnight30_screen.py`: exact combinatorial and rational certificate checks.

The initial runner uses three slots, a 60-second first batch, then 600-second
chunks, with a 256 MiB archive ceiling. Completed JSONL pools are compressed.
The lifecycle, orphan-process cleanup and publication-order regression checks
are reproducible with `python search/test_overnight30_supervisor.py`.
For recovery in the original environment (after checking that no runner is
active), launch the following with detached process/session handling and
network access for the authorized Git pushes:

```sh
/workspace/threecontext-venv/bin/python search/overnight30_supervisor.py \
  --until 2026-11-05T05:00:00Z --data-repo /workspace/ghz30-overnight \
  --code-root /workspace/threecontext --python /workspace/threecontext-venv/bin/python \
  --workers 3 --first-chunk-seconds 60 --chunk-seconds 600 --max-archive-mb 256
```

The launch log is `/tmp/ghz30-supervisor.log`; the durable status and job history
are `status.json` and `manifest.json` inside the run directory. Each job records
its code commit and worker source hashes. A first-batch restart preserves
completed pools and advances chunk IDs rather than overwriting them.

Hourly scheduled continuations are research work, not merely status reports:

1. Fetch the two authorized branches and inspect the latest status, candidate
   pools, solver failures, coverage and best scores.
2. If the current supervisor is alive, let it continue. Do not launch a duplicate
   supervisor. In a different environment, a recent remote experiment checkpoint
   indicates an active publisher; inspect and analyze it instead of duplicating
   its work. If the heartbeat/checkpoints are stale and the original runner is
   unavailable, resume from the published experiment branch with new seeds and
   the same absolute deadline.
3. Work on the best new candidates and possible structural obstructions. Review
   and, where justified, improve search moves, filters or family allocation.
   Validate new filters against known constructions and distinguish a heuristic
   choice from a necessary condition. Push source/proof changes immediately.
   Useful next experiments include symmetry-preserving extensions and mutations
   of the best supports, and a separate dimension-19 mode learning pair-component
   cuts. Hall-deficiency cuts are global by Theorem 52; pair-disconnection cuts
   must not restrict the general event-number search. Initial best supports already had 95–122 edges;
   simply raising a minimum edge count did not reliably improve theta.
   The intersection helper has now generated a C2 seed with theta about 2.87972;
   the SAT worker loads it and mixes current-best neighborhood exploration with
   unrestricted models. On the next supervisor configuration change, skip the
   now-excluded `c5_mixed` family in selection while preserving the family-to-seed
   numbering and the other families' resume chains.
4. Keep original examples and exact witnesses. Store pools compactly, archive
   finished chunks when needed, and distinguish labelled graphs from proven
   nonisomorphic classes. A graph6 string is not a canonical isomorphism label.
5. Before the deadline, continue useful research without sending routine hourly
   notifications. Notify only on a credible near-GHZ candidate, an exact new
   result, a meaningful failure or required user action.
6. At or after 05:00 UTC, launch no new search. Check that workers have stopped,
   finish checkpoint publication, verify the main findings, merge experiment
   outputs into the research branch and push. Give the user a concise final
   report of coverage, best candidates, exact results and what remains open.

Do not turn numerical failures, interrupted runs, or an inability to find a
construction into nonexistence claims. Archive no chat unless the user requests
it. Do not send messages through email or other external services.
