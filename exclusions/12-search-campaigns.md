# Bounded searches and checkpoint reviews (no global exclusions)

Full proofs for [RESULTS.md](../RESULTS.md) §3.9.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** none (search logs; individual graphs are excluded by exact certificates).

**Computation files used** (paths cited in the proofs below):

* `search/OVERNIGHT30.md`
* `search/best30_support.json`
* `search/e2scalar_cubic.py`
* `search/event30_petersen_templates.py`
* `search/event30_vertex_probability_lp.py`
* `search/overnight30_asymmetric_reviews/2026-11-05T0100/`
* `search/overnight30_asymmetric_reviews/2026-11-05T0200/`
* `search/overnight30_c5.py`
* `search/overnight30_fast_dual.py`
* `search/overnight30_intersection_runs/prototype_seed1/`
* `search/overnight30_obstructions.md`
* `search/overnight30_petersen_reviews/2026-11-05T0200/`
* `search/overnight30_phase_reviews/2026-11-05T0100/`
* `search/overnight30_probability_reviews/2026-11-05T0200/`
* `search/overnight30_probability_transfer/2026-11-05T0200/`
* `search/overnight30_quotient_expansion/2026-11-05T0000/`
* `search/overnight30_quotient_expansion/2026-11-05T0100/`
* `search/overnight30_reviews/2026-11-04T2200/verify.py`
* `search/overnight30_reviews/2026-11-04T2300/verify.py`
* `search/overnight30_reviews/2026-11-05T0000/verify.py`
* `search/overnight30_reviews/2026-11-05T0100/verify.py`
* `search/overnight30_reviews/2026-11-05T0200/`
* `search/overnight30_reviews/2026-11-05T0200/verify.py`
* `search/overnight30_reviews/2026-11-05T0225_leader/`

---
**Weak-symmetry construction campaign (4–5 Nov, in progress).** The next search allows eleven C₂, C₃ and C₅
actions with several orbits or fixed points, and a separate unrestricted asymmetric population search. Event
probabilities and overlap weights are free. Exact recoloring witnesses, disconnected supports and false twins
prune candidates; pair perfect matchings are now required globally by Theorem 3.19, while pair connectivity
remains a separate dimension-19 restriction. A first
asymmetric seed with numerical θ ≈ 2.9122785 is already excluded by an explicit proper coloring of sizes
(9,10,11), and is retained only as a mutation seed. No new realization or global exclusion is claimed.
See [`search/OVERNIGHT30.md`](../search/OVERNIGHT30.md) for the deadline, checkpoint branches and continuation
procedure, and [`search/overnight30_obstructions.md`](../search/overnight30_obstructions.md) for the screening proofs.
The saved graphs encode the allowed nonzero-overlap support H. The numerical theta scores and certificates
in this campaign concern its exclusivity complement, `θ(complement(H))`; a GHZ realization requires value three.


**Constructing weak symmetry from asymmetric seeds (bounded run).** Intersect a graph with its image under one
transposition per context, then add compatible complete edge orbits. A 100-second prototype ranked all 45³
choices of the three transpositions and generated 1915 distinct labeled supports, scoring 678; nine further
scores were skipped at the deadline. The best graph has 97 edges and numerical θ ≈ **2.8797224192**. It passes
the contraction and configured coloring screens, and its six moved vertices induce C₆. Its B–C support has five
components, excluding dimension 19; no θ = 3 realization is claimed. The saved pool is in
`search/overnight30_intersection_runs/prototype_seed1/`, and the continuing SAT worker uses its best graph as a seed.
Theorem 3.16 subsequently excludes this graph in every dimension: its B–C support contains the isolated edges
`[10]–[21]` and `[11]–[20]`, each a complete bipartite component with no possible third-context bridge.

**22:00 checkpoint review (4 Nov, bounded).** The completed pools contain 69,112 scored records representing
68,486 distinct labeled supports. Reviewing the top records and family leaders selected 89 labeled graphs;
exact graph-isomorphism checks reduced this selected set to 18 representatives. All eighteen have individual
exact exclusions (one previously certified), with nine additional dimension-19 support obstructions. This is
not an isomorphism census of the entire pool. The strongest new graph is a 95-edge C₅-double-orbit support with
numerical θ ≈ **2.9134341612**, and exact upper bound **1821/625 = 2.9136**. It passes the current combinatorial
and dimension-19 support screens, illustrating why those necessary conditions alone are insufficient.

Seven leading asymmetric representatives have only eighteen B–C edges, so that pair support on twenty vertices
is necessarily disconnected. The continued search imports six diverse family leaders as mutation seeds and
replaces stalled two-edge switches by moves that also remove third-context triangle conflicts. The review's
26 new exact certificates and 71 selected-set isomorphism claims are reproducible with
`python search/overnight30_reviews/2026-11-04T2200/verify.py --isomorphism`; omit `--isomorphism` for verification
using only standard Python. These results leave the global bounds unchanged.

**23:00 checkpoint review (4 Nov, bounded).** Twenty newly completed chunks add 107,777 labeled supports,
including 93,632 with numerical scores, after deduplication against the previous completed pool. Selecting
169 leading/family labels gives 125 representatives distinct within this selection and from the previously
selected classes; this is not an isomorphism census of the full pool. Thirty-three selected representatives
have exact exclusions. The strongest new selected support is asymmetric, with numerical θ ≈ **2.9130510892**
and exact upper bound **29141/10000 = 2.9141 < 3**. It passes the existing combinatorial and dimension-19
support tests. The overall C₅ leader remains unchanged. Both substantive numerical failures in these chunks
were independently excluded; eleven routine end-of-budget records were not re-solved. Standard Python verifies
the 36 certificates, 44 explicit isomorphism mappings and published input hashes:
`python search/overnight30_reviews/2026-11-04T2300/verify.py --inputs`.

The asymmetric worker now makes bounded excursions from diverse near-leading graphs, using clustered partial
rewiring and temporarily higher temperature. A twenty-second resume check scored 121 new supports and accepted
four downhill moves, preserved its historical best and pool, and passed the H₃₃/H₃₆ positive controls. Two
improved family supports were added as explicitly excluded mutation seeds. No new realization is claimed.

**00:00 checkpoint review (5 Nov, bounded).** Nineteen newly completed chunks add **311,477 labeled supports**,
including **60,905 newly scored labels**, against the preceding completed pool. Selecting 130 leading/family
labels yields 92 new representatives relative to this selection and the previously reviewed classes, with 38
explicit isomorphism mappings; this is not a full-pool isomorphism census. Twenty-two selected representatives
have exact exclusions. The new asymmetric leader has numerical θ ≈ **2.9162207091** and exact upper bound
**29173/10000 = 2.9173 < 3**. It passes the current structural and dimension-19 support diagnostics. Each of the
four strongest selected graphs has trivial context-preserving automorphism group. The sole numerical timeout
is independently excluded; eight deadline endings remain ordinary bounded-search outcomes. The immutable
review is pinned to experiment commit `5484ce3`. Standard Python verifies its 24 local certificates, 38 saved
isomorphism mappings, 14 referenced proofs and published input hashes:
`python search/overnight30_reviews/2026-11-05T0000/verify.py --inputs`.

A separate sixty-second analytic expansion examines 3,560 additional published C₅ quotient classes and
certifies 3,378: 502 by sector-probability inequalities, 1,299 by affine/Cauchy saturation, and 1,577 using
the disjoint-neighborhood probability bounds. Together with the selected 150, this excludes **3,528 of 5,503
published quotient classes**. Another 182 reviewed classes remain inconclusive and 1,793 were not reached.
These are conditional quotient exclusions, not a complete classification of C₅ graphs. Compact proofs,
representative bindings and a standard-library verifier are in
`search/overnight30_quotient_expansion/2026-11-05T0000/`.

**01:00 checkpoint review (5 Nov, bounded).** Nineteen completed chunks add **421,977 labeled supports** and
**46,053 newly scored labels** against the earlier completed pools. Selecting 128 leading/family labels yields
111 new representatives relative to this selection and previously reviewed classes, with 17 explicit
isomorphism mappings. Twenty selected representatives have exact exclusions; these selected-set counts are
not a full-pool isomorphism census.

The population search's historical leader improved to numerical θ ≈ **2.9166384145**, but Theorem 3.20 excludes
it directly: context B splits into two five-event sets, one with disjoint A-neighborhoods and the other with
disjoint C-neighborhoods, giving total probability at most **15/16 < 1**. The worker retired it and retained its
full graph and certificate. Its full automorphism group has order two, while its context-preserving group is
trivial. The active guide at the cutoff is fully asymmetric, θ ≈ **2.9073614218**, with a separately verified
upper bound **7271/2500 = 2.9084 < 3**. The lower active score reflects stronger filtering.

The immutable review is pinned to experiment commit `5a2b454`. Its verifier checks 23 certificates, 17 saved
isomorphism mappings, five referenced proofs, input hashes and the saved historical record:
`python search/overnight30_reviews/2026-11-05T0100/verify.py --inputs`.
The sole numerical timeout is independently excluded; seven deadline skips remain ordinary budget endings.
No global bound has changed.

The completed published-pool quotient review contains **5,589 classes from 34,721 scored C₅ records**.
Reviewing all 1,879 previously unexamined classes yields 1,843 further exact exclusions: 534 sector-probability
certificates, 502 affine/Cauchy saturation certificates and 807 disjoint-neighborhood moment certificates.
Complete finite-phase enumeration then excludes five residual classes, covering **9,062 normalized phase
assignments and 2,269 unit representatives**, with largest exact theta upper bound **2.967026795602 < 3**.
The combined catalogs exclude **5,376 of these 5,589 published quotient classes**, leaving **213 unresolved**.
These are quotient and phase counts, not graph-isomorphism counts or a classification of the whole C₅ family.
Independent enumeration, graph-bound integer dual checks, catalog relabeling/SAT tests and false-certificate
controls pass. The immutable bundles are `search/overnight30_quotient_expansion/2026-11-05T0100/` and
`search/overnight30_phase_reviews/2026-11-05T0100/`. A separate strict-probability LP trial on the 218 classes
left before the phase work produces no further certificates; this is inconclusive, not evidence of feasibility.

A bounded construction batch repairs the historical leader's disjoint-neighborhood obstruction by adding
shared neighbors and clearing the resulting triangles. It processes **223 previously unscored labels**:
118 have exact pre-score exclusions and 105 receive numerical scores, representing 55 isomorphism classes
within this batch. The best fully asymmetric guide has θ ≈ **2.9092320745** and exact upper bound
**29103/10000 = 2.9103 < 3**. Its exact proof and construction summary are in
`search/overnight30_asymmetric_reviews/2026-11-05T0100/`. The live worker now tries this repair every 128
ordinary proposals and uses the same screening and acceptance rules. All 118 rejection certificates,
50 saved isomorphism mappings and 32 deterministic repair controls replay exactly. The new graph is an
excluded mutation guide, not a GHZ construction.

**02:00 checkpoint review (5 Nov, bounded).** Nineteen further completed chunks add **270,430 labeled
supports and 46,181 newly scored labels** against all earlier completed main-worker pools. Among 127
selected leading/family labels, exact comparisons give 124 new representatives relative to this selection
and previously reviewed classes, with three explicit isomorphism maps. Nineteen selected representatives
have exact exclusions; this remains a selected-set review, not a full-pool isomorphism census.

The strongest new support is fully asymmetric and has numerical θ ≈ **2.9156526869**, with exact upper
bound **29167/10000 = 2.9167 < 3**. It passes the configured structural and dimension-19 support diagnostics
and remains an excluded mutation guide. The historical maximum 2.9166384145 and its exact partition
exclusion are preserved. Both substantive numerical failures in the new chunks are independently excluded;
six deadline skips are normal budget endings.

Corollary 3.22 has produced **281 verified dominance cuts** in natural symmetry runs. Of these, 241 use
proper closed subsets of 23–29 vertices; forty use all thirty vertices. All saved witnesses and their SAT
clauses replay exactly. The immutable review `search/overnight30_reviews/2026-11-05T0200/` is pinned to
experiment commit `3536304`. Its standard-library verifier checks 21 local certificates, three isomorphism
maps, two referenced proofs, all 281 closure cuts and immutable input bindings:
`python search/overnight30_reviews/2026-11-05T0200/verify.py --inputs`. Global bounds remain unchanged.

An additional per-vertex probability relaxation needs no symmetry or uniformity. It combines sector
inequalities, disjoint-subset bounds and exact context normalization; weighted-degree and closed-subset
constraints are also available. Of 121 attempted selected representatives that passed the fast screens,
**93 receive exact rational scalar certificates**. Eleven overlap the audit's earlier exclusions, so the
combined review excludes **101 of 124 selected representatives**. The 28 LP inconclusions are not feasibility
claims. The new format and independent controls are in `search/event30_vertex_probability_lp.py` and
`search/overnight30_probability_reviews/2026-11-05T0200/`. No automatic per-candidate LP filter is added.

Complete phase enumeration excludes **eleven more C₅ quotient classes**, covering **11,730 normalized
assignments and 2,935 exact graph-bound duals**. The largest certified upper bound is 2.970481016859.
These bounds can be loose: that value belongs to a numerical score about 2.64945, not a near-three
candidate. An incremental published-pool census adds 34 quotient classes, giving **5,623 classes in total,
of which 5,387 are excluded and 236 remain unresolved**. Of those residuals, 34 are newly published and
have not received the earlier analytic review. The phase bundle independently verifies finite coverage,
pool bindings and worker integration. The refreshed C₅ guide scores 2.8549236048 and has exact individual
upper bound `57298781491/20000000000<3`.

Natural repair logs show that a single broken five-event block often leaves an exact **5+4+1** obstruction,
with probability budget **1411/1440<1**. Matched deterministic controls on the same excluded parent compare
128 single-block and 128 paired-block repairs: the latter improve fast-screen admission from **55 to 119**
and distinct labels from **91 to 127**, with no numerical scoring. The worker now alternates these repairs
at its unchanged 128-proposal cadence, preserving both sharing pairs and falling back safely. This is an
admission/diversity result for one parent, not a numerical fitness guarantee. Exact natural-certificate,
protected-edge and checkpoint/RNG controls are in `search/overnight30_asymmetric_reviews/2026-11-05T0200/`.

Finally, an exact finite reduction for fixed closed-Petersen A–B support gives **110 maximal third-context
neighborhood templates**. Two bounded SAT pilots construct **749 representatives under an explicit
240-element action**; all have individual Hall, probability-propagation or bridge exclusions, with zero
SDP solves. They are not an arbitrary-isomorphism census, and neither pilot exhausts the family.
`search/event30_petersen_templates.py` and `search/overnight30_petersen_reviews/2026-11-05T0200/` verify the
reduction and saved certificates. Closed-Petersen support without isoclinicity remains open.

**Exact certificate transfer and a later leader.** The 93 scalar proofs contain 48 distinct coefficient
templates. For another support, retain only a template whose sector/subset descriptors are valid, recompute
its residual coefficient vector r, and in each context choose `λ=max_i r_i`. Subtract λ times context
normalization and add `(λ−r_i)` times `c_i<1/9`. This cancels every residual coefficient and changes the
right side by `(λ−Σ_i r_i)/9`. Renormalizing gives an ordinary, independently checkable Farkas certificate
whenever the resulting sign and strictness prove a contradiction.

On a frozen sample of 120 previously unreviewed chunk-98 labels, six already fail structural checks and
**52 of the other 114 receive exact transferred certificates**. Eight require a nonzero residual correction.
Four earlier LP-inconclusive controls remain unresolved. These are label counts, not new isomorphism
classes. The trial takes 1.794 seconds with no numerical solver. Separate timing puts incremental exact
transfer and proof replay at about 2.8 milliseconds per surviving sample graph. The asymmetric worker
now uses the cached templates after its existing checks; every emitted proof is verified exactly and
replays independently of the template catalog. Symmetry-worker discovery is unchanged.

The later population leader is fully asymmetric, with **θ≈2.9202387397** and exact upper bound
**29213/10000=2.9213<3**. Its original published record is a population crossover in chunk 101, iteration
287180; it is not a paired-repair result. It passes the current template filter. The supplementary proof
and immutable source binding are in `search/overnight30_reviews/2026-11-05T0225_leader/`; the transfer
bundle is `search/overnight30_probability_transfer/2026-11-05T0200/`. Historical records and the strongest
retained partition witness remain available even when a different exclusion becomes the largest excluded
score. No GHZ realization or improvement of the global event/dimension bounds is claimed.

**Faster C₅ scoring and certified subgraph cuts.** The C₅-double worker now uses an exact Fourier reduction
of the full theta SDP to one real 6×6 and two complex 6×6 positive-semidefinite blocks. This retains arbitrary
event probabilities and overlap weights. Five independent comparisons with full 30×30 SDPs agree within
5.1×10⁻⁸, and every numerical result is checked after reconstructing the full primal matrix. A 20-second
smoke run scored 397 supports and produced 90 rational dual certificates. Each bound below three also excludes
every edge-deleted subgraph, allowing a stronger SAT clause than blocking one assignment. Saved certificates
are checked by exact integer arithmetic, including on resume; failed numerical certification adds no such cut.
The checks are `python search/overnight30_c5.py --self-test` and
`python search/overnight30_fast_dual.py --self-test`.

---


**Search beyond symmetry (heuristic, not evidence of absence).**
* Method: a dual-guided local search over maximal triangle-free tripartite supports, maximising ϑ(H̄). It adds the
  non-edge with the largest dual multiplier and removes the weaker edge of each triangle this creates.
* (10,10,10), 30 events: best ϑ = 2.93747 after about 10⁴ supports, with exact upper bound 5877/2000 = 2.9385
  (`search/best30_support.json`).
  * It is a 94-edge irregular support.
  * It passes the 3-path screen of Proposition 3.14 (Section 1.10, merged from `research/ghz-gaps-four-context`:
    any two events of a context are joined by a path through the other two contexts).
  * Its A–B support is disconnected, so it is not a dimension-19 candidate.
  * For comparison, that branch's overnight campaign (about 7·10⁴ scored supports by 22:00) reports 2.9123 as its
    best asymmetric value.
* Z5-invariant supports (two orbits per context, a family containing the six symmetric families excluded directly in
  [09](09-symmetry.md) and allowing two
  probability values per context): two independent runs stop at ϑ = 2.913434. This matches, to all printed digits,
  the best "C5-double" support of that campaign (2.9134341612, exact bound 1821/625). It is not the family maximum,
  however: the exhaustive F20 screen of Section 2.6 finds a C5-double support with ϑ = 2.91609 (exact bound 2.9171).
* Calibration at (12,12,12), where GHZ graphs exist: it reached ϑ = 2.999988 on a 130-edge graph. That graph is not
  itself a GHZ graph: two solvers agree that ϑ < 3, and all 36 weights are positive.
* Calibration at (9,12,12), where H33 is the unique answer (Theorem 1.2): it stalled at 2.9451.

Final values of the overnight runs (4–5 Nov). Each run was stopped at the end of the session, before its time budget.

| run | supports | best |
|---|---|---|
| (10,10,10), long dual-guided run | ≈ 1.2·10⁴ moves | ϑ = 2.9202 (no improvement on 2.93747) |
| (10,10,10), only dimension-19-eligible supports (every pair support connected, with a perfect matching) | ≈ 1.8·10³ moves | ϑ = 2.9084 |
| (9,12,12) calibration, long run | ≈ 7·10³ moves | ϑ = 2.9429 |
| (9,12,12) calibration with vertex-rewiring moves | ≈ 3·10³ moves | ϑ = 2.9355 |
| E²-scalar cubic filter (`search/e2scalar_cubic.py`, seed 7) | ≥ 193 SAT-stream supports | smallest residual cost 0.938 (a weighting needs 0) |
| uniform-probability SAT/SDP search (`event30_uniform_search.py`, seed 11) | 4113 scored graphs | best margin −0.2743 (a realization needs ≥ 0) |

The rewiring moves did not rediscover H33 either. So the search does not find rare graphs, and its silence at 30
events is weak evidence that no 30-event GHZ graph exists, not a proof. Restricting to dimension-19-eligible supports
lowers the best value from 2.937 to 2.908.


## C₅ quotient campaign, 4–5 November (superseded by Theorem 3.36)

Theorem 3.36 ([09](09-symmetry.md)) excludes every context-preserving automorphism with two 5-cycles on each context.
The partial exclusions below came first. They are kept as a record of the methods, which are valid in general (the
iterated budgets need no symmetry at all), and of their files.

**An excluded six-orbit quotient.** No thirty-event GHZ graph has a context-preserving symmetry
group with two five-vertex orbits per context and the following quotient of neighbor counts, in order
`A₀,A₁,B₀,B₁,C₀,C₁`, up to permuting contexts and their orbits:

    Q = [0 0 1 3 1 2]
        [0 0 1 1 3 1]
        [1 1 0 0 1 3]
        [3 1 0 0 1 1]
        [1 3 1 1 0 0]
        [2 1 3 1 0 0].

*Proof:* average a state-weighted Gram matrix over the group. This preserves positivity, support zeros and
context-completeness equations, although its rank may increase. Thus any realization would give one with
per-event orbit probabilities `(x,1/5−x,y,1/5−y,z,1/5−z)`. The A-neighborhood mass at B₀ and C-neighborhood
mass at B₁ are both 1/5. Since h(1/5)=1/10, both B-orbit probabilities are at most 1/10 and hence equal it.
Equality requires the other neighborhood masses to be 2/5. These are `3/5−2z` at B₀ and `1/5+2x` at B₁,
forcing x=y=z=1/10. An A₁–B₁ edge then joins saturated degree types (2,4) and (4,2); Proposition 3.23 requires
its overlap to be both 1/2 and 1/4. Contradiction. This excludes all supports with this quotient, independently
of their cyclic shifts. It does not assert that the original, unsymmetrized probabilities were uniform. ∎

The 95-edge C₅-double numerical leader has this quotient, giving a second exact exclusion independent of its
rational SDP dual. `python search/event30_c5_quotient.py` checks the quotient arithmetic and the saved leader.

**Iterated probability budgets.** Strict event upper bounds can be propagated without
symmetry assumptions. Initially put U_i=1/9. For any proper nonempty neighborhood N in another context J,
its probability mass lies in the strict interval

    max(0, 1−Σ_{j∈J\N} U_j) < c(N) < min(1, Σ_{j∈N} U_j).

For each event, maximize the three-sector harmonic bound over the closed rectangle defined by its two
neighborhood intervals, intersected with α+β≤1. Replace U_i by the smaller of its old value and this maximum,
optionally rounded upward to a rational grid. Every updated event bound remains strict. An empty strict
sector domain or a context sum ΣU_i≤1 is therefore an exact obstruction.

*Proof:* interval bounds follow from the strict event bounds and context normalization. The harmonic function
has its only positive interior stationary point at `(α,β)=(1/3,1/3)`; on a rectangle edge its other coordinate
is optimized by clamping half the remaining mass to the permitted interval. The simplex boundary has value
zero. Thus all maxima are rational. A maximum below 1/9 activates a strict rectangle bound and cannot be
attained; a maximum of 1/9 is strict by Corollary 3.2. Upward rounding and synchronous iteration preserve the
strict inequalities. ∎

Three rounds add sixteen exact exclusions among the 125 selected representatives from the 23:00 review.
The strongest newly excluded support has numerical θ≈2.90776942: its second-round B-context budget is
**993319/1000000 < 1**. In a deterministic sample of 96 archived supports, the test adds 46 exclusions to the
previous fast screen in 0.92 seconds. Exact transcripts and their standard-library verifier are in
`search/overnight30_probability_reviews/2026-11-04T2300/`; passing a bounded number of rounds proves nothing
about realizability. Both workers now apply three rounds.

**Exact orbit-probability certificates.** For actual automorphism orbits, average the state-weighted Gram
matrix and let x_i be the per-event probability on orbit i of size m_i. For arbitrary rational s+t+u=1,
the variational form of the harmonic bound gives the valid linear inequality

    x_i ≤ s²α_i + t²β_i + u²(1−α_i−β_i).

The neighborhood masses are linear forms determined by the quotient. Together with context normalization
and `(m_i−1)/(9m_i) ≤ x_i ≤ 1/9`, these inequalities yield exact rational Farkas certificates. Numerical
linear programming only discovers multipliers; verification checks the rational linear combination directly.
An equitable partition without a supporting automorphism group does not justify this argument.

The published C₅ pool contains 25,675 scored records and 5,273 quotient classes under context permutations
and orbit swaps. Among the 150 highest-scoring quotient representatives, 126 have these exact exclusions;
108 passed the preceding fast screen. Each certificate excludes every cyclic-phase choice with that quotient.
The 150 representative graphs' actual automorphisms and all 126 proofs are checked by
`python search/overnight30_quotient_reviews/2026-11-04T2300/verify.py`. Together with the six-orbit quotient above, the
certificates produce 5,640 forbidden quotient signatures in the C₅ SAT worker. Its deterministic exact-count
encoding and resumed cuts were checked independently. These are selected-class exclusions, not a proof
against the entire C₅ family.

Exact equality propagation adds four further quotient-class exclusions. A constant neighborhood mass α gives
x_i≤h(α); equality of a context probability budget fixes both orbit probabilities. Attaining h(α) fixes the
other sector mass, and attaining the full harmonic bound forces each incident overlap to be
`√(x_i x_j)/α`. Adjacent saturated orbits must therefore have equal neighborhood masses toward one another.
Rational affine elimination exposes contradictions even when some other orbit probabilities remain free.
Five saved transcripts reproduce the six-orbit exclusion and exclude four additional classes, bringing the total to
**131 of the 150 selected classes**, with nineteen unresolved. Their actual C₅ graph fixtures and exact
derivations verify with `python search/overnight30_saturation_reviews/2026-11-04T2300/verify.py`.
The combined worker catalog excludes **5,756** quotient signatures; the asymmetric worker also recognizes
these verified exclusions when evaluating mutation guides.

**Complete phase exclusions for nine C₅ quotients.** No thirty-event GHZ support has the standard
C₅ action with two five-orbits per context and any of the nine quotients indexed below in the immutable
`search/overnight30_quotient_reviews/2026-11-04T2300/summary.json` catalog. All cyclic phase choices are covered;
no symmetry or uniformity of the realizing vectors is assumed.

| Quotient index | Triangle-free assignments after translation normalization | Representatives after common units |
|---|---:|---:|
| 1 | 330 | 83 |
| 3 | 20 | 6 |
| 11 | 60 | 16 |
| 14 | 2448 | 612 |
| 75 | 408 | 102 |
| 103 | 960 | 240 |
| 107 | 96 | 24 |
| 124 | 816 | 204 |
| 147 | 162 | 41 |

*Proof:* label each five-orbit by ℤ₅. A cross-block is specified by a shift subset D_ab of size Q_ab.
For every triple of orbit nodes in different contexts, triangle-freeness is exactly
`(D_ab+D_bc) ∩ D_ac = ∅`. Choose a spanning tree of nonempty proper cross-blocks. Translation acts freely
on every nonempty proper subset of ℤ₅, so its least translate uniquely fixes each tree-edge phase and thus
all five relative orbit translations. Five of the quotients admit singleton-block trees; the other four use
arbitrary proper subsets. Enumerate the normalized shift subsets, pruning only completed triangle constraints,
then identify common nonzero multipliers, renormalizing the tree after multiplication. These transformations
are graph isomorphisms. Independent residue-set enumerations reproduce all **5300** normalized assignments
and **1328** representatives; these counts do not assert pairwise graph nonisomorphism.

Every representative has an exact rational theta-dual certificate. The largest certified upper bound is
`2991515946933/10^12 = 2.991515946933 < 3`. Thus all phases of all nine displayed quotients are excluded.
The complete manifests, source-catalog hash bindings, graph-bound certificates and independent coverage
checks are in `search/overnight30_phase_reviews/2026-11-05T0000/` and
`search/overnight30_general_phase_reviews/2026-11-05T0000/`; their helpers are
`event30_c5_phases.py` and `event30_c5_general_phases.py`. ∎

Combining these nine finite exclusions with the earlier 131 quotient exclusions and ten new rational
orbit-probability certificates from Theorem 3.20 excludes **all 150 previously selected C₅ quotient classes**.
This is a complete result for that selected catalog, not for all C₅ supports or all (10,10,10) graphs.
