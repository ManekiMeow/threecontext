# The smallest Kochen–Specker set in dimension 3

What is the minimum number of rays in a Kochen–Specker (KS) set in real or complex dimension three?

Definition used throughout (the standard one in the SAT literature): a finite set S of rays is a
KS set iff it has no 010-colouring, i.e. no map c: S -> {0,1} with no two orthogonal rays both 1
and every orthogonal basis (orthogonal triple) inside S containing a ray coloured 1. Size = |S|.

## 1. State of the art (12 December 2026)

| bound | value | source |
|---|---|---|
| smallest known KS set | **31 rays** | Conway–Kochen (unpublished, reported in Peres, *Quantum Theory: Concepts and Methods*, 1993) |
| real lower bound | **25 rays** | Li and Ganesh, [Climbing the SkyLadder](https://arxiv.org/abs/2611.35799), November 2026 preprint |
| real and complex lower bound | **24 rays** | [Li, Bright and Ganesh](https://arxiv.org/abs/2306.13319), IJCAI-24. Independently for real rays, Kirchweger, Peitl and Szeider, *Co-Certificate Learning with SAT Modulo Symmetries*, IJCAI-23 |
| earlier real lower bounds | 22 and 18 | [Uijlen and Westerbaan](https://github.com/bwesterb/ks/blob/master/paper/main.tex) and Arends, Ouaknine and Wampler |

The reported intervals remain **[25, 31] over $\mathbb R$** and **[24, 31] over
$\mathbb C$**. Li and Ganesh enumerate basis structures, with real-algebraic exclusions
and Lean proofs of checker soundness. Their trusted base also includes execution and
coverage logs. The bound of 25 is taken from their report. We have not replayed their
[certificates](https://github.com/BrianLi009/KS24).

**December work here.** Start with [§12](rooted-bases.md) for a local graph constraint
valid at every vertex. [Theorem 17.1](four-basis-minimum.md) proves the **sharp minimum
of 31 real rays if four bases survive at any vertex**. A smaller example would need
at least five at every vertex. At five survivors [Theorem 30.1](five-connected.md)
requires the product equations to connect all five. The
[fifteen angular tests](fifteen-tests.md) give further restrictions on circular
orders with projection classes of size at most three. [§§44–45](triple-order.md)
exclude five triple classes in **every** circular order. With class sizes
at most three, [Theorem 76.1](repeated-minimum.md) excludes the
**entire repeated five-basis order** through 30 rays in a smallest
real counterexample. At the other extreme,
[Theorem 101.1](short-minimum.md) excludes **all five
bases having gaps $4,4,7$**. Thus at five survivors with
these class sizes a smaller example needs both a four-step
gap and a five-step gap, possibly in the same basis. A
[congruence on five columns](five-columns.md) leaves **at most
eleven angular words** before assigning angles or contacts.
[§111](large-columns.md) allows arbitrary class sizes and
adds at most one word. Two shared rays force a tie ordering
giving the repeated word and [at most four continuous
parameters](two-shared.md). The general
[winding inequality](winding-pairs.md) works at any number
of real survivors. The [maximum-choice test](maximum-choices.md)
also works over the complex numbers.
[§8](phase-grids.md) and [§10](corners.md) prove restricted minima
of 33 and 31 even with arbitrary complex phases. [§9](path-obstructions.md) gives
short algebraic obstructions and [§11](deletions.md) rules out compressing Conway–Kochen
by deleting a ray and moving the others while retaining the edges. These results leave
both unrestricted minima open.

### 1.1 Li, Bright, Trandafir, Cabello, Ganesh, arXiv:2604.19947 (April 2026)

[*SAT + nauty*](https://arxiv.org/abs/2604.19947) treats extensions of a particular set.
Its restriction to the full completion is important.

* Exhaustive result: up to 33 rays, Schütte's 33-ray set is the **only** KS set containing the
  complete 25-ray SI-C set (the cross-product closure of the 13-ray Yu–Oh set); 1,641 CPU-hours,
  13 TiB DRAT certificate. Corollary: **no KS set with ≤ 30 rays contains that 25-ray core**.
* Recursive Canonical Labelling (RCL) on top of nauty: hereditary canonical form for orderly
  generation at ~27 ms per check independent of order, versus minutes for the lexicographic
  checks used by SAT+CAS and SMS at orders 23–26. This removes the isomorphism bottleneck of the
  graph-enumeration route.
* A geometric propagator: coordinates of new rays are derived by cross products during the search,
  and partial graphs that cannot be embedded are cut immediately with small clauses.
* Code: github.com/BrianLi009/SAT-nauty (reachable from this environment).

### 1.2 What other recent results constrain

* **Number of bases.** Cabello's [33 complex rays](https://arxiv.org/abs/2508.07335) use
  14 complete bases, compared with Conway–Kochen's 17. Hsu's [25-ray argument](https://github.com/easyvibecoding/math/blob/main/research/real-ks-ten-bases/paper.tex)
  bounds available contacts between bases. His [5 December manuscript](https://github.com/easyvibecoding/math/blob/main/research/ks-and-segment-continuation-2026-12-03/ks30/eleven-bases.tex)
  gives at least **eleven bases at any real order**, via a shared random direction,
  greedy conflict resolution and rank-five Gram bounds. The neighbourhood count in §12
  measures a different quantity, the bases still present after removing one ray's neighbours.
* **Coordinates and rigidity.** [Trandafir and Cabello](https://doi.org/10.1103/PhysRevA.111.052204)
  treat rigidity of Conway–Kochen. [Kernaghan](https://github.com/michaelkernaghan/contextuality/blob/main/paper/v12_s1_intro.tex)
  studies coordinate alphabets, including continuous complex parameters.
  [Donahue](https://github.com/0thernes/kochen-specker-extremal-lab/blob/main/paper/ks-minimum.md)
  gives finite certificates and enumerates minimizers in several grids. Theorems 8.1
  and 10.1 explain two of these minima using projections and binary choices.
* **Real versus complex obstructions.** A forbidden real subgraph can be valid in
  complex dimension three. Compare [Siddique and Mian](https://arxiv.org/abs/2607.26413)
  on real nonembeddability with the four explicit complex realizations in §9.

## 2. Earlier finite coordinate experiments

Sections 2–7 record the October experiments and their original costs. The idea is to
fix a finite universe $V$ of rays with small coordinates and determine the smallest KS
set contained in $V$. A lower bound in one universe applies only there. The December
arguments from Section 8 onwards avoid enumeration of candidate graphs.

## 3. Method (`ks3d/`)

* `rays.py`, `qrays.py`: exact ray universes (integers / Q(√d) with Fractions), orthogonal pairs,
  bases.
* Implicit hitting sets / CEGAR (`minks.py` with CP-SAT master, `cegar.py` with incremental
  CaDiCaL master). Key fact: for **any** 0/1 assignment c of the whole universe, every KS set
  S ⊆ V must contain a witness against c (an orthogonal pair coloured 1,1 or a basis coloured
  0,0,0). Each such clause is a valid cut. The master picks S with |S| ≤ T hitting all cuts; a SAT
  oracle either colours S (new cuts, from that colouring greedily extended to V) or proves S is a
  KS set. If the master becomes infeasible, V contains no KS set of size ≤ T (**exact**, modulo
  solver correctness).
* Extra master constraints, valid for every inclusion-minimal KS set (so no solution is lost):
  every ray of S lies in a basis inside S, and has ≥ 3 orthogonal rays inside S (a ray of degree
  ≤ 2 can always be coloured last).
* Symmetry: all 48 signed coordinate permutations act on V; every cut is added with all its images
  and the master carries lex-leader constraints. Sound because the master's feasible set is then
  invariant under the group.
* `verify.py`: independent re-check of found sets (exact orthogonality, Glucose instead of CaDiCaL,
  vertex-criticality).

Cross-checks: the CP-SAT and incremental-SAT masters agree on heights 2 and 3; height 2 reproduces
a 31-ray set and height 1 / Q(√2) reproduces Peres's 33-ray set.

## 4. Results

| universe V (rays spanned by vectors with coordinates ...) | rays in a basis | bases | result | time |
|---|---|---|---|---|
| integers in [-1, 1] | 9 | 4 | no KS set | <1 s |
| integers in [-2, 2] | 49 | 26 | **min = 31** (exact) | <1 s |
| integers in [-3, 3] | 97 | 50 | **min = 31** (exact) | 2 s |
| integers in [-4, 4] | 205 | 110 | **no KS set with ≤ 30 rays** (exact) | 9 min |
| integers in [-5, 5] | 421 | 266 | ≤ 30: **undecided**, master did not finish 20 iterations in ~5 h | |
| a + b√2, a, b ∈ {-1,0,1} | 201 | 88 | **min = 33** (exact; Peres's set is optimal here) | 15 min |
| a + b√2, a ∈ [-2,2], b ∈ {-1,0,1} | 481 | 258 | ≤ 30: **undecided**, same | |
| a + b√3, a, b ∈ {-1,0,1} | 177 | 84 | KS sets exist, **none with ≤ 33 rays** (exact) | 2 min |

The 31-ray sets found (`found_sets.json`) are uncolourable and vertex-critical by `verify.py`, with
71 orthogonal pairs and 17 bases. The height-two example is the Conway–Kochen pattern
in [§10](corners.md).

**Conclusion so far (exact, computer-assisted):** no KS set with fewer than 31 rays can be built
from rays with integer coordinates of absolute value ≤ 4, from {0,±1,±√2}-type coordinates
a+b√2 with |a|,|b| ≤ 1, or from a+b√3 with |a|,|b| ≤ 1.

**Conjecture (not proved):** 31 is the true minimum. The evidence above is consistent with it but
does not touch the general problem: a smaller KS set could use rays with larger or other algebraic
coordinates.

## 5. Limits of the October runs

* Height 5 and Q(√2) with |a| ≤ 2 are beyond the current master: the hitting-set SAT problem
  itself becomes hard. Needs case splitting on a fixed basis orbit plus parallel runs, or a
  stronger master (e.g. cuts from many diverse near-colourings up front).
* Section 6 records timings of the older enumeration method. Li and Ganesh have since
  changed the objects enumerated and resolved order 24 for real rays.

## Reproduce

```
pip install python-sat ortools
cd ks3d
python3 cegar.py 4 30            # integer height 4, target <= 30
python3 fieldks.py 2 1 1 32      # Q(sqrt2), |a|,|b| <= 1, target <= 32
python3 verify.py found_sets.json
```

## 6. SAT + nauty timing test (October 9, 2026)

The paper's solver (github.com/BrianLi009/SAT-nauty, commit a9577f2) was built here (4 cores).
Each run is one exact order, single-threaded. Runner for arbitrary seeds: `ks3d/satnauty_seed.py`
(the seed must be in its own RCL canonical order, or the solver blocks it immediately and
reports a vacuous UNSAT. The runner relabels it with `verifiers/rcl_canon`.)

| seed | order | result | canonical partial graphs | wall time |
|---|---|---|---|---|
| 25-ray SI-C core | 26–29 | no KS graph | 0 | < 1 s |
| 25-ray SI-C core | 30 | no KS graph | 4 | 1 s |
| 25-ray SI-C core | 31 | no KS graph | 72 | 8 s |
| Yu–Oh 13 rays | 20 | no KS graph (3,993 colourable candidates rejected) | 31,842 | 56 s |
| Yu–Oh 13 rays | 21, 22, 23 | **unfinished after 2 h 20 min** | | > 8,000 s |

These reproduce the paper for orders 26–31. With the Yu–Oh seed the cost grows by more than
100× from order 20 to 21, so orders 24–30 with this seed are far beyond this machine. Even a cluster
would need a better split, e.g. Trandafir–Cabello's suggestion to seed Yu–Oh and forbid the full
25-ray completion.

Lovász theta screen (`theta.py`). ϑ(G) < ν(G) (ν = max number of disjoint bases) is a valid
sufficient test for KS. But on the 31-ray set α = 11, ϑ = 11.71, ν = 7, and the colourable
30-ray subsets have almost the same values, so the screen cannot separate KS from non-KS graphs.
Cost: ϑ SDP (cvxopt) 79 ms vs SAT colouring 0.3 ms on 31 vertices.
In fact the screen can never fire on a graph that has rays: ϑ(G) ≥ n/3 ≥ ν(G) (Theorem 7.1 (b)
with w = 1). Section 7 shows that no spectral test of this kind can work.

### 6.1 Cube-split timing for the Yu–Oh seed (`estimate.py`)

Cubes fix the seed neighbourhoods of the first two new vertices and the edge between them
(141 feasible neighbourhoods, 39,762 cubes). Times are CPU-seconds on this machine; each cube
costs ~0.015 s solver start-up, i.e. ~600 CPU-s of overhead per order.

| order | unsplit run | all cubes (CPU-s) | hardest cubes | result |
|---|---|---|---|---|
| 19 | 0.9 s | 590 | < 0.1 s | no KS set |
| 20 | 56 s | 684 | 3.3 s | no KS set |
| 21 | > 8,700 s (killed) | **2,168** | 140 s, 225 s, 267 s | no KS set (exact, all cubes UNSAT) |
| 22 | | **≥ 39,700** (4,563 for 39,744 finished cubes; 18 cubes unfinished: 15 at > 900 s, 3 at > 7,200 s) | > 2 h | 1 candidate graph, **not embeddable**; 18 cubes undecided (stopped) |

The hard cubes are the ones where both new vertices have **no** Yu–Oh neighbour: the cost lives
in structures far from the seed, so seeding helps less and less as the order grows. For the same
reason, forbidding the full 25-ray completion (`yuoh13x`) cannot change orders < 25 at all (25
vertices are needed to contain it). From 25 on it removes only the branch the paper showed is cheap
(25-core extensions to order 31 take 8 s).

Order-22 candidate (cube 286): 22 vertices, 49 edges, 12 bases, min degree 3, not 010-colourable.
Forcing coordinates by cross products from the fixed Yu–Oh vectors determines all 22 rays, and 7
required orthogonalities then fail (e.g. vertex 13 = (1,-3,-2) is adjacent to vertex 15 = (1,-2,-3)
but not orthogonal to it). So the graph has no orthogonal representation extending Yu–Oh. The
solver runs with `--unembeddable-check 0` and reports such graphs for a post-check, as in the paper
(43 of its 44 order-33 candidates failed the same check). Checker: `check_solution.py`.

### 6.2 Cost projection for "no KS set with ≤ 30 rays contains Yu–Oh"

Measured growth per added ray: 20 → 21 about 30× (56 s → 2,168 s), 21 → 22 at least 18×.
At the time the global bound was 24, so the projection considered orders 24–30, the
most expensive ones. Projecting order 30 alone from order 21 (2.2·10³ s) with a constant
per-order factor r:

| r | order 30 (CPU-hours) |
|---|---|
| 18 (current) | ~10^11 |
| 10 | ~6·10^8 |
| 5 | ~10^6 |

Even the optimistic r = 5 means about a million CPU-hours for order 30 alone, plus orders 24–29. A
~20,000-core cluster would need weeks for that, and r = 10 would need decades. **Conclusion: a
brute-force Yu–Oh-seeded proof up to 30 rays is not a realistic cluster project with this
solver.** The cost sits in cubes whose new rays have no Yu–Oh neighbour, i.e. the effectively
unseeded part of the problem. Forbidding the 25-ray completion does not touch that part.
Caveat: r was measured at only two steps and may fall at higher orders. Finishing orders 22–24
on a cluster (hours to days) would measure that before committing a large allocation.

## 7. Graph spectra and the minimum (October 27, 2026)

Question: does the spectrum of the orthogonality (exclusivity) graph G, or of its complement Ḡ
(the non-orthogonality graph), say anything about the smallest KS set?

**Answer: not about the KS property itself, provably; a little about embeddability.** Every
spectral bound, and every degree-2 semidefinite bound, is satisfied by the rays themselves, for
every set of rays in ℂ³, KS or not (Theorem 7.1, Proposition 7.2). The KS contradiction first becomes visible to algebraic certificates of
degree 4 (Theorem 7.3), and spectral bounds have degree 2. Spectral tests can only help on the
other side of the problem, ruling out graphs that have no rays (§7.4). Even there they are weak:
* unweighted spectra catch none of the 17 minimal obstructions;
* a degree-2 SDP with propagation catches 4;
* a degree-3 SDP catches 8 of the 13 that are obstructions over ℂ.

Notation: R is a set of pairwise non-collinear rays in ℂ³ with orthogonality graph G, T the set
of its orthogonal bases (= triangles of G), m = |T|, Π_v the projector onto ray v, and
w_T(v) = number of bases through v. R is KS iff α(G, w_T) < m. (An independent set meets each
basis at most once, and w_T(S) counts the bases it meets, so a 010-colouring is exactly an
independent set of w_T-weight m.)

### 7.1 The barrier

**Theorem 7.1.** Let m ≥ 1.

(a) *Exclusivity graph.* ϑ(Ḡ) = ξ_f(G) = 3, where ξ_f is the projective rank.
* Consequently, for every Hermitian matrix B supported on the edges of G and every p ≥ 0,
  `1 + max(E⁺_p(B)/E⁻_p(B), E⁻_p(B)/E⁺_p(B))^{1/|p−1|} ≤ 3`, where E^±_p are the positive and
  negative p-energies.
* This family covers p = 0 (the inertia bound), p = 2 (Ando–Lin) and p → ∞ (Hoffman). The
  inequality is Elphick–Tang–Zhang (arXiv:2504.01295, Theorem 1.8 and Remark 1.9).
* By Lovász, the best Hoffman bound over all edge weightings B of G is exactly ϑ(Ḡ) = 3.
* A KS set, on the other hand, has χ(G) ≥ 4 and χ_f(G) ≥ 3m/(m−1) > 3.

(b) *Complement / independence side.* For every weight w ≥ 0, Schrijver's ϑ′(G, w) ≥ w(V)/3. For
the basis weights, ϑ(G, w_T) = ϑ′(G, w_T) = m, whereas α(G, w_T) = m if R is 010-colourable and
α(G, w_T) ≤ m − 1 if R is KS.

(c) Hence no bound of the following kinds can certify that R is KS, or tell a KS set from a
non-KS set:
* Hoffman, inertia or p-energy lower bounds on χ(G), with any weights.
* Upper bounds on α(G, w) that dominate ϑ′ (Lovász, Schrijver, Hoffman's ratio bound, Delsarte's LP
  bound).
* Cvetković inertia upper bounds on α(G, w), with any weights.

  Here w is any basis-generated weight w = Σ_T λ_T 1_T, λ ≥ 0. Every 010-colouring S has
  w(S) = w(V)/3 exactly, and all these bounds are ≥ w(V)/3.

  On the complement this says, by Lovász's formula
  `ϑ(G, w) = min { λ_max(A) : A_ii = w_i, A_ij = √(w_i w_j) on the edges of Ḡ }`, that every
  matrix carrying the weights √w_T √w_Tᵀ on Ḡ and the diagonal has λ_max ≥ m. The classical value
  of a KS set is at most m − 1.

*Proof.*
* (a) The projectors give a 3/1-representation, so ξ_f ≤ 3. The vectors vec(Π_v) with handle
  vec(I)/√3 form an orthonormal representation of Ḡ with value 3, so ϑ(Ḡ) ≤ 3. Both quantities are
  at least ω(G) = 3.
* The χ_f bound: χ_f(G) ≥ w_T(V)/α(G, w_T) ≥ 3m/(m−1).
* (b) Let Y_ij = |⟨v_i|v_j⟩|² and D = diag(√w). The matrix X = DYD / w(V) is psd (Schur product of
  psd Gram matrices) and entrywise ≥ 0, has trace 1, and vanishes on edges. Its value is
  ‖Σ w_i Π_i‖_F² / w(V) ≥ (tr Σ w_i Π_i)² / (3 w(V)) = w(V)/3.
* For w_T, Σ w_T(v) Π_v = Σ_T Σ_{t∈T} Π_t = m I gives equality. The m bases form a fractional
  clique cover of weight m, so ϑ(G, w_T) ≤ m.
* (c) Ratio-type bounds dominate ϑ′. For the inertia bound, apply Cvetković to the blow-up G_w,
  where each v becomes w_v non-adjacent copies; this is again a multiset of rays, so (a) applies.
  The p = 0 case of (a) gives n⁺ ≤ 2n⁻ and n⁻ ≤ 2n⁺, hence α-bound = |G_w| − max(n⁺, n⁻) ≥ |G_w|/3.
  ∎

**Proposition 7.2 (the unifying reason: degree 2).** For any state ψ, define the functional L by
L(1) = 1, L(x_i) = ⟨ψ|Π_i|ψ⟩ and L(x_i x_j) = Re⟨ψ|Π_iΠ_j|ψ⟩. Then L satisfies every constraint of
degree ≤ 2 of the 010-colouring system x_i² = x_i, x_i x_j = 0 (ij ∈ E), Σ_{t∈T} x_t = 1, because
Σ_{t∈T} Π_t = I. Its moment matrix [[1, p], [p, X]] is psd, since X − ppᵀ is the real part of the
Gram matrix of the vectors (Π_i − p_i)ψ. So no degree-2 Nullstellensatz or sum-of-squares
certificate of non-colourability exists. Ratio-type eigenvalue bounds are certificates of exactly
this kind; the inertia bounds are not, and are handled by (a).

The numbers bear this out (`spectral.py`, `spectral.log`):

| set | KS | χ_f | Hoffman | inertia | p = 2 | ϑ(Ḡ) | ϑ(G, w_T) | m | α(G, w_T) |
|---|---|---|---|---|---|---|---|---|---|
| 31 rays (§4, height 2) | yes | 16/5 | 2.869 | 2.067 | 2.242 | 3 | 17 | 17 | **16** |
| Peres 33 | yes | 13/4 | 2.801 | 2.200 | 2.185 | 3 | 16 | 16 | **15** |
| Yu–Oh 13 | no | 35/11 | 2.702 | 2.167 | 2.101 | 3 | 4 | 4 | 4 |
| Yu–Oh closure, 25 rays | no | 35/11 | **2.879** | 2.200 | 2.412 | 3 | 16 | 16 | 16 |
| 31 rays minus ray 0 (3-colourable) | no | 3 | 2.746 | 2.143 | 2.240 | 3 | 14 | 14 | 14 |
| 31 rays minus ray 10 (not 3-colourable) | no | 16/5 | 2.842 | 2.143 | 2.242 | 3 | 16 | 16 | 16 |

* Every spectral bound is ≤ 3.
* The colourable 25-ray set has a larger Hoffman bound than the 31-ray KS set.
* ϑ(G, w_T) = m in every row, to within 3e-7. The KS property shows only in the exact integer
  α(G, w_T).
* Random Hermitian edge weightings (2000 per set) never exceed 2.66.
* The complement's unweighted spectrum is no better: its Hoffman bound for the clique cover number
  is 7.99 (31 rays) and 7.70 (Peres), against true values 13 and 12.

### 7.2 Where the KS contradiction becomes visible: degree 4

Work in R = ℚ[x]/(x_i² − x_i, x_i x_j : ij ∈ E). Its monomials are x_S for independent sets S. A
Nullstellensatz refutation of degree d is an identity 1 = Σ c_{S,T} x_S g_T with |S| ≤ d − 1 and
g_T = Σ_{t∈T} x_t − 1.

**Theorem 7.3.** For every finite set of rays in ℂ³, the 010-colouring system has no
Nullstellensatz refutation of degree ≤ 3 over any field of characteristic 0.

*Proof.* Take the maximally mixed state: L(x_S) = Re tr(Π_{s₁}⋯Π_{s_k})/3 for |S| = k ≤ 3.
* For k ≤ 3 the real part of tr(Π_aΠ_bΠ_c) = ⟨a|b⟩⟨b|c⟩⟨c|a⟩ is symmetric in a, b, c. Cyclic
  shifts leave it unchanged, and a transposition conjugates it. So L is well defined on monomials.
* L vanishes on dependent sets, because the cyclic product contains a zero inner product.
* For |S| ≤ 2 and a basis T disjoint from S, Σ_{t∈T} L(x_{S∪t}) = Re tr(Π_S Σ_t Π_t)/3 = L(x_S),
  and the dropped terms (t orthogonal to S) are 0 on both sides.
* Rows with S ∩ T ≠ ∅ are 0 in R.
* So L kills every row of degree ≤ 3, while L(1) = 1. ∎

For four factors the trace is no longer symmetric, and the bound is attained (`nsdegree.py`,
`nsdegree.log`):

| set | over ℚ (exact rational elimination) | GF(2) | GF(3) | GF(p), two 31-bit primes |
|---|---|---|---|---|
| 31 rays | **degree 4** (none of degree 3) | 4 | 3 | 4 |
| Peres 33 | **degree 4** (none of degree 3) | 3 | 4 | 4 |
| Yu–Oh closure 25 (colourable) | none (any degree) | none | none | none |

Consequences:
* A degree-4 Nullstellensatz refutation implies a degree-4 sum-of-squares refutation (Lasserre
  level 2), and level 1 never refutes.
* The KS contradiction in dimension 3 is therefore exactly a degree-4 phenomenon for both known
  small sets, and at least degree 4 for every KS set, including any unknown one with 24–30 rays.
* The characteristic-0 assumption matters. The proof uses 1/3 and real parts, and over GF(2) or
  GF(3) degree 3 sometimes suffices.

### 7.3 What the complement does see: the dimension

The Gram matrix of R is I + W, where W is a weighting of the edges of Ḡ (non-zero exactly there)
with eigenvalue −1 of multiplicity n − 3. In other words, R exists iff Ḡ has minimum semidefinite
rank ≤ 3, realised by pairwise non-collinear vectors. This is the only place where "3" enters, and
it is a rank condition. Convex (spectral) relaxations see it only through cliques: ω(G) ≤ 3 and
ϑ(Ḡ) ≤ 3. A 4-cycle, which no set of rays contains (two rays have exactly one common orthogonal
ray), passes every spectral test.

### 7.4 Embeddability tests on the 17 minimal unembeddable graphs

Li–Bright–Ganesh block every KS candidate that contains one of 17 minimal unembeddable graphs,
with 2, 5 and 10 graphs on 10, 11 and 12 vertices. `mugs.json` is the published list from
github.com/BrianLi009/SAT-nauty, `log_archive/min_nonembed_graph_10-12.txt`.
`unembeddable.py` (nauty geng, numerical embedding, then Z3) independently reproduces the two
order-10 graphs and finds none below order 10. Z3 refutes `I?qa``eeO`; for `ICOedPKL?` it times
out and the hand proof below applies.

The degree-2 "Born" test (`born.py`) applies to rays in ℂ³ as well as ℝ³. It uses
X = (3Y − J)/2 with Y_ij = |⟨v_i|v_j⟩|². X is the Gram matrix of the normalised traceless parts of
the projectors, so it satisfies:
* X ⪰ 0 and X_ii = 1;
* X_ij = −1/2 on edges and X_ij ≥ −1/2 everywhere;
* X_ia + X_ib ≤ 1/2 for every edge ab, because two orthonormal rays carry total probability ≤ 1.

If every feasible X has X_ij = −1/2 on a non-edge, the rays i, j are orthogonal in every
embedding, so the edge is added. If a 4-cycle appears, the graph is refuted.

| test | refutes |
|---|---|
| Hoffman, inertia, p = 2 energy (unweighted) | 0 of 17 (values 2.00–2.63) |
| ϑ(Ḡ) ≤ 3 | 0 of 17 |
| Born SDP, distinct rays only | 0 of 17 |
| Born SDP + forced-orthogonality propagation | **4 of 17**: `I?qa``eeO`, `` JsOH?`JH_i_ ``, `` Kko_GC`C?b`q ``, `` K`?KA@se_YCX `` |
| degree-3 Born SDP + propagation | **8 of 17**: the four above and `` J@`ICC[Gv_? ``, `JRPCSGoAgJ_`, `KqCaC?[I_J?Z`, `` K`?LAQOP@KbK `` (three of the eight by forced equal rays) |
| exact paths and a basis identity (§9) | **13 of 17** over ℂ. Graphs 3, 8, 10 and 15 have [exact faithful complex embeddings](path-obstructions.md). |

The degree-3 test (`born.py --degree3`, `born3.log`) adds Z_ijk = Re⟨i|j⟩⟨j|k⟩⟨k|i⟩, fully symmetric.
* For each ray i, the Gram matrix of |i⟩ and the vectors Π_j|i⟩ is
  [[1, Y_i·], [Y_i·, W_i]] with Re W_i[j, k] = Z_ijk and W_i[j, j] = Y_ij. It must be psd, vanish on
  edges jk, and satisfy Σ_{t∈T} Z_ijt = Y_ij.
* This is the degree-2 moment matrix of the state v_i. The symmetry of Z ties the states together;
  it is the same cyclic-trace symmetry as in Theorem 7.3.

Full tables: `born.log`, `born3.log`. Every refuted graph is among the 13 listed in the solver
source (`cadical-rcl/src/unembeddable_graphs.h`, marked * in the logs). The other 4 are embeddable
in ℂ³, so no test valid over ℂ can refute them. Of the 13, degree 2 refutes 4 and degree 3
refutes 8. Neither refutes the cubic graph below.

Example: the cubic order-10 graph `ICOedPKL?` passes the degree-2 and degree-3 tests. Its
obstruction is a holonomy (proof over ℝ).
* Vertex 7 = v has neighbours a = 0, b = 4, c = 2 in the plane v^⊥, one from each of the bases
  {0, 3, 6}, {4, 1, 8} and {2, 9, 5}.
* Put v = e₃ and a′ = e₃ × a. Then rays 3 and 6 are cos θ₁ e₃ + sin θ₁ a′ and
  −sin θ₁ e₃ + cos θ₁ a′; likewise θ₂ for rays 1, 8 (with b) and θ₃ for rays 5, 9 (with c).
* Let c_ab = ⟨a, b⟩ = ⟨a′, b′⟩. The cross edges 6–1, 8–5, 3–9 give tan θ₁ = c_ab tan θ₂,
  tan θ₂ = c_bc tan θ₃ and tan θ₃ = c_ac tan θ₁.
* If some tan θ is 0 or ∞, a ray coincides with v. Otherwise multiplying gives
  c_ab c_bc c_ac = 1, so |c| = 1 and a, b, c are the same ray.
* The other order-10 graph `I?qa``eeO` is the same mechanism with two planes 8^⊥ and 9^⊥ and a
  cycle of four cross edges between them (c⁴ = 1, c the cosine between the planes). Degree 2
  happens to see that case.

### 7.5 Why the GHZ3 method does not transfer

In the three-context GHZ problem (main `RESULTS.md` §2) spectral arguments were decisive:
* The non-orthogonality graph H is triangle-free, so tr(Π₁Π₂Π₃) = 0.
* That gives the cubic identity Σ f(f−1)(f−2) = 0 for F = Π₁ + Π₂ + Π₃.
* The state ψ is a common eigenvector (Fψ = 3ψ).

There the classical contradiction is free (triangle-freeness) and the hard part is quantum
realizability, a Gram-matrix question, which is exactly what spectra measure. In 3D KS the roles
are swapped:
* Realizability is free (any rays).
* The hard part is the classical side, which is invisible below degree 4.
* Every context is a complete basis, so the analogue of F is Σ_T Π_T = m I, which carries no
  information.
* No state is distinguished.
* Ḡ is dense and full of triangles, so there is no trace identity.

### 7.6 Consequences for lower bounds

* Spectral or SDP relaxations of degree ≤ 3 can never replace the colourability check of the SAT
  searches.
* At degree 2 and 3 they can only pre-filter embeddability, and only partly: 4 and 8 of the 13
  complex minimal obstructions. Holonomy-type obstructions such as `ICOedPKL?` pass both.
* A non-computational lower bound would need certificates of degree ≥ 4 (for example Lasserre
  level 2 on candidate graphs, or a structural degree-4 argument). Alternatively it needs
  algebraic or geometric embeddability arguments of the holonomy type above.

Files: `spectral.py` / `spectral.log` (Theorem 7.1 checks, tables), `nsdegree.py` /
`nsdegree.log` (Theorem 7.3, degree computations), `born.py` / `born.log` / `born3.log` /
`mugs.json` (§7.4),
`unembeddable.py` / `unembeddable.log` / `mugs_recomputed.json` (order ≤ 10 recomputation, 533
graphs at order 10; needs nauty's `geng` via `GENG=...`).

## 8. [Equal magnitudes and arbitrary complex phases](phase-grids.md)

If every ray of full support is flat in one common coordinate frame, the sharp minimum
is **33**. The frame need not be included. Two-coordinate rays are unrestricted. For
zero and $N$th roots of unity the exact number of minimum subsets is $3(N/6)^2$ when
$6\mid N$, settling the all-multiples question in Donahue's manuscript. Otherwise there is
no KS subset. A separate graph test applies even with arbitrary magnitudes. Around every
basis through order 32, there must be a mixed triangle or an induced three-vertex path
among the rays having no neighbour in that basis.

## 9. [Path certificates in both fields](path-obstructions.md)

On a path $a-b-c-d$ the squared overlaps satisfy $p_{ad}=(1-p_{ac})(1-p_{bd})>0$.
Comparing paths with the same endpoints gives short cancellation certificates for 12
of the 17 graphs in §7.4. One more follows by summing a projector identity. The other
four have explicit complex realizations and separate real obstructions.

## 10. [A sharp 31-ray family](corners.md)

Fix a basis in the set. Among rays with all three overlaps nonzero, suppose every
orthogonal pair has exactly one member unbiased to that basis. At least **31 rays** are
necessary, with equality only at Conway–Kochen up to unitaries. Thus at every basis of
a smaller KS set some such pair must be both biased or both unbiased.

## 11. [Deletions and possible replacements](deletions.md)

All 31 single deletions remain rigid over $\mathbb C$. At most two arbitrary additions
to the entire height-two grid cannot give a sub-31 example, using the earlier height-four
exclusion. The note also gives a different construction target, a colourable core on at
most 27 rays with three forced ones admitting a common antidistinguishing basis.

## 12. [A local bound at every ray](rooted-bases.md)

Write $b$ for the number of bases and $m_v$ for the number containing $v$. Removing
all neighbours of $x$ leaves

$$
h_x=b+m_x-\sum_{v\in N(x)}m_v
$$

bases. **Real rays require $h_x\ge4$**. Equality forces a specific 19-ray subconfiguration
generated by quarter-turns, attained by Conway–Kochen. Complex rays require $h_x\ge2$
through 45 rays. In both fields the exterior edges of mixed triangles around any basis
form a forest.

## 13. [The 19-ray core and a 25-ray construction attempt](four-bases.md)

At $h_x=4$, twelve attempted colourings give a lower bound of 31 except on explicit
algebraic curves in the two shape parameters. The equally spaced case needs at least 33.
A new 25-ray seed on one exceptional curve has ten bases and minimum degree three.
It is **colourable**. No real extension to 30 rays can work without a fifth basis
avoiding the neighbours of $x$. The proof compares products of horizontal overlaps.

Sections 14–17 below settle the exceptional shapes at $h_x=4$.

## 14. [Counting the cost of blocking the twelve tests](quarter-turn-count.md)

For $h_x=4$ and no additional basis through $x$ with alternatives at both poles,
a real example of order at most 30 must have a gap of $\pi/4$ or a squared overlap
of $1/2$. Weighting the tests rules out the apparent saving when a single additional
ray stops two tests. There is room for only one further pair of poles with alternatives
on both sides.

## 15. [Two curves suffice in the four-basis case](quarter-turn-poles.md)

Theorem 15.1 removes the restriction on extra poles. In every real example through
order 30 with $h_x=4$, the three squared overlaps $p_i$ in a pole-free basis must
satisfy, up to relabelling,

$$
p_1=1/2\quad\text{or}\quad 2p_1p_2=(1-p_1)(1-p_2).
$$

The proof uses the freedom to choose between two quadrants at the new poles,
then switches to $x=1$ to eliminate the last possible allocation of eleven rays.
The two curves intersect at the Conway–Kochen shape.

## 16. [One curve suffices](unit-height.md)

If a height is 1, the 19-ray core must already have the Conway–Kochen shape.
Thus any remaining real example of order at most 30 with $h_x=4$ has a gap
of $\pi/4$. The proof uses eight tests and the fact that selecting both
lower members of two alternative pairs can repair a failed quadrant colouring.

## 17. [Four surviving bases require 31 rays](four-basis-minimum.md)

The last curve is excluded below 31. Four failed tests cost eight extra rays.
Away from the Conway–Kochen shape, selecting $x$ then gives a colouring using
one of two groups of four rays. At the endpoint switching to the low alternatives
either gives a colouring or costs at least four more rays.

Thus a smaller real KS set must satisfy $h_x\ge5$ at every vertex. This is a
local constraint on the orthogonality graph. It leaves the global lower bound
at 25. At $h_x=5$ the rotating quadrant permits just a quarter-turn of excess
missed-basis measure. Bounding how these five sets of missed angles can overlap
is a natural next step.

## 18. [An obstruction at every frame](frame.md)

In real dimension three, every orthogonal frame missing an axis from the set
requires four bases whose nine overlaps with that frame are all nonzero.
At $h_x=5$ the surviving bases contain at least thirteen different rays.
A repeated ray forces a basis through $x$ whose other two members together
contact all five surviving bases, split three and two. The note gives further
tests on the full orthogonality graph.

## 19. [Removing redundant basis obligations](minimal-family.md)

Keep all pair constraints, and require a minimal uncolourable family of bases.
The four-basis exclusion still applies. At five survivors the required bases
through the centre are **exactly** the repeated projection classes modulo a
quarter-turn. In particular at least one class must repeat. Deleting any one
required basis forces a selected mixed ray in each of its coordinate planes.

## 20. [Angular and ray budgets at five survivors](five-angles.md)

The fifteen occurrences admit a circular order with fifteen nonnegative
spacings summing to $\pi/2$. When no projection class reaches size four,
some survivor has squared overlap with the centre at most $\sqrt5-2$.
At a private centre this drops below $0.108$. Each positive spacing with
nonorthogonal ends also requires additional rays in its angular interval.
The proof gives a direct extension rule for choices spanning more than a quadrant.

## 21. [A directed path test for any number of survivors](quadrant-implications.md)

Set the centre to zero and keep directions in two opposite quadrants. Every
survivor now has one or two eligible rays. The restrictions on this family
of colourings reduce exactly to directed reachability. At every angle a
KS set must have a path from a forced positive to a forced negative choice.

## 22. [Eliminating the alternative heights](angular-products.md)

Choosing a representative in each survivor gives a second test with only
pairs at poles inside the paths. All internal heights cancel. At least three
different pairs of survivor occurrences must satisfy genuine polynomial
relations in the projection angles. The note also gives a weighted covering
inequality. Several relations can impose the same restriction on the angles.

## 23. [Connectivity or a half-turn pair](survivor-components.md)

With five survivors the paths connecting them must give a connected graph
unless two survivors differ by a half-turn about the central ray. The latter
requires three classes of size at least three. In particular at a centre
belonging to only one or two required bases, the product equations must
connect all five survivors.

## 24. [A sufficient graph conjecture](four-colours.md)

In every proper 4-colouring each of the six colour pairs must carry a
particular odd path, with every second edge in a required triangle.
Finding just one colouring with a missing path gives a 010-colouring
by reachability. Conjecture 24.2 combines this with the new local
restrictions, without assuming the graph is KS.

## 25. [Five survivors have no isolated vertex](no-isolated.md)

Through order 30 the disconnected alternative in §23 can only be a
three-vertex component and a half-turn pair. An isolated fifth basis
would leave at most eight extra rays for the quarter-turn orbit. This
can be ruled out using only tests at $x=0$, even when one orbit height
exceeds one or an extra pole has no perpendicular partner.

## 26. [A shape restriction on the half-turn pair](half-turn-contacts.md)

In the remaining disconnected case the half-turn pair must have two
equal squared overlaps with $x$ or one equal to $1/2$. Counting the
contacts to both opposite copies leaves at most four pairs of alternatives
for the obstruction. For three different heights below one the product
along the shortest chain is then too large.

## 27. [Excluding a half probability in the half-turn pair](half-turn-unit.md)

A group with height below $1/\sqrt2$ needs a chain that stays inside
all its test quadrants. This removes the unit-height alternative in §26.
The remaining disconnected case has two equal overlaps and all three
below $1/2$.

## 28. [Two possible shapes for a disconnected graph](half-turn-shapes.md)

The tied squared heights of the half-turn pair are forced to be
$(\sqrt5-1)/2$ or $\sqrt2-1$. In either case exactly four pairs of
alternatives outside the survivors are required. Each contacts the
half-turn pair and uses one of its three perpendicular projection lines.

## 29. [Three disjoint survivors cannot complete the split](three-survivors.md)

Each of three disjoint bases has a ray without contacts to the other
two. Their angular intervals force the three projection lines exactly.
The remaining contacts would then require three pairwise opposite signs.
Consequently a disconnected graph requires one repeated survivor ray.

## 30. [Five surviving bases must be connected](five-connected.md)

The repeated-ray case is also impossible. Two limiting quadrants
force two contacts between the three bases. Blocking the choice of
the repeated ray and its opposite projection then costs the last
available ray and leaves a mandatory direction empty.

Thus at **every** real centre with five survivors through order 30,
the product equations must connect all five bases. This removes the
half-turn exception in §23 for disconnected graphs. It leaves open
connected configurations, including ones with a half-turn pair, and
centres with six or more survivors.

## 31. [Fifteen tests and two disjoint counts](fifteen-tests.md)

With no projection class of size four or five, every four consecutive
directions give a compulsory test. The links needed for these tests
are separate from direct contacts at angular spacings in §20. For a
five-letter circular order repeated three times, a triple class is
necessary. With $m_x=1$ this order requires at least thirteen linked
occurrence pairs, of which at least three need internal alternatives.

## 32. [Interlacing forces an overlap sign](interlaced.md)

For two interlaced real bases oriented towards the same centre,
at most one of the three aligned inner products is nonpositive.
For the repeated word with $m_x=1$ this forces exactly five poles,
and two same-line occurrences whose squared overlaps sum to more
than one. In particular one must exceed $1/2$.

## 33. [Excluding the repeated word at a private centre](repeated-word.md)

The case left in §32 is impossible. For non-neighbouring bases,
put the three most nearly opposite pairs on the diagonal of their
transition matrix. Its off-diagonal entries are positive, so at most
one diagonal entry can be nonnegative. Together with the charged-ray
count this blocks at most fourteen of the fifteen tests. Thus the
repeated word under the class-size restriction needs $m_x\ge2$.

## 34. [At least two triple classes](two-triples.md)

The repeated word with classes of size at most three needs at least
two triple classes. With just one, the last two possible counts of
bases through $x$ leave so few alternatives that the fifteen tests
again give a contradiction.

## 35. [A pentagon identity for five triple classes](five-triples.md)

At the other extreme of the repeated word, the five contact ratios
multiply to one. Four contacts would force equal spacing and an
explicit colouring. At least two spacings need extra rays, with
opposite signs of the inner products, out of a budget of four rays.
The regular 26-ray configuration has exactly ten bases and is colourable.

## 36. [Selecting all five middle members](middle-test.md)

With five triple classes a gap must exceed 20 degrees. Either two
middle members are perpendicular, or exactly two spacing contacts
are missing and a pair of extra rays must block the middle selection.
The note gives explicit gap equations for both possibilities.

## 37. [The middle members must contain a perpendicular pair](outer-tests.md)

Selecting the five first or the five last members of the classes
eliminates the second alternative of §36. Two outer extras cannot
block both selections and pay for the missing spacings. Thus three
or four outer extras are necessary, and there is no room for a
separate pair blocking the middle selection.

## 38. [Counting direct contacts at the ten outer targets](outer-count.md)

With five triple classes, two opposite outer members must be
perpendicular or some outer line must carry a pair of two extra rays.
In the absence of both perpendicular opposite members and double
replacements at negative spacings, five further direct contacts are
forced, one for each non-neighbouring basis pair.

## 39. [Flipping an extra pair at equality](outer-flip.md)

In the same five-triple case, the equality scenario at the end of §38
is impossible. Either an opposite pair is perpendicular, or some
negative spacing requires replacing both ends. The latter possibility
leaves at most three missing spacing contacts.

## 40. [A perpendicular pair with opposite projections is forced](opposite-contact.md)

Two elementary sine inequalities limit a double replacement to two
targets altogether. Combined with §39, this forces $K_i=1$ for some
class in the five-triple repeated word. Its two outer members are
perpendicular and span the centre $x$. If there is just one such
class, the middle contact in §37 is unique.

## 41. [Bounding the number of missing contacts](pair-budget.md)

There are at most two opposite contacts, necessarily adjacent if two.
When all $K_i\le1$ at most three spacing contacts are missing. With
two opposite contacts their positions reduce to two patterns.

## 42. [Exactly one opposite contact](seven-contacts.md)

The distance-seven products eliminate both patterns of §41 and also
exclude a second class with strictly positive opposite inner product.
Thus exactly one opposite pair is perpendicular, and the other four
have strictly negative inner products when oriented towards $x$.

## 43. [The two sides of the opposite contact](one-side.md)

Exactly one adjacent spacing is positive. The ten-target count
must be tight. It fixes the number of negative spacings and middle
contacts at one each, and forces another specific perpendicularity.

## 44. [No five triple classes in the repeated order](no-five-triples.md)

The contact required in §43 violates a strict product inequality.
The same inequality gives a shorter proof from §40 by counting
distinct outer targets. This closes the five-triple case of the
repeated order. Under the class-size limit of three, the remaining
numbers of triple classes are two, three and four.

## 45. [Five triples force the repeated order](triple-order.md)

Any basis with a four-step gap would have no middle member. The
five middle members therefore force five equally spaced index triples.
This removes the order assumption in §44.

## 46. [A bound on double classes in the repeated order](repeated-budget.md)

For classes of size at most three, charge the positive spacings
to lower replacement rays and count blocking targets by alternative
pair. With $d$ double classes and $z$ neighbouring basis pairs
having three positive distance-four products this gives $3d+z\le7$.
In particular $d\le2$.

## 47. [Two double classes are impossible](two-doubles.md)

At two double classes, there is at most one unit of slack in §46.
The last two pairs of alternatives would have to cover incompatible
sets of basis residues. The repeated word with class sizes at most
three therefore has at most one double class.

## 48. [Four coplanar consecutive rays](coplanar-windows.md)

A mate of a survivor blocking three targets forces four consecutive
rays into one plane. Trigonometric signs then restrict three pairs
of bases to a path of three edges on the distance-seven cycle.
Counting these paths bounds the number of such mates.

## 49. [At least 29 rays for the repeated order](weighted-targets.md)

In the repeated order with all class sizes at most three,
$n\ge29+d+u$, where $d$ counts double classes and $u$ counts
unpaired poles. Thus at 29 all poles are in required frames
and there are no double classes. The unrestricted bound is unchanged.

## 50. [No positive opposite pair at the lower end](tight-signs.md)

At $n=29+d$ every opposite pair has nonpositive inner product.
This forces four triple classes at order 29 and at least three
when there is a double class at order 30.

## 51. [Five nonnegative distance-seven pairs cannot be disjoint](no-seven-matching.md)

In the repeated order the product of the ten endpoint heights
admits two incompatible bounds from disjoint intervals of gaps.
At most nine targets can be covered by nonnegative distance-seven
pairs. This sign restriction has no ray cutoff.

## 52. [The three orders at nine targets](nine-targets.md)

One duplicated endpoint permits just three cyclic patterns.
None of their six remaining positions can split into three pairs
at distance three, the separation needed by full marks in §50.

## 53. [At least 30 real rays for the repeated order](no-repeated-29.md)

The sole surviving pattern at 29 admits a flip that completes a
colouring. At 30 a double class requires exactly four triples
and one singleton. This bound assumes five surviving bases in
the repeated order and class sizes at most three.

## 54. [The repeated order has no double class](no-doubles.md)

The singleton and double would have to split a single triple.
The product over the five group boundaries forces a lower replacement
at a specific spacing. Selecting the five members of the same type
as that replacement then gives a colouring.

## 55. [One unpaired pole](one-unpaired.md)

With an unpaired pole the last split-mark possibility violates
a strict product inequality. Thus $h=0$ and at least three triple
classes are needed in the repeated order.

## 56. [Exactly two triples are impossible](no-two-triples.md)

Even a pair of poles at a singleton cannot support the required
six marks with two triples. Its permitted targets have the wrong
basis residues. Only three or four triples remain, with no doubles.

## 57. [Two distance-four product obstructions](short-products.md)

Five nonpositive distance-four pairs must share an endpoint unless
all classes are triples. For a singleton between two triples, a
second product inequality forces one of three prescribed signs.

## 58. [The repeated order excludes unpaired poles](no-unpaired.md)

The two possible counts of triple classes give separate contradictions
when an unpaired pole is present. This still allows an extra pair of
poles at one singleton.

## 59. [Only the required poles remain](only-frames.md)

The extra pole pair also gives a residue contradiction. A remaining
repeated order needs 30 real rays and has centre degree six or
eight, with precisely two neighbours for every triple class.

## 60. [Two targets require a second mate](second-mate.md)

When all opposite products are nonpositive, a switch in the
nearer target's test forces a second pair to have an unused
target. This excludes three triples and also leaves $z=0$
with four triples. The strictly positive case is still open.

## 61. [Only two placements of four triples at zero z](four-triple-cuts.md)

Two nonpositive short pairs four slots apart require a prescribed
two-gap sum to exceed the intervening five-gap sum. With four
triples and $z=0$, the singleton slots are $0,1,2$ or $0,1,8$
up to symmetry. The two charges meet four different triples.

## 62. [A separated singleton forces nonpositive opposite pairs](separated-singleton.md)

In the $0,1,8$ row of §61, height comparisons and the demand
in two particular bases imply $h=0$. Neither mark can split.
The last two extras are either a pair on a middle line or
two mates of survivors.

## 63. [The separated singleton is impossible at zero z](no-separated-singleton.md)

The two spares would force coplanar triples with incompatible
angle sums. In particular if $h=0$ only **four consecutive triples
and three consecutive singletons** remain in the repeated order
through 30. Here $h$ counts positive opposite pairs.

## 64. [The repeated order forces a positive opposite pair](no-nonpositive-order.md)

In the last $h=0$ layout two original contacts force a negative
short product. The only possible replacements then give two
common normals. Thus **every** remaining repeated order with
classes of size at most three requires a triple whose two outer
probabilities sum to more than one.

## 65. [Four triples require a positive short-product row](no-zero-z.md)

With four triples $z=0$ is now impossible even with positive
opposite pairs. A full mark paired with a survivor would leave
all three members of a particular basis needing extra blockers.
There are only enough to cover two.

## 66. [Three triples cannot use all six directions](three-triple-capacity.md)

For three triples $z\le1$. At full capacity two particular
bases would require three targets from two extra rays, and
neither ray can serve both bases.

## 67. [Four triples cannot mark all six extras](four-triple-capacity.md)

For four triples $1\le z\le3$. Six lower replacements force
three nonadjacent positive triples, whose middle residues cannot
reach the last target of a particular basis.

## 68. [Five charges with four triples](five-charges.md)

At four triples and $z=3$ all marks must be full. Two positive
opposite classes must be separated by exactly one singleton.
The following table collects intermediate conditions from
§§59–69 for a minimal real counterexample in the repeated
order with all class sizes at most three. The centre has five
survivors and the set has exactly 30 rays. The columns $h,z$
are the sign counts from [§46](repeated-budget.md), distinct
from the survivor count $h_x$.

| triples | singletons | centre degree | other nonhorizontal rays | $z$ | $h$ |
|---:|---:|---:|---:|---|---|
| 3 | 6 | 6 | 8 | 0 or 1 | at least 1 |
| 4 | 3 | 8 | 6 | 1 or 2 | at least 1 |

Sections 70–76 below exclude both rows.

## 69. [A full mark costs a long endpoint](lost-long-end.md)

A lower blocker at one positive triple forces a second positive
triple and a long pair whose endpoint requires a higher mate.
Following those losses excludes $t=4,z=3$. The table in §68
incorporates this exclusion.

## 70. [Three consecutive triples and coplanar windows](consecutive-triples.md)

The opposite height products at the two ends multiply to less
than one. This closes the last exception to $f\le L$ in the
coplanar-window count, even if some of the targets were already
set aside.

## 71. [Exactly one positive opposite pair](one-positive.md)

Assign the targets lost from long pairs to their actual blockers.
The pair budgets still hold, including at split charges.
Thus $15\le18-2h-(L-f)$ and §64 forces **exactly one** positive
opposite pair. This leaves at most one unit of slack.

## 72. [Only two charge counts remain](one-fewer-charge.md)

When both marks at the positive triple save a mate, a new
angle comparison lets the switch of §60 apply. The forced
partition of targets is impossible. Thus $z=0$ for three
triples and $z=1$ for four.

## 73. [Counting by the middle residues](middle-residues.md)

The capacities supplied by the charged spacings in a given
basis simplify to a count of its middle occurrences. At least
one mark in the unique positive triple must have a survivor
or marked mate.

## 74. [A saved full mark forces a loss](forced-long-loss.md)

A strictly positive long pair across the opposite end cannot
itself block that end. This uses up the last unit of slack.
Exactly one full mark is saved, possibly with a saved half mark
at the other end.

## 75. [One saved direction is impossible](no-single-saving.md)

Discarding both endpoints of the forced long pair forces the
spare to cover three targets. Its coplanar window locates it
at a specific triple, contradicting the counts in two bases.

## 76. [The repeated five-basis order is excluded](repeated-minimum.md)

The last split forces four consecutive triples and locates the
unique neighbouring basis pair with three positive short products.
This makes the other saved mark impossible. In a smallest real
counterexample through order 30, five survivors with classes of
size at most three must have a **nonrepeated** circular order.
The linked note includes a guide to the proof.

## 77. [A winding bound for choosing pairs](winding-pairs.md)

At $x=1$ keep two choices in each survivor and both alternatives
at every pole. An inconsistent component must wind around the
horizontal projective circle. A product over the gaps between
its lines bounds **both heights of every pair** in that component.
This real obstruction works at any survivor count.

## 78. [Five bases with gaps four, four, seven](five-short-bases.md)

In the order with the fewest marked positions in §31 the winding
bound forces interior cuts on at least two intervals. They cost
at least five additional rays. Some consecutive bases must have
a direct contact between their facing outer members.

## 79. [The maximum choices need different endpoints](maximum-choices.md)

At $x=1$ choose a largest overlap in each survivor. A shortest
conflict returning to the same choice would need
$22+2h_x-c$ rays, where $c$ counts repeated occurrences.
This works in both fields. In §78 at most three direct contacts
are possible. With three, there is just one possible conflict
pair among the maximum choices.

## 80. [Two cuts and the middle members](two-interior-cuts.md)

When at most six rays remain after the spacing costs in §78,
exactly two intervals must split. If they concern different
survivors, the extra rays pointing as middle members cannot
block the other middle members. The proof compares the winding
bound at $x=1$ to possible contacts at $x=0$.

## 81. [Splits on both copies of one interval](both-copies.md)

The same exclusion holds when both splits concern a single
survivor, for the lines needed in the colouring argument. One
ingredient is a version of §77 with one fixed choice. Forcing
the middle member rules out a large angular interval.

## 82. [At least seven rays beyond the spacing payments](seven-interior.md)

For five bases with gaps $4,4,7$ the tests at $x=1$ and $x=0$
together require $D+3k\ge8$. The only possible pairs of counts
of double classes and direct spacing contacts through order 30
are $(2,2),(3,2),(1,3),(2,3)$.

## 83. [Only one split pair can use an original](one-middle-cut.md)

A split pair containing a middle member requires an interval
longer than a quarter of the projective circle. Thus three
splits cost at least eight rays. With just seven rays after
the spacing payments, both sides of one double class must
have their original members paired.

## 84. [Two mates at a double are insufficient](double-mates.md)

The central middle window forces both mates to contact one
target. The large interval of §83 has no possible location.
Now $E\ge8$ and $D+3k\ge9$, leaving $(3,2),(1,3),(2,3)$
in the order with five short bases.

## 85. [The single double obstruction is independent of size](single-double.md)

The central contact equations exclude original contacts at
the same double. Covering both remaining sides would require
two disjoint arcs each longer than half a quadrant. This
rules out relying on a single double with two survivor mates
whenever $k\ge2$.

## 86. [Two splits on pairs of extras need nine rays](two-free-cuts.md)

With $E=8$ one split must use an original middle member.
The proof handles perpendicular split lines with no survivor
on them and a second free pair at a middle member.

## 87. [Two perpendicular lines in the large interval](complementary-cuts.md)

At $E=8$ the survivor with a paired middle member needs
another cut in its own interval. Two free pairs on perpendicular
lines there cannot stop the all-middle choice. Their obstruction
would require incompatible bounds on the angular cut.

## 88. [Two allocations at eight rays](eight-spares.md)

The large interval cannot supply a middle blocker. The
remaining alternatives would need either a double with one
mate and one free pair, or two free pairs at a paid spacing.

## 89. [No pair of poles at the paid spacing](paid-pole-pair.md)

Three missing targets locate the large angle. The extra
making the payment can then be selected with all five
middle members. This leaves one allocation at $E=8$.

## 90. [The eight-ray budget is impossible](no-eight.md)

In the order with five short bases exactly three direct
spacing contacts are required through order 30. They leave
two paths and only one possible conflict between maximum
choices by §79. The remaining budgets are $E=9,10$.

## 91. [At least two survivor pairs in the contradiction](two-active-bases.md)

If just one survivor pair were involved, each endpoint
would be individually impossible using only pairs at poles.
The two self-implications and a trial fixing the third
member rule this out, including when six pole lines are used.

## 92. [Exactly one survivor pair on each path](one-per-path.md)

A direct contact within a contradictory component would
require a large gap product. Pinning the middle member
in the doubly split interval gives an incompatible bound.
Thus every such component uses exactly two of the five
survivors, one on each path.

## 93. [Two separate splits are impossible](distinct-splits.md)

With one split per survivor all four cross choices would
need contact chains. Two chains force the splits onto the
middle copies. Then one required chain would traverse too
much of the projected circle. Thus two splits must belong
to a single survivor. The other remaining case has three
splits, since four would exceed the budget by §83.

## 94. [Two chains must cross three copies](three-copies.md)

Multiplying the costs of complementary cross choices forces
a self-conflict through pole pairs, except possibly when all
three splits are concentrated on one survivor. In all cases
both survivor intervals satisfy $\cos d>1/3$.

## 95. [The two-pair conjecture](two-pair-target.md)

Each survivor pair has at least one endpoint available
through the pole pairs alone. Every cross choice of available
endpoints needs a chain. The other endpoints need returning
chains through the same list of at most six pole lines.

## 96. [Joining two paths at one pole](paired-walks.md)

The two paths starting from opposite choices of a survivor
can be joined at a common pole pair. Their remaining weights
then multiply to a known value. With two splits this forces
two different alternative pairs at the untranslated cut.

## 97. [Exactly three splits are necessary](no-two-splits.md)

The duplicate alternative pair required with two splits
leaves at most five pole lines. Four cannot support the
returning chain, and the fifth would force a contact step
longer than a third of a turn on the projective circle.

## 98. [All three splits concern one survivor](concentrated-splits.md)

The return length bounds and the joined walks exclude two
splits at one survivor with the third at the other. The
remaining three splits divide between the two copies of
one interval as two plus one.

## 99. [How much can a split affect the middle tests?](three-cut-angles.md)

The split interval satisfies $33/20<\sec d<3$. At its
middle residue the split pairs in the contradiction cannot
contact another middle member. If all three pairs are free,
two perpendicular split lines together can contact at most
one other middle member.

## 100. [A split pair containing the middle member](paired-middle.md)

If the other two lines are perpendicular, joining two
implication paths gives a stronger inequality. The three
split lines then supply no contacts in the component to
other middle members. One more free pair at any of these
poles still allows a colouring.

## 101. [Excluding five short bases](short-minimum.md)

The three splits required at $x=1$ leave too few rays to
obstruct five middle choices at $x=0$. This settles the
two-pair conjecture for a putative record. In the case
of five survivors with at most three occurrences per class
there must be between seven and fourteen marked positions.

## 102. [Classifying the remaining angular orders](five-columns.md)

Column counts modulo three force exchanges in opposite
directions, with one exceptional arrangement of three parallel
triples. This leaves eleven possible words up to symmetry
and only $7,9,11,13$ marked positions. The case with thirteen
is one adjacent transposition in the repeated word.

## 103. [Which pairs can stop two of the fifteen windows?](mixed-windows.md)

Between interlaced bases only one of three opposite pairs
can have nonnegative inner product. Between bases that do
not interlace the two centres have strictly negative inner
product. An original contact there can serve just one target,
and along a path just one of the fifteen trials.

## 104. [Prescribing a ray against five disjoint bases](five-prescribed.md)

In either field an independent transversal of five disjoint
bases can include any prescribed ray. For the last case of
three binary choices a cycle of implications or a square
of orthogonalities would be necessary. At five disjoint
survivors this forces at least two alternative pairs at poles.

## 105. [Obstructions after deleting some options](five-restricted.md)

Suppose each of five disjoint bases retains two or three
options and at least one retains three. Failure requires a
directed triangle or four-cycle on the reduced pairs. The
additional contacts needed for each cycle are explicit.
This works for any deletion pattern over either field.

## 106. [Ranking unavailable choices at one basis](ranked-returns.md)

The largest internal probability on a returning conflict
identifies a different pair for each unavailable member.
For four pairs spanning a common ray, if two members of
a basis are unavailable then the third has probability
above $1/2$. Two forced pairs also suffice to settle one
case of prescribing a ray against six disjoint bases.

## 107. [Four prescribed pairs and two full bases](two-full-bases.md)

If every member of the two full bases extends separately
through the four pairs spanning the prescribed ray, some
two extend together. The key is that two different sinks
of the implication graph would have to be the same common
perpendicular.

## 108. [Four different variables for four available members](separate-requests.md)

For four pairs with no forced choices, two unavailable
members, one in each full basis, cannot give an obstruction
if the four available members use different variables.
The argument couples implication order to an overlap bound
from a two-by-two minor, valid also for complex rays.

## 109. [When the four requests share variables](shared-requests.md)

With two choices available on each side and no forced pair,
failure now requires one specific direct contact. The four
requests use three variables, one in opposite senses.
An implication between requests of the same basis forces
the implied probability to exceed one half.

## 110. [Two short returns are insufficient](longer-return.md)

The length-three path through the shared pair and the
forced direct contact require at least one of the two
unavailable members to have probability above $1/9$.
Its returning conflict uses at least three pairs.

## 111. [Large projection classes and repeated rays](large-columns.md)

The column argument works even for classes of size four
or five. An actual shared ray can be put at a specific
edge of a column path. Two shared rays leave just two
separations of the two five-slot blocks.

## 112. [The tests that survive a large class](large-windows.md)

A class of size four costs exactly one of the fifteen
quadrant windows and a class of size five costs two.
The spacing budget still applies at every spacing away
from these classes, even if an interior ray is repeated.

## 113. [A sharper count for maximum choices](maximum-refined.md)

A returning chain cannot use a member of the very basis
whose maximum started the chain. This improves §79 by
one ray over both fields. At five real survivors through
order 30 a distinct pair of maxima must conflict even if
two rays repeat.

## 114. [Four parameters for two shared rays](two-shared.md)

Two shared rays reduce the survivors to two explicit
families. Ratios of heights telescope in each family,
fixing the angle between the two classes if all three
consecutive steps among the remaining rays are direct.

## 115. [A free pair away from two shared rays](odd-lines.md)

At separation seven and $d\ge\pi/4$, two reflected quadrant
tests force a pair of two extra rays away from both lines
through the shared projections. Direct contacts alone
would require opposite strict orders of the shared heights.

## 116. [An angle bound from the two shared projections](even-lines.md)

Choosing both shared rays and the remaining third ray
gives a complementary chain test. At separation seven,
$\tan d\ge9/5$ forces a further pair of perpendicular
poles supporting alternatives at both ends through order 30.

## 117. [One free pair cannot stop both odd-line tests](odd-pair-count.md)

Except on two explicit contact equations, the two tests
require different pairs of extra rays. Conjecture 117.3
asks whether two shared rays can be excluded altogether
for a smaller real record.

**Reproduce the fixed checks** from the repository root.

```sh
python3 -m pip install networkx numpy scipy sympy python-sat
python3 ks3d/check_structure.py
python3 ks3d/check_quadrant_paths.py
python3 ks3d/check_five_survivors.py
python3 ks3d/check_repeated_order.py
python3 ks3d/check_short_bases.py
python3 ks3d/check_extensions.py
python3 ks3d/verify.py ks3d/found_sets.json
```

These scripts check exact examples, symbolic identities, integer certificates,
local contact tables and colouring witnesses. The general arguments are
mathematical proofs in the linked notes.

## Related: the three-context GHZ problem

The intervals above resemble the three-context GHZ minimum of between 30 and 33 events in the
main `RESULTS.md`. Section 4.8 there compares the two problems.
* There is no reduction either way: GHZ paradoxes need dimension ≥ 18.
* Peres's 33 rays split 9 + 12 + 12 like H33, but with a different orthogonality pattern.
* The real link of H33 is to *complex* dimension 3. H33 is the operator lift of the qutrit Hesse configuration, the
  same 21-ray SIC-plus-MUB structure that gives state-independent contextuality in Bengtsson–Blanchfield–Cabello
  (arXiv:1109.6514).
