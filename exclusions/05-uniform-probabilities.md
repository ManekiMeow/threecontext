# Uniform probabilities

> **Historical scope.** The status statements below predate [Theorem 1.16 and Corollary 1.17](14-ten-ten-ten.md). The current bounds are $31\le n_{\min}\le33$ and $d_{\min}=20$.

[Theorem 3.28a](15-uniform-exclusion.md) now excludes uniform probabilities in every dimension. The earlier conditional results below include the degree and saturation restrictions used in its proof.

Full proofs for [RESULTS.md](../RESULTS.md) §3.4.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Proposition 3.23, Theorem 3.24, Lemma 3.26, Theorem 3.27, Corollary 3.28, Corollary 3.25.

**Computation files used** (paths cited in the proofs below):

* `search/UNIFORM30.md`
* `search/construction30_isoclinic.py`
* `search/event30_hoffman.py`
* `search/event30_uniform_rectangle.py`
* `search/event30_uniform_results.json`
* `search/event30_uniform_search.py`
* `search/tail_obstruction.py`
* `search/uniform30_cubic_results`
* `search/uniform30_cubic_results/`
* `search/uniform30_cubic_verify.py`

---
**Proposition 3.23 (uniform 30-event constraints and an unweighted obstruction).** Suppose all thirty events have
probability 1/10. These statements do not assume dimension 19.

* Each event's numbers of neighbours in the two other contexts belong to
  **(2,4), (3,3), (3,4), (4,2), (4,3), (4,4)**. Indeed Lemma 5.9 becomes
  `1/k + 1/l + 1/(10−k−l) ≤ 1`, with positive integer k,l and k+l < 10. The displayed list is exhaustive.
  Types (2,4), (4,2), and (4,4) saturate the inequality and force overlap exactly 1/k toward a context containing
  k neighbours, after positive-state rephasing. Thus an edge between two saturated vertices cannot have endpoint
  cross-degrees 2 and 4: the two forced overlap values would disagree.
* All events cannot have type (4,4), even with complex or unequal overlaps. Here the inequality is equality.
  For the two orthogonal neighbourhood projectors P,Q and R = I−P−Q, Cauchy–Schwarz equality forces
  `Pg_i = (√10/4)Pψ`, `Qg_i = (√10/4)Qψ`, `Rg_i = −(√10/2)Rψ`. It follows that
  `Fg_i = (4/3)g_i + (√10/6)ψ` for every event, hence

      F = (4/3)I + (5/3)|ψ⟩⟨ψ|.

  Its trace 30 would require dimension 85/4, impossible.
* **No regular unweighted Hoffman construction exists on 30 events.** Such a construction has r neighbours per other
  context and Gram matrix `I+A/r`, with A the 0/1 adjacency matrix. The first item leaves r = 3 or 4; the second
  excludes r = 4. For r = 3, suppose A is 6-regular, triangle-free and `I+A/3 ⪰ 0`. Then

      P = (A+3I)(2A−3I)² = 4A³−27A+27I ⪰ 0.

  Removing its uniform-eigenvector contribution gives `P−(729/30)J ⪰ 0` with diagonal 27/10. Thus
  `108/5 ≤ P_ij ≤ 27` off the diagonal. Integrality forces `(A³)_ij = 13` on edges and 6 on nonedges:

      A³ = 7A−6I+6J,    (A⁴)_ii = 78.

  For a fixed vertex, its 23 nonneighbours therefore have integer common-neighbour counts μ_j with
  `Σ μ_j = 30` and `Σ μ_j² = 78−36 = 42`. But `(μ−1)(μ−2) ≥ 0` for every integer μ, so
  `Σ μ_j² ≥ 3·30−2·23 = 44`, a contradiction. This argument does not exclude graphs that need unequal edge weights.

**A further necessary support condition in dimension 19.** The bipartite overlap support between each pair of
contexts must be connected. For each connected component (X,Y), completeness of ψ in both context spans gives
`Σ_{i∈X} √c_i g_i = Σ_{j∈Y} √c_j g_j ≠ 0`. Different components give orthogonal common vectors. But in the remaining
generic case, `S_k ∩ S_l = span ψ`, so there can be only one component.

**Scope and reproduction.** These exclusions leave the global bounds **n_min ∈ [30,33] and d_min ∈ [19,20]**
unchanged. A dimension-19 realization must have only nontrivial principal angles, at least one non-isoclinic pair,
connected pair supports, and probabilities strictly below 1/9. A 30-event construction in any dimension must go
beyond the regular unweighted Hoffman ansatz. Exact algebra checks:

```sh
python search/tail_obstruction.py
python search/construction30_isoclinic.py
python search/event30_hoffman.py
```

**Targeted irregular search (bounded, not exhaustive).** `search/event30_uniform_search.py` combines SAT with an
SDP fixing probabilities to 1/10 while allowing unequal real overlaps. It enforces the six degree pairs above,
triangle-freeness, independence number 10, and connected pair supports. The last restriction targets dimension 19
and is an additional construction choice when seeking arbitrary rank. The H36 positive control passes.
A 165-second run examined 1115 SAT models and scored 463 graphs; its best numerical PSD margin was −0.282968.
No realization was found. The best saved graph is also excluded without the uniform-probability restriction by the
exact dual bound `θ ≤ 13761/5000 = 2.7522`. These are results about a bounded run and one saved graph, not a proof
that uniform or irregular (10,10,10) examples do not exist.

```sh
python search/event30_uniform_search.py --verify --output search/event30_uniform_results.json
```

*Checked here (4 Nov, second pass).*
* Theorems 3.7 and 3.8 and the connectivity condition were checked line by line, including:
  * the row identities and the |N| ≤ 3 step;
  * the bipartite D-graph and the RS = 1 contradiction;
  * the odd-rank argument forcing W = −I;
  * the design integrality k(k − 1)/9.
* Proposition 3.23 was checked line by line, including the A³ = 7A − 6I + 6J counting.
* `tail_obstruction.py`, `construction30_isoclinic.py`, `event30_hoffman.py` and both certificate checkers of §1.10
  run cleanly.


**Theorem 3.24 (uniform contexts force zero rectangles).** In a thirty-event three-context GHZ realization,
if every event in contexts A and B has probability 1/10, some three A events and three B events have no
allowed cross-edge. Equivalently, the allowed A–B support has a 3×3 zero rectangle. This holds in every
dimension, for complex realizations, and even when some allowed edges have zero actual overlap.

*Proof:* if there is no such rectangle, triangle-freeness forces every C event to have at most two allowed
neighbors in A or in B. Its corresponding neighbor mass α is at most 1/5. The sector bound
`c≤h(α)=α(1−α)/(1+3α)`, with h increasing on [0,1/5], gives c≤1/10. Normalization of the ten C events forces
equality everywhere: C is uniform, and every event has saturated degree type (2,4) or (4,2) toward A,B.

For a type (2,4) event with neighbor sets S,T, Cauchy equality gives, after positive-state rephasing,

    g_c = (3/4) Σ_{a∈S} g_a + (1/2) Σ_{b∈T} g_b − (1/4) Σ_{a∈A} g_a.

Its incident overlaps are 1/2 toward A and 1/4 toward B. For two events of the same type, orthogonality gives
`3|S∩S′|+|T∩T′|=2`, so their two-element neighborhoods are disjoint. For two opposite types, writing
`s=|N_A(c)∩N_A(d)|`, `t=|N_B(c)∩N_B(d)|`, the two equality expansions give
`3s+4t=4` and `4s+3t=4`. Thus s=t=4/7, impossible for integers. All ten C events must have the same type,
but at most five pairwise disjoint two-element sets fit in a ten-event context. Contradiction. ∎

**Uniform saturation consequences.** In a fully uniform thirty-event realization, saturated events in one
context all have type (2,4), all have type (4,2), or consist of a single (4,4) event. Indeed two (4,4) events
would require `3(s+t)=8`; a (2,4) event and a (4,4) event would require `6s+3t=8`, also impossible, and the
reflected case is identical. The degree-two events have disjoint neighborhoods on their small side. Four
would have total probability 2/5, contradicting Theorem 3.20's strict four-event bound. Thus each context has
at most three degree-two events in total. These are conditional uniform-probability restrictions.

**Lemma 3.26 (saturated events cover both other contexts).** In a fully uniform thirty-event realization,
let c have saturated degree type (k,l) ∈ {(2,4),(4,2),(4,4)} toward A,B, and put S=N_A(c), T=N_B(c).
Then `N_AB(T)=A\S` and `N_AB(S)=B\T`. In particular its empty rectangle S×T is maximal on both sides.
This holds in every dimension and for complex overlaps.

*Proof.* Write α=k/10, β=l/10, ρ=1−α−β, and positively rephase the state overlaps. Sector equality gives

    g_c = a Σ_{s∈S} g_s + b Σ_{t∈T} g_t − d Σ_{x∈A} g_x,
    a=(1/10)(1/α+1/ρ), b=(1/10)(1/β+1/ρ), d=1/(10ρ).

For x∈A\S, orthogonality to c yields `Σ_{t∈T} ⟨g_x,g_t⟩=d/b=β/(β+ρ)>0`.
Thus x has a neighbour in T. Triangle-freeness forbids neighbours of T in S, proving the first equality.
Exchange A and B, using their equal vector sums, for the second. The outside overlap sums are respectively
(1/2,1/3), (1/3,1/2), and (2/3,2/3) for the three listed types. ∎

The [reflection argument](14-pair-reflection.md) now proves Theorem 3.27 and Corollary 3.28 without
the uniformity assumption. The original proof under that assumption follows.

**Theorem 3.27 (no cubic pair with uniform probabilities, 13 Nov).** In a thirty-event three-context GHZ
realization with every event probability 1/10, the actual nonorthogonality support between any two contexts
cannot be a 3-regular bipartite graph. This holds in **every dimension**, with arbitrary complex overlap
weights and without any graph or vector symmetry assumption.

*Computer-assisted proof.* Fix the putative cubic A–B support. nauty's bicoloured graph generator gives
**1,165** pair supports, including disconnected ones. **494** have identical neighbourhoods in one part and
are excluded by Proposition 3.14. For each of the remaining **671**, a C-event is an empty rectangle S×T of
one of Proposition 3.23's six degree types. Distinct C-events have distinct rectangles by Proposition 3.14.
Select ten rectangles, enforcing the A/B degrees toward C (three or four), the uniform saturation constraints
of Theorem 3.24, the length-three paths of Proposition 3.14, Corollary 3.4's covering bounds, and Lemma 3.26.
Every condition used at this stage holds in all dimensions.

A SAT solver enumerates these choices, learning only graph-bound exact exclusions: **8 independent-set
cuts** (eleven orthogonal events cannot each have probability 1/10) and **275 integer theta-dual certificates**.
Their largest upper bound is `716514154733/250000000000 < 3`. Each of the 671 final formulas is UNSAT,
with its proof independently checked by drat-trim. One initial dimension-19 run used connectivity cuts;
that case was rerun without them and all 72 models received exact theta certificates. The final package uses
**no dimension-specific cuts** and includes the four twin-free disconnected pair cases. Thus the exhaustive
exclusion applies in every dimension. ∎

**Corollary 3.28.** Under these uniform-probability assumptions, at least two of the three actual pair supports
are irregular. Indeed Theorem 3.18 permits two regular pair supports only when at least one is cubic, now
excluded. In particular this rules out the fully regular weighted case, extending Proposition 3.23 beyond its
unweighted Hoffman ansatz.

The catalog, graph-bound certificates, independent SAT audit records and reproduction instructions are in
[`search/uniform30_cubic_results/`](../search/uniform30_cubic_results/) and
[`search/UNIFORM30.md`](../search/UNIFORM30.md). Bulk SAT traces can be regenerated and checked again with
`python search/uniform30_cubic_verify.py search/uniform30_cubic_results --replay --drat /path/to/drat-trim`.
The default verifier rechecks all exact cuts and binds reconstructed formulas to the recorded SAT audits.

This closes **154 of the 8,854 necessary degree-profile classes**, leaving 8,700. Uniform probabilities
alone are still not excluded; the remaining pair supports can be irregular. The global bounds remain
**30 ≤ n_min ≤ 33 and 19 ≤ d_min ≤ 20**.

**Corollary 3.25 (isoclinic closed-Petersen pairs, every dimension).** A thirty-event GHZ realization cannot
have an isoclinic reduced pair whose allowed pair support is `I+P`, with P having Petersen parameters
(10,3,0,1), even with initially nonuniform probabilities.

*Proof:* write `p_i=√c_i`, `q_j=√d_j` and x=u² for the pair cosine. The overlap matrix obeys
`XX†=xI+(1−x)pp†` and `X†X=xI+(1−x)qq†`. The case u=0 gives full nonzero support; u=1 identifies the two
context spans, contradicting triangle-free orthogonality of their projections of a positive-probability
C event. Thus 0<u<1.

In column j, its three off-diagonal allowed rows are mutually nonadjacent in P and intersect only at j.
The row Gram identities force `X_ij=√(1−x)p_i η_j` on these entries, with |η_j|=1. Applying the column Gram
identities to the three off-diagonal columns of row i gives `c_i=√(d_j d_k)` for each of their three pairs.
Their probabilities therefore all equal c_i. The six-regular complement of P is connected, so all A and B
probabilities become 1/10. The entries used here are forced nonzero; allowed diagonal zeros do not affect
the argument. Any three closed P-neighborhoods cover at least eight vertices, by the intersection parameters
(as in Theorem 3.9). Thus `I+P` has no 3×3 zero rectangle, contradicting Theorem 3.24. ∎

`python search/event30_uniform_rectangle.py` checks every saturated-type compatibility case, the optional
strict moment bound, probability-equality propagation and all 120 Petersen neighborhood triples. The main
rectangle proof and Corollary 3.25 are analytic and do not depend on an SDP certificate or a dimension bound.
