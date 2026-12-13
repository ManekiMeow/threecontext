# Smaller three-context GHZ graphs, lower bounds, and the four-context Kochen–Specker problem

Follow-up to *Exploring the boundary of quantum correlations with a time-domain optical processor*
(arXiv:2208.07794; Sci. Adv. 2025). Everything numerical is reproducible from `search/`; every
graph certificate marked **(exact)** is checked in rational arithmetic by `search/verify_all.py`,
`search/minimal37.py`, `search/dualcert.py`, or the standalone certificate checkers specified below. Section 2.1 gives
an analytic projection bound, with symbolic checks in `search/projection_bound.py`; Sections 2.2–2.3 classify and
exclude several cases in dimension 19. Section 1.10 exhausts a balanced incidence-construction family.
Section 3.15 has a solver-independent combinatorial certificate rejecting the historical four-context skeleton.

Notation (following Theorem 1 of the paper). `H` is the graph whose vertices are the events and
whose edges join **non-orthogonal** pairs. In the paper's figure this is the Perkel graph. The
exclusivity graph is `G = complement(H)`. A three-context GHZ paradox is the same thing as a graph
`H` with

* `H` triangle-free (`alpha(G) = 2`),
* `H` 3-colourable (`chi(H) = 3`; the colour classes are the contexts),
* `theta(complement(H)) = 3`.

Because `theta(Hbar) <= chi(H) = 3`, only the inequality `theta(Hbar) >= 3` needs a certificate.

**Scope of this file.** §1–2: three-context GHZ graphs (smaller examples than Perkel, lower bounds). §3: KS sets
covered by four cliques (four contexts). The separate question of the **smallest KS set in dimension 3** has moved to
[ManekiMeow/ks3d](https://github.com/ManekiMeow/ks3d/blob/main/RESULTS.md) (private).
The [public snapshot][ks-bounds] gives reported bounds of [25, 31] for real rays and [24, 31] for complex rays.
[Section 7][ks-spectra] explains why the spectral methods of §2 below cannot detect the 3D KS property
and how the contradiction first shows at algebraic degree 4.

[ks-bounds]: https://github.com/ManekiMeow/threecontext/blob/50e43b8e33d8c429e3feaa0aff28e5fcb3a2bf59/ks3d/RESULTS.md
[ks-spectra]: https://github.com/ManekiMeow/threecontext/blob/50e43b8e33d8c429e3feaa0aff28e5fcb3a2bf59/ks3d/RESULTS.md#7-graph-spectra-and-the-minimum-october-27-2026

## Summary

| question | result |
|---|---|
| (1) smaller graph than Perkel (57 vertices) | **33 vertices, dimension 20** (exact, new; Section 1.7): H33, built from the affine plane AG(2,3), with the 9 points as one context and two copies of the 12 lines as the other two. Its realization is unique and has dimension 20, the smallest known. It was found from the equality case of Theorem 5, not by search. It is the smallest member of a family built from affine planes and nets (Section 1.8), and the operator lift of the qutrit Hesse configuration (Section 1.9). Previous record: **36 vertices** (exact), an 8-regular, vertex-transitive tri-Cayley graph over Z2×Z6 with integer spectrum {8, 2^16, 0^9, −4^10}. It is certified by the **unweighted** Hoffman bound and has a real realization in dimension 26 in which every overlap is ±1/4 and every event has probability 1/12. Also found: a 37-vertex graph that has realizations of rank 32 (and approximately 24), and a 39-vertex graph over Z13. See Section 1.6 on dimensions. |
| (2) minimality | **n_min ∈ [30, 33] and d_min ∈ [19, 20]** (exact proofs, Sections 2–2.3). Every three-context GHZ graph has at least 30 vertices (Corollary 6). The projection bound **n ≤ 2d − 7** (Corollary 30, from the three-projection trace inequality, Lemma 29) rules out dimension 18. Its equality case rules out 31 events in dimension 19 (Theorem 31), so **dimension 19 requires exactly 30 positive-probability events, in contexts (10,10,10)**. No event has probability exactly 1/9. **The rotated-tail shape is now excluded (Theorem 35), and so are all pairwise-isoclinic reduced context triples (Theorem 36).** Only the generic case with at least one non-isoclinic pair remains. Section 2.5 (route 1) shows that the triple splits into two-dimensional blocks whenever E² commutes with the three projections, and that a uniform-probability realization of this aligned kind needs a four-element neighbourhood. It also certifies exactly that no 30-event support invariant under Z10, D5, A5, S5, F20 or Z2⁴⋊Z5 has ϑ = 3, in any dimension. **Section 2.6 (Theorem 67) excludes every 30-event GHZ graph whose context-preserving automorphism group is transitive on some context**, in any dimension. The remaining symmetric candidates must be intransitive on every context. **Theorem 75 now also excludes the complete C5-double family (two 5-cycles per context)**, without assuming uniform probabilities or symmetric realizing vectors. In every dimension each event's deviation from the rigid H33-type overlaps is capped entrywise (Lemma 59), which forces near-covering of each context (Corollary 40). H33's dimension minimality is not yet proved. Every event has probability ≤ 1/9 (Lemma 3). A context with exactly 9 events forces at least 12 in each other context and dimension ≥ 20 (Theorem 5); H33 is the only equality case. Two events of probability exactly 1/9 in one context force ≥ 11 events in each other context, and three force ≥ 12 (Theorem 21). For contexts (10,10,10), (10,10,11) or (10,10,12), no event has probability 1/9 at all (Corollary 32). H33 attains both n = 2d − 7 and d = max_k |I_k| + 8. **Upper bounds on d (Section 2.7):** a strict vector 3-colouring of rank r forces d ≤ N − r (complementary slackness). This is exact on all 21 GHZ graphs from our searches and constructions, but not on every GHZ graph: Perkel plus eight unusable edges has largest dimension 37 and colouring rank 4. It reproves d = 20 for every realization of H33, real or complex, and a dimension-19 support must have α ≤ 13. The 33-, 36- and 37-vertex graphs are vertex-critical (exact). The symmetric families searched contain nothing below 36: tri-Cayley graphs over all groups of order ≤ 12, and all Cayley graphs of order 30 and 33. A bounded search of the four size partitions below 33 (Section 2.1) found nothing either. **All ten balanced linear-incidence generalizations of H33 are excluded in every dimension by exact theta certificates (Theorem 38, Section 1.10); regular unweighted Hoffman constructions on 30 events are also impossible (Proposition 37).** **With uniform probabilities, Theorem 77 now excludes any cubic pair support even with free complex weights; at least two pair supports must be irregular. Uniform probabilities alone remain open.** H33 is not vertex-transitive and its contexts have unequal sizes. Lemma 29 to Theorem 31 and §3.15 come from the branch `research/ghz-gaps-four-context` (4 Nov) and were checked here. |
| (3) four-context KS set | Not found. Sufficient criterion: four orthonormal bases whose non-orthogonality graph is K4-free. Consequences in that setting: every ray is non-orthogonal to at least 30 rays in the other bases, and the dimension must be at least 19 (Corollary 30; the GHZ bound can never give more than 20, the dimension of H33). In dimension 19 the graph would be 76-vertex and 30-regular, with 10 neighbours per other basis (Theorem 31, §3.15). The K4-free case is the only one in which this bound applies. Numerical searches found nothing. **Reductions (Section 3.7):** rays outside every basis are redundant, so the problem is exactly "four disjoint orthonormal bases with a KS union". Only internal bases meeting ≥ 3 of the four can block a K4. A symmetry group transitive on all four bases forces the K4-free case. Four Pauli eigenbases are never KS. In the K4-free case every cross overlap is at most 1/3. **Computer-assisted: no example exists in d ≤ 5, so d ≥ 6** (Section 3.8, Theorem 15). **The orthogonality graph is never strongly regular, and a vertex-transitive one forces the K4-free case** (Section 3.10). **H33 cannot be used in the K4-free route** (two of its contexts have overlap 1/2 > 1/3; Theorem 19). Attempts to build a KS set on H33 in d = 20 all fail, and the structure behind this (four 5-dimensional class blocks, a duality W, a 10000-ray orbit of GHZ states) is in Section 3.11. **Symmetric families (Section 3.12, computer-assisted):** Cayley skeletons over Z_p that are invariant under the e-th powers are empty for 56 pairs (p, e) with p ≤ 151, including every e = 2, 3. **Multiplier families (Sections 3.12–3.13):**
* e = 2 and e = 3 give no example for any p (Theorem 24, Corollary 26).
* e = 4 gives exactly ten skeletons passing every necessary condition we have (Theorem 28; p = 97 to 457, 388 to 1828 rays).
* e = 5 gives 19 and e = 6 at least 111.

Whether these conditions (K4-free, ϑ = 3 at every ray, ϑ(G) = 4, the flat spectral signature) are sufficient is exactly the open realizability question. No realization was found numerically, but the searches are only weak evidence (Section 3.14). Flat realizations are excluded for p = 97 by a counting proof (Proposition 27). **KS-uncolourable skeletons without a realization exist** (Section 3.14, exact certificates): the 16-ray Shrikhande pattern; a d = 41 skeleton satisfying every combinatorial condition; and a d = 137 skeleton in the zoo's family that passes the local GHZ test at three of its four bases. More certified non-realizable skeletons (the historical d = 6 SAT model, Shrikhande blow-ups up to d = 20) are in Section 3.15. **Proposition 74 (§3.15)** turns the duality of Proposition 68 into a global rank test: a realizable skeleton's ϑ-optimal face must contain a point of rank ≥ 2d − c_kl (the Gram matrix of the projectors). All 20 multiplier candidates pass it. In d = 19, Theorem 67 also forbids ray stabilisers that are transitive on a neighbour set. A moment relaxation that couples the neighbourhoods of different rays is strictly feasible for p = 97 (§3.16), so it does not exclude that candidate either. The path forward is in Sections 3.8 and 3.14. |

---

## 1. Smaller examples

### 1.1 Tri-Cayley graphs

For a group Γ and subsets S0, S1, S2 ⊂ Γ, let `T(Γ; S0, S1, S2)` be the graph with vertex set `Z3 × Γ`, where
`(a, g) ~ (a+1, g·s)` for every `s ∈ S_a`.

* It is 3-partite, and the classes `a = 0, 1, 2` are the three contexts.
* It is triangle-free iff `e ∉ S0·S1·S2`.
* Γ acts by automorphisms. For abelian Γ the Lovász SDP splits into |Γ| Hermitian 3×3 blocks (`search/ftheta.py`).
* The Perkel graph is `T(Z19; S, 7S, 49S)` with `|S| = 3`.

**Uniform weights.** If each `|S_a| = 3`, the optimal weights are forced to be uniform. A full scan (`search/tricayley333.py`)
shows that **q = 19 is the smallest cyclic group that works**. So the Perkel graph is the smallest 6-regular member of
this family, and smaller examples need larger connection sets.

**Complete scans** (all connection-set sizes, all S up to symmetry, exact SDP):

* Γ = Z_q with q ≤ 12: **nothing** (`search/fsall.log`).
* Γ = Z3², D5, Z2×Z6, D6, A4, Dic3 (all non-cyclic groups of order 9–12): exactly **one** graph up to isomorphism (`search/groups.log`). It appears both over
  Z2×Z6 and over Dic3, and it is H36 below.
* Γ = Z13: two graphs (39 vertices). Γ = Z14: several (42 vertices).

**Vertex-transitive graphs below 36.** If H is vertex-transitive, then `θ(H̄) ≤ χ_f(H) = n/α(H)`. Also `α ≥ n/3` because H is
3-colourable. So `α = n/3`, which forces `3 | n` and `deg ≤ α = n/3` (neighbourhoods are independent). Moreover
`θ(H) = n/θ(H̄) = n/3` forces `λ_min(A) ≤ −k/2` (Hoffman). Combined with Theorem 2 (n ≥ 28), the only VT orders below 36
are 30 and 33. An exhaustive scan of **all** triangle-free Cayley graphs on Z30, D15, Z3×D5, Z5×S3 and Z33
(`search/cayley_vt.py`, `search/cayvt.log`; best θ = 2.839) finds nothing. So **H36 is the smallest Cayley-graph
example**. Non-Cayley vertex-transitive graphs of order 30 and 33 were not checked.

### 1.2 The 36-vertex graph (previous record)

Let `H36 = T(Z2×Z6; S0, S1, S2)`, where elements of Z2×Z6 are written as pairs (a, z), and

    S0 = S1 = {(0,0), (0,3), (0,4), (1,4)},   S2 = {(0,1), (1,0), (1,1), (1,3)}.

* 36 vertices with contexts of size 12, 12, 12. 144 edges, 8-regular (4 neighbours in each other context).
  Triangle-free, girth 4, diameter 3. Every vertex has a unique vertex at distance 3.
* Adjacency spectrum: `8^1, 2^16, 0^9, −4^10`. Since `λ_min = −4 = −k/2`, Hoffman's bound gives
  `θ(H̄) ≥ 1 − 8/(−4) = 3` **(exact; the certificate is the 0/1 adjacency matrix)**.
* **Quantum realization.** Take the Gram matrix `I + A/4` (PSD of rank 36 − 10 = **26**). It is the only one (Section 1.6). The state ψ is the normalized
  sum of the vectors of any one context. Then every event has probability exactly 1/12, every non-orthogonal pair has
  overlap 1/4, and each context sums to 1.
* **(exact)** It is vertex-critical: by vertex-transitivity one deletion suffices, and a rational dual certificate gives
  `θ(complement(H36 − v)) ≤ 2.959`.
* Quantum–classical ratio 3/2, as for every three-context GHZ graph.

### 1.3 The 37-vertex graph (smallest dimension found: 24)

Let `H37 = T(Z13; {0,1,3,9}, {0,1,4}, {1,2,5,7})` with the vertices `(0,5)` and `(2,11)` removed.

* Contexts of size 12, 13, 12. 129 edges, degrees 6/7/8, triangle-free.
* **(exact)** `θ = 3`, via the rational certificate `search/shr_q13_1_0139_014_1257_cert.json`. This gives weights
  `c_i > 0` and `Y_ij` on edges with `B = Y + diag(c)` PSD, `B_ij = 0` on non-edges, and `sum(B)/tr(B) = 3`.
  The event probabilities are `c_i`.
* **(exact)** It is vertex-critical: every one-vertex deletion has `θ ≤ 2.9857` (`search/minimal37.py`).
* Unlike Perkel and H36, its optimal Gram matrix is **not unique** (Section 1.6). Walking inside the optimal face
  reaches an extreme point of rank **32** (non-edge residual 1e-10). A gradient search gives an approximate rank-**24**
  realization (orthogonality residual 3e-6, context sums 0.99997), which is not certified.

### 1.4 The 39-vertex graph over Z13

`T(Z13; {0,1,3,9}, {0,1,10}, {1,6,8})` has 130 edges and degrees 6/7.

* Certificate **(exact)**: `W = 1/4 A_{01} + 1/3 A_{12} + 1/3 A_{20}`. Every vertex has W-weight exactly 1 into each
  other class, so `W1 = 2·1`.
* `W + I ⪰ 0`, with spectrum of W equal to `2, 0.714^12, 0.244^12, −0.958^12, −1^2`. Hence `θ(H̄) ≥ 1 + 2/1 = 3`.
* All 39 events have probability 1/13. Deleting any edge orbit destroys the paradox.

### 1.5 Local search

* Randomized vertex deletion from all tri-Cayley hits never went below 36 or 37.
* Annealing over edge-maximal tripartite triangle-free graphs on 36 vertices (starting near H37) reached θ = 2.989 at
  best.

### 1.6 Is the realization dimension determined by the graph?

Any realization (vectors g_i, state ψ) gives an optimal point `B_ij = <ψ|g_i><g_i|g_j><g_j|ψ>/3` of the Lovász SDP.
Here rank B = dimension. The graph fixes only the **zero pattern** of B (zeros on non-edges). The edge entries and the
weights are free, subject to B ⪰ 0, tr B = 1, sum B = 3. So the dimension is fixed by the graph only when this optimal
face is a single point. In general the realizations form a face whose points have different ranks. The Cholesky rank
of the solver output is the **maximum** rank on that face, not the minimum.

`search/face2.py` computes the face around the interior-point optimum B₀, i.e. the affine space of `U M Uᵀ` with
`range U = range B₀` satisfying the constraints. It then walks to extreme points (numerical, tolerance 1e-7):

| graph | max rank (solver/Cholesky) | face dimension | lowest rank found |
|---|---|---|---|
| Perkel (57) | 37 | **0**, so the Gram matrix is unique | 37 |
| H36 | 26 | **0**, so it is unique: `I + A/4` | 26 |
| H37 | 35 | 92 | 32 at an extreme point; about 24 approximately |
| H33 | 20 | **0** (Theorem 5, step 6), so it is unique | 20 |

So for Perkel the answer to the paper's open question ("we do not know if a lower-dimensional realization exists")
is no among real realizations. **37 is forced**, because the optimal Gram matrix is unique, as expected for an
edge-transitive graph where symmetrization loses nothing. The same holds for H36 with 26. Complex realizations were
not analysed: a complex Gram matrix could add antisymmetric imaginary parts on edges. For H33 the uniqueness proof
(Theorem 5) covers complex realizations as well: 20 is forced.

### 1.7 The 33-vertex graph H33 from the affine plane AG(2,3) (new record)

This graph came out of the equality case of Theorem 5 (Section 2), not out of a search.

* **Contexts.** A = the 9 points of AG(2,3) = Z3². B and C = two copies of its 12 lines.
* **Edges (non-orthogonal pairs).** A point and a line (in B or in C) are adjacent iff the point lies on the line. A
  line b ∈ B and a line c ∈ C are adjacent iff they are distinct and parallel. That gives 96 edges, with degree 8 for
  points and 5 for lines.
* **Triangle-free.** A triangle would need a point on two parallel lines.
* **Realization (exact).** The Gram matrix has 1/√12 on point–line edges, 1/2 on line–line edges and 0 on non-edges.
  * Its spectrum is `3^1, 2^3, (3/2)^16, 0^13`, so it is PSD of rank **20**. The check uses the rational matrix
    `D⁻¹GD` and the identity `K(K − 3/2)(K − 2)(K − 3) = 0`.
  * The state is ψ = (1/3)Σ_A g_a = (1/√12)Σ_B g_b = (1/√12)Σ_C g_c.
  * Every point has probability 1/9 and every line 1/12, so each context sums to 1 and `θ(H̄33) = 3`.
* **Unique realization.** By Theorem 5 the realization is unique up to unitaries, so dimension 20 is forced. For
  comparison: H36 needs 26, Perkel 37, and H37's approximate 24 is not certified.
* **Vertex-critical and edge-critical (exact).**
  * Deleting a vertex leaves a proper 3-colouring with a class of at most 9 vertices, out of only 32. By Lemma 3 and
    Theorem 5 that is impossible.
  * Deleting a point–line edge violates step 3 of Theorem 5. Deleting a line–line edge violates step 6.
* **3-colourings.** Every proper 3-colouring has the 9 points as one class; the 16 colourings with a fixed colour for one
  point all have this shape. Every vertex sees both other colours in each colouring, as the rigidity argument of
  Section 2 requires.
* **Why the earlier searches missed it.** The contexts have unequal sizes (9, 12, 12) and the graph is not regular,
  so it lies outside the tri-Cayley and Cayley families of Section 1.1.
* Files: `search/h33.py` (exact verification, including the uniqueness step), `search/h33.log`, `search/h33.g6`.

### 1.8 A family: GHZ graphs from affine planes and nets (new)

H33 is the first member of an infinite family (`search/affine_ghz.py`, log `search/affine_ghz.log`).

* **Construction.** Take a net of order q with r parallel classes: q² points and rq lines, r ≤ q + 1, and r = q + 1 is
  the affine plane. The graph H(q, r) has three contexts:
  * A = the points; B and C = two copies of the lines;
  * a point and a line are adjacent iff incident; a B-line and a C-line are adjacent iff they are distinct and parallel.
* **The paradox is the parallel postulate.** A noncontextual assignment would be a point on two distinct parallel
  lines. So H(q, r) is triangle-free.
* **Realization.** Expanding ψ in each context forces the probabilities 1/q² (points) and 1/(rq) (lines), and the
  overlaps 1/√(rq) (incidences) and 1/(q − 1) (parallel pairs).
  * This Gram matrix is PSD, i.e. a GHZ realization, **iff r(q − 2) ≥ 2(q − 1)**.
  * The dimension is r + (q − 1)(2r + q + 1), minus r(q − 1) in the equality case.
* **Members:**

  | (q, r) | n | contexts | dimension |
  |---|---|---|---|
  | (3, 4) | **33** | 9, 12, 12 | **20** (H33) |
  | (4, 3) | 40 | 16, 12, 12 | 27 |
  | (4, 4) | 48 | 16, 16, 16 | 43 |
  | (5, 3) | 55 | 25, 15, 15 | 51 |
  | (4, 5) | 56 | 16, 20, 20 | 50 |
  | (5, 6) | 85 | 25, 30, 30 | 78 |

* **Failures, consistent with §2.** (2, 3) fails, because its points would have probability 1/4 > 1/9 (Lemma 3). (3, 3)
  fails too; it has 27 vertices, and Theorem 2 excludes 27.
* **Minimality within the family.** Only the two equality cases, (3, 4) and (4, 3), drop in dimension. H33 is the
  smallest member, since q = 3 needs all four classes and q ≥ 4 gives n ≥ 40.

### 1.9 Is there a link with the 3D KS problem? (new)

The two minimum problems have similar numbers. KS sets in ℝ³ need between 25 and 31 rays ([bounds][ks-bounds]), and
three-context GHZ graphs between 30 and 33 events. The numbers measure different things, and there is no reduction
either way.

* **Dimension separates them.**
  * A GHZ realization needs dimension ≥ 18 and contexts of ≥ 9 events (§2).
  * So no ray set in ℂ³ contains a three-context GHZ paradox, and no GHZ graph is realizable in ℂ³.
  * In particular, the Xu–Chen–Gühne reduction of a 3D KS set at a ray (§3.2) always yields all-versus-nothing proofs
    with many contexts of 2–3 rays, never three contexts.
* **"33 = 33" is a coincidence.** Peres's 33 rays in ℝ³ also split 9 + 12 + 12: the rays with entries in {0, ±1}, and
  two families of 12 with √2. But the 9 rays are orthogonal to 0 or 4 rays of one family and 0 or 2 of the other. An
  affine plane would need 4 and 4 for every point.

**The genuine link is with qutrit geometry (complex dimension 3), exact; `qutrit_picture` in `search/affine_ghz.py`.**
* **H33 inside qutrit operator space.** The 9 points of H33 span S₁, which is the operator space M₃(ℂ). The dictionary
  is:
  * **points:** the qutrit phase-point operators A_a/√3, where A_a = I − 2|f_a⟩⟨f_a| and the f_a form the Hesse SIC;
  * **lines:** the S₁-parts of the lines are the 12 MUB projectors P_ℓ/2;
  * **state:** ψ = I/√3, the maximally mixed qutrit state.
* **Orthogonality flips.** In ℂ³ the Hesse configuration has ⟨f_a|m_ℓ⟩ = 0 iff a ∈ ℓ. This is the orthogonality
  pattern of the 21-ray state-independent contextuality set of Bengtsson, Blanchfield and Cabello (arXiv:1109.6514).
  In operator space it becomes tr(A_a P_ℓ) = 1 iff a ∈ ℓ: incidence turns into *non*-orthogonality.
* **From inequality to paradox.** Those 21 rays are not a KS set: the SIC rays lie in no basis, so they can be coloured
  0. Lifting them, plus 11 extra dimensions that make each copy of the lines orthonormal, turns the same incidence
  structure into the smallest known all-versus-nothing paradox with three contexts.
* **Other dimensions.** The same dictionary holds for H(q, q + 1) with the phase space of a q-level system (checked for
  q = 3, 5, 7).
* **Why the 3 of "three contexts" selects the qutrit.**
  * Lemma 3's bound c ≤ 1/9 is a three-context bound. It excludes the qubit plane (points of probability 1/4).
  * Theorem 5 forces a context of exactly 9 events to be AG(2,3), the qutrit phase space.
  * So among phase-space constructions the qutrit is the smallest one with three contexts.

Conclusion: no structural link between the two minimum problems was found, and none is forced. The real 3D KS sets
(Conway–Kochen 31, Peres and Schütte 33) have cubic and octahedral structure, unrelated to the affine plane. The shared
"3" is the qutrit's: it connects H33 with qutrit state-independent contextuality (Bengtsson–Blanchfield–Cabello,
Yu–Oh type), not with the minimum KS set in ℝ³.

The methods do not transfer either ([3D KS results, §7][ks-spectra]). Here the classical contradiction is free (H is
triangle-free) and the hard part is quantum realizability, which is what spectra measure. In 3D KS the roles are
reversed: every spectral or degree-≤3 algebraic bound is satisfied by the rays themselves.

### 1.10 Testing a balanced incidence construction on thirty events (new, 4 Nov)

A natural way to seek (10,10,10) is to replace H33's affine plane by a **linear 10₃ configuration**: ten points,
ten three-point lines, three lines through each point, and at most one line through any pair of points.
Let A be the points and B,C two copies of its lines. Join points to incident lines and B-lines to disjoint C-lines.
The resulting H has 30 vertices, is triangle-free and 6-regular, with three neighbours per other context.

**Theorem 38 (computer-assisted, exact certificates).** Every graph in this family satisfies
**θ(complement(H)) ≤ 11/4 < 3**. None is a three-context GHZ graph in any dimension, over ℝ or ℂ, regardless of
probabilities or overlap weights. Here B and C must be copies of the **same** labelled line system.

*Exhaustive reduction and certificate.*

1. Each point is collinear with six others. Its three noncollinear points form its neighbourhood in a simple cubic
   **leave graph** L on ten vertices. The ten lines decompose the edges of `K₁₀ − L` into triangles. Conversely every
   such decomposition gives a linear 10₃ configuration.
2. Enumerate all cubic L by filling the missing neighbours of one unfinished vertex at a time. Isomorphic partial
   graphs have the same completion classes, so exact isomorphism permits safe deduplication. This gives **21** cubic
   graphs (19 connected, two disconnected), without importing a catalogue. Graph hashes select comparison buckets;
   they never decide isomorphism.
3. Enumerating triangle exact covers of their complements gives **20** decompositions and **10** incidence-isomorphism
   classes. For each resulting H, store a rational symmetric matrix D with D_ii = 1 and D_ij = 1 on edges of H.
   Exact elimination verifies `(11/4)I − D ≻ 0`. The Lovász dual therefore gives the claimed bound.

The largest numerical theta value among the ten classes is approximately 2.744732, but the theorem uses only the
rational certificates and the finite enumeration. An independent audit used a different partial-graph completion
order, a SAT exact-cover encoding, and integer Bareiss determinants; it reproduced all 21 leaves and 20 covers and
verified all 300 leading principal minors across the ten certificates.

```sh
python search/construction30_configurations.py verify
python search/construction30_configurations_audit.py
```

This regenerates the complete classification, checks coverage by the saved representatives, and verifies all
rational duals. The first checker needs NetworkX; the independent audit also needs python-sat. Neither uses an SDP
solver. Data: `search/construction30_configurations_certificates.json`.
The `generate` mode additionally needs CVXPY/Clarabel to regenerate the rational witnesses.

**Scope.** This is stronger than excluding the constant-overlap Gram matrix `I+A/3`: it excludes every quantum
realization of these ten graphs. It does not exclude choosing **different** linear configurations for B and C on the
same point set, or arbitrary (10,10,10) graphs. Those are separate construction targets.

**Different B,C line systems (bounded construction search).** `search/construction30_mixed.py` independently
chooses the two incidence types and varies their relative point labelling, retaining every allowed disjoint-line
edge. Twenty runs, covering all ten B-types with two seeds each, made 1400 mutations. The best numerical theta
was **2.841082702**, with a saved exact upper bound **713/250 = 2.852** for that graph. All twenty saved best graphs
have rational dual certificates below 3. This is not an exhaustive exclusion of the mixed-line family.

```sh
python search/construction30_mixed.py verify
```

Verification needs only standard Python and excludes the saved graphs without assumptions on their event
probabilities or realization dimension.

**Allowing repeated point pairs (bounded construction search).** A further extension drops linearity: B and C each
still have ten distinct three-point lines and three lines through every point, but two lines may share two points.
Starting from the best mixed-linear graph, `search/construction30_nonlinear.py` made 1200 degree-preserving incidence
switch proposals over four seeds (344 accepted, 1167 SDP evaluations including the shared starting graph).
It found no improvement; all four saved best graphs remain the starting graph, with exact theta upper bound 713/250.
The nonlinear family is not exhausted or excluded. Its saved certificates can be checked with
`python search/construction30_nonlinear.py verify`.

Requiring distinct lines loses no 30-event GHZ example in this construction. Duplicate lines within B or C would
be nonadjacent vertices with identical neighbourhoods. In a primal theta Gram representation, replace their two
orthogonal vectors by their sum. This preserves positivity, trace, objective and every prescribed zero, producing
a triangle-free, three-colourable graph on 29 events with theta 3, contrary to Corollary 6.

**Weak-symmetry construction campaign (4–5 Nov, in progress).** The next search allows eleven C₂, C₃ and C₅
actions with several orbits or fixed points, and a separate unrestricted asymmetric population search. Event
probabilities and overlap weights are free. Exact recoloring witnesses, disconnected supports and false twins
prune candidates; pair perfect matchings are now required globally by Theorem 52, while pair connectivity
remains a separate dimension-19 restriction. A first
asymmetric seed with numerical θ ≈ 2.9122785 is already excluded by an explicit proper coloring of sizes
(9,10,11), and is retained only as a mutation seed. No new realization or global exclusion is claimed.
See [`search/OVERNIGHT30.md`](search/OVERNIGHT30.md) for the deadline, checkpoint branches and continuation
procedure, and [`search/overnight30_obstructions.md`](search/overnight30_obstructions.md) for the screening proofs.
The saved graphs encode the allowed nonzero-overlap support H. The numerical theta scores and certificates
in this campaign concern its exclusivity complement, `θ(complement(H))`; a GHZ realization requires value three.

**Proposition 39 (event contraction and a weak involution).** In a thirty-event GHZ support graph, every two
vertices in the same context are endpoints of a length-three path whose internal vertices lie in the other two
contexts. More generally, no nontrivial identification of vertices within contexts can have a triangle-free
quotient. Each pair-support adjacency matrix therefore has distinct rows and columns, and the group of
automorphisms preserving each context acts faithfully on each context. If an automorphism exchanges exactly one pair
in each context and fixes all other vertices, its six moved vertices must induce a **six-cycle**.

*Proof:* use the state-weighted vectors `f_i = √c_i g_i`, whose sum in each context is ψ. Replace each identified
group by the sum of its vectors. Within-context orthogonality preserves both the total squared norm and the
context sums, and an absent quotient edge still imposes orthogonality. Thus a triangle-free quotient would be
a GHZ graph on fewer than thirty vertices, contrary to Corollary 6. Identifying just u,v can create a triangle
only from a path `u–b–c–v` through the other contexts, proving the first assertion.

If u,v have identical neighborhoods in either other context, either orientation of such a path would close an
original triangle. This proves the row/column assertion. An automorphism fixing one context pointwise gives each
vertex and its image the same neighbors there, so distinctness forces it to fix every vertex.

For the stated involution, apply that assertion to each exchanged pair. Neither internal path vertex can be
fixed: invariance would then give an original triangle. Hence all three blocks between the moved pairs are
nonempty. Each invariant block is a matching or K₂,₂. A K₂,₂ block, together with the other two nonempty blocks,
would contain a triangle. All three blocks are therefore matchings; their union is a six-cycle or two triangles,
and triangle-freeness leaves only the six-cycle. ∎

**Corollary 40 (orbit-counting obstruction, strengthened at 22:00).** Let K be a group of automorphisms preserving
each context of a thirty-event GHZ graph. If K has r orbits on context A, then it fixes at most **2ʳ−2** vertices
in any other context B. More generally, B embeds equivariantly into the nonempty proper subsets of A.
In particular, no such graph admits a C₅ action with orbit decompositions **(5,5), (5,1,1,1,1,1),
(5,1,1,1,1,1)** (`c5_mixed`), in any dimension.

*Proof:* every event has a neighbor in each other context. Its A-neighborhood cannot equal all of A: a neighbor
in the third context would then miss A entirely by triangle-freeness. The neighborhood map is therefore an
equivariant map into nonempty proper subsets, and Proposition 39 makes it injective. A K-fixed vertex has a
neighborhood that is a union of K-orbits, with only 2ʳ−2 nonempty proper choices. The stated C₅ action would
give five fixed B-vertices but only two such neighborhoods. ∎

For cyclic actions, the stronger equivariant injection also compares the numbers of subset orbits of each
length. Exhausting the 42 cycle partitions of ten vertices leaves exactly four forbidden ordered type pairs
among pairs of equal permutation order: `(10) → (5,2,2,1)`, `(10) → (5,2,1,1,1)`,
`(6,4) → (4,3,1,1,1)`, and `(5,5) → (5,1,1,1,1,1)`. This enumerates obstructions from this particular
neighborhood-injection test, not all impossible symmetry types.

**Proposition 41 (one moving cycle per context).** Suppose an automorphism has exactly one p-cycle in each
context and fixes the other vertices, where p is prime. Write the three cyclic moving-to-moving support sets
as `S_AB,S_BC,S_CA ⊂ Z_p`, with the directions A→B→C→A, and put `T = S_AB+S_BC+S_CA`.
Then `0 ∉ T` and `T ∪ (−T) = Z_p \ {0}`. For p = 3, the nine moved vertices induce either C₉ or K₃,₃ with a
perfect matching subdivided. For p = 5, the three blocks cannot all be single matchings.

*Proof:* distinct rows and columns require each moving block to be nonempty and proper, since fixed vertices
cannot distinguish members of a moving orbit. A triangle corresponds precisely to a zero sum in T. A
length-three path joining two vertices in the same moving orbit cannot use a fixed internal vertex, since
invariance would close an original triangle. Its displacement is therefore in T or −T, proving the coverage
condition by Proposition 39. For p = 3, two blocks of size two already force a triangle with any nonempty
third block. Three single matchings give C₉; block sizes (2,1,1) give the subdivided-matching graph. For p = 5,
three single matchings give only two possible nonzero displacements, whereas all four are required. ∎

The standard-library checker `python search/event30_orbits.py` verifies the cycle-type enumeration and all
moving-block patterns for p = 2,3,5. For p = 5, it rejects 250 of the 1725 triangle-free labeled moving patterns
by the displacement test. The remaining 1475 patterns are not claimed to extend to GHZ graphs.

**Theorem 42 (large-orbit obstruction).** A thirty-event GHZ graph has no group of automorphisms preserving
each context whose orbit pattern in every context is `(m,1,...,1)`, for **m = 7, 8 or 9**. The group need not
be cyclic, and the realization need not inherit its symmetry. Consequently the group of context-preserving
automorphisms has no element of order 7 or 9, and its order is not divisible by 7.

*Proof:* all event probabilities satisfy `0 < c_i < 1/9` (Corollary 32). The pointwise Cauchy–Schwarz inequality
gives, for neighborhood probability α in one other context,

    c_i ≤ h(α) := α(1−α)/(1+3α).

Indeed the other two terms have total denominator mass 1−α and reciprocal sum at least `4/(1−α)`.
The function h increases up to α = 1/3 and decreases thereafter. A fixed vertex sees either all or none of
each moving orbit; no averaging of a Gram matrix is used.

* **m = 7.** Moving-orbit mass exceeds 2/3, so a fixed vertex touching one has probability below
  `h(2/3) = 2/27`. The three fixed vertices in each context have total probability greater than 2/9, so at least
  one is *heavy*, with probability greater than 2/27. Heavy vertices see only fixed vertices and need at least
  two neighbors in each other fixed triple: a singleton neighborhood has mass below 1/9 and
  `h(1/9) = 2/27`. Heavy vertices in different contexts cannot be adjacent, since their two-neighbor sets in
  the third fixed triple intersect. There is therefore exactly one heavy vertex per context; two in one context
  would leave a heavy vertex elsewhere at most one eligible neighbor. Its two neighborhood masses are each
  at most 4/27. The pointwise bound is increasing in both masses on this rectangle (the residual is at least
  19/27), so its probability is at most `1/(27/4+27/4+27/19) = 38/567 < 2/27`, a contradiction.
* **m = 8.** The fixed pair in each context has mass greater than 1/9, so it contains a heavy vertex of
  probability greater than 1/18. Touching a moving orbit bounds a fixed probability below
  `h(7/9) = 7/135 < 1/18`. Each heavy vertex thus sees only fixed vertices, and must see a heavy vertex in each
  other context: a sole nonheavy neighbor bounds its probability by `h(1/18) = 17/378 < 1/18`. A triangle-free
  tripartite graph with at most two vertices per part and a neighbor of each other color at every vertex must
  have two vertices in every part; a singleton part would force a triangle. All six fixed vertices are therefore
  heavy and have no moving neighbors. The support is disconnected, contrary to the thirty-event lower bound.
* **m = 9.** A fixed vertex's neighborhood in another context is either its moving orbit or its fixed singleton:
  it is an invariant nonempty proper subset. Moving-to-moving blocks are nonempty by Proposition 39, so no
  fixed vertex can touch both other moving orbits. The three fixed vertices consequently induce a triangle-free
  graph of minimum degree one, hence a path. Write its center as a and endpoints as b,c. Vertex b has
  neighborhood masses `c_a` and `1−c_c`, so its positive residual mass gives `c_a < c_c`. But c has a singleton
  neighborhood `{a}`, giving `c_c ≤ h(c_a) < c_a`, a contradiction.

Faithfulness on each context (Proposition 39) forces an order-7 or order-9 element to have the corresponding
orbit pattern on all three ten-vertex contexts. Cauchy's theorem then excludes a group order divisible by 7. ∎

**Theorem 43 (pair-component bridge constraints).** Let (X,Y) be a component of the support between two
contexts, and let W consist of third-context vertices with neighbors in both X and Y. In any positive-event
GHZ realization,

    c(X) = c(Y) ≤ c(W).

Every third-context event must bridge at least one such component. No pair-support component can be a complete
bipartite graph. On thirty events, necessarily `|W| ≥ max(|X|,|Y|)`.

*Proof:* put `x = Σ_X √c_i g_i`, `y = Σ_Y √c_j g_j`. The equality of the full context sums gives
`x−y = −(Σ_{A\X} √c_i g_i − Σ_{B\Y} √c_j g_j)`. Pair-component orthogonality makes the two sides orthogonal,
so x = y = v. Thus `m := ||v||² = c(X) = c(Y) > 0` and `⟨ψ,v⟩ = m`. Every third-context vector outside W
is orthogonal to v, because it misses X or Y. Projection onto the third context, followed by Cauchy–Schwarz,
gives `m² ≤ c(W)||Π_C v||² ≤ c(W)m`. This does not assume that v lies in the third context span.
The component vectors sum to ψ, so a third-context event bridging none would have zero state probability.
A complete bipartite component has W empty by triangle-freeness, which is impossible. Finally, for thirty
events, `c(X) ≥ (|X|−1)/9`, whereas a nonempty W of size at most |X|−1 has `c(W) < |W|/9`; the empty case
is already excluded. Exchange X,Y for the other cardinality bound. ∎

**Theorem 44 (degree probability budget).** For each event let q≤r be its numbers of neighbors in the two
other contexts. Under the necessary conditions q≥1 and q+r≤10, put `a=(r−1)/9`, `b=(q−1)/9` and

    U(q,r) = 1/9,                                      if a ≤ 1/3;
             a(1−a)/(1+3a),                            if a > 1/3 and b ≤ (1−a)/2;
             1/(1/a + 1/b + 1/(1−a−b)),                otherwise.

Every thirty-event GHZ graph satisfies **Σ_{i∈I_k} U(q_i,r_i) > 1** in each context, without any symmetry or
uniform-probability assumption.

*Proof:* a proper neighborhood of size r has probability greater than (r−1)/9, because its complement has
10−r events, each below 1/9. Maximize the three-sector harmonic bound over the relaxed closed lower bounds
α≥a, β≥b. Strict convexity of `1/α+1/β+1/(1−α−β)` gives the three cases above: equal thirds, then
`(a,(1−a)/2,(1−a)/2)`, then `(a,b,1−a−b)`. In the first case Corollary 32 gives c_i<U. In the other cases an
active lower bound is strictly exceeded by the actual neighborhood mass, so again c_i<U. Sum over a context. ∎

This rejects the former screened asymmetric seed with numerical θ≈2.8876788: its A-context budget is exactly
**313/315 < 1**. The current C₅-double leader passes. `search/event30_orbit_degree.py` verifies the exact rational
bounds; summing over an automorphism orbit also yields necessary orbit-degree restrictions.

**Theorem 45 (regular pair-support restrictions).** In a thirty-event GHZ graph, if the supports A–B and A–C
are q- and r-regular bipartite graphs, then `(q,r)` is one of **(3,3), (3,4), (4,3)**. When all three pair supports are regular,
their degree triple is `(3,3,3)` or a permutation of `(3,3,4)`. Probabilities and complex overlaps remain free.

*Proof:* write `F(α,β,ρ)=1/(1/α+1/β+1/ρ)`. It is strictly concave on the positive probability simplex: the
variational formula `F=min_{s+t+u=1}(αs²+βt²+ρu²)` gives concavity, and equality requires proportional sector
vectors, hence identical vectors on the simplex. Regularity gives `Σ_A α=q`, `Σ_A β=r` and q+r<10, so Jensen yields
`1 ≤ 10F(q/10,r/10,1−(q+r)/10)`. Integer enumeration leaves the six pairs of Proposition 37. For (2,4),
(4,2) and (4,4), equality forces c_a=1/10 and sector masses q/10,r/10,1−(q+r)/10 at every A-event.

It suffices to exclude (2,4) and (4,4). Put E=Π_B, G=Π_C, `ρ=1−(q+r)/10`, `s=1+(q/10)/ρ`,
`t=1+(r/10)/ρ`, and L=sE+tG. Cauchy–Schwarz equality gives
`Lg_a = g_a + ψ/(√10·ρ)`, hence L=I on the reduced A-space orthogonal to ψ.
The projection identity

    s(LE+EL) = L²−tL+s(s+t)E

therefore makes the compression of E to that space the scalar `κ=(1−t)/(s(2−s−t))`: κ=4/9 for (2,4),
and κ=1/6 for (4,4). Since Eψ=ψ, distinct A-events have `⟨g_a|E|g_a′⟩=(1−κ)/10`. Equality also forces
`⟨g_a|g_b⟩=(√10/q)√c_b` on every A–B edge. Thus every pair of distinct A-events has common-B probability
mass `(1−κ)q²/100`, respectively 1/45 or 2/15. They need at least one or two common neighbors, respectively,
since each c_b<1/9. But the q-regular B-side supplies only `10·binom(q,2)` common-neighbor incidences:
10<45 in the first case, and 60<90 in the second. Contradiction. ∎

`python search/event30_regular_blocks.py` checks the operator identity using only projection idempotence,
the exact fractions, the incidence contradictions and the remaining degree triples.

**Proposition 46 (an excluded six-orbit quotient).** No thirty-event GHZ graph has a context-preserving symmetry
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
forcing x=y=z=1/10. An A₁–B₁ edge then joins saturated degree types (2,4) and (4,2); Proposition 37 requires
its overlap to be both 1/2 and 1/4. Contradiction. This excludes all supports with this quotient, independently
of their cyclic shifts. It does not assert that the original, unsymmetrized probabilities were uniform. ∎

The 95-edge C₅-double numerical leader has this quotient, giving a second exact exclusion independent of its
rational SDP dual. `python search/event30_c5_quotient.py` checks the quotient arithmetic and the saved leader.

**Theorem 47 (two nine-orbits and a fixed point).** A thirty-event GHZ graph has no context-preserving
automorphism group with orbit pattern `(9,1)` in two contexts and a fixed vertex in the third context.
The third context's other orbit sizes are unrestricted. In particular, this excludes C₃×C₃ actions with
two regular nine-orbits, including the mixed patterns `(9,1)/(9,1)/(3,3,3,1)`.

*Proof:* write a,b for the fixed vertices in the first two contexts. Proposition 39 makes every cross-context
neighborhood nonempty and proper and makes its neighborhood map injective. The moving-to-moving block is
therefore nonempty. If ab is an edge, any third-context fixed vertex c must see one singleton and the opposite
nine-orbit: the other two choices create triangles. Say its masses are c_a and 1−c_b. Its positive residual
mass gives c_b>c_a, whereas b's singleton neighborhood gives c_b<c_a, a contradiction.

If ab is absent, a sees the entire opposite nine-orbit, and similarly for b. Triangle-freeness forces every
third-context fixed vertex to see both a and b. Neither a nor b can touch a nonfixed third-context orbit:
all its vertices would then have the same opposite-context singleton neighborhood, contradicting injectivity.
Thus their third-context neighborhoods coincide with the fixed-point set, of mass s. At a, positive residual
mass gives c_b>s; the pointwise bound at b gives c_b<s. Contradiction. No averaging is used. ∎

**Theorem 48 (three distinct kernel lines).** No thirty-event GHZ graph admits a context-preserving C₃×C₃
action with context orbit types `R=(9,1)`, `T=(3,3,3,1)`, `T=(3,3,3,1)` when the three moving orbits in each
T-context have distinct kernel lines. This is an exclusion in every dimension, allowing nonuniform
probabilities and arbitrary complex overlap weights.

*Proof:* regard the regular orbit as F₃² and the three-orbits as its line quotients. The two T-contexts must
use the same kernel lines by neighborhood injectivity. Moving edges between different kernels are impossible:
their regular-orbit neighborhoods contain cosets of different lines, which intersect and create a triangle.
For each common kernel, the three cyclic support sizes u,v,s are in {1,2}, with u+v+s≤4. A three-orbit
cannot have cross-degree one: its probability mass would be below 2/9, while its seven-event complement
forces it above 2/9.

Write a,b,c for the fixed vertices. If b sees the regular nine-orbit, it sees only c in the third context,
and c sees only a in the regular context. Every same-kernel moving B–C block is then a six-cycle. Each one
touched by a is an entire pair component whose opposite side a misses; a bridges no B–C component, violating
Theorem 43. Thus ab=ac=1 and bc=0. Singleton-neighborhood bounds force a to touch moving orbits in both other
contexts. Its degree bound forces exactly one in each, of different kernels K₁,K₂; call the remaining
kernel K₀. Their K₁,K₂ blocks have sizes (1,1,2).

The B–C component containing b is group-invariant. Balanced component sizes modulo three force it to contain
c, so both fixed edges through K₀ are present. The edges b–C_{K₁} and c–B_{K₂} are also forced: otherwise an
isolated six-cycle contributes zero to a's state overlap, giving c_a≤c_b<c_a, or its symmetric counterpart.
Only the K₀ size triples `(1,1,2)`, `(1,1,1)`, `(2,1,1)`, `(1,2,1)` remain.

GL(2,3) identifies all ordered triples of distinct kernel lines. Independent translations of the six orbit
coordinates normalize the regular-to-three-orbit supports; simultaneous negation identifies the two matching
phases, and exchanging the two T-contexts identifies the wide cases. Exactly three canonical supports remain:

| K₀ type | Edges | Exact upper bound on θ |
|---|---:|---:|
| `(1,1,2)` | 92 | 14369/5000 = 2.8738 |
| `(1,1,1)` | 89 | 1761/625 = 2.8176 |
| `(2,1,1)` | 98 | 28501/10000 = 2.8501 |

All bounds are below three. The standard-library checker
`python search/event30_c3square.py --verify-certificates` verifies all 48 linear coordinate changes, the 45
local cyclic support triples, explicit global isomorphisms and the three rational dual certificates. The full
structural reduction is recorded in that file. The two-distinct-kernel case is treated in Theorem 50. ∎

**Proposition 49 (iterated probability budgets).** Strict event upper bounds can be propagated without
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
attained; a maximum of 1/9 is strict by Corollary 32. Upward rounding and synchronous iteration preserve the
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
`python search/overnight30_quotient_reviews/2026-11-04T2300/verify.py`. Together with Proposition 46, the
certificates produce 5,640 forbidden quotient signatures in the C₅ SAT worker. Its deterministic exact-count
encoding and resumed cuts were checked independently. These are selected-class exclusions, not a proof
against the entire C₅ family.

Exact equality propagation adds four further quotient-class exclusions. A constant neighborhood mass α gives
x_i≤h(α); equality of a context probability budget fixes both orbit probabilities. Attaining h(α) fixes the
other sector mass, and attaining the full harmonic bound forces each incident overlap to be
`√(x_i x_j)/α`. Adjacent saturated orbits must therefore have equal neighborhood masses toward one another.
Rational affine elimination exposes contradictions even when some other orbit probabilities remain free.
Five saved transcripts reproduce Proposition 46 and exclude four additional classes, bringing the total to
**131 of the 150 selected classes**, with nineteen unresolved. Their actual C₅ graph fixtures and exact
derivations verify with `python search/overnight30_saturation_reviews/2026-11-04T2300/verify.py`.
The combined worker catalog excludes **5,756** quotient signatures; the asymmetric worker also recognizes
these verified exclusions when evaluating mutation guides.

**Theorem 50 (two-kernel affine-plane actions).** No thirty-event GHZ graph admits a context-preserving
C₃×C₃ action with orbit types `R=(9,1), T=(3,3,3,1), T=(3,3,3,1)` when the two T-contexts use two distinct
kernel lines. This includes both aligned multiplicities `(X,X,Y)/(X,X,Y)` and opposed multiplicities
`(X,X,Y)/(X,Y,Y)`, with X≠Y. Probabilities and complex overlap weights are unrestricted.

*Proof, opposed multiplicities:* different-kernel moving blocks vanish because their regular-orbit cosets
intersect. A fixed T-vertex seeing the regular nine-orbit would leave six events with only three distinct
degree-two neighborhoods in the opposite singleton-kernel orbit. Thus ab=ac=1 and bc=0. The fixed point a
selects one moving orbit in each T-context. Same-kernel selections leave an orbit without neighbors; selecting
both singleton-kernel orbits gives a closed B–C set with side counts 6:4, incompatible with balanced components.
Hence a selects an orbit in each repeated kernel. Their sole matching partners force degree-two cyclic blocks
and singleton regular-to-orbit supports. Each remaining repeated-kernel orbit has three possible local size
pairs `(1,2),(1,1),(2,1)`. The fixed edges to those remaining orbits are forced, and at least one of the two
other fixed-to-moving edges is required by component balance. Fiber translations and independent x/y sign
changes leave at most 27 canonical supports. All have exact dual bounds below three, the largest being
5511/2000. `python search/event30_c3square_opposed.py` checks all certificates and 54 phase isomorphisms.

*Proof, aligned multiplicities (finite certificate):* independent fiber translations normalize each of the
six regular-to-orbit supports to `{0}` or `{1,2}` without restricting the other edge orbits. The complete group
action has 54 cross-context edge orbits. Necessary triangle, degree, row-distinction and fixed-point conditions
give a reviewed SAT encoding. Exact structural certificates exclude 299 generated supports and all their
subgraphs. The other 65 assignments map explicitly to fourteen representatives, with rational dual bounds
below three (largest 1714/625). A separately checked LRAT proof derives the empty clause from the base CNF
and these 364 certified cuts, establishing complete coverage of the normalized family. No bounded-search
failure or numerical infeasibility is used.

The full proof bundle is `search/event30_c3square_aligned_certificates/`. Standard Python verifies all 313
exact certificates, the group action, orbit partition, vertex maps, clause bindings and 222 RUP proof steps:
`python search/overnight30_c3square_search.py --verify-coverage search/event30_c3square_aligned_certificates`.
The optional `--rebuild-base` additionally regenerates the reviewed base CNF using python-sat. ∎

**Theorem 51 (no nine-vertex symmetry orbit).** In a thirty-event GHZ graph, a group of automorphisms preserving
each context cannot have an orbit of size nine in even one context. The other contexts' orbit structures are
arbitrary. This does not exclude every group whose order is divisible by nine.

*Proof:* first exclude a C₃×C₃ subgroup acting regularly on nine events of a context. Faithfulness on every
context (Proposition 39) leaves only orbit types R=(9,1), T=(3,3,3,1), or D=(3,3,1,1,1,1), with distinct kernel
lines as needed for faithfulness. A second R is excluded by Theorem 47; D has four fixed vertices but only two
possible nonempty proper invariant neighborhoods in R, contradicting injectivity. Thus the other two contexts
are T. Their kernel-line sets coincide by neighborhood injectivity; Theorems 48 and 50 exclude respectively
three and two distinct lines.

Now let G have a nine-orbit in one context. Its action there is faithful. A Sylow 3-subgroup P is transitive
on that orbit: choose it to contain a Sylow 3-subgroup of a point stabilizer, and use the index nine. Conjugate
P into a Sylow subgroup `C₃ wr C₃` of S₉. Its intersection B with the base F₃³ is nonzero and invariant under
the cyclic block shift T. Since `(T−I)³=0`, B contains the nonzero diagonal shift z. A lift g of the block cycle
either has order nine, excluded by Theorem 42, or has order three and commutes with z. In the latter case
⟨g,z⟩ is a regular C₃×C₃ subgroup, already excluded. The exact checker
`python search/event30_degree9_group.py` independently enumerates all thirteen transitive subgroups of this
Sylow group and verifies the required regular subgroup in each. ∎

**Theorem 52 (perfect matchings in every pair support).** Every bipartite pair support of a thirty-event GHZ
graph has a perfect matching, in every realization dimension.

*Proof:* let S be a nonempty subset of context A, and let N(S) be its allowed neighbors in context B.
Write P_S and P_N for the projections onto these orthonormal subsets. Since ψ belongs to the span of B and S
is orthogonal to B\\N(S), `P_S ψ = P_S P_N ψ`, hence `c(S) ≤ c(N(S))`. Suppose `|N(S)| ≤ |S|−1`.
For `1 ≤ |S| ≤ 9`, normalization and Corollary 32 give
`c(S) > (|S|−1)/9 ≥ c(N(S))`. If `|S|=10`, then `c(S)=1` while `c(N(S))<1`. Both are contradictions.
Hall's theorem supplies a perfect matching. This argument permits allowed edges with zero actual overlap
and complex realizations. It does not imply that the pair support is connected; connectivity remains a
dimension-19 restriction. `python search/event30_hall.py` checks the certificate and boundary cases. ∎

**Theorem 53 (probability bounds for disjoint neighborhoods).** Let U be m events in one context of any
three-context GHZ realization. If their neighborhoods in another context are pairwise disjoint, their total
probability is strictly less than the following rational bound:

| m | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| bound | 7/32 | 5/16 | 2/5 | 15/32 | 21/40 | 23/40 | 49/80 | 13/20 | 27/40 |

These bounds allow unequal event probabilities, complex vectors and arbitrary realization dimension.
In particular, a thirty-event support cannot contain six such events. It also cannot partition a context
into such subsets of sizes (5,5), (5,4,1), or (5,3,2), allowing a different other context for each subset.
Singletons use the strict bound 1/9 from Corollary 32.

*Proof:* choose event phases with positive state overlaps and put `X_i=√c_i g_i`, `P_i=E X_i`, `Q_i=F X_i`,
where E,F project onto the other two context spans. Their Gram matrix together with ψ is positive semidefinite.
The X–X block is diagonal; disjoint neighborhoods make P–P diagonal. Projection idempotence gives X–P=P–P
and X–Q=Q–Q, while triangle-freeness makes every diagonal P–Q entry zero. Each state coupling is c_i.
Take the real part and average simultaneous permutations of the m indices. This preserves necessary linear
Gram conditions and does not assume any automorphism of the graph. Write c for mean probability, p,q for
mean P,Q squared norms, and r,t for mean off-diagonal Q–Q and P–Q entries. The standard and trivial
permutation subspaces give the positive semidefinite matrices

    S = [[c,p,q−r], [p,p,−t], [q−r,−t,q−r]],
    T = [[1,c,c,c],
         [c,c/m,p/m,(q+(m−1)r)/m],
         [c,p/m,p/m,(m−1)t/m],
         [c,(q+(m−1)r)/m,(m−1)t/m,(q+(m−1)r)/m]].

For each displayed m, the saved rational matrices Z_S,Z_T satisfy `Z_S ⪰ 0`, `Z_T ≻ 0` and the exact
coefficient identity `b_m/m − c = Tr(Z_S S)+Tr(Z_T T)`. Since T₀₀=1, the right side is strictly positive.
All identities and positivity checks use rational arithmetic in `search/event30_disjoint_probability.py`;
certificates are in `search/overnight30_disjoint_reviews/2026-11-05T0000/`.
Six events in a ten-event context have mass greater than 5/9, contradicting 21/40. Summing the bounds
over the stated context partitions gives respectively 15/16, 1411/1440, and 1, with strict inequality. ∎

**Theorem 54 (complete phase exclusions for nine C₅ quotients).** No thirty-event GHZ support has the standard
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
orbit-probability certificates from Theorem 53 excludes **all 150 previously selected C₅ quotient classes**.
This is a complete result for that selected catalog, not for all C₅ supports or all (10,10,10) graphs.

**Theorem 55 (no isoclinic pair with uniform probabilities in dimension 19).** If every event has probability
1/10 in a dimension-19 three-context GHZ realization, none of its three pairs of reduced context spaces is
isoclinic. This strengthens Theorem 36 under the additional uniform-probability assumption. It does not exclude
nonuniform realizations with one or two isoclinic pairs.

*Proof:* use the actual nonzero-overlap support throughout, deleting allowed zero-overlap edges if necessary.
Suppose A–B is isoclinic with principal cosine u. The nine negative eigenvalues of `Re(P_A P_B)` are
`(u²−u)/2`; the triple trace −1 therefore gives `1/3 ≤ u ≤ 2/3`. At either endpoint the third reduced space
must be exactly the negative eigenspace, making all three pairs isoclinic, contrary to Theorem 36. Thus the
inequalities are strict. This angle restriction itself does not require uniform probabilities.

1. Under uniform probabilities the overlap matrix X has every row and column sum one, and
   `XX†=X†X=u²I+(1−u²)J/10`. Proposition 37 allows only cross-degree types (2,4), (3,3), (3,4), (4,2), (4,3),
   and (4,4). Its row norms are below 1/2, so Cauchy–Schwarz forces every A–B degree to be three or four.
   The same inequality gives `u²≥1/6`; equality would force `X=M/4` with M a four-regular 0/1 matrix and
   nonintegral common-neighbor counts 4/3. Hence `u²>1/6`.
   For the full context projections E_A,E_B, the isoclinic identity is
   `E_AE_B+E_BE_A=E_A+E_B−(1−u²)I+(1−u²)|ψ⟩⟨ψ|`.
   Its expectation in any C event is zero by triangle-freeness. A saturated C degree type (2,4) or (4,2)
   would therefore give `3/4=(1−u²)9/10`, forcing the excluded value `u²=1/6`. Every C event consequently
   has at least three neighbors in each of A and B.

2. Put `κ=(1−u²)/10>0`. For each column j of X form a graph L_j on its incident rows, joining pairs whose
   supports intersect only in that column. An edge forces `X_ij conjugate(X_lj)=κ`. In a connected component,
   entries have a common phase and alternating positive magnitudes R,S with RS=κ; an odd cycle forces all
   magnitudes to equal √κ. A three-entry column cannot have a triangular L_j: its sum forces κ=1/9,
   contradicting its squared norm `1−9κ`. For a four-entry column, a connected odd L_j similarly forces
   κ=1/16 with inconsistent norm. A connected balanced bipartite L_j gives `2(R+S)=1` and norm `1/2−4κ`;
   equality to `1−9κ` forces κ=1/10, impossible since RS≤1/16. Thus a three-entry column has at most two
   L_j edges, and a four-entry column at most three; equality in the latter case means a star or a triangle
   plus an isolated vertex.

3. Let a count three-entry columns. All 45 row pairs intersect because their Gram entries equal κ. Their
   total incidences are `60−3a`, so at least `30+3a` pairs intersect only once. Summing the local bounds gives
   at most `30−a` such pairs. Hence a=0: all rows and columns have degree four, every L_j has three edges,
   and there are exactly 30 single and 15 double intersections. The transpose has the same properties.

4. A star column's sum and norm force κ=2/25 and entries (2/5,1/5,1/5,1/5). A triangle column has entries
   (z,z,z,w), with `w=1−3z`, `|z|²=κ` and `Re z=7κ/2`. At κ=2/25 these are
   `z=(7±i)/25`, `w=(4∓3i)/25`, all nonreal. The transpose classification therefore prevents a row from
   meeting columns of both types. The support is connected, so all columns have the same type.

5. If all columns are triangles plus isolated vertices, each row is isolated in exactly one column: its six
   single intersections come from its three triangle memberships. Put isolated entries on the diagonal.
   The remaining support is a three-regular 0/1 matrix M. Its 30 directed arcs lie on the 15 double-intersection
   pairs, so each pair has both arcs and M is symmetric. Adjacent vertices have no common neighbor and
   nonadjacent vertices have exactly one. Any three closed neighborhoods therefore cover at least eight
   vertices: their union is `9−e+t`, where e is their induced edge count and t their triple intersection;
   triangle-freeness gives e≤2, and e=2 gives t≥1. Thus X has no 3×3 zero submatrix, contrary to the
   neighborhoods of a C event established in step 1.

6. If all columns are stars, each row is a center exactly once, since `3h+(4−h)=6` forces h=1. Aligning
   centers gives `X=(2I+M)/5`, where M has three ones in every row and column. Both Gram identities give
   `MM†+2(M+M†)=M†M+2(M+M†)=I+2J`. There are no opposite arcs. The nonadjacency graph with matrix
   `J−I−M−M†` is cubic; each of M's ten in-neighborhood triples is a triangle in it. These triangles are
   distinct, since repeated triples would give a column intersection of at least three. Ten triangles in
   a cubic graph on ten vertices force every vertex into three triangles, hence every component is K₄.
   Ten is not divisible by four, a contradiction. ∎

`python search/event30_isoclinic_uniform.py` checks the rational identities and combinatorial counts. It also
checks valid real and complex isoclinic **two-context** matrices on closed Petersen support, and all 120 triples
of their neighborhoods. These controls distinguish feasible pair geometry from the impossible third-context
extension. The proof and controls were independently reviewed; no numerical optimization is used.

**Theorem 56 (strict weighted-degree bounds and one-sided regularity).** For every ordered pair of contexts
A,B in a thirty-event GHZ graph,

    2 < Σ_{b∈B} c_b |N_A(b)| < 5.

Consequently, if all ten B vertices have the same A-degree q, then q is three or four. Neither the A-side
degrees nor the other pair supports need be regular. Every bipartite pair support has at least twenty edges.
These statements hold in every dimension and for complex realizations.

*Proof:* put `α_i=Σ_{b∈N_B(i)}c_b` for i∈A and `d̄=Σ_i α_i=Σ_b c_b |N_A(b)|`. The sector bound gives
`c_i≤h(α_i)`, where `h(a)=a(1−a)/(1+3a)` and `h″(a)=−8/(1+3a)³<0`. Jensen therefore gives
`1≤Σ_i h(α_i)≤10h(d̄/10)`, equivalently `(d̄−2)(d̄−5)≤0`.

At an endpoint q=2 or 5, equality forces every A probability to 1/10, every α_i=q/10, and the other two
sector masses to `β=ρ=(1−α)/2`. Saturation forces each allowed A–B overlap to `√(c_i c_b)/α`.
Expanding ψ in A then gives `√c_b=(|N_A(b)|/q)√c_b`; hence B is q-regular toward A.

Let E,F project onto B,C and put `s=(1+α)/(1−α)`, `L=sE+2F`. Cauchy equality makes L act as identity on
`span(A)∩ψ⊥`. The projection identity `s(LE+EL)=L²−2L+s(s+2)E` forces the compression of E there to be
`κI`, with `κ=1/s²`. Since Eψ=ψ, its compression in the A event basis is `κI+(1−κ)J/10`.
The saturated overlaps therefore force every pair of A events to have common-B probability mass
`q²(1−κ)/100`: this is 1/45 for q=2 and 2/9 for q=5. The first case requires a common neighbor for all
45 pairs, but ten degree-two B vertices supply only ten incidences. The second requires at least three
common neighbors per pair because every c_b<1/9, but ten degree-five B vertices supply only 100 incidences,
fewer than 135. Both endpoints are impossible. Allowed zero overlaps cause no problem: saturation itself
forces every incident allowed overlap to be nonzero.

For the edge bound, every B vertex has at least one A neighbor. If the degrees are constant, they are three
or four. Otherwise let δ≥1 be their minimum and e their sum. Then
`d̄=δ+Σ_b c_b(|N_A(b)|−δ)<δ+(e−10δ)/9=(e−δ)/9≤(e−1)/9`.
Since d̄>2, e≥20. `python search/event30_one_sided_regular.py self-test` checks the exact equality-case
arithmetic, projection identity and certificate controls. ∎

**Theorem 57 (uniform contexts force zero rectangles).** In a thirty-event three-context GHZ realization,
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
would have total probability 2/5, contradicting Theorem 53's strict four-event bound. Thus each context has
at most three degree-two events in total. These are conditional uniform-probability restrictions.

**Lemma 76 (saturated events cover both other contexts).** In a fully uniform thirty-event realization,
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

**Theorem 77 (no cubic pair with uniform probabilities, 13 Nov).** In a thirty-event three-context GHZ
realization with every event probability 1/10, the actual nonorthogonality support between any two contexts
cannot be a 3-regular bipartite graph. This holds in **every dimension**, with arbitrary complex overlap
weights and without any graph or vector symmetry assumption.

*Computer-assisted proof.* Fix the putative cubic A–B support. nauty's bicoloured graph generator gives
**1,165** pair supports, including disconnected ones. **494** have identical neighbourhoods in one part and
are excluded by Proposition 39. For each of the remaining **671**, a C-event is an empty rectangle S×T of
one of Proposition 37's six degree types. Distinct C-events have distinct rectangles by Proposition 39.
Select ten rectangles, enforcing the A/B degrees toward C (three or four), the uniform saturation constraints
of Theorem 57, the length-three paths of Proposition 39, Corollary 60's covering bounds, and Lemma 76.
Every condition used at this stage holds in all dimensions.

A SAT solver enumerates these choices, learning only graph-bound exact exclusions: **8 independent-set
cuts** (eleven orthogonal events cannot each have probability 1/10) and **275 integer theta-dual certificates**.
Their largest upper bound is `716514154733/250000000000 < 3`. Each of the 671 final formulas is UNSAT,
with its proof independently checked by drat-trim. One initial dimension-19 run used connectivity cuts;
that case was rerun without them and all 72 models received exact theta certificates. The final package uses
**no dimension-specific cuts** and includes the four twin-free disconnected pair cases. Thus the exhaustive
exclusion applies in every dimension. ∎

**Corollary 77a.** Under these uniform-probability assumptions, at least two of the three actual pair supports
are irregular. Indeed Theorem 45 permits two regular pair supports only when at least one is cubic, now
excluded. In particular this rules out the fully regular weighted case, extending Proposition 37 beyond its
unweighted Hoffman ansatz.

The catalog, graph-bound certificates, independent SAT audit records and reproduction instructions are in
[`search/uniform30_cubic_results/`](search/uniform30_cubic_results/) and
[`search/UNIFORM30.md`](search/UNIFORM30.md). Bulk SAT traces can be regenerated and checked again with
`python search/uniform30_cubic_verify.py search/uniform30_cubic_results --replay --drat /path/to/drat-trim`.
The default verifier rechecks all exact cuts and binds reconstructed formulas to the recorded SAT audits.

This closes **154 of the 8,854 necessary degree-profile classes**, leaving 8,700. Uniform probabilities
alone are still not excluded; the remaining pair supports can be irregular. The global bounds remain
**30 ≤ n_min ≤ 33 and 19 ≤ d_min ≤ 20**.

**Corollary 57a (isoclinic closed-Petersen pairs, every dimension).** A thirty-event GHZ realization cannot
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
(as in Theorem 55). Thus `I+P` has no 3×3 zero rectangle, contradicting Theorem 57. ∎

`python search/event30_uniform_rectangle.py` checks every saturated-type compatibility case, the optional
strict moment bound, probability-equality propagation and all 120 Petersen neighborhood triples. The main
rectangle proof and Corollary 57a are analytic and do not depend on an SDP certificate or a dimension bound.

**Corollary 57b (closed small neighborhoods, arbitrary probabilities).** Let S be a subset of the thirty
events containing an entire context. Suppose each v∈S has at most two allowed neighbors in some other
context, and that its whole allowed neighborhood in that context lies in S. Then the support has no GHZ
realization, in any dimension and over complex vectors.

*Proof:* let M be the largest probability among events of S. For an event attaining M, its specified
neighbor mass is at most 2M. Since 0<M<1/9 and h is increasing through 2/9, the sector inequality gives
`M≤h(2M)=2M(1−2M)/(1+6M)`, hence M≤1/10. The full context A contained in S must therefore be uniform.
For each A event, equality forces its chosen small neighborhood to consist of exactly two events, each
of probability 1/10, with sector masses (1/5,2/5,2/5). Probabilities elsewhere need not be uniform.

Write I_B,I_C for the probability masses in intersections of two A events' B and C neighborhoods.
The same Cauchy-equality expansion used in Theorem 57 gives `3I_small+I_large=1/5` for equal small-side
orientations. Since I_small is a multiple of 1/10, it must vanish. Opposite orientations give
`3I_B+4I_C=2/5` and `4I_B+3I_C=2/5`, hence I_B=I_C=2/35. Each intersection lies inside one of the
two-element small neighborhoods, so its mass is a multiple of 1/10, a contradiction. Thus all ten A events
have the same orientation and pairwise disjoint two-element neighborhoods in a ten-event context. Impossible. ∎

Taking S to be all thirty events shows that **some event must have at least three allowed neighbors in
each of the other two contexts**. Triangle-freeness then gives a 3×3 zero rectangle in at least one context
pair, without any uniformity assumption. This does not force such a rectangle in each specified pair.
The closed subset is found by repeatedly removing vertices with no eligible whole neighborhood inside the
remaining set. Degrees are always measured in the original graph; deleting vertices never creates a new
eligible neighborhood. The certificate records the subset, contained context and chosen neighborhoods.
`python search/event30_degree_two_cover.py self-test` checks the exact arithmetic, full and proper closed
subsets, altered graphs, false certificates and the H₃₃/H₃₆ rational primal controls. The global
`degree_two_closure` method is used by both workers; symmetry cuts replay the same exact witness.

**Theorem 58 (probabilities and concentration for one isoclinic pair).** Suppose a thirty-event GHZ
realization has an isoclinic reduced A–B pair with principal cosine u. In any ambient dimension, put
`t=u(1−u)` and `q=t/(2+t)`. Then

    1/3 < u < 2/3,       1−9q < c ≤ q

for every probability c in the opposite context C. The upper bound is strict when u=1/2 by Corollary 32.
No uniformity or real-overlap assumption is made. For example, u=3/5 requires `1/28<c≤3/28`.

*Proof:* for the full context projections, `T=(E_AE_B+E_BE_A)/2` has eigenvalue 1 on ψ, eigenvalues
`λ₋=−t/2` and `λ₊=u(1+u)/2`, each ninefold, and zero on the complement of the A–B span. The cases u=0,1
are immediately impossible by triangle-free neighborhood orthogonality. For 0<u<1 that same orthogonality
gives `⟨g_c,Tg_c⟩=0`, hence `0≥c−t(1−c)/2`, proving c≤q. Equality confines the reduced event vector to
the negative eigenspace Q₋. Summing the ten bounds gives 1/3≤u≤2/3. At either endpoint C is uniform and
its entire reduced space equals Q₋, whose cosines with both other spaces are `√((1−u)/2)`. The whole
realization then lies in dimension 19 with three isoclinic pairs, contrary to Theorem 36.

Normalization gives c≥1−9q. Equality would put the other nine reduced C vectors in Q₋. They are independent:
their Gram matrix is `I−ww†`, with determinant equal to the omitted positive probability c. Thus the entire
reduced C space would equal Q₋, all ten probabilities would attain q, and an excluded endpoint would follow.
This proves the strict lower bound. The strict angle interval was already known in dimension 19; the
argument here extends it to every dimension and supplies the individual probability bounds.

There is also a quantitative subspace restriction. Let `R_C=E_C−|ψ⟩⟨ψ|`, and write
`a=tr(Q₋R_C)`, `b=tr(Q₊R_C)`, `r=tr(Q₀R_C)` for the negative, positive and extra zero eigenspaces on ψ⊥.
Then `a+b+r=9`, and summing the zero expectations gives

    b+(1−u)r/2 = s(u) := 9(1−u)/2−1/u,
    0≤b≤s(u)≤9/2−3√2,     0≤r≤9−2/t≤1,     a≥2/t≥8.

The first universal bound follows from AM–GM; the others follow from
`1−ta/2+u(1+u)b/2=0`. In dimension 19, r=0 and b=s(u) exactly, so
`‖R_C−Q₋‖²_F=2b≤9−6√2`. These are projection trace bounds, not rank bounds. ∎

`python search/event30_isoclinic_probability.py` verifies the rational identities, spectral blocks,
endpoint arithmetic and exact example bounds. The general nonuniform isoclinic case remains open.

**Constructing weak symmetry from asymmetric seeds (bounded run).** Intersect a graph with its image under one
transposition per context, then add compatible complete edge orbits. A 100-second prototype ranked all 45³
choices of the three transpositions and generated 1915 distinct labeled supports, scoring 678; nine further
scores were skipped at the deadline. The best graph has 97 edges and numerical θ ≈ **2.8797224192**. It passes
the contraction and configured coloring screens, and its six moved vertices induce C₆. Its B–C support has five
components, excluding dimension 19; no θ = 3 realization is claimed. The saved pool is in
`search/overnight30_intersection_runs/prototype_seed1/`, and the continuing SAT worker uses its best graph as a seed.
Theorem 43 subsequently excludes this graph in every dimension: its B–C support contains the isolated edges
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

The population search's historical leader improved to numerical θ ≈ **2.9166384145**, but Theorem 53 excludes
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

Corollary 57b has produced **281 verified dominance cuts** in natural symmetry runs. Of these, 241 use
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

## 2. Lower bounds (exact proofs)

**Setup.** Let `g_i` (`i ∈ V(H)`) be unit vectors with `g_i ⊥ g_j` for non-edges, let `ψ` be the state, and let
`I_1, I_2, I_3` be the colour classes. Each `I_k` is orthonormal and `Σ_{i∈I_k} |<ψ|g_i>|² = 1`, so `ψ ∈ S_k := span(I_k)`.

Let `Π_k` be the projector onto `S_k` and set `F = Π_1 + Π_2 + Π_3` on `span{g_i}` (dimension d). Then:

* `F = Σ_i g_i g_i†`, so `tr F = n`;
* `Fψ = 3ψ`;
* the spectrum of F lies in [0, 3].

**Lemma (triangle-free ⇒ cubic trace identity).** We have
`tr(Π_1Π_2Π_3) = Σ_{i∈I1, j∈I2, l∈I3} <g_i|g_j><g_j|g_l><g_l|g_i> = 0`. Every term vanishes, because a non-zero term would need a triangle.

Expanding `tr F³` over the 27 words in `Π_1, Π_2, Π_3` gives `tr F³ = 3 tr F² − 2 tr F`, that is,

    Σ_f f (f − 1)(f − 2) = 0   (sum over the eigenvalues f of F).

**Theorem 1 (n ≥ 27, and d ≥ 17).** Use the identity `f(f − 3/2)² = f(f−1)(f−2) + f/4`. Summing over the spectrum gives
`Σ_f f (f − 3/2)² = n/4`. The eigenvalue 3 (from ψ) contributes `27/4`, so

    n − 27 = 4 Σ_{f ≠ ψ} f (f − 3/2)²  ≥ 0.

For the dimension, the eigenvalue 3 contributes +6 to `Σ f(f−1)(f−2) = 0`. Every other eigenvalue contributes at
least `−2/(3√3)`, so at least `9√3 > 15.5` eigenvalues besides 3 are non-zero. Hence `d ≥ 17`.

**Theorem 2 (n = 27 is impossible, so n ≥ 28).** If n = 27, then every eigenvalue other than ψ's is 0 or 3/2, so
`F = 3/2·(1 + ψψ†)` on `C^d` (with d = 17).

* For `i ∈ I_1`, `F g_i = g_i + Π_2 g_i + Π_3 g_i`. So `Π_2 g_i + Π_3 g_i = g_i/2 + (3/2) a_i ψ`, where `a_i = <ψ|g_i>`.
* Pair this with `g_m` for an edge `i ~ m ∈ I_3`. The term `<g_m|Π_2 g_i>` vanishes (no common neighbour,
  by triangle-freeness). This gives `<g_m|g_i> = 3 a_i ā_m` for **every edge**.
* Expand `a_i` in the basis `I_3`: this gives `c(N_3(i)) = 1/3`, where `c_j = |a_j|²`. Any vertex with `a_i = 0` could be deleted,
  contradicting n ≥ 27, so all `a_i ≠ 0`.
* Then `<g_i|F g_i>` forces `c_i = 1/9` for all i. After rephasing so that every `a_i = 1/3`, the Gram matrix is
  exactly `I + A/3`, with A the 0/1 adjacency matrix of H.
* Its spectrum `{3, 3/2, 0}` means A has the eigenvalue 3/2. A rational non-integer cannot be an eigenvalue of an
  integer matrix. Contradiction. ∎

(Equivalently, H would have to be strongly regular with parameters (27, 6, 0, 3/2). This is consistent with the
paper's Theorem 3.)

(The numbering continues from Theorem 2 and skips 4, because §3 uses "Theorem 4" for the paper's Theorem 4.)

**Lemma 3 (one identity per event, so every event has probability ≤ 1/9).** Let `E = F − 3/2 − 3/2·ψψ†` and
`c_i = |<ψ|g_i>|²`. Then for every event i

    ||E g_i||² = (1 − 9 c_i) / 4.

*Proof.*
1. Let i ∈ I_1 and put p = Π_2 g_i and q = Π_3 g_i, so that F g_i = g_i + p + q.
2. The neighbours of i are pairwise non-adjacent (H is triangle-free), so their vectors are orthonormal and p ⊥ q.
3. We have `<g_i|p> = ||p||²` and `<g_i|q> = ||q||²`. Because ψ ∈ S_2 ∩ S_3, `<ψ|p> = <ψ|q> = <ψ|g_i>`.
4. Expand `||p + q − g_i/2 − (3/2)<ψ|g_i>ψ||²`. The terms in ||p||² and ||q||² cancel, and 1/4 − (9/4)c_i is left. ∎

Summing over i gives back `n − 27 = 4 Σ ||E g_i||²` (Theorem 1). Three consequences:

* `c_i ≤ 1/9`, so every context has at least 9 events of positive probability. This is the GHZ case of Lemma 14
  (§3.7), with a shorter proof.
* `c_i = 1/9` holds iff `F g_i = (3/2) g_i + (3/2)<ψ|g_i> ψ`.
* The Cauchy–Schwarz form of Lemma 14 gives more: `c_i (1/α + 1/β + 1/ρ) ≤ 1`, where α and β are the probabilities
  of the neighbourhood of i in the other two contexts and ρ = 1 − α − β.

`search/vertex_identity.py` checks the identity and the inequality on the realizations of H33, H36, H37 and H39. The
identity holds to within 2e-15. The maximum event probabilities are 1/9, 1/12, 0.094 and 1/13.

**Theorem 5 (a context with exactly 9 events).** Suppose a context A contains exactly 9 events of positive probability.
Then each of the other two contexts B and C contains at least 12 events of positive probability, and the realization
has dimension at least 20. If both B and C have exactly 12, the graph is H33 (§1.7) and its realization is unique up
to unitaries.

*Proof.* Delete the events of probability 0. This keeps a realization and can only lower the dimension. By Lemma 3
every a ∈ A has `c_a = 1/9`, so `F g_a = (3/2) g_a + (3/2)<ψ|g_a> ψ`. Rephase so that `<ψ|g_a> = 1/3`. Then
ψ = (1/3)Σ_A g_a.

1. *T = Π_2 + Π_3 on S_1.* `T g_a = F g_a − g_a = g_a/2 + ψ/2`. So S_1 is T-invariant, T = 1/2 on the 8-dimensional
   space S_1 ⊖ ψ, and Tψ = 2ψ.
2. *Two projections.* If Tv = λv with λ ≠ 1, then `<v|Π_2 v> = <v|Π_3 v> = λ||v||²/2`. (Expand
   `||Π_3 v||² = ||λv − Π_2 v||²`.) With λ = 1/2 and polarization, `<g_a|Π_2 g_a'> = δ_aa'/4 + 1/12`.
3. *Neighbours in A.* Take an edge a ~ b with b ∈ B.
   * Triangle-freeness gives `<g_b|Π_3 g_a> = 0`, so `<g_b|F g_a> = 2<g_b|g_a>`.
   * Comparing with `F g_a = (3/2) g_a + ψ/2` gives `<g_b|g_a> = <g_b|ψ>`.
   * Then `<g_b|ψ> = (1/3) Σ_A <g_b|g_a> = (|N_A(b)|/3) <g_b|ψ>`, so every b ∈ B has exactly 3 neighbours in A.
4. *Counting.* For a ≠ a', steps 2 and 3 give `Σ_{b ∈ N_B(a) ∩ N_B(a')} c_b = <g_a|Π_2 g_a'> = 1/12 > 0`.
   * So each of the 36 pairs of A has a common neighbour in B.
   * Each b ∈ B covers exactly 3 pairs, so |B| ≥ 12. The same holds for C.
5. *Dimension.*
   * Π_2 − Π_3 anticommutes with T − 1. So it maps the 1/2-eigenspace S_1 ⊖ ψ injectively into the 3/2-eigenspace of
     T.
   * That eigenspace is orthogonal to S_1. So Π_1 vanishes on it and F = 3/2 there, which gives 8 more dimensions.
   * The 17-dimensional sum is invariant under Π_2, and Π_2 has rank 1 + 8·(1/4) + 8·(3/4) = 9 on it.
   * The remaining |B| − 9 ≥ 3 dimensions of S_2 lie in its orthogonal complement. Hence d ≥ 17 + 3 = 20.
6. *Equality.* Suppose |B| = |C| = 12.
   * Each pair of A then has exactly one common neighbour in B. So the sets N_A(b) form a Steiner triple system on 9
     points, i.e. the 12 lines of AG(2,3), and step 4 gives `c_b = 1/12`. The same holds for C.
   * An edge b ~ c needs N_A(b) ∩ N_A(c) = ∅.
   * Rephase so that all `<g_b|ψ>, <g_c|ψ>` equal 1/√12. For a ∉ N_A(c), the non-edge (a, c) gives
     `Σ_{b ∈ N_B(a), N_A(b) ∩ N_A(c) = ∅} <g_c|g_b> = 1/2`.
   * These equations are solvable only if N_A(c) is a line of B's plane. The solution is then 1/2 on its two parallels
     (exact check over all 84 triples in `search/h33.py`).
   * So C's lines are B's lines, the B–C edges join distinct parallel lines with `<g_c|g_b> = 1/2`, and the Gram
     matrix is that of §1.7. ∎

**Corollary 6 (n ≥ 30 and d ≥ 18).** Every three-context GHZ graph has at least 30 vertices, and every realization
has dimension at least 18.

*Proof.* By Lemma 3 every context has ≥ 9 events of positive probability. If one context has exactly 9, Theorem 5 gives
n ≥ 33 and d ≥ 20. Otherwise every context has ≥ 10, so n ≥ 30.

For the dimension, the d − 1 eigenvalues f ≠ 3 satisfy `Σ f = n − 3` and `Σ f(f−1)(f−2) = −6`. (The eigenvalue 3 is
simple for d ≤ 33.) The convex envelope of `f(f−1)(f−2)` on [0, 3] is −f/4 on [0, 3/2] and `f(f−1)(f−2)` on
[3/2, 3]. So `(d−1)·env((n−3)/(d−1)) ≤ −6`. This allows the following n (`search/bounds30.py`, exact):

| d | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|
| largest n | 29 | 32 | 34 | 36 | 38 | 40 |

So d = 17 would need n ≤ 29, contradicting n ≥ 30. ∎

**Theorem 21 (rigid events).** Call an event *rigid* if its probability is exactly 1/9, i.e. E g = 0 (Lemma 3).
If a context A contains two rigid events, each other context contains at least 11 events. If A contains three, each
other context contains at least 12. A need not consist of rigid events; the counting in Theorem 5 is the case of nine.

*Proof.* Rephase every event x so that ⟨g_x|ψ⟩ = √c_x > 0, and let B be another context.
1. *Edges at a rigid event.* Step 3 of Theorem 5 uses only c_a = 1/9. So for every neighbour x of a rigid event a,
   ⟨g_x|g_a⟩ = ⟨g_x|ψ⟩ = √c_x. Expanding ⟨ψ|g_a⟩ in B then gives Σ_{b∼a} c_b = 1/3.
2. *Pairs of rigid events.* For rigid a, the vector g_a − ψ/3 is an eigenvector of T = Π₂ + Π₃ with eigenvalue 1/2.
   * The two-projection step of Theorem 5 needs only such eigenvectors, not a whole rigid context. So for rigid
     a ≠ a′ in A, ⟨g_a′|Π₂|g_a⟩ = 1/12.
   * By step 1 this reads Σ_{b∼a, a′} c_b = 1/12.
   * In particular, an event of B adjacent to two rigid events has probability at most 1/12.
3. *Counting.* Sort the events of B by the rigid events they are adjacent to. Every event has probability at most
   1/9 (Lemma 3).
   * Two rigid events a, a′: the classes "both", "only a", "only a′" and "neither" carry probability 1/12, 1/4, 1/4
     and 5/12. They need at least 1, 3, 3 and 4 events, so |B| ≥ 11.
   * Three rigid events: let t be the probability carried by the events adjacent to all three. The classes carry t,
     1/12 − t (each of the three pairs), 1/6 + t (each single) and 1/4 − t. Every t ∈ [0, 1/12] needs at least 12
     events; for example t = 0 gives 3 + 3·2 + 3. More rigid events only add constraints. ∎

Checks (`search/rigid_events.py`, log `search/rigid_events.log`):
* An exact LP and a MILP over the neighbourhood sets reproduce the minima: 11 for two rigid events, 12 for three to
  nine.
* The bound for three is sharp. In H33 every triple of points meets exactly 12 B-lines: 3 + 6 + 3 if the points are
  not collinear, 1 + 9 + 2 if they are.

**Corollary 22 (rigid and nearly rigid events below 33).** Suppose a realization has n ≤ 32 events of positive
probability, so every context has at least 10 events.
* No context contains three rigid events. A context with two rigid events forces n = 32 with context sizes 10, 11, 11.
  For n ≤ 31, every context contains at most one rigid event.
* *Stability.* There is an ε > 0 such that the same holds with "rigid" replaced by "probability above (1 − ε)/9".
  * For a fixed graph the realizations form a compact set, and there are finitely many graphs with at most 32
    vertices.
  * A sequence of counterexamples would therefore converge to a realization of the same graph in which those events
    are exactly rigid.
  * Theorem 21 applied to the limit gives the other contexts at least 11 (or 12) events of positive probability, and
    these stay positive along the sequence.
  * The ε is not explicit.

So the concentrated case, a context whose deficit sits on one or two events, is excluded. What is left is the
*spread* case: in every context, all events but at most one (two when n = 32) have probability at most (1 − ε)/9.
An example would be ten events of probability 1/10 each.

**Remark (towards the spread case).** For any events a, a′ of A, rigid or not, put w_a = g_a − ⟨ψ|g_a⟩ψ and
J = Π₂ − Π₃. Then exactly

    ⟨g_a′|Π₂|g_a⟩ = δ_aa′/4 + (3/4)⟨g_a′|ψ⟩⟨ψ|g_a⟩ + (1/2)⟨g_a′|E|g_a⟩ + (1/2)⟨w_a′|J|w_a⟩.

This follows from Π₂ = (T + J)/2 and from Ew = (T − 1/2)w on S₁ ⊖ ψ.
* |⟨g_a′|E|g_a⟩| ≤ (1/2)·min(√δ_a, √δ_a′), where δ = 1 − 9c is the deficit (Lemma 3).
* J maps the T-eigenvalue λ to 2 − λ, so |⟨w_a′|J|w_a⟩| ≤ √δ_a + √δ_a′ + √(δ_a δ_a′).
* Both corrections vanish for rigid pairs, which is step 2.
* The identity holds to 3·10⁻¹⁶ on H36 and H37, whose events are not rigid.

In principle this identity gives a quantitative Corollary 22, but the class probabilities in step 3 have slack of only about
1/36, so ε stays tiny. Excluding n = 30 and 31 this way would need ε > 1/9, because every 10-event context carries
total deficit 1. Excluding n = 32 would need ε > 1/8. The spread case needs a non-perturbative idea.

**Where minimality stands.** **n_min ∈ [30, 33] and d_min ∈ [19, 20]**, and H33 attains both upper bounds.
The dimension lower bound and the sharper restrictions below use Sections 2.1–2.2.

* By Theorem 5, a graph with fewer than 33 vertices has every context of size 10, 11 or 12, with n ∈ {30, 31, 32}.
* Dimension 18 is impossible. A realization in dimension 19, after deleting zero-probability events,
  must have exactly 30 events, with context sizes (10,10,10).
* By Lemma 3 such contexts are "near-rigid": `Σ_{i ∈ I_k} ||E g_i||² = (|I_k| − 9)/4 ≤ 3/4`.
* By Corollary 22 their deficits are spread: at most one (nearly) rigid event per context, two in the 10-event
  context when n = 32. By Corollary 32 (§2.2), contexts (10,10,10), (10,10,11) and (10,10,12) have no rigid event at
  all, and in (10,11,11) only the 10-event context can contain one.

The natural next step is the spread case: contexts of 10–12 events in which (almost) every event has
probability bounded away from 1/9. A plain
exhaustive search is not an option. The number of triangle-free graphs is already about 3·10^13 at 17 vertices (OEIS A006785),
and `search/rigid.c` handles only n ≤ 13.

**Rigidity and minimum degree (used for pruning).** In a vertex-minimal example every vertex has positive weight. By
the θ-argument (θ(H̄) = 3), every proper 3-colouring of H is a valid choice of contexts. Hence in **every** proper
3-colouring, every vertex has neighbours of both other colours. Otherwise moving it to another colour class would
force its weight to 0.

* In particular the minimum degree is at least 2, so vertices of degree 0 or 1 can be discarded.
* A vertex of degree 2 must have neighbours that receive different colours in every proper 3-colouring.
* By Lemma 3 such a vertex has small probability. With one neighbour in each other context, `c_i ≤ 7/135 ≈ 0.052`.
  In a context of 10 events the shortfalls 1/9 − c_i add up to only 1/9.
* No triangle-free graph on ≤ 11 vertices is rigid in this sense, and the rigid ones on 12–13 vertices have
  theta ≤ 2.5.

### 2.1 A stronger dimension bound from three projections (new, 4 Nov)

*From the branch `research/ghz-gaps-four-context`. It was checked here by hand, by an adversarial numerical test of Lemma 29 (all rank
triples in D ≤ 6, 70 cases, 12 L-BFGS starts each: smallest slack 0, never negative), and on the H33 realization
(slack 0, ranks (8, 11, 11) in D = 19, E with eigenvalue 1/2 of multiplicity 3, and B–C principal cosines 1⁴ and (1/2)⁸).*

All statements in this subsection hold over **ℂ**, with no assumption of uniform probabilities, symmetry,
or uniqueness of the realization. Write d for the dimension of the span of the event vectors. The bound on n
below holds even with zero-probability events; delete those events before applying the subsequent case analysis.

**Lemma 29 (three-projection trace inequality).** For orthogonal projections A, B, C on a D-dimensional space,

    8 Re tr(ABC) ≥ rank A + rank B + rank C − 2D.

*Proof.* Put T = (BC + CB)/2. For fixed B,C, the minimum of `tr A(8T − I)` over projections A is the sum of the
negative eigenvalues of `8T − I`. Use the standard two-projection decomposition of B,C:

* On a one-dimensional joint eigenspace with eigenvalues b,c ∈ {0,1}, the contribution is at least
  `min(0, 8bc − 1) ≥ b + c − 2`.
* On a nontrivial two-dimensional block, B and C have rank one and overlap t ∈ (0,1). The eigenvalues of
  `8T − I` are `λ± = 4t² ± 4t − 1`. Their negative-part sum is at least −2, since
  `λ− + 2 = 4(t − 1/2)² ≥ 0` and `λ− + λ+ + 2 = 8t² ≥ 0`.
  This is precisely the required `rank B + rank C − 2·2 = −2` on that block.

Adding the blocks gives `tr A(8T − I) ≥ rank B + rank C − 2D`, proving the inequality. ∎

**Equality structure.** Equality forces an orthogonal direct sum of:

* two-dimensional blocks with three rank-one projections forming a trine: their sum is `(3/2)I` and
  `tr ABC = −1/8`;
* one-dimensional blocks on which exactly two of A,B,C are 1.

Indeed, on a nontrivial block equality requires t = 1/2 and A the negative eigenspace of `8T − I`.
On the joint eigenspaces, (b,c) = (0,0) cannot attain equality; the other cases force A = 1 − bc.
These minimizing eigenspaces are unique (no zero eigenvalues at equality), so A cannot mix the blocks.

**Corollary 30 (n ≤ 2d − 7, hence d ≥ 19).** Remove the common state ψ from the three context projections:
on `ψ⊥`, let `A_k = Π_k − |ψ⟩⟨ψ|`. Their ranks are `|I_k| − 1`, the ambient dimension is d − 1, and

    tr(A_1 A_2 A_3) = tr(Π_1 Π_2 Π_3) − 1 = −1.

Lemma 29 gives `−8 ≥ (n − 3) − 2(d − 1)`, or **n ≤ 2d − 7**. Combining this with n ≥ 30 excludes d = 18.
H33 attains equality, with n = 33 and d = 20. No assumption that the common state is unique is needed. ∎

The same decomposition also gives **d ≥ max_k |I_k| + 8**: each nontrivial block of `(A_2A_3 + A_3A_2)/2`
has one negative eigenvalue at least −1/8, so trace −1 needs at least eight blocks. Their number is at most
`(d−1) − max(rank A_2, rank A_3)`. Permute the contexts. H33 attains this bound too.

**Theorem 31 (31 positive-probability events in d = 19 are impossible).** Suppose such a realization exists,
with all 31 probabilities positive.

1. Equality in Lemma 29 gives exactly eight trine blocks, because their traces must add to −1. Together with ψ
   they account for 17 dimensions and rank 9 in each context. The two remaining dimensions belong to pair-intersection
   sectors. If their dimensions are x,y,z for pairs (1,2), (1,3), (2,3), then

       x + y + z = 2,   (|I_1|,|I_2|,|I_3|) = (9+x+y, 9+x+z, 9+y+z).

   A 9-event context would force n ≥ 33. Thus, up to permutation, (x,y,z) = (1,1,0), and the contexts have sizes
   (11,10,10). Call the two size-10 contexts B,C; their pair-intersection sector is zero.

2. Let Q project onto the two one-dimensional pair sectors. The frame operator is
   `F = (3/2)I + (3/2)|ψ⟩⟨ψ| + (1/2)Q`.
   Choose event phases with `⟨g_i|ψ⟩ = √c_i > 0`. For an edge b~c between B,C, triangle-freeness gives
   `⟨g_b|F|g_c⟩ = 2⟨g_b|g_c⟩`, while `⟨g_b|Q|g_c⟩ = 0`. Consequently

       ⟨g_b|g_c⟩ = 3√(c_b c_c),    Σ_{c∈N_C(b)} c_c = 1/3,

   and likewise with B,C reversed. The B–C overlap matrix has rank 9: its nonzero singular values are
   1 and eight copies of 1/2, from ψ and the eight trine blocks.

3. In either size-10 context, the deficits `δ_i = 1/9 − c_i ≥ 0` sum to 1/9. A subset of probability 1/3
   therefore contains either three events, all with δ_i = 0, or four events containing **all** events with δ_i > 0.
   (For a subset of size k, its deficit is `(k − 3)/9`, between 0 and 1/9.)
   Every deficient C-event has a neighbour in B, so all deficient C-events have identical B-neighbourhoods.
   Their columns in the overlap matrix are proportional. Rank 9 permits at most two such columns; positivity and
   total deficit 1/9 require at least two. Hence there are exactly two deficient events, of combined probability 1/9,
   and eight saturated events of probability 1/9. The same holds in B.

4. Choose two distinct saturated B-events b,b′. Lemma 3 gives Qg_b = Qg_b′ = 0. The trine decomposition then gives
   `⟨g_b|Π_C|g_b′⟩ = (1/4)⟨g_b|g_b′⟩ + (3/4)√(c_b c_b′) = 1/12`.
   On the other hand the edge formula in step 2 gives this entry as
   `9√(c_b c_b′) Σ_{c∈N_C(b)∩N_C(b′)} c_c`, whose prefactor is 1.
   The two deficient C-events are twins and occur together in this common neighbourhood. Its probability is
   therefore an integer multiple of 1/9, which cannot equal 1/12. Contradiction. ∎

**What remains.** After deleting zero-probability events, a dimension-19 example must have **n = 30 and contexts
(10,10,10)**. The event-number question still has four possible partitions below H33:
(10,10,10), (10,10,11), (10,10,12), and (10,11,11); all but the first require dimension at least 20.
Thus a 31- or 32-event example would improve the event record without improving the dimension record.

**Reproduction.** `python search/projection_bound.py` checks the block identities, equality shape enumeration, and
rational contradiction. The arguments above provide the proofs; no numerical optimizer is used in them.
`search/gap_search.py` performs a separate, bounded heuristic search over the four event-size partitions, starting
from modifications of H33. Its saved graphs and numerical values are in `search/gap_search_results.json`.
Three seeds and 150 mutations per seed were run for each partition (1800 mutations total):

| context sizes | best numerical θ | exact upper bound for that saved graph |
|---|---|---|
| (10,10,10) | 2.869169 | 14351/5000 = 2.8702 |
| (10,10,11) | 2.912789 | 14569/5000 = 2.9138 |
| (10,10,12) | 2.922369 | 14617/5000 = 2.9234 |
| (10,11,11) | 2.911353 | 7281/2500 = 2.9124 |

The last column comes from rational dual certificates verified by `dualcert.exact_upper`, reproduced with
`python search/gap_search.py --verify --output search/gap_search_results.json`. It excludes those four individual
graphs. **Failure to find θ = 3 in these runs does not exclude any of the four size partitions.**

### 2.2 Towards d_min = 20: the dimension-19 case (4 Nov)

By Theorem 31, a realization in dimension 19 has n = 30 positive events in contexts (10,10,10), and Lemma 29 holds
with slack exactly 1. This subsection classifies the remaining projection shapes. Section 2.3 now excludes the
rotated-tail shape and all pairwise-isoclinic triples in the generic shape; **H33's dimension minimality remains
open**. Notation:
* rigid: c_x = 1/9, as in Theorem 21;
* the deficit is 1/9 − c_x, and it sums to 1/9 over a 10-event context;
* f_Y(x) = Σ_{y ∈ N_Y(x)} c_y is the neighbourhood weight of x in context Y.

**Corollary 32 (no rigid events below 32, and in (10,10,12)).** In contexts (10,10,10), (10,10,11) or (10,10,12), no
event is rigid. In (10,11,11) only the 10-event context can contain one.

*Proof.*
1. Let x be rigid and let Y be a 10-event context other than its own. Step 1 of Theorem 21 gives f_Y(x) = 1/3.
2. The deficits of Y are ≥ 0 and sum to 1/9. A subset of k events of weight 1/3 has deficit (k − 3)/9. So N_Y(x)
   consists either of three rigid events, or of four events that contain every non-rigid event of Y. In the second
   case six rigid events remain outside it.
3. Either way Y contains ≥ 3 rigid events. Theorem 21 then gives ≥ 12 events in each other context.
4. Choose Y so that this fails:
   * in (10,10,10), (10,10,11) and (10,10,12), let Y be a 10-event context that does not contain x; the remaining
     10-event context has fewer than 12 events;
   * in (10,11,11) with x in an 11-event context, let Y be the 10-event context; the 11-event contexts have fewer
     than 12. ∎

So the "concentrated" alternative of Corollary 22 is gone except in the 10-event context of (10,11,11).

**Lemma 33 (two shapes in dimension 19).** Let W = ψ^⊥ (dimension 18) and A_k = Π_k − |ψ⟩⟨ψ| (rank 9). Exactly
one of the following holds.
* **(i) Eight trines and a tail.** W = T ⊕ L.
  * On each of eight blocks of T, the three projections are trines.
  * On the two-dimensional tail L they are three lines ℓ_1, ℓ_2, ℓ_3, two of which are orthogonal.
* **(ii) Fully generic.** For every pair k ≠ l, W splits into nine two-dimensional blocks on which A_k and A_l are
  lines at an angle strictly between 0 and π/2. There are no one-dimensional sectors.

*Proof.*
1. Decompose W under the pair (A_2, A_3). Write m for the number of two-dimensional blocks (cosines t_j ∈ (0, 1)),
   and n11, n10, n01, n00 for the one-dimensional sectors.
2. Ranks and dimension give n10 = n01 = 9 − m − n11 and n00 = n11, so m ≤ 9.
3. T = Re(A_2A_3) has eigenvalues (t_j² ± t_j)/2 on block j, 1 on the (1,1) sector and 0 elsewhere. Its negative
   eigenvalues are ≥ −1/8. Hence −1 = tr(A_1T) ≥ −m/8, so m ≥ 8.
4. If m = 8, every inequality is tight:
   * t_j = 1/2, A_1 contains the eight negative eigenvectors and avoids every positive one, so the blocks are trines;
   * the ninth direction of A_1 lies in the kernel of T: either in (1,0) ⊕ (0,1), where ℓ_2 ⊥ ℓ_3, or in the
     (0,0) sector, where ℓ_1 ⊥ ℓ_2 = ℓ_3.
5. If some pair has m = 8, relabel to get (i). Otherwise m = 9 for all three pairs, which is (ii).
6. The cases exclude each other. Eight trines leave a tail with triple product 0 (the total is −1), so some tail pair
   is orthogonal, which gives a one-dimensional sector. ∎

**Proposition 34 (dimension 19).**
1. No event is rigid (Corollary 32).
2. No neighbourhood weight equals 1/3: f_Y(x) ≠ 1/3 for every event x and every other context Y. Indeed f_Y(x) = 1/3
   with every event of Y non-rigid would need |N_Y(x)| = 4 and N_Y(x) ⊇ Y, by step 2 above.
3. In shape (i), every event has a nonzero component along its context's tail line, since ||E g_x||² = (9/4)(1/9 −
   c_x) > 0 and E = 0 on T. Moreover, after relabelling ℓ_2 ⊥ ℓ_3 and ℓ_1 = cos φ ℓ_2 + e^{iχ} sin φ ℓ_3 with
   **0 < φ < π/2**:
   * If φ ∈ {0, π/2}, or the tail is (1,1) ⊕ (0,0), then E has no matrix element between the tails of some pair of
     contexts. That pair then has the exact edge formula ⟨g_x|g_y⟩ = 3√(c_x c_y) of Theorem 31, so f = 1/3, which
     contradicts part 2. (This is the d = 19 analogue of Theorem 31's pair sectors.)
   * For 0 < φ < π/2, with tail amplitudes β_b = ⟨ℓ_2|g_b⟩, γ_c = ⟨ℓ_3|g_c⟩, a_a = ⟨ℓ_1|g_a⟩ (|·|² = 9(1/9 − c)) and
     Γ = Σ over the neighbourhood of |tail amplitude|², one gets exactly:
     * f_C(b) = 1/3 + sin²2φ |β_b|² Γ_C(b)/(9c_b) > 1/3;
     * f_B(a) = 1/3 − cos²φ |a_a|² (1 − Γ_B(a))/(9c_a) < 1/3, and similarly for A–C.
     
     The proof uses the vectors ℓ_2 = Σ_b β̄_b g_b ⊥ S_3, ℓ_3 = Σ_c γ̄_c g_c ⊥ S_2, Π_1ℓ_2 = cos φ ℓ_1, and the edge
     formula ⟨g_x|g_y⟩ = 3√(c_xc_y) + 2⟨g_x|E|g_y⟩ with E|_L = |ℓ_1⟩⟨ℓ_1| − 1/2.

**What is left for d_min = 20.**
* Shape (i), including every rotated tail line, is now excluded by Theorem 35 below.
* Shape (ii) remains, but its three pairs cannot all be isoclinic (Theorem 36). At least one pair of reduced
  context spaces must have unequal principal angles.
* If all thirty probabilities are 1/10, every pair must have unequal principal angles: Theorem 55 excludes even
  one isoclinic reduced pair. Nonuniform realizations with one or two isoclinic pairs remain open.

Every remaining event has probability strictly below 1/9. Shape (ii) is not empty at the level of projections.
For example, in each of nine blocks take three real lines:
* β at angle 0 and γ at arccos(1/3), so ⟨β|γ⟩ = 1/3;
* α ∥ β − γ, so ⟨α|β⟩ = −⟨α|γ⟩ = 1/√3.

This gives ranks (9, 9, 9), tr(A_1A_2A_3) = −1, slack exactly 1, E = ±1/6, and every event probability 1/10. It is
consistent with Lemmas 3 and 29 and with the per-event identity ⟨w_x|A_lA_m|w_x⟩ = −c_x. It is nevertheless
**not** a GHZ realization: Theorem 36 uses the pointwise triangle-free condition to show that two of its support
degrees would have to equal 5/2. Thus this convenient projection model cannot supply the missing construction.

Checks: `search/projection_d19.py` (H33's equality structure; both shapes at the projection level; adversarial test of
Lemma 29).

**Event minimality is further away.** n = 30, 31, 32 must be excluded in every dimension with 2d − 7 ≥ n. The slack
of Lemma 29 is 2d − 7 − n, so it grows with d (up to 19 at n = 30, d = 28). The projection method controls only
small slack. n_min = 33 needs a combinatorial argument or an exhaustive search over the partitions (10,10,10) to
(10,11,11), with Corollary 32 and Proposition 34 as pruning rules.

**A direct numerical search does not help yet.** L-BFGS minimised Σ|⟨a|b⟩⟨b|c⟩⟨c|a⟩|² over three orthonormal contexts
containing ψ. Even in dimension 20 with sizes (9, 12, 12) it did not find H33 (14 starts, best 1.1·10⁻⁴), so its
silence in dimension 19 carries no information.

### 2.3 Pointwise support obstructions for (10,10,10) (new, 4 Nov)

These results use the zeros of individual overlaps, beyond the trace constraints of Sections 2.1–2.2.
Theorems 35–36 apply to complex realizations and allow arbitrary orthonormal event bases inside the context spans.
They do not assume those bases respect the two-dimensional projection blocks.

**Theorem 35 (the rotated-tail shape is impossible).** No dimension-19 realization has shape (i) of Lemma 33.

*Proof.* Proposition 34 already excludes the tail endpoints. In the remaining case choose tail phases so that
`ℓ_A = u ℓ_B + v ℓ_C`, with u,v > 0, u²+v² = 1 and ℓ_B ⊥ ℓ_C. Exchange B,C if necessary so u² ≥ 1/2.
Let `p_X,i = √c_i` and `q_X,i = ⟨g_i|ℓ_X⟩` for each context X. They are orthogonal unit vectors. Moreover
`|q_X,i|² = 1 − 9c_i > 0`, by Lemma 3 and Corollary 32. For the overlap matrix `Y_ab = ⟨g_a|g_b⟩`:

    Y p_B = p_A,   Y q_B = u q_A,
    YY† = I/4 + (3/4)p_A p_A† + (u² − 1/4)q_A q_A†.

On every nonzero entry the edge identity `⟨g_a|F|g_b⟩ = 2Y_ab` gives

    Y_ab = 3 p_A,a p_B,b + u q_A,a conjugate(q_B,b).

1. **At most three nonzeros in each row and column.** For a row a, write N for its support,
   `f = Σ_N c_b`, `Γ = Σ_N |q_B,b|²`, and `S = Σ_N p_B,b q_B,b`. The two row identities give

       3p_A,a S + u q_A,a Γ = u q_A,a,
       3p_A,a f + u q_A,a conjugate(S) = p_A,a.

   Hence `f = 1/3 − u²|q_A,a|²(1−Γ)/(9c_a)`.
   N cannot be all ten columns, since then this would give f = 1/3 instead of 1. All q entries are nonzero,
   so Γ < 1 and f < 1/3. Any subset of at least four events in a size-10 context with every c < 1/9 has weight
   greater than 1/3 (its complement has at most six events). Thus |N| ≤ 3. Apply the same argument to Y† for columns.
2. **Disjoint row supports force a connected bipartite graph.** Form D on the ten rows, joining disjoint supports.
   Each row meets at most three columns, each shared with at most two other rows. Therefore every vertex of D has
   degree at least `9 − 3·2 = 3`. On a D-edge ij, the Gram identity gives, with `r_i = q_A,i/p_A,i`,

       r_i conjugate(r_j) = −K,    K = 3/(4u²−1) > 1.

   Every edge reverses the complex phase, so D is bipartite. Each component has at least six vertices, because its
   minimum degree is three. There are only ten vertices, so D is connected. Along even paths the ratio r is unchanged.
   It therefore equals `Rη` on one part and `−Sη` on the other, for R,S > 0 and |η| = 1, with RS = K.
3. **Normalization contradicts K > 1.** Let P,Q be the two parts' probability masses. Orthogonality of p_A,q_A
   and their unit norms imply `P+Q = 1`, `PR = QS`, and `PR²+QS² = 1`. But
   `PR²+QS² = RS(P+Q) = RS`, so RS = 1, contradicting RS = K > 1. ∎

**Theorem 36 (pairwise-isoclinic context spans are impossible).** In dimension 19, the three reduced spaces
`S_k ∩ ψ⊥` cannot all be pairwise isoclinic, meaning that all nine principal cosines of each pair are equal.
In particular no construction consisting of nine identical two-dimensional triples of lines can work.

*Proof.* Denote the reduced rank-nine projections by P_A,P_B,P_C, with `tr(P_A P_B P_C) = −1`.

1. **Odd rank forces identical blocks.** A pair cosine 0 would give trace 0; cosine 1 would identify two reduced
   spaces and make the trace nonnegative. All pair cosines therefore lie strictly between 0 and 1. Choose frames

       Q_A = [I;0],   Q_B = [uI;sI],   Q_C = [vI;tW],

   with u,s,v,t > 0, u²+s² = v²+t² = 1 and W unitary. Put a = uv, b = st. Isoclinicity of B,C implies
   `W+W† = hI`, since their overlap matrix is aI+bW. Thus W has eigenvalues e^{±iθ}. If m eigenvalues have the
   plus sign, the imaginary part of the triple trace is `ab(2m−9)sinθ`. It must vanish. Since 9 is odd, sinθ = 0,
   giving W = ±I. The plus sign makes the trace positive, so W = −I: the triple is nine identical line blocks.
2. **The probabilities become uniform.** Each line block has triple product −1/9. Its three-vector Gram
   determinant is zero, so its squared pair cosines sum to `1+2(−1/9) = 7/9`.
   The sum of its three projections has eigenvalues 4/3 and 5/3. Hence `E² = I/36` on ψ⊥.
   Lemma 3 now gives `(1−c_i)/36 = (1−9c_i)/4`, forcing every c_i = 1/10.
3. **The support would be an impossible design.** Put `p = 1/√10 · 1`. Write the three cross-overlap matrices
   as `X = pp† + x R_A†R_B`, `Y = pp† + y R_A†R_C`, `Z = pp† + z R_B†R_C`, where
   `R_k R_k† = I_9` and `R_k†R_k = I_10−pp†`. The line triple product gives, for s₀ = |x|²,

       YZ† = pp† − (X−pp†)/(9s₀).

   Triangle-freeness makes `(YZ†)_ab = 0` whenever X_ab ≠ 0. Every nonzero X_ab is consequently
   `(1+9s₀)/10`. Its row and column sums are 1, so `X = M/k` for a k-regular 0/1 matrix M, where
   `k = 10/(1+9s₀)` is an integer between 2 and 9. Also

       XX† = s₀I + (1−s₀)J/10,
       (MM†)_ij = k(k−1)/9  for i ≠ j.

   The last quantity counts common neighbours and must be integral. In 2 ≤ k ≤ 9 only k = 9 works, giving
   s₀ = 1/81. The same holds for every pair, whose squared cosines would sum to 1/27 instead of 7/9. ∎

For the explicit model in Section 2.2, s₀ = 1/3 on two pairs already gives the impossible degree k = 5/2.

**Proposition 37 (uniform 30-event constraints and an unweighted obstruction).** Suppose all thirty events have
probability 1/10. These statements do not assume dimension 19.

* Each event's numbers of neighbours in the two other contexts belong to
  **(2,4), (3,3), (3,4), (4,2), (4,3), (4,4)**. Indeed Lemma 14 becomes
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
* Theorems 35 and 36 and the connectivity condition were checked line by line, including:
  * the row identities and the |N| ≤ 3 step;
  * the bipartite D-graph and the RS = 1 contradiction;
  * the odd-rank argument forcing W = −I;
  * the design integrality k(k − 1)/9.
* Proposition 37 was checked line by line, including the A³ = 7A − 6I + 6J counting.
* `tail_obstruction.py`, `construction30_isoclinic.py`, `event30_hoffman.py` and both certificate checkers of §1.10
  run cleanly.

### 2.4 Near-rigidity budgets (new, 4 Nov)

In H33 every event is "rigid" towards the others in a precise sense: Theorem 31's edge formula
⟨g_x|g_y⟩ = 3√(c_xc_y) holds where E vanishes. The operator E = F − (3/2)(1 + |ψ⟩⟨ψ|) measures the deviation, and
Lemma 3 caps it event by event. Writing the cap entrywise gives a budget that holds **in every dimension**.

**Lemma 59 (E-budget).** For every event x of context k and every context l,

    Σ_{y ∈ I_l} |⟨g_y|E|g_x⟩|² = ‖Π_l E g_x‖² ≤ ‖E g_x‖² = (1 − 9c_x)/4.

With phases ⟨g|ψ⟩ = √c > 0 and m the remaining context, the entries are:
* for y ∈ I_l with l ≠ k: ⟨g_y|E|g_x⟩ = ½⟨g_y|g_x⟩ + ⟨g_y|Π_m|g_x⟩ − (3/2)√(c_xc_y);
* for y ∈ I_k, y ≠ x: ⟨g_y|E|g_x⟩ = ⟨g_y|Π_l|g_x⟩ + ⟨g_y|Π_m|g_x⟩ − (3/2)√(c_xc_y), with l, m the two other contexts.

*Proof.* Π_k g_x = g_x, and ⟨g_y|Π_l|g_x⟩ = ⟨g_y|g_x⟩ when y ∈ I_l. Expand ⟨g_y|F|g_x⟩ and subtract
(3/2)(⟨g_y|g_x⟩ + √(c_xc_y)). The bound is Bessel's inequality for the orthonormal set I_l, together with Lemma 3. ∎

On an edge, triangle-freeness kills ⟨g_y|Π_m|g_x⟩, so the entry is ½⟨g_y|g_x⟩ − (3/2)√(c_xc_y). This is the edge
formula with its error term. The rigid values are therefore:
* 3√(c_xc_y) on edges;
* (3/2)√(c_xc_y) for ⟨g_y|Π_m|g_x⟩ on non-edges;
* (3/2)√(c_xc_y) for the common-neighbour overlaps ⟨g_y|Π_l + Π_m|g_x⟩ inside one context.

Lemma 59 caps each event's total squared deviation from these values, separately for each context, by (1 − 9c_x)/4.

**Corollary 60 (covering).** Put δ_x = 1/9 − c_x.
* (a) Fix l ≠ k. Let B_0(x) be the events of I_l that are neither adjacent to x nor share a neighbour with x in
  I_m. Then c_x · Σ_{y ∈ B_0(x)} c_y ≤ δ_x.
* (b) Let D_2(x) be the other events of I_k that share no neighbour with x. Then c_x · Σ_{y ∈ D_2(x)} c_y ≤ δ_x.

*Proof.* For such y both overlap terms vanish, so the entry is −(3/2)√(c_xc_y). Sum the squares and compare with
Lemma 59. ∎

Consequences:
* A rigid event is adjacent to, or at distance 2 from, every event of the other contexts. It shares a neighbour with
  every event of its own context.
* H33 satisfies all of this (`search/ebudget_check.py`: max slack 8·10⁻¹⁶, entry formulas to 10⁻¹⁵, no
  violation).
* For (10,10,10), so in dimension 19, summing gives Σ_{x ∈ I_k} c_x c(B_0(x)) ≤ 1/9, and likewise for D_2.
  With probabilities near 1/10, each event leaves **at most about one event** of each context uncovered. With
  exactly uniform probabilities (all 1/10), |B_0(x)| ≤ 1 and |D_2(x)| ≤ 1.

**Remark 61 (more structure in the generic shape).**
* *Perfect matchings.* In shape (ii), the overlap matrix of every pair of contexts is nonsingular: its singular values
  are 1 and the nine cosines, all positive. By the Frobenius–König theorem each pair support has a perfect matching.
  With the connectivity condition above, each pair support is connected and has a perfect matching.
  Moreover, for every event x, N_l(x) × N_m(x) is a zero block of the nonsingular (l, m) overlap matrix, so
  |N_l(x)| + |N_m(x)| ≤ 10.
* *One isoclinic pair is already restrictive.* Suppose a single pair (B, C) has all nine cosines equal to t. Its
  overlap matrix X then satisfies XX† = t²I + (1 − t²)pp†.
  * For b ≠ b′, Σ_c X_bc X̄_b′c = (1 − t²)√(c_bc_b′) > 0. So every two B-events share a C-neighbour, and likewise
    with B and C exchanged (the disjoint-support graph of Theorem 35 is empty).
  * Counting pairs gives Σ_c C(k_c, 2) ≥ 45, so the pair has at least 35 edges (average degree ≥ 3.5; 35 needs
    five degrees 4 and five degrees 3). About half of its neighbourhoods are therefore heavy (weight > 1/3).
  * Theorem 36 needs all three pairs isoclinic; this constraint holds pair by pair.
* *Transfer form of triangle-freeness.* Take the pair (A, B) and principal frames, with Y − pp† = R_A†DR_B and D
  the diagonal matrix of cosines. The compression through C is Z = Y_AC Y_CB. Then
  Z = pp† + Φ̃Y with Φ̃ = R_A† M D⁻¹ R_A, where M is the matrix of A_C between the principal frames.
  Triangle-freeness reads Φ̃Y = −pp† on the support of Y.
  * Theorem 36 is the case Φ̃ ∝ I − pp†. There the edge entries all become proportional to √(c_ac_b), which leads to
    the design contradiction.
  * In the generic case Φ̃ mixes the rows.

**Why this does not yet close dimension 19.** For spread patterns the budgets are not exhausted. Take probabilities
near 1/10, so each budget is (9/4)(1/90) = 1/40 per context. By Cauchy–Schwarz on the row identities, a row needs
at least:
* about 0.0012 of its budget with three neighbours;
* about 0.0042 with four neighbours;
* exactly the whole budget with two neighbours (so equality is forced there).

Integrality gaps of the Theorem 31/36 type (1/12 or 1/6 against sums of probabilities near 1/9) bite only with
rigid or isoclinic structure, so the generic non-isoclinic case still needs one more idea. Two routes look viable:
1. A design argument for the three transfer matrices Φ̃ simultaneously, generalising Theorem 36.
2. A finite, isomorph-free enumeration of support graphs, followed by exact ϑ certificates. The pruning rules would
   be:
   * connected pair supports with perfect matchings;
   * Proposition 37's degree pairs;
   * Corollary 60.

   With uniform probabilities all of these are purely combinatorial, so the search in `event30_uniform_search.py`
   could be made exhaustive for that sub-case.

### 2.5 Route 1: transfer matrices, aligned triples and symmetric constructions (new, 4–5 Nov)

This section follows route 1 above. It:
* records the transfer structure behind Theorem 36 (Lemma 62);
* characterizes the triples that split into two-dimensional blocks, which contain the most rigid non-isoclinic case,
  E² scalar (Proposition 63);
* constructs the natural examples of the remaining class, where a group acts transitively on each context, and
  identifies why they fail (Proposition 64 and two examples);
* shows that the supports of all these examples already fail rank-free (Theorem 65).

**H33's dimension minimality is still open.** Every example we could construct in the remaining class fails, for an
identified reason, but the general non-aligned case is not settled.

**Lemma 62 (transfer form of triangle-freeness, d = 19).** In shape (ii), Y = Y_AB is invertible. Put
Z = Y_AC Y_CB and Ω = Y⁻¹Z.
1. Ω p_B = p_B. Ω is the matrix, in the B-event basis, of T_B = (Π_A|_{S_B})⁻¹ Π_AΠ_C on S_B. On ran A_B,
   T_B = Q_B E − 1/2, where Q_B is the oblique projection onto ran A_B along (ran A_A)^⊥.
2. For every a ∈ A, the principal submatrix Ω[N_B(a), N_B(a)] is singular, with left null vector
   (Y_ab)_{b ∈ N_B(a)}. Columns of Ω_A = ZY⁻¹ behave the same way.
3. If the three projections are simultaneously block diagonal with two-dimensional blocks (lines α_j, β_j, γ_j;
   "aligned"), then Ω = U_B^† diag(1, λ_j) U_B is normal, with λ_j = conj(τ_j)/|⟨α_j|β_j⟩|² and τ_j the block's
   triple product. If moreover all three pairs are isoclinic, the blocks are identical (Theorem 36, step 1) and
   Ω = λ + (1 − λ) p_B p_B^†. Item 2 then gives Y_ab = (1 − 1/λ)√(c_a c_b) on every edge, the starting point of
   Theorem 36.

*Proof.*
1. Invertibility of Y gives G_A^†Π_C G_B = G_A^†G_B Ω, i.e. Π_AΠ_C = Π_A (G_B Ω G_B^†) on S_B. T_B fixes ψ.
2. For w ∈ ran A_B, Ew = A_A w + A_C w − w/2, so A_A A_C w = A_A (E − 1/2) w. Applying (A_A|_{ran A_B})⁻¹ gives
   item 1's formula.
3. Item 2 is the Hadamard condition Y ⊙ Z = 0 written as Z = YΩ: row a of Y vanishes off N_B(a), so
   (Z_ab′)_{b′ ∈ N_B(a)} = (Y_ab)_{b ∈ N_B(a)} Ω[N_B(a), N_B(a)] = 0.
4. In the aligned case Y = U_A^† diag(1, ⟨α_j|β_j⟩) U_B and Z = U_A^† diag(1, ⟨α_j|γ_j⟩⟨γ_j|β_j⟩) U_B. ∎

So every B-neighbourhood is a singular set of one matrix, whose spectrum {1, λ_j} is fixed by the projection geometry.
* Theorem 36 is the case of a single eigenvalue on p_B^⊥.
* With two or more eigenvalues the edge overlaps are no longer proportional to √(c_a c_b), and integrality is lost.
  The results below show what replaces it in the structured cases.

**Proposition 63 (aligned triples).** Put J_k = 2A_k − 1 on W, so that 2E = J_A + J_B + J_C.
1. *Criterion.* If E² commutes with A_A, A_B and A_C, then every anticommutator {J_k, J_l} is central in the algebra
   generated by the three. In shape (ii), W therefore splits into nine two-dimensional blocks invariant under all
   three projections, each A_k being a line in each block (the triple is aligned).

   Conversely, an aligned triple has E² = ⊕_j ρ_j² 1₂ with ρ_j² = μ_j/4, where μ_j = 1 + 8 Re τ_j and Σ_j μ_j = 1.
2. *E² scalar.* If E² is a multiple of the identity, then E² = 1/36 and all thirty probabilities equal 1/10. Every
   block has Re τ_j = −1/9, and G = I + Y satisfies

       Y³ = (7/9) Y + (2/9)(J − I),    Y_AB Y_BC Y_CA + Y_AC Y_CB Y_BA = (2/9)(J − I)  on each context block.

   * So any two events of a context are joined by three-step paths through the other two contexts.
   * Proposition 37's identity A³ = 7A − 6I + 6J is the unweighted case Y = A/3.
   * Theorem 36's isoclinic triples are the case of nine congruent blocks.
3. *Aligned counting.* An aligned triple has σ = Σ_{k<l} tr(A_kA_l) = 7, so Σ_{k<l} ‖Y_kl‖_F² = 10. Summed over
   all thirty events, the row bound Σ_{y ∈ N_l(x)} |Y_xy|² ≥ c_x/f_l(x) then gives

       Σ_x c_x (1/f_l(x) + 1/f_m(x)) ≤ 20.

   Suppose the probabilities are uniform and every event has three neighbours in each other context. Then equality
   holds, every row is flat, Y = A/3, and Proposition 37 excludes it. **So an aligned dimension-19 realization with
   uniform probabilities (in particular any with E² scalar) has an event with four neighbours in some context.**
4. *Design identities.* In the aligned case put P = Y_AB Y_BA, Q = Y_AC Y_CA and M = Y_AB Y_BC Y_CA on the A-events.
   These matrices commute (all are diagonal in the A-event unitary U_A), M has zero diagonal, and

       P Q (I + M + M^† − P − Q) = M M^†.

   This is the vanishing Gram determinant of every block, written in event coordinates. The B and C versions hold
   too. These identities are the aligned replacement for the isoclinic formulas behind Theorem 36. They constrain
   the support and the weights together, but we have not turned them into a contradiction.

*Proof.*
1. Write K_kl = {J_k, J_l} and X = 2E, so X² = 3 + K_AB + K_AC + K_BC and {J_A, X} = X² − 1 − K_BC.
   * Since X² commutes with J_A, 0 = [X², J_A] = [X, {J_A, X}] = −[X, K_BC].
   * K_BC commutes with J_B and J_C (use J² = 1), hence with J_A = X − J_B − J_C. The same holds for K_AB and K_AC.
   * In each irreducible block the J_k are Hermitian unitaries with scalar anticommutators 2c_kl. They therefore
     represent a Clifford algebra of a positive semidefinite form, whose irreducible representations have dimension
     at most 2.
   * One-dimensional blocks, or two-dimensional ones on which some A_k is 0 or 1, would create one-dimensional
     sectors of a pair. Lemma 33 excludes these in shape (ii).
2. If E² = ρ², Lemma 3 gives ρ²(1 − c_x) = (1 − 9c_x)/4 for every event. Summing over a context gives 9ρ² = 1/4.
   * The spectrum of G is {3, (5/3)⁹, (4/3)⁹, 0¹¹}, and Y1 = 2·1.
   * So (Y − 2/3)(Y − 1/3)(Y + 1) = (2/9)J, which expands to the cubic identity.
   * Its context blocks are the second identity (triangle-freeness kills the diagonal).
3. In the aligned case each block's Gram determinant vanishes, |x_j|² + |y_j|² + |z_j|² = 1 + 2 Re τ_j. Sum over j.
   * The row bound is Cauchy–Schwarz on Σ_{N_l(x)} Y_xy √c_y = √c_x.
   * Count each pair twice, once by rows and once by columns.
   * With c ≡ 1/10 and all degrees 3, the left side is 30 · 2/3 = 20. Equality in Cauchy–Schwarz makes
     Y_xy = √(c_x c_y)/f_l(x) = 1/3 on every edge. ∎

`search/aligned_d19.py` checks item 1 in two ways:
* on random two-valued triples (commutant of dimension 9, central anticommutators);
* on random solutions of [E², A_k] = 0 with tr(ABC) = −1 (always nine 2-dimensional blocks).

It also checks the identities of items 2 and 4 on aligned data.

Without alignment σ is not fixed. On random rank-9 triples with tr(A_AA_BA_C) = −1 and near-trine cosines it took
values on both sides of 7, from 6.985 to 7.010. The counting of item 3 therefore holds only approximately in
general.

**Proposition 64 (covariant configurations).** Let a finite group Γ act unitarily on C^d, fix ψ up to a phase,
preserve each context and act transitively on it.
1. All events have the same probability (1/10 in (10,10,10)). After twisting by the character of ψ, each context
   span is the permutation module Ind_{H_k}^Γ 1, by Frobenius reciprocity, since ⟨g_x|ψ⟩ ≠ 0.
2. Let d = 19, and suppose the three contexts are the same Γ-set with module 1 ⊕ ρ_1 ⊕ … ⊕ ρ_r, multiplicity free.
   * Then each ρ_i occurs in W exactly twice: W ≅ ran A_A ⊕ ran A_B.
   * By Schur's lemma A_k = ⊕_i 1_{ρ_i} ⊗ |ℓ_{k,i}⟩⟨ℓ_{k,i}| with lines ℓ_{k,i} ∈ C², so the triple is aligned with r
     block types.
   * With E_i the primitive idempotents of the orbital (Bose–Mesner) algebra,

         Y_kl = J/10 + Σ_i a_kl(i) E_i,   a_kl(i) = ⟨ℓ_{k,i}|ℓ_{l,i}⟩.

   * The support of Y_kl is a union of orbitals. Each missing orbital is one linear equation on the a_kl(i), and each
     block type needs a singular 3×3 Gram matrix of its three lines.
3. If r = 1 (Γ is 2-transitive), all pairs are isoclinic and Theorem 36 applies. For r ≥ 2 the pairs are isoclinic
   inside each block type only. The configuration then lies in the remaining non-isoclinic case unless all block
   types happen to have the same overlaps.

*Example (S5 on the 2-subsets of {1,…,5}: module 1 ⊕ V4 ⊕ V5, the Petersen scheme).*
* With degrees 3–4, the only triangle-free orbital support is disjointness for all three pairs (the Petersen
  relation). Every other union of orbitals has a degree outside {3, 4} or creates a triangle.
* The vanishing of the "equal" and "meet" coefficients forces a(V4) = −2/3 and a(V5) = 1/3 for every pair, and
  overlap 1/3 on every edge. This is a genuinely non-isoclinic candidate: its pair cosines are 2/3 four times and
  1/3 five times.
* It fails because the two block Gram matrices have determinants **−25/27 and 20/27** instead of 0. Three lines in
  C² cannot have these overlaps.

*Example (Z10 acting regularly: all nine nontrivial characters, r = 9).*
* Write y_kl for the first row of Y_kl, a function on Z10 with sum 1, and x, y, z for the Fourier coefficients of
  y_AB, y_BC, y_AC. Each χ ≠ 0 needs Φ_χ = 1 + 2 Re(x y z̄) − |x|² − |y|² − |z|² = 0.
* Triangle-freeness (S_AB + S_BC disjoint from S_AC) gives the identity
  Σ_χ Φ_χ = 10(1 − ‖y_AB‖² − ‖y_BC‖² − ‖y_AC‖²).
* If all supports have size 3, the right side is ≤ 0, with equality only for flat y = 1/3. Then x(5), y(5),
  z(5) ∈ {±1/3} (±1 would give coinciding lines), and Φ_5 = 2/3 ± 2/27 ≠ 0.
* For the remaining support classes with degrees 3 and 4, a least-squares search finds no solution of the nine
  equations. The smallest residual over 132 classes is 0.41, and Φ_χ < 0 dominates: the Gram matrices would have to
  be indefinite.

`search/covariant_d19.py` checks both examples (the first exactly). Theorem 65 makes the second rigorous and much
stronger.

**Theorem 65 (symmetric 30-event supports, exact).** Let Γ be one of the following, acting in the same way on the
three contexts:
* Z10 or D5, acting regularly (the tri-Cayley supports of Section 1.1);
* A5 or S5 on the 2-subsets of {1,…,5};
* F20 = AGL(1,5) on its ten cosets of an involution;
* Z2⁴ ⋊ Z5 on Z5 × Z2 (translations and even sign changes).

Then every Γ-invariant triangle-free (10,10,10) support H has ϑ(H̄) < 3. **No 30-event GHZ realization in any
dimension, in particular none in dimension 19, has a support invariant under one of these groups.** Γ-covariant
realizations are a special case.

| Γ | maximal invariant supports | max ϑ(H̄) | largest certified bound |
|---|---|---|---|
| Z10 regular | 45 classes | 2.82847 | 2.8295 |
| D5 regular | 18 classes | 2.76659 | 2.7676 |
| A5 or S5 on 2-subsets | 19 | 2.77227 | 2.7733 |
| F20 on 10 cosets | 522 | 2.86603 | 2.867 |
| Z2⁴ ⋊ Z5 | 656 | 2.76659 | 2.7676 |

*Proof.*
* ϑ only grows when edges are added, so maximal triangle-free supports suffice.
* Relabelling a context, automorphisms of Γ and permuting the contexts preserve ϑ.
* Every listed bound is a rational dual matrix with an exact PSD check (`dualcert.exact_upper`).
* Supports with an empty pair have ϑ ≤ 2: two contexts would then be mutually orthogonal and carry total
  probability 2. ∎

Section 1.1 had already scanned the regular cases numerically (tri-Cayley graphs over groups of order ≤ 12). The
certificates make them exact, and the non-regular actions are new.

```sh
python3 search/symmetric_theta.py --certify     # about 5 minutes
python3 search/covariant_d19.py
python3 search/aligned_d19.py
python3 search/transfer_d19.py
```

**Search beyond symmetry (heuristic, not evidence of absence).**
* Method: a dual-guided local search over maximal triangle-free tripartite supports, maximising ϑ(H̄). It adds the
  non-edge with the largest dual multiplier and removes the weaker edge of each triangle this creates.
* (10,10,10), 30 events: best ϑ = 2.93747 after about 10⁴ supports, with exact upper bound 5877/2000 = 2.9385
  (`search/best30_support.json`).
  * It is a 94-edge irregular support.
  * It passes the 3-path screen of Proposition 39 (Section 1.10, merged from `research/ghz-gaps-four-context`:
    any two events of a context are joined by a path through the other two contexts).
  * Its A–B support is disconnected, so it is not a dimension-19 candidate.
  * For comparison, that branch's overnight campaign (about 7·10⁴ scored supports by 22:00) reports 2.9123 as its
    best asymmetric value.
* Z5-invariant supports (two orbits per context, a family containing every family of Theorem 65 and allowing two
  probability values per context): two independent runs stop at ϑ = 2.913434. This matches, to all printed digits,
  the best "C5-double" support of that campaign (2.9134341612, exact bound 1821/625). It is not the family maximum,
  however: the exhaustive F20 screen of Section 2.6 finds a C5-double support with ϑ = 2.91609 (exact bound 2.9171).
* Calibration at (12,12,12), where GHZ graphs exist: it reached ϑ = 2.999988 on a 130-edge graph. That graph is not
  itself a GHZ graph: two solvers agree that ϑ < 3, and all 36 weights are positive.
* Calibration at (9,12,12), where H33 is the unique answer (Theorem 5): it stalled at 2.9451.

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

**What this means for d_min = 20.**
* Every construction in the remaining class that we could build fails, and its support already fails rank-free.
  Theorem 31 puts every dimension-19 realization at exactly 30 events. So the strongest form of the question is
  whether any (10,10,10) support has ϑ(H̄) = 3; a negative answer would give both n_min ≥ 31 and d_min = 20. By
  SDP duality (a theorem of alternatives against the clique-cover dual 3I + J − 3·blockJ), ϑ(H̄) < 3 holds exactly
  when some real symmetric X, supported on same-context pairs and cross non-edges, is negative definite on
  {v : equal context sums}.
* Within dimension 19, Proposition 63 settles the structure of the aligned family. The remaining gap is:
  * aligned triples with non-uniform probabilities;
  * aligned triples with uniform probabilities, as soon as some event has a four-element neighbourhood;
  * all non-aligned triples, where E² does not commute with the projections.

  The E²-scalar sub-case is the natural next target. It has the exact weighted identity of Proposition 63.2, but the
  integrality that closed Proposition 37 is gone once the edge weights vary.

  A first handle on that sub-case is the diagonal of Y⁴ = (7/9)Y² + (2/9)(2J − Y), i.e. (Y⁴)_xx = (7/9)r_x + 4/9,
  where r_x is the squared norm of row x. Split the off-diagonal entries of row x of Y² into three groups:
  * the 9 other events of x's context, with sum 2 − r_x;
  * the 10 − d_l non-neighbours in context l, with sum 1 (the entries vanish on N_l(x));
  * the 10 − d_m non-neighbours in context m, with sum 1.

  Cauchy–Schwarz on each group gives, for every event,

      (7/9) r_x + 4/9 − r_x² ≥ 1/(10 − d_l) + 1/(10 − d_m) + (2 − r_x)²/9,

  with d_l, d_m the two neighbourhood sizes. Consequences:
  * a (3,3) event has r_x ≤ 0.763 and a (3,4) event r_x ≤ 0.705;
  * the saturated types (4,4) and (2,4) of Proposition 37 (r_x = 1/2 and 3/4) attain equality.

  Their two-step rows are therefore flat. For a (4,4) event, every non-neighbour in another context receives 2-path
  weight exactly 1/6, and every other event of its context exactly 1/6. Those counts alone are consistent;
  Theorem 79 below couples the three context pairs and excludes the (4,4) case by a tree-parity argument.

  In each block θ_{k,j} := |⟨t_j|ℓ_{k,j}⟩|² = 4/3 − 3·(squared cosine of the other two lines), where t_j is defined
  below. Since 0 ≤ θ ≤ 1, **every squared cosine lies in [1/9, 4/9]**. Equivalently, every nontrivial singular value
  of every Y_kl lies in [1/3, 2/3]. Applied to e_b − 1/10 this gives, for each event, a squared row norm at most 1/2
  into each other context.

  The blocks give more. Let T be the +1/6 eigenprojection of E, so that 3Y² + 2Y − I − J/2 = W†TW =: q. This is 5/3
  times a rank-9 projection. In block j, T is the line of the unit Bloch vector n̂_j = 3(n_A + n_B + n_C). Call
  block j **k-special** if n_k = −n̂_j. Its squared cosines are then 1/6, 1/6 and 4/9 (the 4/9 for the pair not
  involving k), and τ_j = −1/9. A block is special for at most one context.
  * A (4,4) event x has q_xx = 0. So Tw_x = 0, and its profile lives on the blocks special for its own context.
  * For a (2,4) event x of context k, with four neighbours in context m, the flat rows give q_xz = 0 for every
    z ∈ I_m. So A_m T w_x = 0, and the value q_xx = 3/4 forces x to live on the m-special blocks only.
  * Two events of one context have ⟨w_x|w_x′⟩ = −1/10 ≠ 0, so their profiles share a block. Hence each context
    contains saturated events of at most one of these kinds. There are at most nine special blocks, and therefore
    at most nine (4,4) events. Every other event, of any context, also needs weight on those special blocks; for a
    (4,4) event of A, each B-event needs weight ≥ 1/15 there.

  **The E²-scalar case is a weighted-graph problem.** Conversely, let Y be a Hermitian weighting of a
  triangle-free (10,10,10) support with:
  * zero diagonal blocks;
  * row sums 1 into each other context;
  * Y³ = (7/9)Y + (2/9)(J − I).

  Then I + Y ⪰ 0 is the Gram matrix of a GHZ realization with all probabilities 1/10 and E² = 1/36 (take ψ as the
  normalised sum of one context). The traces tr Y = tr Y³ = 0 leave four multiplicity patterns. Their ranks are
  21, 20, 19 and 18. These are only formal trace possibilities: Corollary 30 excludes 18, and Lemma 78 below
  excludes 20 and 21 by the projection algebra. Thus only dimension 19 can occur. Proposition 37's excluded
  unweighted case is Y = A/3. The weighted problem remains open, now subject also to Theorem 77 and Lemma 78.

**Lemma 78 (scalar-defect rigidity and a support obstruction, 13 Nov).** Suppose a GHZ realization in
contexts (10,10,10) has E² scalar on the reduced event span W=span{g_i}∩ψ⊥. Then its probabilities are 1/10,
its event span has dimension exactly 19, and every cross-context degree is **three or four**. In particular
neither saturated degree type (2,4) nor (4,2) can occur. No reality or support-symmetry assumption is needed.

*Proof.*
1. **Scalar defect forces nine two-dimensional blocks.** If E²=sI on W, Lemma 3 gives
   `s(1−c_i)=(1−9c_i)/4`. Summing over ten events yields s=1/36, and then c_i=1/10.
   Put A_k=Π_k−|ψ⟩⟨ψ|, J_k=2A_k−I on W and X=ΣJ_k=2E, so X²=I/9.
   The central-anticommutator argument of Proposition 63.1 uses no dimension assumption: each
   `{J_k,J_l}` commutes with all three generators. On each irreducible block these anticommutators are
   scalars, so the three generators form a representation of a Clifford algebra on at most three generators;
   its irreducible blocks have dimension one or two. A one-dimensional block would give X=±1 or ±3,
   contradicting X²=1/9. In a two-dimensional irreducible block no J_k can be scalar: its anticommutators
   would then force both other generators to be scalar too. Each J_k is therefore traceless and each A_k
   has rank one in that block. Since rank A_k=9, there are exactly nine blocks: dim W=18.
2. **Pair singular values are bounded.** In one block write a,b,c for the three squared pair cosines and
   τ for the triple product. Proposition 63 gives Re τ=−1/9. The three-line Gram determinant gives
   `a+b+c=7/9`, while `abc=|τ|²≥1/81`. Hence

       a(7/9−a)²−4/81 = (a−1/9)(a−4/9)(a−1) ≥ 0.

   Since 0≤a≤7/9, this forces 1/9≤a≤4/9, and likewise for b,c. Thus every nontrivial squared singular value
   of a pair overlap matrix Y=Y_AB lies in [1/9,4/9]. In positively rephased event coordinates, put
   `p=1/√10 · 1`. The row and column sums of Y are one, and

       Q := (4/9)I + (5/9)pp† − YY† ⪰ 0.

3. **An endpoint row would need too many common neighbours.** Suppose an A-event a has exactly two
   B-neighbours. Its row sum is one, so Cauchy–Schwarz gives `(YY†)_aa≥1/2`. The displayed PSD bound gives
   `(YY†)_aa≤4/9+(5/9)/10=1/2`. Equality makes Q_aa=0; positivity then makes the entire a-row of Q zero.
   Therefore `(YY†)_aa′=1/18` for all nine other A-events a′. Each must share a B-neighbour with a.
   But each of a's two B-neighbours has at most four A-neighbours by Proposition 37, so together they can
   reach at most `2(4−1)=6` other A-events. This contradicts nine. Interchange the contexts to exclude
   every degree-two neighbourhood. ∎

The proof couples a matrix equality case to the actual zero pattern. Its final contradiction cannot be read
from singular values alone. It also closes the earlier degree-two/special-block possibility in the discussion
above. It does **not** say that uniform probabilities imply E² scalar, or exclude general uniform dimension 19.

**A smaller analytic target.** In the existing 8,854-class necessary degree-profile catalog, removing both
degree-two types leaves 476 classes. Theorem 77 excludes 66 of these because they contain a cubic pair,
leaving **410 necessary classes at this stage**. Theorem 79 below further reduces this to 55.
These counts describe profiles, not support graphs or realizable configurations. Every remaining event has type (3,3), (3,4), (4,3), or (4,4).

The next proof target is to couple these remaining zero patterns to Lemma 62's neighbourhood null vectors
and Proposition 63's simultaneous weighted identities. All neighbourhood submatrices must be singular in
transfer matrices arising from the **same three overlap matrices**. Treating their spectra or their singular
submatrices independently loses that compatibility. An exclusion of this subcase would still leave aligned
non-scalar and non-aligned dimension-19 configurations open.

`python search/e2scalar_endpoint.py` checks the exact polynomial factorisation, rational endpoint constants,
counting contradiction and the 476−66=410 profile reduction. The proof itself is analytic, not a numerical
search or an enumeration of those 410 families.

**Theorem 79 (no saturated event in the scalar-defect case, 13 Nov).** Under Lemma 78's hypothesis,
no event has degree type (4,4). Together with Lemma 78 this leaves only **(3,3), (3,4), and (4,3)**.
This is an analytic exclusion for arbitrary complex weights; its proof does not use Theorem 77's enumeration.

*Proof.* Work in positive-state phases, so every pair overlap matrix has row and column sums one.

1. **A degree-three pair row cannot attain squared norm 1/2.** Lemma 78 gives
   `Q=(4/9)I+(5/9)pp†−YY† ⪰0`. If such a row attained 1/2, Q would vanish on that row and
   `(YY†)_aa′=1/18` for all nine other rows. Its three neighbour columns, each of degree at most four,
   must therefore each have degree four and have disjoint sets of other row-neighbours. Write z_j for
   the three nonzero row entries. For each neighbour column, its three other entries must all equal
   `1/(18 conjugate(z_j))`. The column sum gives

       z_j + 1/(6 conjugate(z_j)) = 1,
       |z_j|² + 1/6 = conjugate(z_j).

   Thus every z_j is real and solves `z²−z+1/6=0`. Three such roots cannot sum to one: if m use the plus
   root, that would require `2m−3=−√3`. Consequently the squared norm is strictly below 1/2. In particular,
   **an overlap 2/3 cannot be incident to a degree-three pair row or column**, since its other two entries
   sum to 1/3 and Cauchy–Schwarz would give squared norm at least `4/9+1/18=1/2`.

2. **There could be at most one (4,4) event globally.** For such an event x, sector equality gives
   `Fg_x=(4/3)g_x+(√10/6)ψ`, hence `Ew_x=−w_x/6`, where w_x=g_x−ψ/√10.
   In each scalar-defect two-dimensional block, E has a unique negative eigenline. If x is in context A,
   its nonzero block components therefore occupy A-lines equal to that eigenline. The B- and C-lines
   cannot equal it, since their pair squared cosines are at most 4/9. A (4,4) event in a different context
   would consequently have reduced vector orthogonal to w_x. Its overlap with x would be 1/10, whereas
   saturation forces any nonzero overlap of x to be 1/4. This is impossible. Two such events in one
   context are already excluded by Theorem 57's saturation consequences.

3. **A putative x forces a local tree.** Suppose x∈A has neighbourhoods S⊂B and T⊂C, both of size four;
   put V=B\S and U=C\T, both of size six. The A-special blocks occupied by w_x have squared cosines
   `(1/6,1/6,4/9)` for A–B, A–C, B–C. Indeed on their A-line, `(A_B+A_C)w_x=w_x/3`; the two-line
   projection sum then has smaller eigenvalue 1/3, giving B–C cosine 2/3 and the two A cosines squared 1/6.
   Thus for Y=Y_AB,

       YY† e_x = (1/6)e_x + (1/12)1.

   Since Y_xb=1/4 on S, every a∈A\{x} obeys `Σ_{b∈S}Y_ab=1/3`. Each column b∈S obeys
   `Σ_{a≠x}Y_ab=3/4`. In the incidence graph between the nine other A-events and S, a connected component
   with r A-vertices and c S-vertices must therefore satisfy `r/3=3c/4`, or `4r=9c`. The only nonempty
   possibility within r≤9,c≤4 is (r,c)=(9,4), so this graph is connected. It has at least twelve edges,
   and at most twelve because each b∈S has at most three neighbours besides x. It is therefore a tree,
   and **every b∈S has degree four toward A**. By step 2 and Lemma 78, every b∈S has degree three toward C.
   The same partial-sum argument gives `Σ_{c∈T}Y_AC(a,c)=1/3` for every a≠x.

4. **The third context turns that tree into a parity contradiction.** Saturation of x gives
   `Σ_{b∈S}Y_BC(b,c)=2/3` for each c∈U (Lemma 76's outside-overlap identity). If c had only one S-neighbour,
   that edge would have weight 2/3 at a degree-three B–C row b∈S, forbidden by step 1. Hence every c∈U
   has at least two S-neighbours. There are exactly twelve S–U edges, so **every c∈U has exactly two**.

   Every a≠x has overlap sum 2/3 toward U and hence a neighbour there. Triangle-freeness makes its
   S-neighbourhood disjoint from that neighbour's two S-neighbours, so a has at most two S-neighbours.
   The local tree in step 3 therefore has six A-leaves and three A-vertices with two S-neighbours.
   Suppressing the latter and deleting the leaves gives a tree on the four S-vertices, with three distinct edges.

   For any of those three double-neighbour A-events a, its overlap sum toward V is 2/3. If its total
   B-degree were three, its sole V-edge would have weight 2/3, forbidden by step 1. Its B-degree is thus
   four, and its C-degree must be three by step 2. Its T-overlap sum is 1/3; two T-neighbours would leave
   a sole U-edge of weight 2/3, again impossible. Consequently it has one T-neighbour and **two U-neighbours**.
   Both U-neighbours must have S-neighbourhood equal to the complementary pair of its two S-neighbours.

   The three distinct edges of the contracted tree have three distinct complementary pairs. Each needs
   two distinct U-events, accounting for all six U-events. Every S-vertex consequently belongs to an even
   number of these S-neighbourhoods. Its degree toward U, however, is three. Contradiction. ∎

**Lemma 80 (oriented transfer paths and neighbourhood antichains, 13 Nov).** In the scalar-defect case,
for every ordered pair of distinct A-events a,a′ there is a path `a–B–C–a′`, in this prescribed context order.
The cyclic variants hold too. In particular, in every pair support, no vertex neighbourhood is contained in
another vertex neighbourhood on the same side. Thus both the row and column neighbourhood families are antichains.

*Proof.* Put `M=Y_AB Y_BC Y_CA`. In the aligned block basis M is normal with eigenvalues 1 and τ_j, where
`Re τ_j=−1/9`. Write `M=H+iK`, with H and K Hermitian. Uniform probabilities give `H=(J−I)/9` and K has
spectrum {0, Im τ_j}. For a block's squared pair cosines a,b,c,

    a+b+c=7/9,     |τ_j|²=abc≤(7/27)³,
    ‖K‖² ≤ (7/27)³−1/81 = 100/19683 < 1/81.

If an off-diagonal entry M_aa′ vanished, then `K_aa′=i/9`, contradicting this norm bound. Therefore every
M_aa′ is nonzero, which requires an actual path in the specified order. If `N_B(a)⊆N_B(a′)`, every term in
M_aa′ would vanish: triangle-freeness forbids an edge from N_B(a′) to N_C(a′). This proves the antichain
statement; interchange and cycle contexts for the other versions. The argument permits complex entries and
cancellation; it bounds K as a Hermitian matrix, not entrywise real or imaginary parts of M. ∎

**Lemma 81 (global covering and reflected events, 13 Nov).** In the scalar-defect case, every two distinct
events in the same context share a neighbour. Pairs having neither an edge nor a common neighbour form a
matching between different contexts. Both endpoints of any such pair have degree type (3,3), and every
incident overlap at either endpoint equals 1/3 in positive-state phases.

*Proof.* Call a distinct pair u,v uncovered if it has neither an edge nor a common neighbour.

1. **Uncovered pairs form a matching.** Lemma 59 gives `⟨g_v,E g_u⟩=−3/20` for an uncovered pair.
   Since F has largest eigenvalue 5/3 on W and `‖E g_u‖²=1/40`,

       Σ_v |⟨g_v,E g_u⟩|² = ⟨E g_u,F E g_u⟩ ≤ (5/3)(1/40) = 1/24.

   Two uncovered partners would contribute `2(3/20)²=9/200>1/24`, so each vertex has at most one.
2. **An uncovered pair is an exact reflection, forcing flat edges.** Put R=6E on W; this is a Hermitian
   involution. With `w_u=g_u−ψ/√10`, we have `‖w_u‖²=‖w_v‖²=9/10` and
   `⟨w_v,Rw_u⟩=−9/10`. Cauchy equality therefore gives `Rw_u=−w_v`.
   If z is a neighbour of u, it is not a neighbour of v. Triangle-freeness and Lemma 59 give

       6⟨g_z,E g_u⟩ = 3⟨g_z,g_u⟩−9/10 = −⟨g_z,w_v⟩ = 1/10.

   Thus every overlap incident to u equals 1/3. The row sum into each other context is one, so u has
   exactly three neighbours there. The same argument applies to v.
3. **The two endpoints cannot lie in the same context.** Suppose u,v∈A. In every two-dimensional block
   occupied by w_u, the relation `Rw_u=−w_v` makes the A-line an R-eigenline. If its eigenvalue is ε=±1,
   then the sum of the other two line projections acts there with eigenvalue `1/2+ε/6`. The squared
   cosine from A to either other line is consequently `1/4+ε/12`. For the A–B pair Gram matrix
   `P=Y_AB Y_BA`, this implies, after restoring the common state,

       P e_u = (1/4)e_u − (1/12)e_v + (1/12)1.

   Let S=N_B(u), of size three. Its incident weights are 1/3, and v has no S-neighbours. For each of the
   eight other A-events a, the displayed identity gives `Σ_{b∈S}Y_AB(a,b)=1/4`. Each S-column has sum
   2/3 over these eight rows. A connected component with r rows and c columns must satisfy
   `r/4=2c/3`, or `3r=8c`. Within r≤8,c≤3, the only nonempty possibility is (8,3).
   This incidence graph is therefore connected and needs at least ten edges. But each S-column has
   at most three neighbours besides u, giving at most nine edges. Contradiction. ∎

Thus the support graph's square is the complete graph on thirty vertices minus a possible cross-context
matching. A degree-seven event has no uncovered partner. This is stronger than applying Corollary 60
separately to the three contexts: it uses the common frame operator and the scalar defect to couple them.
As a regression check, the same-context obstruction rejects all 275 saved theta-certified supports in the
cubic-pair archive under the scalar hypothesis. Those supports were already excluded; this is a check of
the new analytic screen, not an additional claim about the unrestricted uniform problem.

**The remaining scalar target now has 55 profiles.** Theorem 79 removes all saturated degree types. Write
`t_AB,t_AC,t_BC` for the numbers of degree-four vertices on either side of each pair; equality of edge totals
makes the two sides agree. The pair edge counts are `30+t_AB`, `30+t_AC`, `30+t_BC`. At each context the two
sets of degree-four vertices are disjoint, so every pairwise sum of the t's is at most ten. Theorem 77 makes
each t positive. Up to context permutation this is exactly

    1 ≤ t₁ ≤ t₂ ≤ t₃,     t₂+t₃ ≤ 10,

which has **55** solutions. All three pair supports are now irregular, with between 31 and 39 edges.
This sharpens the earlier 410-profile reduction; it is not an enumeration of support graphs. The full
scalar-defect problem remains open. The new target is to impose Lemmas 80–81 and the simultaneous weighted
transfer identities on these 55 profiles, rather than searching the already excluded saturated cases.

`python search/e2scalar_support.py` checks the endpoint arithmetic, local component balance, all sixteen
labelled contracted trees as a parity sanity check, the exact transfer norm bound, and the 55 profiles by two
independent descriptions. It also checks Lemma 81’s frame budget and component balance;
`--check-archive` replays its support screen on the 275 archived supports. These analytic proofs do not rely
on a bounded numerical search.

**Bounded feasibility probes.** `search/e2scalar_support_pilot.py` encodes a selected one of the 55 profiles
with triangle-freeness, the earlier necessary support constraints, and Lemma 80's directed paths. Three
30-second probes, at edge-excess triples (1,1,1), (3,3,3) and (5,5,5), all returned **UNKNOWN**: neither a
support model nor a refutation was found within the budget. The summaries and reconstructed CNF hashes
are in `search/e2scalar_support_pilot_results/`. These runs add no exclusions and do not test the full complex
weighted identities. Reproduce one with
`python search/e2scalar_support_pilot.py 1,1,1 /tmp/scalar-111 --seconds 30`.

A second round added Lemma 81's stronger covering constraints with `--scalar-cover` and used
60 seconds per profile; all three runs again returned UNKNOWN. Both rounds are archived explicitly as
inconclusive. These time limits are checked between bounded solver calls, so a call can slightly overrun
its nominal wall-time budget.

**Lemma 82 (scalar case: projectors linear in Y and Y², 15 Nov).** In the scalar-defect case put Z = Y². The
orthogonal projections onto the eigenspaces of Y for the eigenvalues −1, 1/3 and 2/3 (ranks 11, 9, 9) are

    P₋₁  = (9/20)(Z − Y) + I/10 − J/30,
    P₁/₃ = (3/2)I + (3/10)J − (3/4)Y − (9/4)Z,
    P₂/₃ = (6/5)Y + (9/5)Z − (3/5)I − (3/10)J.

P₋₁ projects onto the 11-dimensional space of linear relations among the event vectors. Write ρ_x = Σ_y |Y_xy|²
for the row norm of event x. Then:
* (a) **ρ_x ∈ [1/2, 4/5]** for every event, because the projector diagonals lie in [0, 1].
* (b) **Σ_y |Z_xy|² = (7/9)ρ_x + 4/9** for every event x. This is the diagonal of Y⁴ = (7/9)Y² + (2/9)(2J − Y).
  * The row of Z vanishes on the neighbours of x. Its sums are 1 over the non-neighbours in each other context and
    2 − ρ_x over the rest of x's own context.
  * Cauchy–Schwarz then gives ρ_x ≤ 0.763 for a (3,3) event and ρ_x ≤ 0.705 for a (3,4) event. The lower bounds
    are 2/3 and 7/12.
* (c) With flat weights (every overlap 1/3 on three neighbours), (b) is exactly Proposition 37's gap: the 2-path
  counts force Σ|Z_xy|² ≥ 44/81 against the required 42/81.
  * Weighted rows can close this gap, but only by deviating from flat. The total squared deviation is exactly
    Σ_{x,k} Σ_{y ∈ N_k(x)} |Y_xy − 1/d_k(x)|² = T/6, where T = t_AB + t_AC + t_BC ≤ 15.
  * So every scalar realization is close to flat, and the obstruction is quantitative rather than integral.
* (d) **Real realizations:** Y_AB⁻¹ = J − 9·Y_BC·Y_CA. Hence (Y_AB⁻¹)_ba = 1 on every A–B edge and on every pair
  with no path b–C–a. In the complex case the correction is controlled by the imaginary parts of the triple products,
  as in Lemma 80.

*Proof.* Y1 = 2·1, and Y has the eigenvalues 2/3, 1/3, −1 on 1^⊥ (Lemma 78). The displayed matrices take the
value 1 on their own eigenvalue and 0 on the other three, including y = 2 on 1, where J contributes 30. For (d),
every aligned block has triple product −1/9, so 1/s_j = −9 t_j r_j. ∎

`python search/e2scalar_projectors.py` checks the projector values exactly, the windows in (a)–(b) and the identity
in (d) on random aligned data.

**Computational status (15 Nov, bounded; no exclusions).**
* *Whole-graph SAT.* The branch's encoding with Lemmas 80–81 found neither a model nor a refutation in 30 minutes
  per profile on (1,1,1), (3,3,3) and (1,4,5) (CaDiCaL).
* *Pair catalogue.* The rectangle method of Theorem 77 would fix the A–B support. But genbg counts 122,443,
  3,319,312, 33,805,296 and 156,556,459 bipartite 10+10 graphs with degrees 3–4 and 30 + t edges for t = 1, 2, 3, 4,
  before twin and antichain filtering. That is out of reach as stated.
* *Lifted SDP.* A per-support test using Z ⪰ Y², the projectors of Lemma 82 as linear matrix inequalities and (b)
  in convex form is implemented (`search/e2scalar_lifted_sdp.py`). It cannot be evaluated meaningfully until
  candidate supports exist, because every 30-event support found so far already fails the plain theta test.

Closing the scalar case therefore needs one of two things. Either a quantitative version of (c), showing that a
deviation of total T/6 cannot close the 2-path gap at every vertex at once, or a much smaller support catalogue.

### 2.6 Which symmetries can a 30-event GHZ graph have? (new, 5 Nov)

Dimension 19 forces exactly 30 events in contexts (10,10,10) (Theorem 31). Every statement in this section is about
the support graph alone, so it holds in every dimension, and in particular in dimension 19. Let K be the group of
automorphisms of H that map each context to itself. Two facts from Section 1.10
(Proposition 39 and Corollary 40, from `research/ghz-gaps-four-context`, checked here) drive everything:
* (F1) K acts faithfully on each context. An automorphism fixing a context pointwise is the identity.
* (F2) For contexts A ≠ B, b ↦ N_A(b) is a K-equivariant injection of B into the nonempty proper subsets of A. In
  particular, if K has r orbits on A, it fixes at most 2^r − 2 vertices of B.

**Lemma 66 (minimal transitive groups of degree 10).** Every transitive permutation group of degree 10 contains a
transitive subgroup permutation-isomorphic to one of six groups:
* C10 or D5, acting regularly;
* F20 = AGL(1,5), on its ten cosets of an involution;
* A5, on the ten 2-subsets of {1,…,5};
* 2⁴:5, on Z5 × Z2: translations and even sign changes;
* 5²:8, on two blocks of five points: the two block rotations σ1, σ2 together with t of order 8, where
  tσ1t⁻¹ = σ2 and tσ2t⁻¹ = σ1², so that t² multiplies both blocks by 2.

*Proof.* Let T be a minimal transitive subgroup.
1. *Primitive.* The nine primitive groups of degree 10 are A5, S5, A6, PGL(2,9), M10, S6, PΓL(2,9), A10 and S10.
   * A5 and S5 act on the 2-subsets of five points.
   * The other seven contain A6, acting on the ten splittings of six points into two triples.
   * A point stabiliser A5 of A6 acts on these splittings as on 2-subsets.
2. *Blocks of size 2.* T has an element σ of order 5. It is a 5-cycle on the five blocks and has two point orbits.
   * Suppose T contains a nontrivial sign change k.
     * The σ-module generated by k is ⟨11111⟩, the even-weight code, or everything.
     * T therefore contains C10 or 2⁴:5.
   * Otherwise T embeds into the transitive subgroups of S5 of order divisible by 10.
     * D5 gives the regular D5.
     * F20 gives the coset action of F20.
     * S5 contains a transitive F20.
     * A5 is impossible: its block stabiliser A4 has no subgroup of index 2.
3. *Two blocks of size 5.* Let P be a Sylow 5-subgroup.
   * If |P| = 5, then P = ⟨σ⟩ acts with two 5-cycles. The Frattini argument gives a block-swapping 2-element t
     normalising P. According as t centralises, inverts or acts with order 4 on P, ⟨σ, t⟩ is C10, D5 or F20.
   * If |P| = 25 and some block-swapping t fixes a line through σ1^aσ2^b (a, b ≠ 0), the same argument applies to
     that line.
   * Otherwise t acts on P = F5² with L² = cI, c a non-square. Then t has order 8 and T = P⋊⟨t⟩ = 5²:8. It is
     minimal because no subgroup of order 5 is normalised by a block-swapping element. ∎

**Theorem 67 (no transitive symmetry).** No 30-event GHZ graph, in any dimension, has a context-preserving
automorphism group that is transitive on one of its contexts.

*Proof.* Suppose K is transitive on A. Let M ≤ K be minimal transitive on A; by Lemma 66 it is one of the six groups.
1. By (F1) and (F2) with r = 1, M acts faithfully and without fixed points on B and on C.
2. The orbit sizes of each group leave only these actions on ten points:
   * C10: regular only (the 5+5 and 2+2+2+2+2 actions are not faithful);
   * D5, F20, A5: the transitive action, or two copies of the natural action on five points;
   * 2⁴:5 and 5²:8: a transitive action with one of three point-stabiliser classes.
3. For every such triple of M-sets, the table lists all maximal triangle-free M-invariant supports.
   * Every one has ϑ(H̄) < 3.
   * One representative of every class (classes as defined below the table) carries a rational dual certificate
     with an exact PSD check.
4. ϑ is monotone, so every M-invariant support has ϑ(H̄) < 3. ∎

| minimal group M | actions on (A, B, C) | maximal invariant supports | classes | max ϑ(H̄) | largest certified bound |
|---|---|---|---|---|---|
| C10 | (10, 10, 10) | 50829 | 200 | 2.82847 | 5659/2000 |
| D5 | (10, 10, 10) | 35729 | 74 | 2.76659 | 6919/2500 |
| D5 | (10, 10, 5+5) | 20877 | 97 | 2.80754 | 5617/2000 |
| D5 | (10, 5+5, 5+5) | 24353 | 451 | 2.84853 | 5699/2000 |
| F20 | (10, 10, 10) | 519 | 83 | 2.86603 | 2867/1000 |
| F20 | (10, 10, 5+5) | 223 | 223 | 2.89072 | 28917/10000 |
| F20 | (10, 5+5, 5+5) | 287 | 287 | **2.91609** | 29171/10000 |
| A5 | (10, 10, 10) | 16 | 16 | 2.77227 | 27733/10000 |
| A5 | (10, 10, 5+5) | 19 | 19 | 2.68825 | 6723/2500 |
| A5 | (10, 5+5, 5+5) | 62 | 62 | 2.67517 | 13381/5000 |
| 2⁴:5 | one stabiliser class on all three (3 cases) | 653 each | 130 each | 2.76659 | 6919/2500 |
| 2⁴:5 | mixed stabiliser classes (15 cases) | 425 each | 221 each | 2.52102 | 1261/500 |
| 5²:8 | one stabiliser class on all three (3 cases) | 13 each | 13 each | 2.66644 | 13337/5000 |
| 5²:8 | mixed stabiliser classes (15 cases) | 4 each | 4 each | 2 | 2 |

Here "10" is a transitive action and "5+5" two copies of the natural action on five points. "Classes" counts
supports up to the relabellings induced by automorphisms of M and of the three M-sets. A computer check confirms
that 5²:8 has exactly three conjugacy classes of subgroups of index 10, all with faithful coset actions.

`python3 search/transitive_symmetry.py --certify` reproduces the table.

**Consequences.**
* *Vertex-transitive graphs.* §1.1 checked only the Cayley ones. Suppose the full automorphism group preserves the
  context partition and is transitive on all 30 vertices.
  * The stabiliser of A is transitive on A, and K has index at most 2 in it.
  * So K has orbits (10) or (5,5) on A, and Theorem 67 excludes (10).
  * In the (5,5) case K contains an element of order 5 with two 5-cycles on A. By (F2) it then has two 5-cycles on
    every context.
* *Elements of order 5.* An element of order 5 acts with two 5-cycles on all three contexts ("C5-double") or with a
  single 5-cycle on all three. By (F2), two 5-cycles on A allow at most two fixed points on B.

**Theorem 75 (complete C5-double exclusion, 12 Nov).** No thirty-event GHZ graph, in any dimension,
admits a context-preserving automorphism with two 5-cycles on each of its three contexts. No symmetry of the
realizing vectors, uniform event probabilities, or restriction to real realizations is assumed.

*Computer-assisted proof.* Label the six five-orbits by `A0,A1,B0,B1,C0,C1`. Each of the twelve cross-orbit
blocks is a shift subset of Z5, with cardinality between zero and five. Theorem 44's orbit/context probability
budgets, Theorem 52's Hall condition and Theorem 45's regularity restriction give necessary quotient filters.
For each nonempty triple of blocks, Cauchy-Davenport and triangle-freeness force the three cardinalities to
sum to at most six. The six-node quotient itself must contain a triangle, by Proposition 39. Exhausting all
block counts leaves **2,947,616 labelled quotients**, or **62,891 classes** under context permutations and
within-context orbit swaps. Independent C++ and Python implementations compare the entire labelled sets.

Average a state-weighted Gram matrix over the cyclic action. Its orbit probabilities satisfy
`4/45 < x_i < 1/9` and `x_(2k)+x_(2k+1)=1/5`. Thus every neighborhood mass lies in an exactly computable
rational interval. Maximizing the three-sector harmonic bound over the two-mass rectangle, with upward
rational rounding, excludes **62,198** quotient classes. Twelve exact saturation certificates and 169 exact
probability certificates exclude another 181, leaving **512 quotients**. This averaging is used only for a
rank-free obstruction and does not require an equivariant realization.

Each remaining quotient has a spanning tree of nonempty proper shift blocks. Fix the five relative orbit
translations on that tree and enumerate all triangle-free shift assignments. Independent C++ and Python
counts agree, quotient by quotient: **122,796** normalized assignments remain. Common nonzero multipliers
of Z5 leave **31,084 representatives** (not necessarily pairwise nonisomorphic). Every representative has
an exact exclusion: **10,192** have a same-context pair with no length-three path, so Proposition 39 applies;
the other **20,892** have rational theta-dual bounds at most **598932314483/200000000000 < 3**.
All certificates are graph-bound
and checked by two arithmetic implementations. Numerical optimization only discovers the dual candidates;
integer matrix products and diagonal-dominance bounds verify positivity. No representative is left unresolved. ∎

The full census, analytic derivation, certificates and reproduction instructions are in
`search/c5_double_classification/2026-11-12/README.md`. Run `python search/c5_double_verify_all.py` to rebuild
both coverage stages and replay every certificate, without an SDP solver. Existing theorem numbers are unchanged.

**Consequences and remaining symmetry.**
* Combining Theorems 67 and 75 excludes every vertex-transitive action that preserves the three-context
  partition: the context-preserving kernel would have one ten-orbit or two five-orbits on each context, and
  the latter case contains a C5-double element, as above.
* Every context-preserving element of order five must now have exactly one 5-cycle and five fixed vertices
  in each context. A Sylow 5-subgroup has order at most five: a subgroup of order 25 in S10 contains an element
  with two disjoint 5-cycles. Faithfulness on each context follows from Proposition 39.
* C5-double was **not** the only unexcluded intransitive symmetry. C2, C3 and C4 actions, and the single-5-cycle
  action with five fixed points per context, remain possible subject to the existing restrictions. This is not
  an exhaustive list of group actions. C7 and C9 elements were already excluded by Theorem 42; the previous
  frontier paragraph here incorrectly listed them as open.
* Automorphisms that permute contexts without a transitive action on all thirty vertices, and fully asymmetric
  graphs, are not settled by this theorem. The global bounds remain `30 <= n_min <= 33` and `19 <= d_min <= 20`.

### 2.7 Upper bounds on the dimension (new, 8 Nov)

Corollary 30 bounds d from below: d ≥ (N + 7)/2. This section bounds it from above. A realization spans
d = dim(S_A + S_B + S_C) = rank G dimensions. An upper bound on d is therefore a lower bound on the nullity N − d,
the number of independent linear relations among the event vectors.

*Why this direction could close dimension 19.* Suppose some upper bound, valid for all 30-event realizations, gave
d ≤ 18. Together with Corollary 30 (d ≥ 19), no 30-event realization would exist. By Theorem 31 that excludes
dimension 19, and it would also give n_min ≥ 31. Equivalently, one needs N − d ≥ 12 at N = 30, while Corollary 30
says N − d ≤ 11.

*Baseline.* N − d ≥ 2, from the relations Σ_{x∈I_k}⟨g_x|ψ⟩g_x = ψ for k = A, B, C. The bound is attained:
* by the Z13 graph of §1.4 (rank 37 of 39);
* by the interior-point realization of H37 (rank 35 of 37).

So no bound in terms of N alone beats N − 2, and every useful bound must use more structure.

**Proposition 68 (vector 3-colourings give relations).** Let unit vectors u_x ∈ R^r (x ∈ V(H)) satisfy
⟨u_x, u_y⟩ = −1/2 on every edge of H, a *strict vector 3-colouring*. Then every realization, real or complex,
satisfies

    Σ_x u_x ⊗ Π_x ψ = 0,    Π_x = |g_x⟩⟨g_x|,

that is, r linear relations Σ_x (u_x)_i ⟨g_x|ψ⟩ g_x = 0. If the u_x span R^r, the relations are independent, so
**d ≤ N − r**.

*Proof.* Non-adjacent events are orthogonal, so Π_xΠ_y = 0 off the edges, and ⟨u_x, u_y⟩ = −1/2 on them. Hence

    ‖Σ_x u_x ⊗ Π_xψ‖² = Σ_x c_x − ½ Σ_{x≠y} ⟨ψ|Π_xΠ_y|ψ⟩ = 3 − ½(⟨ψ|F²|ψ⟩ − 3) = 0,

since Fψ = 3ψ. If U = [u_x] has rank r, then the r coefficient vectors ((u_x)_i⟨g_x|ψ⟩)_x are independent, because
every ⟨g_x|ψ⟩ ≠ 0. ∎

In SDP language this is complementary slackness for ϑ(H̄) = 3.
* The dual optimal points are exactly the matrices Z = [2⟨u_x, u_y⟩].
* The primal optimal points are B = (1/3)D*GD with D = diag⟨g_x|ψ⟩, and rank B = d (§1.6). So ZB = 0.
* Write r_v(H) for the largest rank of a strict vector 3-colouring, and d_max(H) for the largest rank on the optimal
  face. Then **d_max(H) + r_v(H) ≤ N**, with equality exactly when the SDP is strictly complementary.
* The context colouring, where u_x is one of three unit vectors at 120° according to the context, has rank 2. It
  gives the baseline.

**Corollary 69 (where vector colourings come from).**
* (a) *Probability-one independent sets.* If K is independent in H with c(K) = Σ_{x∈K} c_x = 1, then
  Σ_{x∈K}⟨g_x|ψ⟩g_x = ψ, because ‖Π_Kψ − ψ‖² = 1 − c(K). Hence N − d ≥ dim aff{1_K : K independent, c(K) = 1}.
  * Every colour class of every proper 3-colouring of H has c(K) = 1. Each class is orthonormal, so c(K) ≤ 1, and
    the three classes carry 3 in total.
  * The same holds for every set in the support of an optimal fractional 3-colouring, since χ_f(H) = ϑ(H̄) = 3 and
    c is an optimal dual solution.
  * Such a fractional colouring λ gives a graph-only colouring Z = 3Σλ_K 1_K1_Kᵀ − J. It is PSD by Cauchy–Schwarz
    (Σλ_K = 3 and Σ_{K∋x}λ_K = 1), and its rank is the affine dimension of the support of λ.
* (b) *Kempe components.* Let Q be a connected component of the bipartite graph between contexts l and m. Then
  c(Q ∩ I_l) = c(Q ∩ I_m).
  * The vectors Π_{Q∩I_l}ψ = Π_{Q∩I_m}ψ of different components are nonzero, mutually orthogonal and lie in
    S_l ∩ S_m. So **dim(S_l ∩ S_m) ≥ c_lm**, the number of components.
  * Swapping the two colours on one component gives a new proper 3-colouring.
* (c) *Dichotomy.* If ϑ(H̄) < 3, some Z = 3I − A with λ_max(A) < 3 is positive definite, so r_v(H) = N. If H is a
  GHZ graph, Proposition 68 and Corollary 30 give r_v(H) ≤ (N − 7)/2.
  * At N = 30 every optimal solution has full support (Corollary 6). So **a strict vector 3-colouring of rank ≥ 12
    certifies ϑ(H̄) < 3 for a 30-vertex graph**, where the usual dual certificate has rank 30.
  * In particular, a 30-vertex graph whose proper 3-colourings have colour classes spanning an affine space of
    dimension ≥ 12 is not a GHZ graph.

*Proof of (b).* The spans of different components are mutually orthogonal: there are no edges between components,
and each context is orthonormal. Decompose ψ = Σ_Q Π_{Q∩I_l}ψ = Σ_Q Π_{Q∩I_m}ψ. Both are decompositions along the
same orthogonal subspaces, so the pieces agree. Every event has a neighbour in each other context, because
Σ_{y∈I_m}⟨g_y|ψ⟩⟨g_x|g_y⟩ = ⟨g_x|ψ⟩ ≠ 0. So every component meets both contexts and its piece is nonzero. ∎

**Proposition 70 (rigid events and components).** For each labelling (A; B, C) of the contexts,

    N − d = dim(S_A ∩ (S_B + S_C)) + dim(S_B ∩ S_C) ≥ min(ρ_A + 1, |I_A|) + c_BC,

where ρ_A counts the rigid events (c = 1/9) of A. **H33 attains it: 9 + 4 = 13.**

*Proof.* The relations form the space {(u_A, u_B, u_C) ∈ S_A × S_B × S_C : u_A + u_B + u_C = 0}. Projecting onto
u_A gives the equality.
* A rigid event has Eg_a = 0 (Lemma 3), i.e. g_a = 2Π_Bg_a + 2Π_Cg_a − 3⟨ψ|g_a⟩ψ ∈ S_B + S_C.
* ψ also lies in S_A ∩ (S_B + S_C), and it is outside the span of the rigid g_a unless all of A is rigid.
* The second term is Corollary 69(b). ∎

**Lemma 71 (pair and triple intersections).** For contexts k ≠ l, **dim(S_k ∩ S_l) ≤ 1 + (|I_k| + |I_l| − 18)/2**.
If N ≤ 53, then S_A ∩ S_B ∩ S_C = span ψ.

*Proof.* Let U = (S_k ∩ S_l) ⊖ ψ and let m be the third context.
1. For a unit u ∈ U, Eu = Π_m u + u/2. So ⟨Eu|Π_k + Π_l|Eu⟩ = ⟨Π_mu|Π_k + Π_l|Π_mu⟩ + 2‖Π_mu‖² + 1/2 ≥ 1/2.
2. Sum over an orthonormal basis of U:
   dim U/2 ≤ Σ_{x∈I_k∪I_l} ‖Π_U Eg_x‖² ≤ Σ_{x∈I_k∪I_l} (1 − 9c_x)/4 = (|I_k| + |I_l| − 18)/4.
3. On (S_A ∩ S_B ∩ S_C) ⊖ ψ, E = 3/2 and ⟨Eu|F|Eu⟩ = 27/4. Summing over all events gives
   (27/4)·dim ≤ (N − 27)/4. ∎

H33's two line contexts attain the first bound: dim(S_B ∩ S_C) = 4. **At (10,10,10)** every pair intersection has
dimension at most 2, so the bipartite graph between any two contexts has at most two components.

**Proposition 72 (inertia, and dimension 19).** Let s_1, …, s_{d−1} be the eigenvalues of S = A_A + A_B + A_C on
ψ^⊥. Put k₁ = #{s_i ≤ 1} and k₁⁻ = #{s_i < 1}. Then

    α(H) ≤ N − d + k₁   and   α(H) ≤ d − k₁⁻.

In dimension 19 (N = 30), at most two s_i are ≤ 1 and at most one is ≥ 2. Hence **a dimension-19 realization has
α(H) ≤ 13.**

*Proof.* G = I + Y has the eigenvalues 3, the s_i, and 0 (N − d times). For an independent set I, G[I] is the
identity. So interlacing gives at least |I| eigenvalues ≤ 1 and at least |I| eigenvalues ≥ 1.

In dimension 19 the eighteen s_i satisfy Σ s_i = N − 3 = 27 and Σ f(s_i) = (N − 27)/4 = 3/4, with
f(s) = s(s − 3/2)². The second identity is Σ_x ‖Eg_x‖² (Lemma 3). The function f is concave on [0, 1] and convex on
[1, ∞). Suppose k ≥ 3 eigenvalues are ≤ 1, with sum T.
* The small eigenvalues cost at least ⌊T⌋f(1) + f(T − ⌊T⌋).
* The others cost at least (18 − k)·f((27 − T)/(18 − k)).
* For k = 3 the total is smallest with three eigenvalues equal to 1 and fifteen equal to 8/5, giving
  3/4 + 6/25 = 0.99 > 3/4. Larger k costs more.
* An eigenvalue ≥ 2 costs at least f(2) = 1/2, so two of them would exceed 3/4. ∎

**Remark (two further bounds; neither can reach 18).**
* *Spectral conditioning.* Cauchy–Schwarz on the two moment identities gives
  (3/2)(d − 1) ≤ N − 3 + ½√((N − 27)·tr S⁻¹). A large d therefore needs small eigenvalues of S, i.e. near-relations.
* *Pataki's bound* on the extreme points of the optimal face, which has m = #non-edges + 2 linear constraints,
  gives a real realization with d(d + 1)/2 ≤ m. This bounds the *smallest* dimension of a graph. At N = 30, d ≤ 18
  needs m < 190, i.e. more than 247 edges, which no triangle-free graph has (Mantel: at most 225). The complex
  version (d² ≤ 2·#non-edges + 2) fails the same way.

**Checks.** `python3 search/upper_bounds.py` (log `search/upper_bounds.log`) prints the eigenvalue gaps behind each
numerical rank. Notes on the columns:
* d_max is the largest rank on the optimal face. It is the dimension for H33, H36 and Perkel, whose optimal face is a
  point.
* "Prob-1 sets" are the independent sets with c(K) = 1 for the interior-point probabilities.

| graph | N | d_max | r_v | d_max + r_v | prob-1 sets (number, affine dim.) | Prop. 70 | N − α + k₁ | spectral | Cor. 30 |
|---|---|---|---|---|---|---|---|---|---|
| H33 | 33 | 20 | 13 | 33 | 17, 5 | **20** | 21 | 23.9 | 20 |
| H36 | 36 | 26 | 10 | 36 | 6, 4 | 34 | 33 | 27.4 | 22 |
| H37 | 37 | 35 | 2 | 37 | 3, 2 | 35 | 36 | 75 | 22 |
| Z13 (39) | 39 | 37 | 2 | 39 | 3, 2 | 37 | 38 | 45.0 | 23 |
| Perkel | 57 | 37 | 20 | 57 | 60, **20** | 55 | 38 | 46.2 | 32 |

* **Strict complementarity holds on all five graphs.** It is exact for H33, H36, Perkel and Z13 (exact ranks on both
  sides) and numerical for H37. So N − r_v is exactly the largest realization dimension of each of these graphs. On
  them no upper bound valid for all realizations can beat it, and every other bound here is weaker. It is not
  automatic, though; see "Is d_max + r_v = N automatic?" below.
* *Exact certificates.* Each gives d ≤ N − rank for every realization, real or complex.
  * H33. Z has 2 on the diagonal and −1 on edges, and the following off-edge entries:
    * 1/2 between two points;
    * 0 between a point and a line missing it;
    * 0 between parallel lines of one context;
    * 1/6 between intersecting lines, in any contexts;
    * 1 between the two copies of a line.

    Z is PSD of rank 13, so d ≤ 20. It is one point of a one-parameter family of rank-13 colourings. With
    Corollary 30 this **reproves that every realization of H33 has dimension exactly 20**, without Theorem 5's
    uniqueness argument.
  * H36. Z = (36/5)P₋₄ = −(A³ − 10A² + 16A)/40, where P₋₄ projects onto the −4 eigenspace of the adjacency matrix. It
    has rank 10, so d ≤ 26.
  * Perkel. Its 60 independent 19-sets cover every vertex 20 times. The uniform fractional colouring gives a colouring
    of rank 20, so d ≤ 37.
  * §1.6 proved uniqueness for H36 and Perkel only among real realizations. **Complex realizations cannot exceed 26
    and 37 either.**
* For H33 the probability-one sets give only 5 of the 13 relations, while Proposition 70 (nine rigid points, four line
  components) gives all 13. For Perkel the sets alone give all 20.

**Is d_max + r_v = N automatic? No** (8 Nov, `search/strict_complementarity.py`; numerical except Lemma 73).
* It holds on all 21 GHZ graphs from our searches and constructions: H33, H36, Perkel, the 14 tri-Cayley hits over
  Z13 and Z14 (r_v = 2 or 3), and the affine graphs H(4,3), H(4,4), H(4,5), H(5,3) (r_v = 13, 5, 6, 4).
* It also held on most graphs derived from these: disjoint unions and random gluings of H33, H36 and H(4,3), vertex
  deletions of affine graphs, and Perkel, Z13 and H37 with random extra edges. The exceptions are below.

**Lemma 73 (adding an edge).** Let G be a GHZ graph and let e = xy join two events in different contexts with no
common neighbour. Then G + e is again a GHZ graph. Let [z₋, z₊] be the range of Z_xy over the strict vector
3-colourings of G; it contains −1 (the context colouring). If z₋ < −1 < z₊, then d_max(G + e) = d_max(G) and
r_v(G + e) = r_v(G). In particular, equality for G gives equality for G + e unless −1 is an endpoint of [z₋, z₊].

*Proof.* G + e is triangle-free and still three-coloured by the contexts, and the realizations of G remain
realizations. Let B be optimal for G + e and Z a colouring of G. Then ⟨Z, B⟩ = 3 tr B − ⟨J, B⟩ + 2(1 + Z_xy)B_xy
= 2(1 + Z_xy)B_xy ≥ 0. Both signs of 1 + Z_xy occur, so B_xy = 0. Hence B is optimal for G and the primal faces
agree. The colourings of G + e are those of G with Z_xy = −1. This hyperplane meets the relative interior of the
colouring face of G, so the largest rank is unchanged. ∎

**A counterexample.** Let E' consist of eight new edges added to Perkel's graph, each joining two events in different
contexts with no common neighbour. In the (context, index) labels of `search/perkel.json` they are (1,11)–(2,9),
(0,10)–(2,0), (0,4)–(1,6), (0,14)–(2,4), (0,12)–(2,5), (0,18)–(2,17), (1,18)–(2,16) and (0,7)–(2,6). Then
Perkel + E' is a GHZ graph, and Perkel's realization B_P (all probabilities 1/19) is still optimal for it.
* *No realization uses the new edges.* Over the optimal face every B_e (e ∈ E') stays within [−2·10⁻⁷, 8·10⁻⁷]; an
  edge of Perkel carries 5.8·10⁻³. Forcing B_e = ±10⁻⁴ on one of them lowers the value. So the face is {B_P} and
  d_max = 37.
* *The colourings collapse.* They have range in ker B_P, so in exact coordinates (an integer basis of ker(A + 3I))
  they form a 31-dimensional affine family of 20 × 20 matrices.
  * Random 4-dimensional sections carry positive margin (≥ 0.05).
  * Random 5-dimensional sections carry none (|margin| ≤ 2·10⁻⁹).
  * So r_v = 4, and d_max + r_v = 41 < 57.
* *Why.* With the other seven new edges fixed at −1, the range of Z_e + 1 over the colourings of Perkel is [0, ·]
  for each new edge, and {0} for two of them. So each new constraint only touches the colouring face: this is the
  endpoint case that Lemma 73 leaves open. For a control set E'' of eight other random edges the ranges contain 0
  in their interior (for example [−0.8, 2.4]). Applying the proof of Lemma 73 to all eight edges at once then gives
  d_max = 37 and r_v = 20, which is what the computation finds.
* Two random 12-edge augmentations of Perkel show the same signature (margin ≈ 2·10⁻⁵ on ker B_P).

*Support graphs.* In the counterexample all eight new edges are unusable by every realization. Deleting them gives
back Perkel, where equality holds. In a support graph, i.e. the non-orthogonality graph of an actual realization,
every edge carries a nonzero overlap in that realization, so such edges cannot occur. Whether
d_max + r_v = N holds for every support graph is open. Random 14- and 16-edge augmentations of Perkel are too
degenerate numerically to decide.

In any case equality concerns the largest realization, while dimension 19 concerns the smallest. So only the
inequality of Proposition 68 is available for that question.

**What this means for dimension 19.** A dimension-19 support (30 events, contexts (10,10,10)) must satisfy:
* r_v(H) ≤ 11. In particular, the colour classes of all proper 3-colourings, and all supports of optimal fractional
  3-colourings, together span an affine space of dimension at most 11.
* At most two components between any two contexts, and dim(S_k ∩ S_l) ≤ 2 (Lemma 71).
* α(H) ≤ 13 (Proposition 72).

None of the upper bounds comes near 18.
* There are no rigid events (Corollary 32) and at most two components per pair. So the combinatorial sources of
  Proposition 70 give at most three relations.
* The inertia bound does not cut the best near-miss support (`search/best30_support.json`), which has α = 10.
* Every bound here also applies at the largest-rank point of the optimal face. A bound that closes the case must
  therefore be at least as strong as N − r_v.

The natural certificate for an upper-bound proof of d_min = 20 is a vector 3-colouring of rank ≥ 12 on every
candidate support. That is less than a full dual certificate needs. But by Corollary 69(c), finding one on every
30-vertex candidate is still equivalent to proving that no 30-event GHZ graph exists.

---

## 3. Four-context Kochen–Specker sets

**Update on the bounds.** Sections 2–2.1 now give n ≥ 30 and d ≥ 19 for three-context GHZ graphs (Corollaries 6, 30).
In dimension 19 the positive support must have exactly 30 events in contexts (10,10,10) (Theorem 31). Some
subsections below were written earlier and still say "≥ 28 rays" or "d ≥ 17" for the K4-free route (Route A). The
improved values ≥ 30 and d ≥ 19 apply there. The condition "d ≤ 16" (then every ray lies in a K4) becomes d ≤ 18.
These bounds come from a three-context GHZ graph at every ray, so they cannot exceed d_min(GHZ) ≤ 20 (H33). They say
nothing about Route B, where the best bound is d ≥ 6.

**Reduction.** Take four orthonormal bases `B_1, …, B_4` of `C^D` such that no 4-tuple (one vector from each) is pairwise
non-orthogonal. That is, their 4-partite non-orthogonality graph is K4-free. Then `B_1 ∪ … ∪ B_4` is a KS set.

*Proof:* a KS colouring must pick one vector per basis, and the picked vectors must be pairwise non-orthogonal.

The converse holds when the union contains no further bases. In general, extra bases inside the union could help,
and this route stays open (see below).

**Necessary local structure (K4-free case).** Fix `w ∈ B_4`. Its neighbours `N_k(w) ⊂ B_k` (k = 1, 2, 3) are
orthonormal, `w ∈ span N_k(w)` (since B_k is complete), and the non-orthogonality graph on `N(w)` is triangle-free.
So `(w, N(w))` is a **three-context GHZ paradox with state w**. By Section 2:

* every ray is non-orthogonal to **at least 30** rays of the other three bases (Corollary 6; 28 by Theorem 2);
* `D ≥ 19` (Corollary 30; 18 by Corollary 6).

So a K4-free four-context KS set would contain a three-context GHZ graph at every vertex. This
also recovers the paper's Theorem 4: shared vectors between bases are impossible in this setting.

**Searches (negative so far).**

* `search/k4opt.py` minimizes `Σ_{4-tuples} Π_{pairs} |<v_a|v_b>|²` over four real orthonormal bases, for
  D = 8, 12, 17, 20, 24 with 2 random starts each. The minimum stays at 37–50% of the Haar-random value and never
  approaches 0. This is weak evidence only: the landscape is highly non-convex, and any solution is non-generic.
* In the group-covariant ansatz `B_k = {U_g v_k}`, with an abelian G acting regularly, edges come from the Fourier supports of the
  unimodular functions `ū_k u_l`. Unimodular functions with small Fourier support are essentially functions on
  quotient groups. This makes that ansatz tensor-product-like, i.e. Bell-type, which the paper argues cannot work
  with fewer than four contexts. So a genuinely new structure is needed.

**Input from Lisoněk–Badziąg–Portillo–Cabello, PRA 89, 042101 (2014) and Cabello, arXiv:2011.13790.**

1. *The 21-ray, 7-basis set (d = 6) needs exactly 5 contexts* (`ks/ks21.py`, exact arithmetic in Z[ω]).
   * Its orthogonality graph has 105 edges and is exactly the line graph of K7, with no hidden orthogonalities. So its clique cover number is 5.
   * Any 4 orthogonal groups cover at most 18 of the 21 rays.
   * A 5-cover: B1, B2, B3 plus the two triangles {45,46,56} and {47,57,67} of the K4 on {4,5,6,7}, each completed to a basis with 3 new rays (`ks/ks21_cover5.py`).
   * Result: a 27-ray KS set covered by **5 contexts in d = 6**. This ties the Mermin star's 5 contexts in a lower dimension (6 instead of 8).

2. *Theorem 4 of the paper and the K4-free criterion assume that the four covering bases are the only bases.*
   * Both arguments put ψ = v₀ and use only the covering contexts.
   * A general KS set V ⊂ B1 ∪ … ∪ B4 can also contain **internal bases** that mix rays from several B_k. A KS colouring must hit each of these exactly once too.
   * A pairwise non-orthogonal transversal (v1, …, v4) is then not a colouring if some internal basis avoids all four rays. So a K4 is allowed, as long as every K4 is "blocked" by an internal basis.
   * This is exactly the mechanism of Cabello's true-implies-false sets (01-gadgets). It is also how the 7-context set works: its 7 bases are internal to any 5-cover.
   * So the general four-context problem is strictly larger than the K4-free one. Theorem 4's "disjoint" conclusion, and "no parity proof", are proven only in the K4-free setting.

3. *Dimension constraints in the general setting.*
   * A 4-context KS set has |V| ≤ 4d rays.
   * The smallest KS sets have 18 rays in d = 4 (proven minimal) and at least 24 rays in d = 3 ([computer-assisted lower bound][ks-bounds]). Both exceed 4d, so **d ≥ 5**.
   * In d = 6 the only known KS set with ≤ 24 rays is the 21-ray set above, which needs 5 contexts.
   * Lisoněk et al. exhaustively list vertex-transitive "parity" candidates up to 31 vertices: 18 (d=4), 21 (d=6), 26 (d=4), 27 (d=6), 30 (d=4). Every one other than the 21-ray set violates |V| ≤ 4d.

### 3.1 Gadgets inside the four covering bases: what is possible (new)

**Gadget lemma.** Take a three-context GHZ paradox (ψ; I_1, I_2, I_3) and complete each I_k to an orthonormal
basis B_k. In any KS colouring of any set containing B_1, B_2, B_3, f(ψ) = 0. Proof: if f(ψ) = 1, every ray
orthogonal to ψ is 0, so the 1 of B_k lies in I_k. Those three rays are pairwise non-orthogonal, which is a triangle in H.
So each new GHZ graph (H36, H37, H39, Perkel) is a "**0-gadget for ψ that uses only 3 bases**". A four-context KS set is
then exactly a fourth basis B_4 all of whose rays are forced to 0, using only the internal bases of the union.

**Linking lemma (internal bases inside 4 bases).** Let B' ⊂ B_1 ∪ … ∪ B_4 be an orthonormal basis different from the B_k.
Then its pieces A_k = B' ∩ B_k span mutually orthogonal subspaces. In the two-basis case, W = span(A_k) = span(B_l \ A_l)
is spanned by subsets of **both** B_k and B_l. Each such common coordinate subspace W yields exactly two new bases,
and the classical constraint is only "B_k has its 1 inside W iff B_l does".

**Measured on the actual constructions** (`ks/ghzgeom.py`, `ks/ghz_gadget.py`, `ks/ghz_gadget2.py`):
* For H36 (d = 26): S_k ∩ S_l = span(ψ) exactly and dim (S_k + S_l)^⊥ = 3.
* For Perkel (d = 37): S_k ∩ S_l = span(ψ) and (S_k + S_l)^⊥ = 0.
* So the three GHZ contexts share **no** common coordinate subspace other than through ψ, and the only available links
  are B_4 ↔ B_k via S_k or S_k^⊥.
* Completing H36 with every link we could create gives 90–104 rays and 4–6 internal bases. The union is
  **KS-colourable** (SAT). A surviving colouring puts its B_4-one on a ray orthogonal to ψ; nothing forces those rays to 0.
* Conclusion: one GHZ gadget plus links forces only ψ. Each of the other d − 1 rays of B_4 needs its own forcing
  mechanism, and that mechanism must reuse the same three bases.

**Symmetric lifting = unimodular phase problem (lemma).** Suppose an abelian group G with |G| = D permutes all four
bases regularly, so the Gram matrix is G-invariant. Then each Fourier block of W is a 4×4 matrix with zero diagonal and
W² = 2W + 3I. This forces it to be 4|v⟩⟨v| − I with |v_a| = 1/2. So every basis is a G-orbit of a Fourier-flat vector with
phase function u_a, and rays (a, g), (b, h) are non-orthogonal iff h − g ∈ T_ab = supp FT(ū_a u_b).
* **Quadratic phases (stabilizer bases) never give a K4-free set.** The supports are cosets β_b − β_a + R_ab, so
  x_a = β_a is always a K4. This is why Pauli/Mermin-type constructions need a fifth context.
* **Cubic phases** over Z₂ⁿ, n = 5…8 (`ks/covariant4.py`, hill climbing on the exact K4 count): best K4 counts per vertex
  were 24, 96, 204, 214 (one search per n). None reached 0. A K4-free solution must also satisfy Σ_a |T_a4| ≥ 28 and
  D ≥ 17 (Section 2), which rules out n ≤ 4 and most of n = 5.

**Alphabet search, d = 6** (`ks/alphabet6.py`, `ks/ks4search.py`). All 1365 rays with entries in {0, 1, ω, ω²} and
their 1609 bases. Local search over 4-tuples of bases, counting all internal bases and KS colourings exactly by SAT:
the best unions contain 16 internal bases but still have ≥ 162 KS colourings.

**Two routes, two different dimension regimes.**
* **Route A: four bases are the only contexts (K4-free).** Every ray's neighbourhood is a three-context GHZ paradox.
  So d ≥ 17 and each ray is non-orthogonal to ≥ 28 others, **also over ℂ**: the trace identity uses only Hermitian
  projectors, and every term of tr(Π₁Π₂Π₃) vanishes. Every construction built from the GHZ graphs lies here or uses
  them as gadgets, which also needs d ≥ 17.
* **Route B: internal bases block the K4s.** KS demands *exactly* one 1 in every basis of the set. This is stronger
  than exclusivity, so neighbourhoods need not be GHZ paradoxes, and the bounds above do not apply. The only bound
  known here is d ≥ 5 (|V| ≤ 4d against known minimal KS sizes). Small-dimensional attempts (d = 6–8 alphabets) belong
  to this route and need small Cabello-type gadgets, not GHZ graphs.

**Refinement: when does a KS set contain a GHZ graph?** Let V be covered by B_1, …, B_4 and take w ∈ B_4.
* The rays non-orthogonal to w lie in B_1, B_2, B_3, and each restricted context has probability 1 in state w.
  So θ(G_w) = 3.
* If those rays contain **no** pairwise non-orthogonal triple, then α(G_w) = 2. G_w is then a three-context GHZ
  graph (Theorem 1) and **d ≥ 17**.
* Hence a four-context KS set with d < 17 must have, for **every** ray w, such a triple among the rays non-orthogonal
  to w. Every ray lies in a pairwise non-orthogonal 4-tuple, and all of these must be killed by internal bases
  ("Route B everywhere").
* Illustration (`ks/ks_neighbourhood.py`): in the 21-ray d = 6 KS set, the paradox derived from any ray w has
  10 events, clique cover 3, α = 2 but θ = 2.5. Its contradiction is a parity argument over 5 contexts, which the
  exclusivity graph does not capture. This is why KS sets exist far below the GHZ dimension bound.

### 3.2 Reversing the Xu–Chen–Gühne reduction (arXiv:2001.07656)

XCG turn a KS set into a GHZ-type proof. Take a ray ψ as the state and delete ψ and all rays orthogonal to it. The
remnants of the bases become *equality* contexts. Their GHZ-type proofs are more general than Theorem 1: their
minimal 10-event proof (from the 18-ray CEG set) has clique cover 4, α = 3, θ = 3.5 (`ks/xcg10.py`).

**Reverse-XCG criterion (proved).** S = B_1 ∪ … ∪ B_4 is KS **iff** for every u ∈ B_4 the XCG reduction of S at u is
classically infeasible. Proof: every KS colouring has exactly one 1 in B_4, and its restriction solves the reduction at
that ray. Conversely, a solution at u extends by f(u) = 1 and f = 0 on rays orthogonal to u.
* A GHZ graph (H36, H37, H39, Perkel) supplies the certificate at u = ψ.
* Reversing the reduction means supplying d − 1 further certificates, one for each u ∈ B_4 \ ψ, inside the same three
  bases. Route 1 gets them as symmetry images; Route 2 gets them from equality-type certificates built from
  internal bases.

**Abelian Route 1 with our graphs is blocked by cosets.** In a G-covariant construction, ψ's neighbours in B_k sit at
positions T_k ⊂ G with |⟨ψ|·⟩|² = 1/m each (uniform for H36, H39, Perkel). This requires a unimodular phase function
whose Fourier transform has constant modulus on T_k ("plateaued").
* If T_k = c_k + H is a coset of a subgroup, the neighbourhood Gram matrix depends only on H. It then has rank ≤ m
  (12, 13, 19), below the GHZ bound 17 and the rigid ranks 26 / 37 / 37. So this case is **impossible (proved)**.
* Non-coset plateaued supports: in Z_D (D = 26–48), random 12-element supports never admit such a function (residual
  ≥ 1; `ks/flatsupport.py`); only subgroup supports do. Non-coset plateaued functions do exist over Z₂ⁿ (Boolean
  plateaued functions), but there the support sizes are powers of 4, not 12, 13 or 19.
* The non-uniform example H37 (rank ≥ 32) is not covered by this argument.

### 3.3 Route 1 with non-abelian symmetry, and with H37

**General covariant setting.** Let a group Γ (|Γ| = D) act regularly on all four bases. Then B_4 = {δ_g} and
B_k = {λ_g b_k} with b_k a unitary element of ℂ[Γ]. The union is KS iff the neighbourhood of δ_e is
triangle-free. ψ = δ_e's class-k neighbours are λ_g b_k with b_k(g⁻¹) ≠ 0.

**Commuting-span obstruction (proved).** In any three-context GHZ paradox the context spans S_k cannot pairwise
commute. Otherwise F = Π₁+Π₂+Π₃ is diagonal with eigenvalues in {0,1,2,3}, and Σ f(f−1)(f−2) = 6·#{f = 3} ≥ 6 > 0,
contradicting the trace identity.
* **Consequence for Route 1, any group (abelian or not):** if the neighbour positions of each class are cosets of
  subgroups (b_k supported on a coset), the spans S_k are coordinate subspaces ℂ[·] of ℂ[Γ]. These commute, so the
  construction is **impossible**. This strengthens the abelian result of §3.2.
* **Our four graphs:**
  * H36, H39 and Perkel have S_k ∩ S_l = span ψ (`ks/intersections.py`).
  * H37 has context sizes 12, 13, 12, which forces trivial subgroup intersections.
  * Their natural placements (tri-Cayley over Z₂×Z₆, Z₁₃, Z₁₉, i.e. each class on a coset or a coset minus a point)
    collapse every class into one ℂ[H] of dimension ≤ 19, so they are excluded.
* Route 1 therefore needs **non-coset supports** for the b_k. Unitarity of b_k with support on a prescribed
  12–13-element set is then a "perfect sequence" condition, Σ_x b̄(x) b(xg) = 0 for all g ≠ e. Random supports never
  satisfy it (cf. `ks/flatsupport.py`), so targeted embeddings of H37 need structured non-coset supports. This is
  open.

**Generic non-abelian search** (`ks/nonabelian4.py`). Exact unitarity is enforced via a Newton–Schulz polar factor of
the convolution operator, and the smooth K4 count of the whole covariant 4-partite structure is minimized. Groups:
SL(2,3), S₄, D₁₂ (24), D₁₃ (26), Heis₂₇, S₃×S₃, A₄×Z₃ (36), Z₁₃⋊Z₃ (39, the symmetry of the Z₁₃ graphs), Z₇⋊Z₃×Z₂ (42),
S₄×Z₂ (48), Z₁₉⋊Z₃ (57, Perkel's symmetry) and A₅ (60).
* In every run the K4 loss drops only to 21–42 % of its start, and all supports stay full
  (`ks/na_*.log`). There is no sign of a sparse K4-free configuration.

### 3.4 Toward impossibility: Theorem 4 holds in general (new proof)

The paper's proof of Theorem 4 reasons with α and θ of the exclusivity graph left after removing v₀. That does
not account for internal bases, whose "exactly one" constraints the exclusivity graph cannot see (§3.1–3.2).
Here is a proof that includes them.

**Lemma (two-context colouring).** Let S be a set of rays and v₀ ∈ S. Suppose every ray non-orthogonal to v₀ lies in
C ∪ C′, the remnants (after deleting rays ⊥ v₀) of two complete bases contained in S. Then S has a KS colouring with
f(v₀) = 1.

*Proof.*
1. Let p(x) = |⟨x|v₀⟩|² on C and p′(y) = |⟨y|v₀⟩|² on C′. Each sums to 1, since v₀ lies in the span of each remnant.
2. For X ⊆ C, let Y ⊆ C′ be the rays orthogonal to all of X. Then X ∪ Y is orthonormal, so Bessel gives
   p(X) + p′(Y) ≤ 1, i.e. p(X) ≤ p′(N(X)).
3. By Hall's / the transportation theorem there is a coupling q(x, y) with marginals p, p′ supported on
   non-orthogonal pairs.
4. Any other basis B′ ∌ v₀ of S has remnant A ∪ A′ (A ⊂ C, A′ ⊂ C′, A ⊥ A′) of total probability 1 in state v₀. So
   P(x ∈ A) + P(y ∈ A′) = 1, and the two events are disjoint under q. Hence every (x, y) in the support of q hits B′
   exactly once.
5. f = 1 on {v₀, x, y} (pairwise non-orthogonal) and 0 elsewhere is a KS colouring. ∎

(Shared rays. If the two bases share rays, so that C ∩ C′ ≠ ∅, put mass p(z) on (z, z) for each shared z and
apply Hall to the rest. X ∪ Y ∪ (C ∩ C′) is still orthonormal, so step 2 goes through. In step 4,
E|{x, y} ∩ R| = p(R ∩ C) + p(R ∩ C′) − p(R ∩ C ∩ C′) = p(R) = 1 for the remnant R of B′. So the lemma, and
Theorem 4 below, need no disjointness assumption.)

**Consequences (internal bases allowed).**
* **Theorem 4 holds in general.** If a KS set is covered by four bases, they are pairwise disjoint (a ray in two of
  them has all its neighbours in the other two). So the union has 4D distinct rays.
* In a KS set covered by k bases, no ray lies in k − 2 or more of them.
* No KS set is covered by three bases. This extends the Xu–Chen–Gühne lemma, which assumed each vector lies in exactly
  one context.

**Necessary condition per ray.** Let w ∈ B₄ with neighbours in B₁, B₂, B₃ and probabilities p(w)_r = |⟨r|w⟩|².
Suppose p(w) is a convex combination of pairwise non-orthogonal transversal triples, i.e. p(w) ∈ STAB(G_w). Then every
internal basis is hit exactly once almost surely, so a KS colouring exists. Hence **in a four-context KS set every ray w
gives a state-dependent contextual point p(w) ∉ STAB(G_w)** for the other three bases.
* Route A (K4-free) satisfies this trivially, since there are no transversal triples.
* In Route B it is a genuine constraint.

**What an impossibility proof still needs.** A single ray cannot give the contradiction: the GHZ graphs are
maximally contextual for one state. The argument has to combine all rays, e.g. show p(w) ∈ STAB(G_w) for at least one
w, using Σ_{w∈B₄} p(w)_r = 1 for every r.

### 3.5 Orthogonal GHZ states for completed GHZ contexts (exact MILP)

Route A reformulated: three complete bases B₁, B₂, B₃ of ℂᵈ admit a fourth basis making a KS set iff there are
d mutually orthogonal **GHZ states**, i.e. states whose support in B₁ ∪ B₂ ∪ B₃ is triangle-free.
* A GHZ state is a point of ∩_k span(support in B_k); in all our examples this intersection is one-dimensional.
* So GHZ states are isolated, and descent or greedy searches miss them. Both heuristics failed the positive
  control (two block-diagonal copies of H36 have ≥ 2 orthogonal GHZ states), so their "1 found" results are void.

**Exact test** (`ks/ghzmilp.py`): a mixed-integer program over ψ ∈ ℂᵈ and binaries z_r (z_r = 1 ⇒ ⟨r|ψ⟩ = 0).
* Constraints: every triangle has a zero ray; ψ ⊥ ψ₀; ⟨r*|ψ⟩ = 1, enumerated over r* ∈ B₁.
* A unit GHZ state has some B₁-overlap ≥ 1/√d, so the big-M bound √d + 1 is safe and infeasibility for every r* is a proof.
* It passes the positive control (finds the second GHZ state of 2 × H36).
* Status codes: 0 = feasible, 2 = infeasible, 1 = time limit.

Results for the realization dimension d, completing each I_k by an ONB of S_k^⊥. Completions are random
(Haar), or symmetry-adapted (eigenvectors of the translation symmetry inside S_k^⊥):

| graph | d | completion | triangles | GHZ state ⊥ ψ₀? |
|---|---|---|---|---|
| H36 | 26 | random | 11816 | **none** (26/26 infeasible) |
| H36 | 26 | symmetric | 3410 | **none** (26/26 infeasible) |
| H39 | 37 | random | 39408 | **none** (37/37 infeasible) |
| Perkel | 37 | random | 27378 | none found (36 infeasible, 1 time limit) |
| H39 | 37 | symmetric | 5088 | undecided: r* ∈ completion rays (18) infeasible; r* ∈ I₁ undecided (30-min MILP limit) |
| Perkel | 37 | symmetric | 4122 | undecided: r* ∈ completion rays (18) infeasible; r* ∈ I₁ undecided (30-min MILP limit) |

So for the decided cases the largest orthogonal GHZ family is exactly 1 (ψ₀ alone), far from the d needed. Normalising on a ray of I₁ makes the big-M MILP much harder; those cases need a stronger formulation (e.g. symmetry breaking or exact support enumeration). This is
evidence for, not a proof of, an upper bound on orthogonal GHZ families. Remaining freedom: other completions,
and embedding in a larger space D > d.

### 3.6 Graph invariants alone cannot rule out four contexts

Route A in graph language: the orthogonality graph G on |V| = 4d rays is four disjoint d-cliques with α(G) = 3.
This forces ϑ(G) = 4 (cover by 4 cliques, and every state sums to 4) and ϑ(Ḡ) = d (the rays are an orthonormal
representation of Ḡ in dimension d, and ϑ(G)ϑ(Ḡ) ≥ n). It also gives χ(G), χ_f(G) ≥ 4d/3 > d automatically.

**Counterexample to a purely graph-theoretic proof.** The GHZ exclusivity graph (complement of the Shrikhande
graph) has n = 16, four disjoint 4-cliques, α = 3, ϑ(G) = ϑ(Ḡ) = 4 and χ_f ≥ 16/3 > 4. So it meets every condition
for d = 4. Yet no four-context KS set exists in d = 4, since every KS set has ≥ 18 rays (Xu–Chen–Gühne).
The obstruction is the rank: the Gram matrix P must satisfy P² = 4P with identity blocks. ϑ(Ḡ) = d is only its SDP
relaxation. Rank-sensitive arguments (the trace identity behind d ≥ 17 in Route A, the 18-ray bound in Route B)
are needed.

**Most promising routes now.**
1. Several GHZ states in the same three bases. One could look for a non-abelian symmetry (e.g. the multiplier
   group of Z13 acting on the H39 realization), mapping ψ to ψ' ⊥ ψ while permuting the completed contexts.
2. Cubic or higher-degree phase functions over larger or non-abelian groups (the covariant formulation above),
   searched with the K4 count as the objective.
3. (Route B) Larger alphabets ({0, ±1, ±i, ω^k}) in d = 6–8, using the exact SAT pipeline in `ks/ks4search.py`.

(Superseded by §3.8, which uses the reductions of §3.7.)

### 3.7 Rays outside the bases, incomplete cliques, and which internal bases matter (new)

Conventions: V is a finite set of rays in ℂ^d (d ≥ 3). A *clique* is a set of mutually orthogonal rays, and a
*basis* is a clique of size d (automatically a maximal clique). A KS colouring puts exactly one 1 on every basis
contained in V and never puts 1 on two orthogonal rays.

**Question: can a KS set contain a ray that lies in no orthonormal basis of the set?** Yes, but such a ray is never
needed. Also, the four cliques of a four-clique cover can always be taken to be complete bases.

**Lemma 7 (deletion).** Let V be KS and r ∈ V. If r lies in no basis contained in V, then V \ {r} is KS. The same
holds if r lies in exactly one basis B ⊆ V and every ray orthogonal to r lies in B.

*Proof.* Let f colour V \ {r}.
* First case: put f(r) = 0. The bases of V are those of V \ {r}, and a 0 never breaks exclusivity.
* Second case: B \ {r} is still a clique, so it carries at most one 1. Put f(r) = 1 − f(B \ {r}). Then B has exactly
  one 1, and if f(r) = 1, every ray orthogonal to r (all in B \ {r}) is 0.

Either way f colours V. ∎

* So in a critical KS set every ray lies in a basis and has at least d orthogonal neighbours. A ray in two bases has
  at least d + 1, because two distinct bases share at most d − 2 rays. For d = 3 this is the "minimum degree 3"
  property of Uijlen–Westerbaan (arXiv:1412.8544, Prop. 10).
* Check (`ks/reductions_check.py`): Mermin's star plus 7 rays in no basis (5 generic, 2 orthogonal to some star
  rays) is KS, and it stays KS after they are deleted. Peres' 33-ray set has no ray outside its 16 triads.

**Lemma 8 (monotonicity).** Any finite superset of a KS set is KS. A colouring of the superset restricts to a
colouring of the subset, because orthogonality is intrinsic and every basis of the subset is a basis of the superset.

**Corollary 9 (four cliques = four disjoint bases).** Suppose the orthogonality graph of a KS set is covered by four
cliques C₁, …, C₄ (the paper's "four context-cover"); the cliques need not be bases. Complete each C_i to an
orthonormal basis B_i. By Lemma 8, B₁ ∪ … ∪ B₄ is KS. By Theorem 4 (§3.4) the B_i are pairwise disjoint.
* So **a four-context KS set exists iff some ℂ^d has four pairwise disjoint orthonormal bases whose union (4d rays) is
  KS.** Rays outside the four bases never help, and assuming complete contexts, as the paper's Theorem 4 does, loses
  nothing.
* The other reading, "the orthogonality graph has only four maximal cliques", is impossible:
  1. Delete the rays that lie in no basis (Lemma 7). What remains is covered by those of the four cliques that are bases.
  2. Three or fewer bases are never KS (§3.4).
  3. Four bases are disjoint, so every orthogonal pair lies inside one B_i, and one ray from each B_i is a colouring.
* Critical cores can still have incomplete covering cliques. The critical 21-ray set needs five cliques, two of them
  triangles in d = 6 (§3, item 1); only its completion is covered by bases.

**Lemma 10 (common coordinate subspaces split the problem).** Let W be a proper nonzero subspace spanned by subsets
of all four bases. Then V is KS iff V ∩ W and V ∩ W^⊥ are both KS. Each of these is again a union of four disjoint
bases, of W and of W^⊥ respectively.

*Proof.* Every ray of V lies in W or in W^⊥. So every basis B′ ⊆ V splits into a basis of W and a basis of W^⊥, both
inside V, and every such pair is a basis. Rays of W are orthogonal to rays of W^⊥, so a colouring has all its 1s on
one side, where it restricts to a colouring. Conversely, a colouring of one side, extended by 0, colours V. ∎

So in the smallest dimension d_min with an example, the four bases share no proper coordinate subspace. An example
that has one satisfies d ≥ 2·d_min ≥ 10.

**Lemma 11 (two-piece internal bases never block a K4).** Let T = {a₁, …, a₄} with a_k ∈ B_k be pairwise
non-orthogonal, and let B′ ⊆ B_k ∪ B_l be an internal basis. Then T meets B′.

*Proof.* Put A_k = B′ ∩ B_k, A_l = B′ ∩ B_l and W = span A_k, so that span A_l = W^⊥. If T misses B′, then a_k is
orthogonal to A_k, so a_k ∈ W^⊥; and a_l is orthogonal to A_l, so a_l ∈ W. Then a_k ⊥ a_l, a contradiction. ∎

* **Consequence.** V is KS iff every K4 misses some internal basis that meets **at least three** of the B_k. If no
  internal basis meets three covering bases, V is KS iff it is K4-free (Route A), and then d ≥ 17. In particular the
  two-basis links of §3.1 can never help.
* Structure of a blocking basis B′ with pieces A_k (k ∈ S, |S| ≥ 3): the spaces W_k = span A_k are mutually
  orthogonal with ⊕ W_k = ℂ^d, and B_k \ A_k spans ⊕_{l≠k} W_l. B′ blocks exactly the K4s with a_k ∈ B_k \ A_k for all
  k ∈ S, and never a K4 through one of its own rays.
* The lemma is sharp. In d = 3, let e_k ∈ B_k with B_k \ {e_k} spanning e_k^⊥ (k = 1, 2, 3). Then {e₁, e₂, e₃} is a
  3-piece internal basis, and the K4 ((e₂+e₃)/√2, (e₁+e₃)/√2, (e₁+e₂)/√2, a₄) misses it (`ks/reductions_check.py`).

**Lemma 12 (averaging).** Let μ be a probability distribution on K4s and ρ a state with μ(a_k = r) = ⟨r|ρ|r⟩ for every
k and every r ∈ B_k. Then μ-almost every K4 is a KS colouring. In particular V is not KS.

*Proof.* For any basis B′ ⊆ V, |T ∩ B′| ≤ 1 because T is pairwise non-orthogonal, and
E_μ|T ∩ B′| = Σ_{r∈B′} ⟨r|ρ|r⟩ = tr ρ = 1. ∎

* ρ = |w⟩⟨w| with w ∈ B₄ gives the per-ray condition of §3.4. The two-context lemma is the case where Hall's theorem
  supplies μ.
* ρ = I/d gives χ_f(G) > d, the Ramanathan–Horodecki condition for state-independent contextuality (PRL 112, 040404
  (2014)). For four disjoint bases χ_f(G) ≥ 4d/α(G) = d always holds. So the condition says that the 4d rays cannot be
  fractionally partitioned into K4s.
* **Corollary 12a (symmetry kills Route B).** Suppose a group of unitaries or antiunitaries maps each B_k onto itself
  and acts transitively on each B_k. Then **every K4 is a KS colouring**, so V is KS iff it is K4-free, and then
  d ≥ 17. To see this, average one K4 over the group. The marginals are uniform, i.e. ρ = I/d, so every K4 in the
  orbit, T included, meets every basis exactly once.
  * Hence every covariant construction (§3.2–3.3: one group acting transitively on all four bases) is Route A, and
    minimizing the K4 count there was the right objective.
  * A Route-B example, if one exists, has no symmetry group that is transitive on all four bases.
* **Corollary 12b (local form).** Suppose the unitaries that fix w ∈ B₄ and preserve B₁, B₂, B₃ act transitively on
  each N_k(w). Then every triangle of N(w), together with w, is a colouring.

**Theorem 13 (Pauli bases).** Four eigenbases of maximal commuting sets of n-qubit Pauli operators (or n-qudit, p
prime) never form a KS set. Neither do any four bases that are invariant under the full Pauli group.

*Proof.*
1. The Pauli group preserves the eigenbasis of each Lagrangian L_k and acts transitively on it: a Pauli P shifts the
   eigenvalue characters by ω(P, ·). By Corollary 12a, the union is KS only if it is K4-free.
2. Take w in the eigenbasis of L₄. The span S_k of N_k(w) is a joint eigenspace of the abelian group L₄ ∩ L_k ⊆ L₄.
   So the three projectors commute, and tr(Π₁Π₂Π₃) = dim(S₁ ∩ S₂ ∩ S₃) ≥ 1, because w lies in all three.
3. Triangle-freeness gives tr(Π₁Π₂Π₃) = 0 (the commuting-span obstruction, §3.3). Contradiction.
4. Second claim: if the Pauli group preserves B_k, the Paulis that fix a ray of B_k form a subgroup of index ≤ d. They
   share an eigenvector, so they commute and form a Lagrangian, and B_k is its eigenbasis. ∎

* Check (`ks/pauli4.py`):
  * The Mermin star (5 bases, 40 rays, 25 bases inside) is KS, and each of its five 4-subsets is colourable.
  * 4000 random 4-tuples of the 135 three-qubit Lagrangians (half of them chains of overlapping Lagrangians) are all
    colourable, and their K4s always have uniform marginals.
  * Internal bases meeting ≥ 3 covering bases occur in about 30% of these 4-tuples but never block a K4.
* So Mermin-type constructions provably need a fifth context. This extends the abelian covariant argument of §3.2.
* **Consequence for covariant Route A.** Suppose the stabilizer H of a ray w acts on ℂ^d without multiplicities. Then
  the commutant of H is commutative, so all H-invariant subspaces have commuting projectors. The S_k(w) are
  H-invariant, so the contradiction of step 3 applies. A covariant Route-A example therefore needs ray stabilizers
  with multiplicities (as in regular actions, H = 1) and a symmetry group that does not contain the Pauli group.

**Lemma 14 (pairs outside every K4 have overlap ≤ 1/3).** Let a ∈ B_k and w ∈ B_l (k ≠ l) be non-orthogonal rays that
lie in no common K4. Then |⟨a|w⟩| ≤ 1/3.

*Proof.* Let B_m, B_n be the other two bases, X = N_m(a) ∩ N_m(w) and Y = N_n(a) ∩ N_n(w). Since (a, w) lies in no K4,
every ray of X is orthogonal to every ray of Y. So P = P_X, Q = P_Y and R = I − P − Q are orthogonal projectors.
Expanding in B_m gives ⟨a|w⟩ = ⟨a|P|w⟩, and expanding in B_n gives ⟨a|w⟩ = ⟨a|Q|w⟩. Hence ⟨a|R|w⟩ = −⟨a|w⟩. By
Cauchy–Schwarz, |⟨a|w⟩|² is at most each of ‖Pa‖²‖Pw‖², ‖Qa‖²‖Qw‖² and ‖Ra‖²‖Rw‖². The three ‖·a‖² sum to 1, and so do
the three ‖·w‖². By AM–GM the smallest of the three products is at most 1/9. ∎

* **Route A:** every non-orthogonal pair from different bases has |⟨a|w⟩| ≤ 1/3. So every ray is non-orthogonal to
  at least **9 rays of each other basis** (the per-basis version of the bound of 30). By Theorem 5, if it meets
  exactly 9 rays of one basis, it meets at least 12 of each of the other two.
* **Route B:** every cross pair with overlap above 1/3 lies in a K4.
* The same argument, with ψ in place of the fourth basis, applies to any three-context GHZ paradox: every event has
  probability ≤ 1/9, so every context has at least 9 events. The known examples comply: 1/12 (H36), 1/13 (H39), 1/19
  (Perkel), and a maximum of 0.094 for H37. The 9 points of H33 attain 1/9 (§1.7). Lemma 3 of §2 gives a one-line proof
  of the bound.

**Updated picture.**

| | Route A (K4-free) | Route B (K4s exist, all blocked) |
|---|---|---|
| internal bases | irrelevant | blockers must meet ≥ 3 covering bases (Lemma 11) |
| symmetry | allowed; covariant ⇒ KS iff one ray's neighbourhood is triangle-free | no group transitive on all four bases (Cor. 12a) |
| each ray | neighbourhood is a 3-context GHZ graph with ≥ 30 rays, ≥ 9 in each other basis (≥ 12 in the other two if one has exactly 9); all cross overlaps ≤ 1/3 (Lemma 14) | lies in a K4 if d ≤ 17; p(w) ∉ STAB(G_w); pairs with overlap > 1/3 lie in a K4 |
| dimension | d ≥ 19 (Corollary 30; at d = 19 every neighbourhood has shape (10,10,10)) | d ≥ 6 (Theorem 15, computer-assisted) |
| Pauli eigenbases (Lagrangians) | impossible (Thm 13) | impossible (Thm 13) |
| orthogonality graph | may be regular or vertex-transitive; never strongly regular (Thm 16) | never strongly regular, vertex-transitive (Thm 17) or doubly Hoffman-tight regular (Prop. 18) |

Parity proofs are not excluded once internal bases are counted. With disjoint covering bases, each ray lies in
1 + m(r) bases, where m(r) counts internal bases. A parity proof therefore needs every m(r) odd and an odd number M of
internal bases. Double counting, Σ_r (1 + m(r)) = d(4 + M), then forces d even. Every ray lies in an internal basis, so
M ≥ 4, i.e. M ≥ 5.

### 3.8 Path forward

The two routes now live in different regimes. Route B is asymmetric and may sit in small dimension. Route A sits in
d ≥ 17 and allows symmetry, under which KS reduces to a single-ray test. Recommended order:

1. **Route B in small d: exhaustive computer-assisted classification (d = 5 done, d = 6 next).** After §3.7 the problem in fixed d is
   finite combinatorics plus realizability. There are four disjoint d-cliques plus cross orthogonalities, and every K4
   must miss a d-clique that meets at least three of them.
   * `ks/smalld_sat.py` encodes this together with necessary geometric conditions:
     * each ray is orthogonal to ≤ d − 2 rays of another basis;
     * expanding ⟨x|y⟩ in a third basis forces the supports to meet when x ̸⊥ y, and not in exactly one ray when x ⊥ y;
     * no two rays are orthogonal to a common (d − 1)-clique;
     * the span equalities forced by internal bases hold (B_k \ A_k and B′ \ A_k have the same orthogonal rays);
     * no common coordinate subspace exists (Lemma 10);
     * every ray lies in a K4 (d ≤ 16).

     UNSAT would prove that no four-context KS set exists in ℂ^d.
   * **Validation, d = 3 and d = 4:** the same encoding is UNSAT for d = 3 (instantly) and for d = 4 (17 s). This
     reproduces "no four-context KS set in d ≤ 4" without the 18- and 24-ray theorems.
     * Ablation at d = 4: dropping the span, unique-completion or splitting clauses still gives UNSAT.
     * Dropping the support clauses, or "every ray lies in a K4", gives SAT within 1 s.
     * So at d = 4 the trace identity (through "every ray lies in a K4") together with Lemma 11 and the
       support-intersection combinatorics already rules everything out.
   * **d = 5 (Theorem 15 below).**
     * The instance has about 19k variables and 2.06M clauses.
     * Without the unique-completion and span clauses it is satisfiable in 0.4 s, by a model that completes the same
       4-clique twice, which is geometrically impossible. So the geometry carries the difficulty.
     * With all clauses, fix one K4 (WLOG the last ray of each basis) and an internal basis blocking it, made of the
       first rays of the bases it meets. Its piece sizes are 3+1+1, 2+2+1 or 2+1+1+1, the only ≥ 3-piece shapes in
       d = 5 (`--case 311 | 221 | 2111`, with lex-leader breaking of the remaining symmetry).
       * **All three cases are UNSAT** (CaDiCaL 1.5.3: 493 s, 1287 s and 2256 s; `ks/smalld_d5.log`).
     * Checks on the case split: with the geometric clauses removed, each of the three cases is SAT, and brute force
       confirms that the models satisfy "every ray lies in a K4" and "every K4 is blocked by a ≥ 3-piece basis".
     * Independent second encoding (`ks/smalld_cegar.py`):
       * the blockers are encoded with selection variables instead of one variable per d-subset;
       * unique completion and span equalities are added lazily (CEGAR);
       * it is about 10× smaller (228k static clauses at d = 5) and settles d = 4 in 3 s (both shapes UNSAT);
       * it is the intended tool for d = 6, where the first encoding does not fit (the five shapes there are 411,
         321, 222, 3111 and 2211).
     * Soundness: `ks/smalld_soundness.py` fixes the variables to the patterns of genuine configurations, and every
       geometric clause is satisfied. The configurations tested:
       * disjoint bases from the {0, ±1} alphabet, hill-climbed to have 3–5 internal bases meeting ≥ 3 covering bases
         (`--three`), with 47–50 cross orthogonalities;
       * the {0, 1, ω, ω²} alphabet;
       * designed configurations containing a blocking basis of each d = 5 shape.
   * Next steps:
     * CEGAR loop: test each model with `ks/realize.py`. Only the prescribed zeros need fitting, by Lemma 8. Block
       unrealizable patterns by minimal unrealizable sub-patterns, proved exactly with Gröbner bases, as in
       Li–Bright–Ganesh's minimum-KS work.
     * Add stronger geometric constraints: known zero patterns of d × d unitaries, and the support consistency of
       U₁₃ = U₁₂U₂₃.
     * Use the per-ray LP of Lemma 12 as a fast certificate of colourability for candidates.
   * **Theorem 15 (computer-assisted).** No four-context KS set exists in ℂ⁵. Hence every four-context KS set has
     d ≥ 6 (previously d ≥ 5).
     * The proof rests on three things:
       * the validity of each clause group (§3.7 and the list above);
       * the WLOG case split with lex-leader symmetry breaking;
       * the correctness of `ks/smalld_sat.py` and of CaDiCaL.
     * Supporting evidence: the soundness tests, the relaxed-instance checks, and d = 3, 4 reproduced from scratch.
     * Not yet done: an independently checked proof certificate (DRAT/LRAT), and an independent cross-check.
       * The second encoding `ks/smalld_cegar.py` hit its 7000 s limit in all three cases without a verdict. Its last
         logged rounds were 450, 850 and 850, each round slower than the last.
       * It never found a model satisfying all clauses, but it did not reach UNSAT either. So it neither confirms nor
         contradicts Theorem 15.
       * At d = 5, adding completion and span clauses lazily is slower than adding them all at once. So for d = 6 a
         hybrid is the better design: completion clauses static, span clauses lazy.
   * Next: d = 6 (24 rays, the dimension of the 21-ray set), using `ks/smalld_cegar.py` and the five shapes 411, 321,
     222, 3111 and 2211. Outcome: either a 24-ray four-context KS set, or d ≥ 7.
2. **Route A with rigid symmetry.** By Corollary 12a, in a covariant configuration KS holds iff the neighbourhood of
   **one** ray is triangle-free. Non-regular monomial constructions are discrete and can be enumerated.
   * Data: a finite group G, a representation ρ of degree d ≥ 17, and four inequivalent monomial structures
     ρ ≅ Ind_{H_k}^G χ_k (H_k of index d, χ_k linear). b_k spans the χ_k-eigenline of H_k, and B_k = ρ(G)·b_k.
   * Overlaps come from Mackey theory: ⟨b_k|ρ(g)b_l⟩ ≠ 0 only if χ_k = χ_l^g on H_k ∩ gH_lg⁻¹.
   * Filters: ρ restricted to H₄ has multiplicities; G does not contain the Pauli group; each ray has ≥ 28
     non-orthogonal rays.
   * Tool: GAP (SmallGroups; irreducible characters of degree 17–64 and their monomial structures).
   * The regular case H_k = 1 was searched in §3.3. The non-regular case is the one the Mermin star uses
     (|G/Z| = 64, d = 8, |H_k/Z| = 8). The Pauli group itself is excluded by Theorem 13, but no other group with
     non-regular monomial structures has been searched.
3. **Theory.**
   * Route B: show that internal bases blocking every K4 force a state ρ and a K4 mixture as in Lemma 12. A first
     test is to run the LP of Lemma 12 (`mixture_with_marginals` in `ks/fourbasis.py`) on random and structured
     configurations that have ≥ 3-piece internal bases, for ρ = I/d and ρ = |w⟩⟨w|.
   * Route A: find a global form of the trace identity. Σ_{a∈B₁, b∈B₂, c∈B₃} ⟨a|b⟩⟨b|c⟩⟨c|a⟩ = tr I = d, while
     K4-freeness forces Σ_{w∈B₄} |⟨w|a⟩⟨w|b⟩⟨w|c⟩|² = 0 for every pairwise non-orthogonal (a, b, c). Combining such
     identities over all four bases might raise d ≥ 17 or exclude Route A altogether.

### 3.9 Combinatorial skeleton of Route A (merged from branch `claude/ghz-contextuality-graphs-1ur6ur`)

This section was written in parallel with §3.7–3.8. Overlaps: Lemma A below is Lemma 11 of §3.7. Lemma B (≥ 3 events
per GHZ context) is superseded by Lemma 14 (≥ 9 events per context, every event probability ≤ 1/9). Open direction 2
(Route B in d = 5, 6) is done for d = 5 by Theorem 15 (§3.8).

**Lemma A (two-piece internal bases are redundant).** Let B′ = A₁ ∪ A₂ (A₁ ⊂ B₁, A₂ ⊂ B₂) be an internal basis.
For a transversal with ⟨a|b⟩ ≠ 0 (a ∈ B₁, b ∈ B₂), "exactly one of a ∈ A₁, b ∈ A₂" holds automatically: both is
impossible since A₁ ⊥ A₂; neither gives a ∈ span(B₁ \ A₁) = span(A₂) and b ∈ span(A₁), so a ⊥ b. Hence Route B needs
internal bases with **≥ 3 pieces**: a coordinate subspace of one basis spanned jointly by rays of two others. This is
why the linked completions of H36 in §3.1 stayed colourable.

**Lemma B (no GHZ class of size ≤ 2).** In a three-context GHZ paradox every context has ≥ 3 events. If N₃ = {c, c′},
rigidity (every event has neighbours in both other classes, which holds whenever the contexts are remnants of complete
bases) splits N₁ = A ⊔ A′ with A = N(c), A′ = N(c′), and N₂ = B ⊔ B′ likewise; triangle-freeness forbids A–B and
A′–B′ edges. Then {c, A′, B′} ∪ {c′, A, B} is a proper 2-colouring of H, so θ(H̄) ≤ χ(H) = 2 < 3. Size 3 admits odd
cycles (c₁–a₁–b₂₃–c₃–a₁₃), so the bound is exactly 3.

**Combinatorial skeleton of Route A** (`ks/skeleton_sat.py`, checker `ks/skeleton_check.py`). Necessary conditions
on the 4-partite non-orthogonality graph of four complete bases, all proved from completeness alone:
* (K4) no transversal 4-clique;
* (C2) a ~ b ⇒ a, b have a common neighbour in each other basis (⟨a|b⟩ = Σ_c ⟨a|c⟩⟨c|b⟩);
* (C4) a ⊥ b ⇒ a, b have 0 or ≥ 2 common neighbours in each other basis (the zero-pattern condition of unitaries);
* (DEG) ≥ 3 neighbours in each other basis (Lemma B) and ≥ 28 in total (§2);
* (TRI) each triple of bases has a triangle (Re tr U₁₂U₂₃U₃₁ = d).
With sound symmetry breaking (double-lex on the B₁–B₂ block, column-lex on B₂–B₃ and B₃–B₄):
* d = 4, 5: **UNSAT** (instant). d = 6: **SAT**, a perfectly regular skeleton (4 neighbours per other basis).
* With the full requirement n ≥ 28: d = 10 **UNSAT**; d = 17 **undecided** (CaDiCaL, 14000 s, no verdict). Deciding
  it needs a stronger encoding (e.g. lazy θ = 3 neighbourhood constraints, direction 1 below) rather than more time.
  *Later:* d ≤ 18 is now excluded analytically (Corollary 30 gives d ≥ 19), and (DEG) can be raised to ≥ 30 in total,
  with ≥ 12 in the other two bases whenever one basis contributes exactly 9 (Theorem 5).
* So these combinatorial conditions alone are insufficient to establish realizability. Since d ≥ 19 analytically,
  the content is in θ(H̄_w) = 3 for every neighbourhood. Section 3.15 certifies that the reproduced d = 6 skeleton
  fails this test, and supplies a d = 20 example passing the updated size bounds that still fails it.

**Open directions.**
1. *CEGAR skeleton search (finding and per-d impossibility).* SAT skeleton → SDP check θ(H̄_w) = 3 for every w → block
   failing neighbourhoods with the sound clause "some non-edge inside N(w) becomes an edge or N(w) gains a vertex"
   (θ(H̄) is monotone under adding edges to H) → repeat; realizability of the final zero pattern by unitaries last.
2. *Route B in small d by case analysis.* Disjointness (§3.4), Lemma A (≥ 3-piece internal bases), XCG's bound (every
   ray needs ≥ 10 neighbours since its reduction is a GHZ-type proof), and |V| = 4d make d = 5, 6 finite case studies.
3. *Block-generic models for Route B.* Enumerate subspace lattices generated by 4 bases (which coordinate subspaces of
   one basis are sums of coordinate subspaces of others); orthogonality is then decided by the lattice, generic entries
   realize it automatically, and KS-colourability is a SAT question. Lemma A says only ≥ 3-piece lattice elements matter.
4. *Global analytic coupling.* The per-w identity tr((I−Q₁)(I−Q₂)(I−Q₃)) = 0 with Q_k the projector onto the rays
   of B_k orthogonal to w, summed over w ∈ B₄, ties the orthogonality counts z_k(w) to the T-masses between
   orthogonal-to-w sets; combined with the uniform marginals Σ_w |⟨r|w⟩|² = 1 it is the only identity we have that
   sees K4-freeness.
5. *Sparse-unitary theory.* Route A is a zero-pattern problem for U₁₂, U₂₃, U₃₄ with U₁₂U₂₃ = U₁₃ etc.; results on
   admissible zero patterns of unitary matrices may give conditions beyond (C4).

### 3.10 Can the orthogonality graph be strongly regular? Regular? (new)

Notation: G is the orthogonality graph of V = B₁ ⊔ … ⊔ B₄ (n = 4d), and H = Ḡ is the non-orthogonality graph
(4-partite, with the bases as parts). For every such V, ϑ(G) = 4 and ϑ(H) = d (§3.6). The bases are maximum cocliques
of H (α(H) = d), and ω(H) ≤ 4, with ω(H) = 4 exactly in Route B. For comparison:
* the paper's Theorem 3 says no strongly regular graph (SRG) hosts a three-context GHZ paradox;
* the four-context GHZ (Mermin) paradox *is* hosted by an SRG: G is the complement of the Shrikhande graph, (16, 9, 4, 6).

For KS sets the answer is negative.

**Theorem 16 (no strongly regular graph).** For four pairwise disjoint orthonormal bases whose orthogonality graph is
strongly regular, the union is KS-colourable. So the orthogonality graph of a four-context KS set is never an SRG
(equivalently, neither is H).

*Proof.* G is primitive: if G = 4K_d there are no cross orthogonalities, and if G is complete multipartite then H is a
union of cliques of size ≤ 4, whereas every ray has ≥ 2 non-orthogonal rays in each other basis. Let k > r > s be
its eigenvalues.
1. *Every K4 is a colouring.*
   * For an SRG, ϑ(G) equals the Hoffman bound −ns/(k − s), and ϑ(H) = n/ϑ(G) = 1 − k/s, the Delsarte clique bound
     of G. (The feasible point aI + bĀ and the dual point J + tA meet; `ks/srg_check.py` has the parameter checks.)
   * So −ns/(k − s) = 4 and 1 − k/s = d.
   * Every 4-coclique T of G (a K4 of H) attains Hoffman's bound, so 1_T − 𝟙/d is an s-eigenvector.
   * Every basis C ⊆ V, covering or internal, is a d-clique attaining Delsarte's bound, so 1_C − 𝟙/4 is an
     r-eigenvector.
   * These eigenspaces are orthogonal, so |C ∩ T| = 1. A K4 that meets every basis once is a KS colouring, so a KS
     set would have to be K4-free (Route A).
2. *Parameters.* A Delsarte clique has the property that every vertex outside it has the same number of neighbours
   in it. So every ray outside B_j is orthogonal to the same number e of its rays, with 1 ≤ e ≤ d − 2 by
   disjointness.
   * Hence k = d − 1 + 3e, r = d − 1 − e and s = −k/(d − 1) = −1 − 3e/(d − 1).
   * Since n = 4d ≢ 1 (mod 4), G is not a conference graph, so s is an integer: s ∈ {−2, −3}.
3. *s = −2.* Then d = 3e + 1. Integral multiplicities force e ∈ {1, 2, 5}, i.e. d ∈ {4, 7, 16}, but Route A needs
   d ≥ 17.
4. *s = −3.* Then H has the parameters (12t + 4, 3t + 3, 2, t + 1) of a GQ(3, t) collinearity graph, with d = 3t + 1.
   * Since λ_H = 2, the graph H[N(w)] is 2-regular for every ray w, i.e. a disjoint union of cycles.
   * The three remnants sum to 3 in state w, so ϑ(G_w) ≥ 3 for the orthogonality graph G_w on N(w).
   * ϑ of the complement of a union of cycles is the largest ϑ(C̄_m) over its components. That is 3 for m = 3, 2 for
     even m ≥ 4, and 1 + 1/cos(π/m) < 3 for odd m ≥ 5.
   * So H[N(w)] contains a triangle, i.e. w lies in a K4, contradicting step 1. ∎

* The Mermin GHZ graph is the t = 1 member of the s = −3 family: H is the Shrikhande graph, whose local graphs are
  6-cycles (ϑ = 2 < 3). This is why it cannot be completed to four bases of ℂ⁴ even though it passes all the global
  invariants of §3.6.
* The other (16, 6, 2, 2) graph is the rook graph L₂(4) with a Latin-square partition. There each of its 8 K4s meets
  each of its 24 candidate bases exactly once, as step 1 predicts (`ks/srg_check.log`).

**Theorem 17 (a vertex-transitive graph forces Route A).** If the orthogonality graph G is vertex-transitive, every K4
is a KS colouring. Here any graph automorphisms count, not only those induced by unitaries. So a four-context KS set
with vertex-transitive G is K4-free, with d ≥ 17 and all of Route A.

*Proof.* Average |gT ∩ C| over g ∈ Aut(G), for a K4 T and a basis C. The average is |T||C|/n = 1, and each term is
≤ 1 because gT is a coclique and C a clique of G. So every term is 1, including g = 1. ∎

* This is the combinatorial form of Corollary 12a. It covers Cayley graphs and all symmetric constructions.
* A Route-B example therefore needs an orthogonality graph that is not vertex-transitive and not doubly Hoffman-tight
  (Proposition 18, part 3).

**Proposition 18 (regular graphs are allowed, with spectral conditions).** Regularity is not excluded: covariant
constructions give regular graphs, and so do the four product bases of the Mermin star. If H is D-regular, i.e. every
ray is non-orthogonal to D rays:
1. λ_min(H) ≤ −D/3, from ϑ(H) = d ≤ −n λ_min/(D − λ_min). Equality holds iff the bases are Hoffman cocliques of H, and
   then every ray meets exactly D/3 rays of each other basis.
2. λ_min(G) ≤ −k_G/(d − 1), equivalently λ₂(H) ≥ (3d − D)/(d − 1), from ϑ(G) = 4 ≤ Hoffman's bound.
3. If both are equalities, every K4 meets every basis exactly once. The argument is step 1 of Theorem 16, with the
   eigenspaces E_{λmin(G)}(G) and E_{−1−λmin(H)}(G). So Route B is impossible there.
4. *Flat* configurations are those in which every nonzero overlap between different bases has modulus 1/√m, i.e. the
   transition matrices are scaled weighing matrices.
   * They are D-regular with D = 3m and λ_min(H) = −m, because the Gram matrix of the projectors, I + A_H/m, is PSD
     and singular.
   * In Route A they need m ≥ 10 (Lemma 14 and D ≥ 28).
   * Every non-orthogonal pair then has between 2√m and m − √m common non-orthogonal rays, by the three-way split in
     the proof of Lemma 14.

* Check (`ks/srg_check.py`): the four Mermin product bases (d = 8) are flat and 12-regular. They have
  λ_min(H) = −4 = −D/3 (equality in 1) and λ₂(H) = 4 > 1.71 (strict in 2), and they are colourable (Theorem 13).
* In Route A every local graph H[N(w)] is a three-context GHZ graph.
  * By the paper's Theorem 3 it is not strongly regular.
  * Since ϑ(complement) ≤ χ_f, it cannot be triangle-free with maximum degree ≤ 3, because such graphs have
    χ_f ≤ 14/5 (Dvořák–Sereni–Volec).
  * So in Route A every ray w has a non-orthogonal neighbour a with at least 4 common non-orthogonal rays, and H
    cannot be edge-regular with λ_H ≤ 3.
  * With Theorem 17, a vertex-transitive edge-regular H with λ_H ≤ 3 is impossible outright.
* **Consequence for searches.**
  * Route A searches may stay inside regular or vertex-transitive graphs. These must satisfy the inequalities of
    Proposition 18, d ≥ 17, D ≥ 28 with ≥ 9 per basis, and GHZ local graphs.
  * Route B searches must leave the vertex-transitive and strongly regular worlds altogether.

### 3.11 Building a four-context KS set from H33 (attempt; new)

Template (§3.1): put ψ in B₄. Complete the contexts of H33 to bases: B₁ = points + A′, B₂ = B-lines + B′,
B₃ = C-lines + C′. Then ψ is forced to 0, and every other ray of B₄ must also be forced to 0. Everything below is
reproduced by `ks/h33_attempt.py` (log `ks/h33_attempt.log`, about 30 s).

**Theorem 19 (H33 cannot be used in Route A).** Let B₁, …, B₄ be orthonormal bases of ℂ^D (any D). Suppose some ray w
has a neighbourhood whose non-orthogonality graph is H33. Then the union contains K4s, so the K4-free route is closed.

*Proof.*
1. By Theorem 5 the realization of H33 is unique. In particular, each B-line and each distinct C-line parallel to it
   have overlap exactly 1/2.
2. 1/2 > 1/3, so by Lemma 14 each of these 24 pairs lies in a K4. ∎

So a KS set built on H33 must use Route B: internal bases meeting ≥ 3 covering bases have to block those K4s. Among
the known GHZ graphs, H33 is the only one whose forced realization breaks the Route-A bound:

| graph | cross overlaps of its known realization |
|---|---|
| H36 | 1/4 |
| H39 | at most 1/3 |
| Perkel | exactly 1/3 (Gram matrix I + A/3, rank 37) |
| H37 | 0.51 in the certified realization, but H37's realizations are not unique, so no obstruction follows |

**Lemma 20 (state-averaging test).** Let V be the union of four orthonormal bases, with any internal bases. If the Born
vector `(⟨r|ρ|r⟩)_r` of some state ρ is a convex combination of K4 indicators, then V is not KS.

*Proof.* Each basis of V has Born weight 1. Each K4 meets each basis at most once. So every K4 in the support of the
combination meets every basis exactly once, which makes it a KS colouring. ∎

Moreover, no state passes this test iff there are weights λ_r with `Σ_{r∈T} λ_r ≥ 0` for every K4 T and
`Σ_r λ_r |r⟩⟨r| ≺ 0`. This follows by separating the two convex sets, and shifting λ by a constant on one basis.

* ρ = I/d is Lemma 12.
* ρ = |y⟩⟨y| is the per-ray condition of §3.4. In the form used below, NCF(y) is the largest weight of K4 mixtures
  through y; NCF(y) = 1 means y can carry the 1 of B₄.

**Structure of the H33 realization (exact, `ks/h33model.py`).**
* **Class subspaces.** ℂ²⁰ = V₁ ⊕ V₂ ⊕ V₃ ⊕ V₄, one 5-dimensional subspace per parallel class.
  * V_i is spanned by the class sum u_i and the two Fourier blocks of that class.
  * The lines of class i lie in V_i. Points and ψ spread over all four V_i with weight 1/4 each.
* **Natural completions.** In each Fourier block the six relevant directions are 30° apart. The block-pure completions
  B′ = {β_k} and C′ = {γ_k} make B₂ and B₃ **block-diagonal**: 5 rays in each V_i.
* **Ten equiangular lines.** Inside V_i, the components of ψ, of the points and of everything below run over 10
  equiangular lines with overlap 1/3. All their triple products are real (±1/27), so this is the maximal system of
  10 equiangular lines in ℝ⁵.
* **Duality W (exact).** There is a unitary involution W with W ψ = the point (0,0). W maps B₂ and B₃ onto themselves,
  fixing the 4 lines through (0,0) and exchanging the other 8 with the β's (resp. γ's). Consequently:
  * Each point a is itself a GHZ state for (B₂, B₃, B₄) whenever B₄ contains ψ and 8 specific vectors (its "dual
    points").
  * The neighbourhood of a is then an exact copy of H33. Its lines are the 4 lines through a plus the 8 β's (resp. γ's).
* **Orbit.** Γ = ⟨AGL(2,3), W⟩ has an orbit of **10000 = 10⁴ rays** through ψ (`ks/h33orbit.py`).
  * The orbit is a product of the four 10-line systems. All overlaps are multiples of 1/6.
  * Every orbit ray carries its own copy of H33: 9 orbit rays, 12 rays of B₂ and 12 of B₃. It is a GHZ state as soon
    as B₁ contains its 9 "points".
  * No orbit ray is orthogonal to a full 9-context. The 72 dual points of the 9 points are distinct, and no two of the
    dual 8-sets are mutually orthogonal.

**Attempts in d = 20. All of them fail.**

| design | GHZ rays | K4s | internal bases (≥ 3 pieces) | outcome |
|---|---|---|---|---|
| random completions, random B₄ | ψ | 80408 | – | every other ray of B₄ has NCF = 1; the uniform state on ψ⊥ is a K4 mixture |
| symmetric completion, random B₄ | ψ | 7448 | – | uniform state on ψ⊥ is a K4 mixture |
| block-aligned (B₄ = {e, β} in every block) | ψ | 512 | 111 (65) | all 512 K4s meet every internal basis once |
| W-symmetric, B₄ = W(B₁) | ψ, (0,0) | 1184 | 14 (0) | all K4s are colourings; uniform state on {ψ, a₀}⊥ is a K4 mixture |
| second copy of H33 with an orthogonal state in the same three bases (`ks/h33copies.py`) | – | – | – | not found (best penalty 2.7, 30 starts per placement) |

* Contextual states orthogonal to ψ do exist: NCF ≈ 0.80 for the symmetric completion and ≈ 0.96 for random ones
  (`ks/h33ctx.py`, smoothed search, checked on ψ itself). So the per-ray test alone does not rule out d = 20.
* The failure is structural. With block-diagonal B₂, B₃, a K4 must take its B₂- and B₃-rays from the same V_i. The
  only internal bases inside B₂ ∪ B₃ are the 14 "block switches", and those meet only two covering bases.
* What a construction in d = 20 still needs:
  * completions that couple the four class subspaces;
  * exact coincidences that create internal bases meeting 3–4 covering bases;
  * failure of the state-averaging test (Lemma 20) for every state.
* This is not an impossibility proof. Completions in special position are not exhausted.
* Next steps:
  * a universal state ρ for Lemma 20, which would close d = 20;
  * larger D, reusing the GHZ web of the orbit;
  * for Route A, only graphs whose cross overlaps are at most 1/3 (H36, H39, Perkel) remain usable.

### 3.12 Families of K4-free four-colourable graphs (overnight search; new)

Proposal: construct families of K4-free four-colourable graphs H, 0-1 colour the complement, and look for KS sets.

**The colouring step is automatic.** Take the colour classes to be the four bases. A 0-1 colouring of the
complement (the orthogonality graph) needs one ray per basis, pairwise non-orthogonal, which is a K4 in H. So
every K4-free H gives a non-colourable complement, and the SAT check below confirms this on every candidate.
* Complete classes lose nothing (Corollary 9).
* The whole question is therefore **realizability** (Route A). It needs d ≥ 18 (now d ≥ 19, Corollary 30), and the
  neighbourhood of every ray must be a three-context GHZ graph with ϑ = 3.

**Families.** Four-partite Cayley graphs: Γ a group of order d, (k, g) ~ (l, h) iff g⁻¹h ∈ S_kl.
* These are exactly the non-orthogonality graphs of four bases on which Γ acts regularly.
* By Corollary 12a any four-context KS set with such a symmetry is K4-free. So "UNSAT for Γ" means that **no
  four-context KS set of either route has a symmetry group acting regularly on all four bases with that Γ**.
* Two families are searched:
  * **multiplier family:** Γ = Z_p and every S_kl a union of orbits of the e-th powers in Z_p^*;
  * **group family:** all Cayley graphs over each group of order 18–40 in `ks/groups.py` (every abelian
    group, dihedral, dicyclic and metacyclic groups, a few products; complete for orders 18–23).

**Method** (`ks/cayley4.py`): SAT over the connection sets with every necessary condition we have:
* (K4) no transversal K4;
* (DEG) ≥ 9 neighbours per basis (Lemma 14), ≥ 30 in total (Corollary 6), and the Theorem 5 refinement;
* (C2) and (C4), including (C4) for pairs inside one basis;
* (TRI) every three bases contain a triangle;
* normalisation (group family only, see the correction below), and lex-leader symmetry breaking.

New sound pruning — **quotient constraints**. A homomorphism Γ → Z_m maps every neighbourhood homomorphically into
the neighbourhood of a residue pattern. If that pattern neighbourhood is bipartite, ϑ = 2 < 3, so such patterns are
forbidden for m = 2, 3. These were the dominant failure: without them, every model over Z₁₈ and Z₃×Z₆ had all four
neighbourhoods bipartite, because each S_kl avoided a whole coset mod 3.

CEGAR on the local GHZ condition: an SDP computes ϑ(N̄(v)) for one vertex per basis. A failure is blocked by "N(v)
gains a vertex or an edge"; a bipartite N(v) is blocked by "an edge inside one side". Candidates passing all four
checks get:
* a brute-force recheck of every condition;
* the 0-1 colouring of the complement (SAT);
* a Douglas–Rachford realizability test on the 4d × 4d Gram matrix, which must be 4 × a rank-d projector with the
  prescribed zeros.

**Validation.**
* The SAT encoding agrees with an independent brute-force checker:
  * every model passes the checker;
  * on random assignments over D₁₈ and Z₃⋊Z₆ the solver and checker give the same verdict (40/40);
  * the orbit version agrees on 30/30 random invariant assignments over Z₃₁;
  * it reproduces an exhaustive enumeration of the cyclotomic family (`ks/cyclo4.py`, without the normalisation: no
    survivor for e = 2 and any prime 19 ≤ p ≤ 151, `ks/cayley4_mult/cyclo4_e2.log`; an earlier check with the
    normalisation covered e = 3, p ≤ 73).
* Realizability controls:
  * four bases of ℂ²⁰ with a planted zero pattern (31% zeros) are recovered to residual 2·10⁻¹²;
  * an impossible pattern stays at residual 1.18.

**Correction (29 Oct).** The pilot and the overnight run imposed the normalisation e ∈ S_3k on the multiplier
family too. There it is not without loss of generality: M fixes 0 in every basis, and a translation of one basis does
not commute with x ↦ mx. Their multiplier-family verdicts therefore cover only the subfamily with (3, 0) ~ (k, 0) for
k = 0, 1, 2. The encoder (and `ks/cyclo4.py`) now drop the normalisation for M ≠ 1 and use all four bases in the
lex-leader clauses instead. The 77 UNSAT instances were re-run: 56 stay UNSAT (below). The group family is unaffected:
there the normalisation is a right translation, which commutes with Γ.

**Daytime pilot (2 min per instance).**
* Multiplier family (normalised subfamily only, see the correction): UNSAT for p = 19 (every e), p = 23 (e = 2),
  p = 29 (e ≤ 7), p = 31 (e ≤ 6), p = 37 (e ≤ 6) and p = 67, 71 (e = 2, 3, 6 and e = 2).
  * Several of these became UNSAT only after the CEGAR had rejected 2–36 graphs whose neighbourhoods have
    ϑ ≈ 2.2–2.6 < 3.
  * Small orbits (size 2–3, close to the full group family) need longer.
  * No graph passed the GHZ check.
* Group family, order 18: models exist, but every one found had a bipartite or ϑ < 3 neighbourhood. Not yet decided.

**Overnight run (28–29 Oct).** `ks/cayley4_run.py` on 4 cores, resumable (state in `ks/cayley4_runs/`, log
`ks/cayley4.log`, table `ks/cayley4_results.jsonl`).
* Job order:
  * multiplier instances with orbit size h = (p − 1)/e ≥ 3, primes 19 ≤ p ≤ 151, 900 s each;
  * the group family for orders 18–24, 1800 s per group;
  * the multiplier instances with h = 2.
* It ran 20:15–01:25 UTC (19.8 CPU-hours). Two container restarts cut it short. The first cost one chunk's in-flight
  jobs. The second stopped the run at 01:25, the 01:30 safety check did not relaunch it, and the last 4.5 hours
  were lost.
* 151 of the 204 jobs ran: 3217 models examined, 11 802 ϑ-blocks and 939 bipartite blocks learned.
* **No graph passed the local GHZ test** (ϑ = 3 at all four bases), so the colouring and realizability stages were
  never reached.
* Multiplier family, normalised subfamily: 77 of the 145 instances with h ≥ 3 were UNSAT and 67 were undecided at
  900 s. The instance (151, 10) and the 29 instances with h = 2 were not reached.
* Group family: nothing decided.
  * Z₁₈ and Z₃×Z₆: no model at all in 1800 s each. With the quotient constraints the solver no longer finds the
    bipartite blow-ups mod 3, and finds nothing else.
  * D₁₈ (32 models, 1806 s), Dih(Z₃×Z₃) (149 models, 1636 s), Z₃⋊Z₆ (23 models, 395 s): in every model all four
    neighbourhoods were bipartite (ϑ = 2), although none is forced to be by a quotient pattern (those are excluded).
  * Z₁₉ (375 s) and Z₂₀ (334 s): no model yet. The other 23 groups of orders 20–24 were not reached.

**Corrected multiplier run (29 Oct).** The 77 instances above without the normalisation, 600 s each (4.1 CPU-hours;
`ks/cayley4_mult/`, per-instance table in `summary.txt`).
* **UNSAT: 56 instances.**
  * e = 2 and e = 3: every prime 19 ≤ p ≤ 151 (29 + 14 instances);
  * e = 4: p = 29, 37, 41, 101, 109, 149;
  * e = 5: p = 31, 41; e = 6: p = 19, 67, 79, 97; e = 7: p = 29.
* Undecided at 600 s: 21 instances.
  * e = 4: p = 53, 61, 73, 89, 97, 113, 137; e = 5: p = 61, 131, 151;
  * e = 6: p = 31, 37, 43, 73, 109, 139, 151; e = 7: p = 43, 71; e = 8: p = 97, 137.
* 15 of the 56 needed the ϑ-CEGAR (up to 107 rejected graphs, for p = 41, e = 4).
* The largest blocked ϑ was 2.966 (p = 89, e = 4), and 2.922 within the UNSAT instances. The 10⁻⁶ threshold is far
  away, so the blocks are not a solver-precision artefact.
* Meaning of UNSAT: for these (p, e) no four-context KS set has a non-orthogonality graph on which the affine group
  {x ↦ mx + t : m ∈ H_e, t ∈ Z_p} acts on every basis (H_e = the e-th powers in Z_p^*).
* For e = 2 the obstruction is pure combinatorics of quadratic residues. In the brute-force check every member fails
  (DEG) or contains a transversal K4. For 23 ≤ p ≤ 151 the counts do not depend on p: of 59 189 classes, 35 829 fail
  (DEG) and 23 360 contain a K4.
  * This should hold for every p. It would follow from the 3-e.c. property of Paley graphs (p ≡ 1 mod 4) and of
    quadratic-residue tournaments (p ≡ 3 mod 4), plus a finite check. Candidate theorem, not yet written out.

**A candidate: p = 137, e = 4.** The undecided instance (137, 4) produced the first graph, in either family, that
passes every test we have.
* Connection sets: S₀₁ = S₂₃ = H₄ (the fourth powers) and S₀₂ = S₀₃ = S₁₂ = S₁₃ = 3H₄. Each has 34 elements and is
  symmetric (−1 ∈ H₄ since p ≡ 1 mod 8).
* Checks (`ks/cayley4_candidate_p137.json`):
  * (K4), (DEG), (C2), (C4) and (TRI) hold (brute-force recheck);
  * every neighbourhood is a 102-vertex, 12-regular, triangle-free, non-bipartite three-partite graph with
    ϑ = 3.000000000000 (Clarabel at tolerance 10⁻¹²). By the criterion in the notation section these are
    three-context GHZ graphs (new ones, tri-Cayley over H₄ ≅ Z₃₄);
  * the complement is not 0-1 colourable, as it must be;
  * global invariants (§3.6, §3.10): ϑ(G) = 4 and ϑ(H) = 137 = d; the graph is vertex-transitive (D₄ permutes the
    bases);
  * Proposition 18: H is 102-regular with λ_min(H) = −34 = −D/3 (equality, multiplicity 3) and
    λ₂(H) = 12.76 ≥ 2.27. This is the spectral signature of a *flat* configuration with m = 34, i.e. transition
    matrices that are complex weighing matrices W(137, 34);
  * every non-orthogonal pair has exactly 6 + 6 common non-orthogonal rays, just above the flat bound √34 = 5.83 per
    basis.
* Realizability in ℂ¹³⁷ (548 rays) is open:
  * Douglas–Rachford on the 548 × 548 Gram matrix (`cayley4.realize` projections) does not converge. From four
    random starts (two run to 3000 iterations, two to 900) it plateaus at residual ≈ 15.7. With the overlaps forced
    flat (modulus 1/√34 on the pattern), two runs of 2000 iterations plateau at ≈ 27.3. A d = 137 control with a
    known solution and this sparsity is not available, so this is evidence, not proof.
  * A realization on which Z₁₃₇ acts by unitaries would need a function supported on a coset of H₄ with a flat
    Fourier transform. Alternating projections from 200 starts stay at rms deviation 0.11 from flat, so numerically
    there is no such symmetric realization.
  * Parameter count: with basis 3 fixed, three unitaries (3p² = 56 307 real parameters) must satisfy
    12p(p − 34) = 169 332 real zero conditions. Only special algebraic structure could beat that.
  * A rigid feature to exploit: (0, x) and (1, x) are orthogonal but have the same 34 + 34 neighbours in bases 2
    and 3. So for every x the spans of {(2, x + 3H₄)} and {(3, x + 3H₄)}, both 34-dimensional, meet in at least 2
    dimensions; likewise for bases 0, 1 with (2, x), (3, x).
* So the candidate is most likely not realizable, but this is not proved.
  *Update, 1 Nov (§3.14):* "most likely" overstated the evidence. DR also stalls on a realizable control, the
  symmetric (covariant) case is special, and the parameter count also fails for the realizable control. Realizability
  is open.

**The candidate is one member of a family.** I scanned every pattern in which each S_kl is a single class of index 4
(4⁶ patterns, up to multiplying by a generator) for the primes p ≡ 1 mod 4 with 41 ≤ p ≤ 229, through (DEG), (K4),
(C2), (C4), (TRI) and ϑ = 3 at all four bases (`ks/cayley4_mult/siblings_e4.py`, log `siblings_e4.log`). Survivors,
up to basis permutations and multipliers:

| p | rays | pattern (classes of S₀₁, S₀₂, S₀₃, S₁₂, S₁₃, S₂₃) | neighbourhood N(v) | common nbrs of a non-orth. pair | √h | Douglas–Rachford |
|---|---|---|---|---|---|---|
| 97 | 388 | 0, 1, 2, 2, 3, 0 | 72 vertices, 10-regular | 5 + 5 | 4.90 | no convergence (≈ 13.3; flat ≈ 22.9) |
| 137 | 548 | 0, 0, 3, 3, 0, 0 (a perfect matching gets one class) | 102, 12-regular | 6 + 6 | 5.83 | no convergence (≈ 15.7; flat ≈ 27.3) |
| 157 | 628 | 0, 1, 2, 0, 3, 1 | 117, 14-regular | 7 + 7 | 6.24 | not run |
| 173 | 692 | 0, 0, 0, 1, 3, 1 | 129, degrees 15–18 | 9 + 9 or 9 + 6 | 6.56 | not run; **no flat realization** (6 < √43) |
| 193 | 772 | 0, 0, 0, 2, 3, 3 | 144, degrees 16–19 | 11 + 8 or 8 + 8 | 6.93 | not run |
| 193 | 772 | 0, 0, 3, 3, 0, 0 (same shape as 137) | 144, 16-regular | 8 + 8 | 6.93 | not run |

* Class i is g^i H₄ for the smallest primitive root g (`cyclo4.classes`); h = (p − 1)/4.
* There are no survivors at p = 41, 53, 61, 73, 89, 101, 109, 113, 149, 181, 197, 229: most patterns contain a K4,
  and the rest fail ϑ = 3. p = 233 and 241 were not scanned.
* Every member was re-verified independently (`ks/cayley4_candidate_p*.json`):
  * the conditions hold by brute force, and the complement is not 0-1 colourable;
  * all four neighbourhoods have ϑ = 3 to 10⁻¹¹, so they are three-context GHZ graphs;
  * H is D-regular with D = 3h and λ_min(H) = −h = −D/3, the flat signature of Proposition 18, and λ₂(H) is well
    above its bound;
  * so a(I + A_H/h) is a feasible point with value 4, and ϑ(G) = 4 for every member.
* The last two columns test flat realizations, where every nonzero overlap has modulus 1/√h. A non-orthogonal pair
  with t common neighbours in some basis needs t ≥ √h. At p = 97, 137 and 157 this holds only just: t unit phases
  must sum to modulus √h, just below t.

Taken together, these graphs pass every necessary condition in this file, local and global. Either some of these
graphs are realizable (they would be the first four-context KS sets, the smallest in d = 97), or there is an
obstruction we have not yet found, and then those conditions do not characterise four-context KS sets. The near-tightness
of the flat bound suggests looking first at flat realizations: complex weighing matrices W(p, h) with cyclotomic
support.

*Update, 30 Oct (§3.13):* the scan is now complete for every p. The all-fourth-powers pattern adds four members at
p = 281, 337, 353 and 457. The Douglas–Rachford column says nothing: DR also stalls on a planted realizable control.
Calibrated searches, and a proof that p = 97 has no flat realization, are in §3.13.

**What the runs show.**
* Every other graph the solver produced, in both families, failed at a single ray: its neighbourhood was bipartite or
  had ϑ < 3. The local GHZ condition is what kills these symmetric families.
* The decided instances are the ones with few orbits. For small orbits and for the group family the SAT search itself
  is the bottleneck (no model in 30 min for Z₁₈ or Z₃×Z₆).
* All of this is computer-assisted without certificates: no DRAT proofs yet, and the ϑ-blocks rest on floating-point
  SDP values (with margin ≥ 0.03).

**Next steps.** Items 1–2 of the earlier list are done or superseded in §3.13. Still open:
3. Resume the undecided instances, the h = 2 instances and the group family. The driver resumes from
   `ks/cayley4_runs/` or `ks/cayley4_mult/`, and `--only` selects jobs.
4. Certificates before anything goes into a paper: DRAT/LRAT proofs for the SAT part, rational dual certificates
   (ϑ ≤ 3 − δ) for each ϑ-block.

### 3.13 Multiplier families: no quadratic or cubic examples, a finite quartic list (new, 30 Oct)

F(p, e) is the multiplier family of §3.12:
* four-partite Cayley skeletons over Z_p, (k, x) ~ (l, y) iff y − x ∈ S_kl, with S_lk = −S_kl;
* every S_kl is a union of classes C_j = g^j H_e (H_e the e-th powers in Z_p^*, j ∈ Z_e), possibly with 0.

Equivalently, the affine group {x ↦ mx + t : m ∈ H_e} acts on all four bases. A four-context KS set with such a
graph is K4-free (Corollary 12a), so Route A applies: d = p ≥ 18 and |S_kl| ≥ 9 (Lemma 14). In particular every S_kl
contains a whole class once (p − 1)/e ≥ 9, and always for e ≤ 2.

**Lemma 23 (cyclotomic extension property).** Let a_1, …, a_m ∈ F_p be distinct, m ≤ 3, and j_1, …, j_m ∈ Z_e. The
number N of x ∉ {a_i} with x − a_i ∈ C_{j_i} for all i satisfies

    N ≥ (p − 3e² − (e − 1)²(2e + 1)√p) / e³        (m = 3),

and N > 0 already for smaller p when m ≤ 2. For e = 2 the sharper bound N ≥ (p − 15 − 2√p)/8 holds, positive for
p > 25.

*Proof.* Write 1_{C_j}(y) = (1/e) Σ_r ψ^r(y) ψ^{−r}(g^j), with ψ a character of order e, and expand the product.
The trivial term gives p − m. A term with s ≥ 1 nontrivial factors is a character sum of a polynomial with s distinct
roots, each of multiplicity < e:
* it vanishes for s = 1;
* it has modulus ≤ √p for s = 2;
* it has modulus ≤ 2√p for s = 3 (Weil);
* the excluded points x = a_i change each term by at most 1 per point.

For e = 2, Σ_x χ((x − a)(x − b)) = −1 exactly, which gives the sharper bound. ∎

**Theorem 24 (no quadratic-residue symmetry).** For no prime p does a four-context KS set have its
non-orthogonality graph in F(p, 2).

*Proof.* d ≥ 18 excludes p ≤ 17, so let p ≥ 19. Each S_kl contains a class, QR or QNR. A transversal K4 through
(3, 0) is a triple
* a ∈ S_30, b ∈ S_31, c ∈ S_32, with
* b − a ∈ S_01, c − a ∈ S_02 and c − b ∈ S_12.

Choose a in its class. Choose b with b ∈ S_31 and b − a ∈ S_01, which is Lemma 23 with m = 2. Choose c, which is
m = 3 and needs p > 25. So for p ≥ 29 every member has a transversal K4 and is not K4-free. For p = 19 and 23 the
exhaustive scan (`ks/multiplier_classify.py 2`) finds a K4 in every single-class pattern, hence in every member. ∎

**Proposition 25 (multiplier families are finite).** For every e, a member of F(p, e) satisfying (DEG) can be K4-free
only if p − (e − 1)²(2e + 1)√p − 3e² ≤ 0, that is, p < p₀(e):

| e | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| p₀(e) | 46 | 838 | 6657 | 31126 | 105841 |

Same proof as Theorem 24. Union patterns contain single-class patterns, so a single-class scan up to p₀(e) is
complete.

**Complete scans** (`ks/multiplier_classify.py`). These list the single-class patterns without a transversal K4,
up to multiplying by a generator:
* **e = 2:** only p ≤ 17 (excluded by d ≥ 18). This gives Theorem 24 a second time, by exhaustion.
* **e = 3:** p = 19, 31, 37, 43, and at p = 61, 67, 79, 127 only the pattern S_kl = H₃ for all pairs. There are none
  for 128 ≤ p ≤ 838.
  * Every instance (p, 3) with 19 ≤ p ≤ 151 is UNSAT in the corrected multiplier run (§3.12).
  * **Corollary 26: no four-context KS set has its graph in F(p, 3), for any p.** This is computer-assisted: it
    relies on the uncertified SAT verdicts for p ≤ 151.
* **e = 4:** many patterns for p ≤ 193; at p = 233, 281, 313, 337, 353, 457 exactly one, S_kl = H₄ for all pairs;
  none for 458 ≤ p ≤ 6657.
  * Of these, the patterns that also pass (C2), (C4), (TRI), (DEG) and ϑ = 3 at all four bases are the six of §3.12
    and the all-H₄ pattern at p = 281, 337, 353 and 457.
  * The all-H₄ pattern fails at p = 233 (ϑ = 2.653) and at p = 313 (ϑ = 2.918).
  * ϑ comes from the h 3×3 blocks of `search/ftheta.py`: a neighbourhood is a tri-Cayley graph over H₄ ≅ Z_h.
* **e = 4, unions.** A union pattern is K4-free only if every single-class choice inside it is, so its class sets
  form a box inside the K4-free set. Enumerating all boxes, with or without 0 in each S_kl
  (`multiplier_classify.py unions`):
  * at p = 29, 137 and 233–457, nothing passes beyond the single-class patterns above;
  * at the other primes up to 173, the boxes leave 1275 multi-class patterns (some with 0) that pass the exact
    checks: 36 at p = 37, 399 at 41, 372 at 53, 186 at 61, 189 at 73, 45 at 89, 24 at 97, 18 at 113 and 6 at 173.
  * **Every one of them fails ϑ = 3** at some basis. The test is the orbit-reduced `theta_orbits`: free H₄-orbits
    are circulant blocks, 0 is a fixed point, and it was checked against the dense SDP. At p = 37 and 41 this agrees
    with the SAT verdicts.

**Theorem 28 (computer-assisted). F(p, 4) has exactly ten skeletons, up to isomorphism, that pass every necessary
condition we have:** p = 97, 137, 157, 173, 193 (two), 281, 337, 353 and 457. The exact conditions are decided
exactly; ϑ = 3 is a numerical SDP value. The all-H₄ members are the most symmetric possible: all four bases are
equivalent under graph automorphisms.

**Beyond e = 4: the families grow** (night of 30 Oct; logs in `ks/multiplier_runs/`). Isomorphism is basis
permutations together with multiplying by a generator.
* **e = 5.** The single-class scan is complete up to p₀ = 31126; K4-free patterns end at p = 941.
  * Single-class survivors of every condition: **ten classes**, at p = 191, 211 (two), 241, 251 and 281, and the
    all-H₅ pattern at p = 631, 701, 761 and 941.
  * Union patterns add more. Each is a single-class pattern with one or two connection sets enlarged to two classes:
    p = 131 (two classes), 151, 191, 211 (two), 241, 251 and 271 (one each). At p = 131, 151 and 271 no single-class
    pattern survives.
  * No union pattern passes at p = 61, 71, 101 or 181. At p = 31 and 41 only unions can meet (DEG), and both are
    UNSAT in the corrected SAT run. **So the e = 5 list is complete: 10 single-class and 9 union-type skeletons,
    19 in all.**
* **e = 6.** The single-class scan is complete up to p₀ = 105841; K4-free patterns end at p = 3457.
  * Single-class survivors: **76 classes** over 42 primes from 223 to 3457. For p ≥ 769 there is one per prime.
  * Union patterns at p ≥ 283 add 35 classes over 13 primes from 307 to 661.
  * Union patterns for p < 283 were still being enumerated in the morning; the boxes at p = 277 alone run to
    hundreds of thousands. Where only unions can meet (DEG): p = 19 is UNSAT in the SAT run; p = 31, 37 and 43
    are undecided.
* So the multiplier families are empty for e ≤ 3, give ten skeletons for e = 4, and grow with e. All of these pass
  every necessary condition of §2–3. Whether those conditions are sufficient is the open realizability question
  (§3.14).

**Realizability: calibration first** (`ks/realize_search.py`).
* The control is four bases of (ℂ²)⁶, basis k a Hadamard on a set Q_k of qubits with |Q_k Δ Q_l| = 4. It has
  d = 64 and density 1/4, the same density as the candidates, and is flat with h = 16. Results on it:
  * Douglas–Rachford and RRR (β = 0.5) stall at residual 2.35 and 2.85. **So the DR failures in §3.12 carry no
    information.**
  * A flat-phase search solves it in one start. That search minimises ‖S² − 2√h S − 3h I‖² over the edge phases of
    S with L-BFGS; G = I + S/√h is the Gram matrix of four bases iff S² = 2√h S + 3h I.
  * A general search solves it in 17 of 40 starts. Here bases 0–2 are free matrices, basis 3 is the standard basis,
    and L-BFGS minimises the orthonormality error plus the forbidden overlaps. The failed starts end at objective
    1–3.4.
* On the candidates, every start of every search stalls far from zero, with a tiny spread across starts. Logs are
  in `ks/realize_runs/`. (§3.14: the control is a flat product configuration, so this calibration says little
  about non-flat realizations of 388+ rays, and a small spread is also what a symmetric landscape gives. This is weak
  evidence, not a sign of an obstruction.)

| candidate | flat search: starts, ‖G² − 4G‖ best–worst | general search: starts, objective best (median) |
|---|---|---|
| e = 4, p = 97 | 30, 53.39–53.57 | 735, 58.98 (60.37) |
| e = 4, p = 137 | 30, 63.95–64.26 | 150, 81.87 (84.15) |
| e = 4, p = 157 | 10, 69.09–69.17 | 40, 96.92 (97.81) |
| e = 4, p = 193 (matching shape) | 8, 77.06–77.20 | 30, 119.0 (120.1) |
| e = 4, p = 193 (other) | 8, 76.48–76.64 | — |
| e = 4, p = 281 (all-H₄) | 3, 90.33–90.38 | — |
| e = 5, p = 191 | (no flat realization) | 40, 117.9 (120.0) |
| e = 5, p = 211 | (no flat realization) | 40, 135.5 (136.9) |
| control (d = 64) | 1, 0 (solved) | 40, 5.6·10⁻¹⁶ (17 of 40 solved; failures 1–3.4) |

**Proposition 27 (no flat realization at p = 97 or 173).** Neither member has four bases in which every nonzero
overlap between different bases has modulus 1/√h.

*Proof.* For p = 173, some non-orthogonal pairs have only t = 6 common neighbours in a basis. Flatness needs
t/h ≥ 1/√h, i.e. t ≥ √43 ≈ 6.56. Contradiction.

For p = 97 (h = 24, and t = 5 common neighbours per basis for every non-orthogonal pair), fix a ray u and rephase
every ray in N(u) so that ⟨u|z⟩ = 1/√h > 0.
1. **Edges inside N(u) are almost real.** Take adjacent y, c ∈ N(u), and let B be the basis of c, which is neither
   u's nor y's. Completeness of B gives ⟨u|y⟩ = Σ_{c′ ∈ B} ⟨u|c′⟩⟨c′|y⟩. The five nonzero terms come from the
   common neighbours c′ of u and y in B, one of which is c. They make √h⟨c′|y⟩ five unit complex numbers that sum to
   √24 ≈ 4.899, so each has real part ≥ 0.899, i.e. phase within ±26° of 0. In particular ⟨c|y⟩ does.
2. **The obstruction.** Now take u = (0, 0), x = (3, 2) and x′ = (3, 95). Both are in N(u) and they are orthogonal
   (same basis). In basis 2 their only common neighbours are (2, 45) and (2, 52), both in N(u). Completeness of
   basis 2 gives
   0 = ⟨x|x′⟩ = Σ_{y ∈ {(2,45), (2,52)}} ⟨x|y⟩⟨y|x′⟩.
   By step 1 each term has phase within ±52° and modulus 1/h, so its real part is ≥ cos 52°/h > 0. Two such terms
   cannot sum to zero. ∎

**Flat realizations across the families.** The bound t ≥ √h alone (t = common neighbours of a non-orthogonal
pair in one basis, minimised over all pairs) rules out flat realizations for:
* p = 173 at e = 4;
* 4 of the 10 single-class classes at e = 5 (p = 191, 211 twice, 241);
* 45 of the 76 at e = 6.

Flat realizations remain possible only for:
* e = 4: p = 137, 157, 193 (both), 281, 337, 353, 457;
* e = 5: p = 251, 281, 631, 701, 761, 941;
* e = 6: 31 classes, at p = 277, 397, 421, 457, 487, 601, 661, 673 and the single-class primes ≥ 769.

(`ks/multiplier_runs/tmin_e.py`.)

`ks/flat_obstruction.py` checks this count for every u, every orthogonal pair x, x′ ∈ N(u) and every third basis; at
u = (0, 0) alone there are 12 contradictions. The same count gives no contradiction at p = 137, where the phase bound is ±34° and cos 68° is too small; for p ≥ 157 the bound
gives no information. Flatness was the natural guess from the spectrum (Proposition 18). **A realization of the
p = 97 member would therefore have to be non-flat, and the general search finds none.**

**The rank-constrained hierarchy** (references/, `ks/rankhier.py`). Level 2 with PPT is implemented in the complex
case: Eq. (40) of the paper with SEP relaxed to PPT, reduced by the U(k) symmetry of Eq. (25). The variables are
index permutations of one matrix, solved with SCS.
* *Validation on C₅* (ϑ = 2.236, true dimension 3): k = 2 and 2.2 are infeasible; k = 2.5, 3 and 4 are feasible.
* *The paper's Fig. 3 graph* (11 vertices, 26 edges; ϑ = 4 recomputed), which the paper excludes in dimension 4:
  * SCS finds feasible points for k = 4.01, 4.02, 4.05, 4.1, 4.3 and 5 (residual ≤ 2·10⁻⁸). The iteration count
    grows steeply as k approaches 4: 8425 at 4.01, 1950 at 4.02, 500 at 4.05.
  * It finds none at k = 4 or 4.005. There the residual stays at 2–3·10⁻⁵ for 19 000 and 38 750 iterations, with
    margin |t| < 10⁻⁵.
  * So the level-2 threshold lies in [4, 4.01], within 0.01 of ϑ = 4.
  * The real variant behaves the same way. It adds the paper's extra constraint ρ^{T_A} = ρ and is reduced by O(k)
    (`feasible_real`). It is feasible at k = 4.01 and 4.05. At k = 4 SCS ends "inaccurate" with margin
    −8·10⁻⁶ after 40 000 iterations.
  * The paper's exclusion of dimension 4 is consistent with this, but it rests on a sliver at most 0.01 wide. We
    could not certify it: there is no Farkas certificate from SCS, and Clarabel needs more than 15 GB here.
* *Audit (1 Nov), prompted by the question whether our reductions hide the obstruction:*
  * The U(k) reduction is exact, since Eq. (25) is a symmetry of Eq. (40). The constraints match Eq. (40) term by
    term: support on the symmetric subspace (Φ_V = VΦ_I), PPT, normalisation, (Λ_A ⊗ id)(ρ) = 1_n ⊗ Tr_A(ρ)/n.
  * One numerical weakness was found and fixed. With normalisation 1, the entries were O(1/(k²n²)), so a small
    negative margin could hide inside the solver tolerance. The normalisation is now n².
* *The Shrikhande pattern of §3.10* (16 rays; not four bases of ℂ⁴, because every local graph is a 6-cycle with
  ϑ = 2):
  * Level 2 is **feasible at k = 4**: residual < 10⁻⁸ and margin 10⁻¹² after 48 s. It stays feasible when the
    degree-2 identities of complete bases (Σ_{m∈B} Γ_im Γ_mj = Γ_ij) are added.
  * It is infeasible at k = 3.5 (margin −0.0127), so the code does detect level-2 infeasibility on this graph. Its
    level-2 threshold is ϑ = 4 itself.
* **So level 2 is genuinely weaker than the local ϑ test; this is not an artefact of the code.**
  * The Fig. 3 graph has an obstruction of degree 2 in Γ, visible in Γ ⊗ Γ with PPT.
  * The Shrikhande obstruction is the local test: completeness forces Σ_{c∈N(u)} |⟨u|c⟩|² = 3, and the matrix
    ⟨u|c⟩⟨c|c′⟩⟨c′|u⟩ is cubic in Γ. Level 2 contains only quadratic moments. Level 3 contains the cubic ones.
  * "Similar size" (11 vs 16 vertices) does not mean "similar degree of obstruction".
  * Shrikhande's minimal orthonormal-representation dimension is ≥ 5, so level 2 is not tight on it.
* Level 3 lives on (ℂⁿ)^{⊗3}. For Shrikhande (n = 16, k = 4) the U(k)-reduced variables are six 4096 × 4096
  blocks, and for the candidates (n = 4p ≥ 388) it is far out of reach. The hierarchy is the right framework for
  certificates, but not a practical one here.

**Next steps.**
1. Decide the p = 97 member in general, or find a non-flat realization. The flat case is closed.
2. Extend Proposition 27 to p = 137, perhaps by combining several rays u, and to the all-H₄ members.
3. e = 5, 6: run the scan up to p₀(e) = 31126 and 105841 (vectorised K4 test, feasible on a cluster).

### 3.14 Realizability re-examined (1 Nov)

Two questions prompted this section:
* Why did §3.12–3.13 lean towards "the zoo is not realizable"?
* Can we exhibit at least one KS-uncolourable skeleton that provably has no realization?

**The evidence for "not realizable", weighed again.**

| evidence | what it actually shows |
|---|---|
| Douglas–Rachford and RRR stall (§3.12) | nothing: they also stall on the realizable control (§3.13) |
| flat-phase search stalls; Proposition 27; t < √h | no **flat** realization (proved for p = 97 by Proposition 27, and for 50 family members by t < √h: p = 173 at e = 4, 4 classes at e = 5, 45 at e = 6); nothing about non-flat ones |
| general L-BFGS search stalls (735 starts at p = 97, best 59.0) | weak: its only calibration is a tensor product of Hadamards (d = 64, flat, product structure, 17 of 40 starts succeed); a 388-ray non-flat solution can be missed |
| small spread across starts | weak: a highly symmetric landscape has many equivalent local minima |
| no covariant realization (§3.12) | excludes only realizations on which Z_p acts by unitaries; a realization need not share the symmetry of its graph |
| parameter count (12p(p − h) zero conditions against about 3p² parameters) | void: the realizable control fails the same count (an excess of about 2.5·10⁴ equations at d = 64, h = 16) |
| "the zoo passes every condition, so the conditions are far from sufficient" (§3.13) | circular: it assumes the zoo is unrealizable |

The known KS sets use uneven overlaps (unequal event probabilities), so flatness was never required. Proposition 18
made it the natural first guess, nothing more.

**Status: the realizability of every zoo member is open.** For skeletons that pass the local test, the only
rigorous exclusions are:
* flat realizations (Proposition 27 and t < √h);
* d ≤ 18 (Corollary 30; 17 by Corollary 6 when this section was written). At d = 19 every local graph has
  shape (10,10,10) (Theorem 31), and no squared overlap equals 1/9 (Corollary 32).

**KS-uncolourable skeletons without a realization** (`ks/unrealizable_examples.py`, exact rational dual
certificates, about 4 minutes):

| skeleton | d, rays | (DEG), (C2), (C4), (TRI) | local ϑ (certified bound) | realization |
|---|---|---|---|---|
| Shrikhande pattern (§3.10) | 4, 16 | (DEG) and (C4) fail | ≤ 2.0001 at every ray (ϑ = 2) | none |
| F(41, 4), best of all 113 SAT models (`ks/unrealizable_p41.json`) | 41, 164 | all hold | ≤ 2.79253 at every ray | none |
| F(137, 4), single-class pattern (0, 3, 3, 0, 0, 2) (`ks/unrealizable_p137.json`) | 137, 548 | all hold | 3 at the rays of bases 0, 2, 3; ≤ 2.67248 at the rays of basis 1 | none |

* All three are K4-free, so the union of the four bases is KS-uncolourable. The SAT colouring of the orthogonality
  graph confirms this.
* *Proof of non-realizability.*
  * For a ray u, completeness of the other three bases gives Σ_{c ∈ N(u)} |⟨u|c⟩|² = 3.
  * The matrix ⟨u|c⟩⟨c|c′⟩⟨c′|u⟩/3 is then a feasible point of the ϑ SDP of N(u) with value 3.
  * A dual point (λ, Y) with λI − J − Y ⪰ 0, rationalised and checked by an exact LDLᵀ, bounds the SDP by λ < 3.
* The p = 137 skeleton is the sharpest example. It has the dimension and family of a zoo member, satisfies every
  combinatorial condition, and passes the local GHZ test at three quarters of its rays. It still has no
  realization. The local test is decided per basis, and one basis is enough to kill it.

Near misses of this kind are the rule in F(p, 4), single-class patterns (`ks/realize_runs/nov1/nearscan.py`,
`nearscan_e4.log`). Every pattern listed
satisfies (K4), (DEG), (C2), (C4) and (TRI), and has ϑ < 3 at some basis:

| p | K4-free patterns | near misses | best near miss: bases with ϑ = 3, smallest ϑ |
|---|---|---|---|
| 89 | 48 | 48 | 2 bases, 2.873 |
| 97 | 51 | 45 (the other 6 are the zoo member) | 0, 2.682 |
| 101, 109 | 6, 6 | 6, 6 | 0, 2.715; 0, 2.853 |
| 113 | 25 | 25 | 0, 2.849 |
| 137 | 15 | 12 | 3 bases, 2.672 |
| 157 | 6 | 0 (all six are the zoo member) | — |
| 173 | 20 | 12 | 2 bases, 2.745 |

**The local test cannot be pushed further at p = 97** (`ks/realize_runs/nov1/local_face.py`, `closed_relations.py`):
* The moduli are not pinned. The optimal face of the local ϑ SDP (rank 70, dual slack of rank 2, real dimension
  288) projects onto a 69-dimensional set of moduli vectors (|⟨u|c⟩|²)_c: every direction allowed by the three
  basis sums. So the local test cannot force flatness, and Proposition 27 cannot be extended through it.
* The off-diagonal entries are shared between neighbourhoods. The completeness identities
  Σ_{c ∈ B} ⟨u|c⟩⟨c|y⟩⟨y|u⟩ = |⟨u|y⟩|² are linear in the triple products and moduli:
  * 13 968 real moduli and 46 560 complex triple products, i.e. 107 088 real unknowns;
  * 27 936 complex equations, i.e. 55 872 real equations;
  * so they cannot pin them either.
* Only 12 completeness relations close inside {u} ∪ N(u), exactly the 12 used in Proposition 27. A proof confined to
  one neighbourhood therefore cannot exclude non-flat realizations.
* The symmetric optimum (moduli 1/24, edge entries 1/360) satisfies the extra convex cuts from Lemma 3
  (probabilities ≤ 1/9) and Lemma 14 (|⟨c|c′⟩| ≤ 1/3).

A proof for a zoo member must combine several neighbourhoods.

**Small d.** By Corollary 6 (now Corollary 30, d ≤ 18), a skeleton with d ≤ 17 that passes the local test would be
locally consistent yet unrealizable. There is none among small Cayley skeletons. Already the combinatorial encoding (K4, DEG, C2, C4, TRI,
quotients) has no model:
* UNSAT: Z₁₃, Z₁₄, D₁₄, Z₁₅, Z₁₆, Z₄×Z₄, Z₂×Z₂×Z₄, Z₂⁴, Dih(Z₂×Z₄);
* no model found (600 s each): Z₂×Z₈, D₁₆, Dic₁₆, Z₈⋊Z₂ (both actions), Z₄⋊Z₄;
* no model found (900 s): Z₁₇.

(These are the 11 groups of order 16 in `ks/groups.py`, not all 14.)

**Next steps (realizability).**
1. A global argument for p = 97 that uses two or more neighbourhoods at once (4-cycle relations through orthogonal
   pairs, with moduli free).
2. A realizability search calibrated on a non-flat, non-product control of comparable size. Planting a sparse
   realizable pattern without product structure is itself the hard part.
3. Level 2 with the Z_p ⋊ H₄ symmetry for p = 97 (cluster). It cannot see the local test, but it might see a
   global obstruction.

### 3.15 Exact rejection of combinatorial candidates; the remaining d = 19 case (new, 4 Nov)

*From the branch `research/ghz-gaps-four-context`, checked here. The certificates are the bipartite-
neighbourhood case of the local test of §3.10 and §3.14 (ϑ = 2); §3.14 has examples that pass every
combinatorial condition, or the local test at three of four bases.*

**A local obstruction with no numerical tolerance.** If a vertex w of a four-partite non-orthogonality skeleton H
has a bipartite neighbourhood, the prescribed zeros cannot be realized by four complete orthonormal bases.
In state w, the rays in each of the other three parts have total Born weight 1. Thus N(w) has weight 3.
But each of its two bipartition classes is an orthogonal set and has weight at most 1 by Bessel's inequality.
Equivalently, `θ(complement(H[N(w)])) ≤ 2 < 3`. This argument also permits additional zero overlaps in a
putative realization: rays omitted from N(w) are already prescribed orthogonal to w, and each colour class remains
orthogonal when more zeros are added. It works over ℂ.

**The historical d = 6 SAT skeleton is not realizable.** Running `skeleton_sat.py 6 12 4` reproduces a regular
24-vertex graph with four neighbours in each other part. Its full graph and a bipartition of a 12-vertex
neighbourhood are saved in `ks/skeleton_d6_certificate.json`. The independent checker confirms K4-freeness,
C2, C4, and TRI, and verifies the obstruction above. This particular model also has an 8-clique in its
orthogonality graph, already too large for d = 6. It is a combinatorial relaxation, not an unresolved quantum
candidate. Its uniform blow-ups retain both obstructions.

**A candidate passing the clique-size and updated degree bounds still fails.** Start instead with the Shrikhande
graph on Z₄², with connection differences ±(1,0), ±(0,1), ±(1,1). Its four parity classes are independent sets of
size 4. Replace every vertex by t independent clones, and every edge by a complete bipartite graph between clones.
For t = 5 the resulting H has:

* 80 vertices in four parts of size 20; its complement has a four-clique cover;
* no K4, so the covering-basis constraints are KS-non-colourable;
* independence number 20, so no prescribed orthogonal clique exceeds the target dimension;
* 10 neighbours per other part, 30 in total, satisfying the current local event-count lower bounds;
* C2, C4, and TRI satisfied (common-neighbour counts scale by t);
* a neighbourhood that is a blow-up of C₆, hence bipartite, giving the exact impossibility certificate above.

Thus increasing dimension and degree by cloning cannot repair this obstruction. The same argument excludes all
uniform blow-ups of Shrikhande, including every t ≥ 5, where the displayed dimension and degree bounds hold.
This extends the known local obstruction of §3.10 to explicit larger skeletons; it is not a general four-context
impossibility theorem. Data: `ks/shrikhande_blowup_certificate.json` stores the base graph and the bipartition.

**Solver-independent verification (standard Python only):**

```sh
python ks/skeleton_certificate.py verify ks/skeleton_d6_certificate.json
python ks/skeleton_certificate.py verify ks/shrikhande_blowup_certificate.json --blowup 5
```

The checker verifies the skeleton constraints and computes the base graph's independence number exactly by
bitset recursion; the clone extension follows from the recorded construction. Regeneration of the first graph
requires python-sat, but verification of the saved witness does not.

**Sharper target for Route A.** Corollary 30 raises its lower bound to **d ≥ 19**. If a K4-free four-basis example
exists in d = 19, every ray's neighbourhood has exactly 30 events with context sizes (10,10,10), by Theorem 31
and the GHZ lower bound. Hence H must have **76 vertices, be 30-regular, and have exactly 10 neighbours per other
basis at every vertex**. Every transition support is a 10-regular 19×19 bipartite graph. Its local theta values
must all equal 3; the certificates above show why degree and support-intersection conditions alone do not suffice.
By Corollary 32 (§2.2) no neighbour then has squared overlap exactly 1/9 with the ray. The general four-context problem,
including Route B, remains open.

**What Sections 2.5–2.7 add for Route A** (new, 9 Nov). In d = 19 every ray r has a neighbourhood N(r) that is a
30-event GHZ graph realized in dimension 19. So every constraint on such graphs becomes a constraint on each ray:
* *Symmetry (Theorem 67).* No automorphism of the skeleton that preserves the four bases and fixes r acts
  transitively on the ten neighbours of r in another basis. In particular, no d = 19 example has a symmetry group that
  is transitive on the non-orthogonal pairs between two of its bases.
* *Local structure (Proposition 68, Lemma 71, Proposition 72).* For every ray r:
  * at most 13 of its 30 neighbours are pairwise orthogonal;
  * its neighbours in two other bases span subspaces that meet in at most two dimensions, so the bipartite graph
    between them has at most two components;
  * every strict vector 3-colouring of N(r) has rank at most 11.

  These are cheap filters for 76-vertex skeletons. No d = 19 candidate is known to test them on.

The duality of Proposition 68 also has a genuinely four-context form, valid in every dimension:

**Proposition 74 (projector identity for four bases).** Let four orthonormal bases of C^d have a K4-free
non-orthogonality skeleton G. Let u_x ∈ R^r be unit vectors with ⟨u_x, u_y⟩ = −1/3 whenever x and y are
non-orthogonal (a strict vector 4-colouring of G). Then

    Σ_x u_x ⊗ |x⟩⟨x| = 0.

Consequences:
* dim span{|x⟩⟨x|} ≤ 4d − rank U.
* The projectors of two bases B_k and B_l already span 2d − c_kl dimensions, where c_kl is the number of components of
  the bipartite graph between them. So every strict vector 4-colouring has rank at most 2d + c_kl.
* Equivalently, the optimal face of ϑ(Ḡ) = 4 contains a point of rank at least 2d − c_kl.

*Proof.*
1. For a unit vector ψ, the computation of Proposition 68 with Σ_x |x⟩⟨x| = 4I gives
   ‖Σ_x u_x ⊗ |x⟩⟨x|ψ⟩‖² = 4 − (1/3)(16 − 4) = 0.
2. The point of the face is the Gram matrix (|⟨x|y⟩|²)/(4d) of the projectors, i.e. the maximally mixed state. It is
   PSD, vanishes on orthogonal pairs, and has trace 1 and entry sum 4.
3. An operator diagonal in both B_k and B_l is constant on each component of their bipartite graph. So the two
   diagonal algebras meet in exactly c_kl dimensions. ∎

**Consequence: a global rank test.** A skeleton has no realization if the largest rank on its ϑ-optimal face is
below 2d − c_kl, even when every local test passes.
* It is a single SDP. For the multiplier skeletons it reduces to five or six 4 × 4 blocks, by the Z_p ⋊ H_e
  symmetry of the analytic centre.
* All 20 multiplier candidates of §3.12–3.13 (e = 4 and 5, p = 97 to 941) attain the generic largest rank 4d − 3
  (`ks/projector_rank.py`, log `ks/projector_rank.log`). They pass the test, and their realizability stays open.

### 3.16 Coupling several neighbourhoods: a moment relaxation, and remarks on a general proof (new, 10 Nov)

§3.14 ended with the remark that a proof for a zoo member must combine several neighbourhoods. This section does
that with a convex relaxation. **It does not exclude the p = 97 candidate.**

**The relaxation.** Take the vectors v_x = |x⟩ for all rays, and u_(w;x) = P_x|w⟩ for w in one fixed basis and x a
neighbour of w. Their Gram matrix M is positive semidefinite.
* Its entries are the path moments ⟨z|w⟩, ⟨z|P_x|w⟩ and ⟨w|P_xP_y|w′⟩. An entry vanishes when two consecutive rays
  are orthogonal in the skeleton.
* Completeness gives linear relations: Σ_{x∈B_k}⟨z|P_x|w⟩ = ⟨z|w⟩ and Σ_{x∈B_k}⟨w|P_xP_y|w′⟩ = ⟨w|P_y|w′⟩.
* The principal blocks with w = w′ are the local ϑ tests of §3.14. The blocks with w ≠ w′ couple different
  neighbourhoods; for example they contain Σ_x⟨w|x⟩⟨x|w′⟩ = 0 for orthogonal w, w′ of one basis.
* The relaxation is convex. So it can be averaged over the automorphisms Z_p ⋊ H of a multiplier skeleton, and over
  complex conjugation, which makes all orbit variables real. A Fourier transform leaves one real block of size
  4 + 3|S| per H-orbit of characters.
* Completeness forces three null vectors in every block. The program maximises λ with M ⪰ λ on their complement.
  λ < 0 would prove that the skeleton has no realization. λ ≥ 0 is inconclusive.

**Results** (`ks/moment_coupling.py`, log `ks/moment_coupling.log`; numerical).
* Control: four mutually unbiased bases in dimension 5 satisfy every relation (residual 10⁻¹⁵), with PSD blocks.
* **p = 97, e = 4:** five blocks of size 76, 1917 real orbit variables, 600 independent completeness relations.
  The optimum is **λ = 4.7·10⁻³ > 0**. The relaxation is strictly feasible, so this level of coupling does not
  exclude the candidate.
* Not tried: u-vectors for w in all four bases (blocks of size 292), the other candidates, and the cuts
  |⟨x|y⟩| ≤ 1/3.

**Remarks on a general proof that Route A is impossible.** None was found. Three observations:
1. *Any such proof must beat the zoo.* The 20 multiplier candidates pass every test we have: the combinatorial
   conditions, the local ϑ tests, the global rank test (Proposition 74) and, for p = 97, the coupled relaxation
   above. Every one of these tests is convex or combinatorial. A general proof therefore needs information that
   convex relaxations of low order do not see, such as rank or algebraic identities (Proposition 27 is of that
   kind, for flat realizations only).
2. *A tensor form of the K4-free condition.* For bases B_1, B_2, B_3 and a ray e of B_4, the condition says that
   |e⟩⊗|e⟩⊗|e⟩ is orthogonal to |a⟩⊗|b⟩⊗|c⟩ for every triangle (a, b, c). With τ_abc = ⟨a|b⟩⟨b|c⟩⟨c|a⟩ and
   D_abc = Σ_e |⟨a|e⟩⟨b|e⟩⟨c|e⟩|², both sums Σ τ_abc and Σ D_abc equal d, and K4-freeness says τ_abc·D_abc = 0
   for every triple. We did not turn this into a contradiction: τ is complex, and the cyclic shift has off-diagonal
   entries in the product basis.
3. *Route A is overdetermined in every dimension.* By Corollary 30 every ray is orthogonal to at least d + 7 rays
   of the other bases. That is at least 4d(d + 7) real equations on fewer than 3d² real parameters (three
   unitaries). A solution would have to be non-generic. Sparse unitary structures of this kind do exist (tensor
   products, group-covariant bases), so this is not an obstruction by itself.

## Files

* `search/verify_all.py`: exact verification of the 39- and 37-vertex examples (runs in under a second).
* `search/h33.py`, `search/h33.log`, `search/h33.g6`: H33 (AG(2,3)) with exact checks: rank-20 PSD Gram matrix, state,
  3-colourings, and the uniqueness step of Theorem 5.
* `search/vertex_identity.py`, `search/vertex_identity.log`: Lemma 3's identity and inequality on H33, H36, H37, H39.
* `search/bounds30.py`, `search/bounds30.log`: the exact spectral table of Corollary 6 (largest n for each d).
* `search/affine_ghz.py`, `search/affine_ghz.log`: §1.8–1.9 (the H(q, r) family, PSD criterion, dimensions;
  qudit phase-space dictionary for q = 3, 5, 7).
* `search/construction30_configurations.py`, `search/construction30_configurations_certificates.json`: §1.10,
  exhaustive linear 10₃ classification and rational dual certificates excluding all ten identical-line-system graphs.
  `search/construction30_configurations_audit.py` independently checks the enumeration, SAT triangle covers and
  certificates using integer Bareiss elimination.
* `search/construction30_mixed.py`, `search/construction30_mixed_results.json`: bounded construction search over
  independently labelled line systems, with rational dual certificates for each run's best graph.
* `search/construction30_nonlinear.py`, `search/construction30_nonlinear_results.json`: extension allowing repeated
  point pairs, with degree-preserving switches and exact certificates for the saved graphs.
* `search/overnight30_symmetry.py`, `search/overnight30_asymmetric.py`: resumable weak-action SAT and asymmetric
  population searches with unrestricted theta scoring. `search/overnight30_screen.py` verifies exact obstructions;
  `search/overnight30_supervisor.py` bounds worker lifetimes and publishes experiment checkpoints.
  `search/overnight30_symmetry_intersection.py` constructs weakly symmetric seeds from asymmetric supports.
* `search/rigid_events.py`, `search/rigid_events.log`: Theorem 21 (exact LP, MILP, sharpness in H33, the identity
  of the remark on H36 and H37).
* `search/projection_bound.py`: symbolic checks for Lemma 29, Corollary 30 and Theorem 31 (d ≥ 19).
* `search/projection_d19.py`: §2.1–2.2 numerical checks: H33's equality structure, the two dimension-19 shapes of
  Lemma 33, and (`--adversarial`) an adversarial test of Lemma 29.
* `search/tail_obstruction.py`, `search/construction30_isoclinic.py`: exact algebra for Theorems 35–36, excluding
  the rotated-tail case and all pairwise-isoclinic reduced context triples.
* `search/ebudget_check.py`: Lemma 59 and Corollary 60 (near-rigidity budgets and covering) on H33.
* `search/strict_complementarity.py`, `search/strict_complementarity.log`: §2.7, d_max + r_v = N on the 21 GHZ graphs
  from our searches, and the Perkel + E' counterexample with its control (about 15 minutes).
* `search/upper_bounds.py`, `search/upper_bounds.log`: §2.7 upper bounds on d on H33, H36, H37, Z13 and Perkel
  (strict complementarity, exact rank-13/10/20 vector colourings, the dimension-19 eigenvalue counts).
* `search/event30_hoffman.py`: Proposition 37, uniform-probability degree constraints and the regular unweighted
  Hoffman obstruction in all dimensions.
* `search/event30_uniform_search.py`, `search/event30_uniform_results.json`: bounded SAT/SDP construction search
  with uniform probabilities, irregular supports and free overlap weights; exact check of its best saved graph.
* `search/gap_search.py`, `search/gap_search_results.json`: bounded searches of the four missing event-size
  partitions and exact dual checks of the best saved graphs.
* `ks/moment_coupling.py`, `ks/moment_coupling.log`: §3.16, the multi-neighbourhood moment relaxation (MUB
  control and the p = 97 candidate; about 5 minutes).
* `ks/projector_rank.py`, `ks/projector_rank.log`: §3.15, Proposition 74's global rank test on the 20 multiplier
  candidates (about a minute).
* `ks/skeleton_certificate.py`, `ks/skeleton_d6_certificate.json`, `ks/shrikhande_blowup_certificate.json`:
  independent exact checks and non-realizability certificates for §3.15.
* `search/minimal37.py`: exact dual certificates showing H37 is vertex-critical.
* `search/ftheta.py`, `search/fsearch.py`, `search/tcount.py`: the Z_q tri-Cayley search.
* `search/groupsearch.py`: tri-Cayley search over non-cyclic groups.
* `search/gcert.py`, `search/dualcert.py`: rational primal and dual certificate generators.
* `search/shrink*.py`, `search/anneal.py`: vertex deletion and local search.
* `search/lowrank.py`, `search/check24.py`: low-dimensional realizations (gradient search).
* `search/face2.py`: optimal-face dimension and extreme-point ranks.
* `search/rigid.c`, `search/check.py`: exhaustive small-n search (n ≤ 13).
* `search/k4opt.py`: four-basis K4-free search.
* `ks/ghzgeom.py`, `ks/ghz_gadget.py`, `ks/ghz_gadget2.py`: GHZ-gadget completions and SAT check.
* `ks/covariant4.py`: covariant (phase-function) four-basis search.
* `ks/alphabet6.py`, `ks/ks4search.py`: d = 6 alphabet search with exact internal-basis SAT check.
* `ks/ks21.py`, `ks/ks21_cover5.py`: the 21-ray d = 6 KS set, its clique cover number 5, and the 5-context cover.
* `ks/fourbasis.py`: shared helpers (orthogonality graph, all bases, SAT colouring, K4s, the averaging LP of Lemma 12).
* `ks/reductions_check.py`: checks for Lemmas 7, 8 and 11 (deletion, monotonicity, sharpness) and criticality of the 21-ray set.
* `ks/pauli4.py`: Theorem 13 check: the Mermin star and random 4-tuples of three-qubit Lagrangian eigenbases.
* `ks/smalld_sat.py`, `ks/realize.py`: SAT relaxation of the four-context problem in small d, and numerical realizability of a pattern.
* `ks/cayley4.py`, `ks/cayley4_run.py`, `ks/groups.py`, `ks/cyclo4.py`: §3.12 (Cayley and multiplier families of
  K4-free four-colourable graphs, SAT + ϑ-CEGAR, complement colouring, realizability; resumable driver; group tables;
  brute-force cyclotomic cross-check). Overnight run: `ks/cayley4_runs/`, `ks/cayley4.log`, `ks/cayley4_results.jsonl`.
  Corrected multiplier run: `ks/cayley4_mult/` (states, log, `summary.txt`, `cyclo4_e2.log`). The p = 137 candidate
  and its checks: `ks/cayley4_candidate_p137.json`; the family members: `ks/cayley4_candidate_p{97,137,157,173,193a,193b}.json`, found by
  `ks/cayley4_mult/siblings_e4.py` (log `siblings_e4.log`).
* `ks/realize_search.py`, `ks/realize_runs/`: §3.13 realizability searches. A planted control, flat-phase and
  general L-BFGS searches, and RRR/Douglas–Rachford.
* `ks/multiplier_classify.py`, `ks/multiplier_runs/`: §3.13. Weil thresholds, the K4-free scans, ϑ via
  `search/ftheta.py` and the orbit-reduced `theta_orbits`, union patterns as boxes.
* `ks/flat_obstruction.py`: Proposition 27, the counting obstruction to flat realizations, and the bound
  t ≥ √h.
* `ks/rankhier.py`: level 2 (PPT) of the rank-constrained hierarchy (`references/`), complex (and a real variant).
  It is tested on C₅, the paper's Fig. 3 graph and the Shrikhande pattern.
* `ks/unrealizable_examples.py`, `ks/unrealizable_p41.json`, `ks/unrealizable_p137.json`: §3.14, KS-uncolourable
  skeletons without a realization, with exact rational ϑ certificates.
* `ks/realize_runs/nov1/`: §3.14 scripts and logs (near misses, local optimal face, closed relations, small-d
  Cayley runs, rank-hierarchy logs).
* `references/`: the rank-constrained-hierarchy paper with notes. `briefings/`: daily briefings.
* `ks/smalld_cegar.py`: second, independent encoding (selection variables, lazy completion/span clauses).
* `ks/smalld_soundness.py`: the geometric clauses hold for patterns of real configurations; `ks/smalld_d5.log`: run log.
* `ks/srg_check.py`, `ks/srg_check.log`: §3.10 checks (SRG parameter families, rook/Shrikhande, regular-graph spectral bounds).
* `ks/h33_attempt.py`, `ks/h33_attempt.log`: §3.11 driver (Theorem 19 check, structure, all attempts). Modules:
  `ks/h33model.py` (explicit coordinates), `ks/h33ctx.py` (NCF and contextual-state search), `ks/h33design.py`
  (block-aligned designs), `ks/h33dual.py` and `ks/h33w.py` (dual copies, the involution W), `ks/h33group.py`,
  `ks/h33orbit.py`, `ks/h33omega.py` (the group and its 10000-ray orbit), `ks/h33copies.py` (second-copy search).
