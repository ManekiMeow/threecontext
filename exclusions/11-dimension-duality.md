# Upper bounds on the dimension (vector colourings, inertia, strict complementarity)

Full proofs for [RESULTS.md](../RESULTS.md) §3.8.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Proposition 3.44, Corollary 3.45, Proposition 3.46, Lemma 3.47, Proposition 3.48, Lemma 3.49.

**Computation files used** (paths cited in the proofs below):

* `search/best30_support.json`
* `search/perkel.json`
* `search/strict_complementarity.py`
* `search/upper_bounds.log`
* `search/upper_bounds.py`

---
## Upper bounds on the dimension (former §2.7)

Corollary 1.5 bounds d from below: d ≥ (N + 7)/2. This section bounds it from above. A realization spans
d = dim(S_A + S_B + S_C) = rank G dimensions. An upper bound on d is therefore a lower bound on the nullity N − d,
the number of independent linear relations among the event vectors.

*Why this direction could close dimension 19.* Suppose some upper bound, valid for all 30-event realizations, gave
d ≤ 18. Together with Corollary 1.5 (d ≥ 19), no 30-event realization would exist. By Theorem 1.6 that excludes
dimension 19, and it would also give n_min ≥ 31. Equivalently, one needs N − d ≥ 12 at N = 30, while Corollary 1.5
says N − d ≤ 11.

*Baseline.* N − d ≥ 2, from the relations Σ_{x∈I_k}⟨g_x|ψ⟩g_x = ψ for k = A, B, C. The bound is attained:
* by the Z13 graph of §1.4 (rank 37 of 39);
* by the interior-point realization of H37 (rank 35 of 37).

So no bound in terms of N alone beats N − 2, and every useful bound must use more structure.

**Proposition 3.44 (vector 3-colourings give relations).** Let unit vectors u_x ∈ R^r (x ∈ V(H)) satisfy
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

**Corollary 3.45 (where vector colourings come from).**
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
  GHZ graph, Proposition 3.44 and Corollary 1.5 give r_v(H) ≤ (N − 7)/2.
  * At N = 30 every optimal solution has full support (Corollary 1.3). So **a strict vector 3-colouring of rank ≥ 12
    certifies ϑ(H̄) < 3 for a 30-vertex graph**, where the usual dual certificate has rank 30.
  * In particular, a 30-vertex graph whose proper 3-colourings have colour classes spanning an affine space of
    dimension ≥ 12 is not a GHZ graph.

*Proof of (b).* The spans of different components are mutually orthogonal: there are no edges between components,
and each context is orthonormal. Decompose ψ = Σ_Q Π_{Q∩I_l}ψ = Σ_Q Π_{Q∩I_m}ψ. Both are decompositions along the
same orthogonal subspaces, so the pieces agree. Every event has a neighbour in each other context, because
Σ_{y∈I_m}⟨g_y|ψ⟩⟨g_x|g_y⟩ = ⟨g_x|ψ⟩ ≠ 0. So every component meets both contexts and its piece is nonzero. ∎

**Proposition 3.46 (rigid events and components).** For each labelling (A; B, C) of the contexts,

    N − d = dim(S_A ∩ (S_B + S_C)) + dim(S_B ∩ S_C) ≥ min(ρ_A + 1, |I_A|) + c_BC,

where ρ_A counts the rigid events (c = 1/9) of A. **H33 attains it: 9 + 4 = 13.**

*Proof.* The relations form the space {(u_A, u_B, u_C) ∈ S_A × S_B × S_C : u_A + u_B + u_C = 0}. Projecting onto
u_A gives the equality.
* A rigid event has Eg_a = 0 (Lemma 1.1), i.e. g_a = 2Π_Bg_a + 2Π_Cg_a − 3⟨ψ|g_a⟩ψ ∈ S_B + S_C.
* ψ also lies in S_A ∩ (S_B + S_C), and it is outside the span of the rigid g_a unless all of A is rigid.
* The second term is Corollary 3.45(b). ∎

**Lemma 3.47 (pair and triple intersections).** For contexts k ≠ l, **dim(S_k ∩ S_l) ≤ 1 + (|I_k| + |I_l| − 18)/2**.
If N ≤ 53, then S_A ∩ S_B ∩ S_C = span ψ.

*Proof.* Let U = (S_k ∩ S_l) ⊖ ψ and let m be the third context.
1. For a unit u ∈ U, Eu = Π_m u + u/2. So ⟨Eu|Π_k + Π_l|Eu⟩ = ⟨Π_mu|Π_k + Π_l|Π_mu⟩ + 2‖Π_mu‖² + 1/2 ≥ 1/2.
2. Sum over an orthonormal basis of U:
   dim U/2 ≤ Σ_{x∈I_k∪I_l} ‖Π_U Eg_x‖² ≤ Σ_{x∈I_k∪I_l} (1 − 9c_x)/4 = (|I_k| + |I_l| − 18)/4.
3. On (S_A ∩ S_B ∩ S_C) ⊖ ψ, E = 3/2 and ⟨Eu|F|Eu⟩ = 27/4. Summing over all events gives
   (27/4)·dim ≤ (N − 27)/4. ∎

H33's two line contexts attain the first bound: dim(S_B ∩ S_C) = 4. **At (10,10,10)** every pair intersection has
dimension at most 2, so the bipartite graph between any two contexts has at most two components.

**Proposition 3.48 (inertia, and dimension 19).** Let s_1, …, s_{d−1} be the eigenvalues of S = A_A + A_B + A_C on
ψ^⊥. Put k₁ = #{s_i ≤ 1} and k₁⁻ = #{s_i < 1}. Then

    α(H) ≤ N − d + k₁   and   α(H) ≤ d − k₁⁻.

In dimension 19 (N = 30), at most two s_i are ≤ 1 and at most one is ≥ 2. Hence **a dimension-19 realization has
α(H) ≤ 13.**

*Proof.* G = I + Y has the eigenvalues 3, the s_i, and 0 (N − d times). For an independent set I, G[I] is the
identity. So interlacing gives at least |I| eigenvalues ≤ 1 and at least |I| eigenvalues ≥ 1.

In dimension 19 the eighteen s_i satisfy Σ s_i = N − 3 = 27 and Σ f(s_i) = (N − 27)/4 = 3/4, with
f(s) = s(s − 3/2)². The second identity is Σ_x ‖Eg_x‖² (Lemma 1.1). The function f is concave on [0, 1] and convex on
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
    Corollary 1.5 this **reproves that every realization of H33 has dimension exactly 20**, without Theorem 1.2's
    uniqueness argument.
  * H36. Z = (36/5)P₋₄ = −(A³ − 10A² + 16A)/40, where P₋₄ projects onto the −4 eigenspace of the adjacency matrix. It
    has rank 10, so d ≤ 26.
  * Perkel. Its 60 independent 19-sets cover every vertex 20 times. The uniform fractional colouring gives a colouring
    of rank 20, so d ≤ 37.
  * §1.6 proved uniqueness for H36 and Perkel only among real realizations. **Complex realizations cannot exceed 26
    and 37 either.**
* For H33 the probability-one sets give only 5 of the 13 relations, while Proposition 3.46 (nine rigid points, four line
  components) gives all 13. For Perkel the sets alone give all 20.

**Is d_max + r_v = N automatic? No** (8 Nov, `search/strict_complementarity.py`; numerical except Lemma 3.49).
* It holds on all 21 GHZ graphs from our searches and constructions: H33, H36, Perkel, the 14 tri-Cayley hits over
  Z13 and Z14 (r_v = 2 or 3), and the affine graphs H(4,3), H(4,4), H(4,5), H(5,3) (r_v = 13, 5, 6, 4).
* It also held on most graphs derived from these: disjoint unions and random gluings of H33, H36 and H(4,3), vertex
  deletions of affine graphs, and Perkel, Z13 and H37 with random extra edges. The exceptions are below.

**Lemma 3.49 (adding an edge).** Let G be a GHZ graph and let e = xy join two events in different contexts with no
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
  endpoint case that Lemma 3.49 leaves open. For a control set E'' of eight other random edges the ranges contain 0
  in their interior (for example [−0.8, 2.4]). Applying the proof of Lemma 3.49 to all eight edges at once then gives
  d_max = 37 and r_v = 20, which is what the computation finds.
* Two random 12-edge augmentations of Perkel show the same signature (margin ≈ 2·10⁻⁵ on ker B_P).

*Support graphs.* In the counterexample all eight new edges are unusable by every realization. Deleting them gives
back Perkel, where equality holds. In a support graph, i.e. the non-orthogonality graph of an actual realization,
every edge carries a nonzero overlap in that realization, so such edges cannot occur. Whether
d_max + r_v = N holds for every support graph is open. Random 14- and 16-edge augmentations of Perkel are too
degenerate numerically to decide.

In any case equality concerns the largest realization, while dimension 19 concerns the smallest. So only the
inequality of Proposition 3.44 is available for that question.

**What this means for dimension 19.** A dimension-19 support (30 events, contexts (10,10,10)) must satisfy:
* r_v(H) ≤ 11. In particular, the colour classes of all proper 3-colourings, and all supports of optimal fractional
  3-colourings, together span an affine space of dimension at most 11.
* At most two components between any two contexts, and dim(S_k ∩ S_l) ≤ 2 (Lemma 3.47).
* α(H) ≤ 11 by [Proposition 3.48c](94-dimension-spectral.md), improving the inertia estimate of 13 above.

None of the upper bounds comes near 18.
* There are no rigid events (Corollary 3.2) and at most two components per pair. So the combinatorial sources of
  Proposition 3.46 give at most three relations.
* The inertia bound does not cut the best near-miss support (`search/best30_support.json`), which has α = 10.
* Every bound here also applies at the largest-rank point of the optimal face. A bound that closes the case must
  therefore be at least as strong as N − r_v.

The natural certificate for an upper-bound proof of d_min = 20 is a vector 3-colouring of rank ≥ 12 on every
candidate support. That is less than a full dual certificate needs. But by Corollary 3.45(c), finding one on every
30-vertex candidate is still equivalent to proving that no 30-event GHZ graph exists.

---
