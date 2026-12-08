# The three-projection bound, 31 events in dimension 19, and extremal realizations

Full proofs for [RESULTS.md](../RESULTS.md) §1.2. Statement numbers are global and unchanged.
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Lemma 29; Corollary 30; Theorem 31; Proposition 83; Theorem 84; Corollary 85; Proposition 88;
Lemmas 89–92; Theorem 93; Corollaries 94–95; Proposition 97.

**Computation files used** (paths cited in the proofs below):

* `search/extremal.py` (log `search/extremal.log`)
* `search/gap_search.py`
* `search/gap_search_results.json`
* `search/projection_bound.py`

---
## A stronger dimension bound from three projections (new, 4 Nov) (former §2.1)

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

## Extremal realizations: n = 2d − 7 (new, 7 Dec 2026)

Call a realization **extremal** if n = 2d − 7, i.e. equality holds in Corollary 30. Zero-probability events are
allowed below unless stated otherwise. H33 is extremal (n = 33, d = 20). Write x, y, z for the dimensions of the pair
sectors Q_12, Q_13, Q_23 (one-dimensional blocks of Lemma 29 on which exactly two contexts are 1).

**Proposition 83 (normal form and spectrum of extremal realizations).** Let ψ be unique (the eigenvalue 3 of G is
simple). Then the following are equivalent.

1. n = 2d − 7.
2. The span decomposes orthogonally as ℂψ ⊕ (eight trine blocks) ⊕ Q_12 ⊕ Q_13 ⊕ Q_23. On each trine block the
   three contexts are rank-one projections summing to (3/2)I; Q_kl ⊂ S_k ∩ S_l is orthogonal to the third context;
   x + y + z = d − 17, and the contexts have 9 + x + y, 9 + x + z and 9 + y + z events.
3. The frame operator is F = (3/2)I + (3/2)|ψ⟩⟨ψ| + (1/2)Q, with Q the projection onto the pair sectors.
4. W = G − I has spectrum 2^1, 1^(d−17), (1/2)^16, (−1)^(d−7).
5. W⁴ − (5/2)W³ + (5/2)W − I = 0.

*Proof.* (1 ⇒ 2) is the equality structure of Lemma 29 in Corollary 30: tr(A_1A_2A_3) = −1 needs exactly eight trine
blocks (−1/8 each), and the remaining one-dimensional blocks carry exactly two of the A_k; counting ranks gives the
context sizes. (2 ⇒ 3): F is 3 on ψ, 3/2 on the trine blocks and 2 on the pair sectors. (3 ⇒ 4): G = g*g and F = gg*
have the same nonzero spectrum, with multiplicities 1, d − 17, 16, and G has n − d = d − 7 zero eigenvalues.
(4 ⇒ 1): the multiplicities add up to 2d − 7. (5 ⇒ 4): tr W = 0, and tr W³ = 0 because W is supported on a
triangle-free tripartite graph. If 2, 1, 1/2, −1 have multiplicities p, q, r, t, these two traces give r = 16p and
t = 10p + q, so n = 27p + 2q; with p = 1 this is 4. (4 ⇒ 5) is clear. ∎

*Consequences.*
* For fixed (x, y, z) the triple of context spans is unique up to unitary equivalence. An extremal realization is
  therefore the same thing as a choice of orthonormal bases of three fixed subspaces whose cross non-orthogonality
  graph is triangle-free. In d = 20 every extremal realization is cospectral with H33.
* **Edge formula.** For an edge b ~ c between contexts k and l, triangle-freeness gives ⟨g_b|F|g_c⟩ = 2⟨g_b|g_c⟩
  (as in Theorem 31, step 2), so ⟨g_b|g_c⟩ = 3√(c_b c_c) + ⟨g_b|Q_kl|g_c⟩.
* **Trine coordinates.** Model the trine blocks as ℂ⁸ ⊗ ℝ² with unit vectors e_1 + e_2 + e_3 = 0, and write
  g_i = √c_i ψ + u_i ⊗ e_k + (sector part) for i in context k. Lemma 3 reads ‖Qg_i‖² = 1 − 9c_i, so ‖u_i‖² = 8c_i,
  and the u_i of one context form a Parseval frame of ℂ⁸. Comparing with the edge formula, ⟨u_b|u_c⟩ = −4√(c_b c_c)
  on every cross edge: **the normalized trine components of adjacent events have inner product exactly −1/2.**

*Degenerate extremal realizations exist in every dimension d ≥ 20* (`search/extremal.py`, part (c)). Split a point p
of H33 into p′ = a g_p + b e and p″ = −b g_p + a e, with e a new unit vector and a² + b² = 1, and add e to one line
context. The graph stays triangle-free, θ stays 3, n grows by 2 and d by 1. But e has probability 0. So the meaningful
question is whether there are extremal realizations **with all probabilities positive** other than H33. Proposition 88
below answers this too, so the right notion of a genuinely new extremal graph is a *twin-free* one.

**Theorem 84 (ten-event contexts).** In an extremal realization let C be a context with 10 events. Then exactly one
other context B has S_B ∩ S_C = ℂψ, and B has at least 12 events of positive probability. If it has exactly 12, they
all have probability 1/12. In that case C has exactly two deficient events of positive probability, with combined
probability 1/9 and identical B-neighbourhoods, and the B-neighbourhoods are the 12 lines of AG(2,3) on the nine
classes of C (the twins counted as one). In particular d ≥ 21.

*Proof.*
1. |C| = 9 + (dimensions of its two sectors) = 10, so one sector of C is 0 and the other is 1. Let B be the context of
   the zero sector and A the third. Then S_B ∩ S_C = ℂψ, and S_C = ψ ⊕ T_C ⊕ Q_AC with dim Q_AC = 1.
2. With Q_BC = 0 the edge formula gives ⟨g_b|g_c⟩ = 3√(c_b c_c) on B–C edges. Zero-probability events therefore have
   no B–C edges. Expanding ψ in the other context: the C-neighbourhood of a positive B-event has C-mass 1/3, and the
   B-neighbourhood of a positive C-event has B-mass 1/3.
3. Π_B acts on ψ, T_C and Q_AC as 1, 1/4 and 0. Let c, c′ ∈ C be distinct, both of positive probability, c saturated
   (c_c = 1/9, so Qg_c = 0). Then ⟨g_c|Π_B|g_c′⟩ = (3/4)√(c_c c_c′). By step 2 the same entry is
   9√(c_c c_c′) Σ_{b ∈ N(c) ∩ N(c′)} c_b. So their common B-neighbourhood has B-mass exactly 1/12.
4. The deficits δ_c = 1/9 − c_c ≥ 0 (Lemma 3) add up to 1/9. A set of k C-events of mass 1/3 has deficit (k − 3)/9,
   so a B-neighbourhood consists of three saturated events, or of four events containing every deficient event.
   * If some C-event has probability 0, it carries the whole deficit, the other nine are saturated, and it has no
     B-neighbours.
   * Otherwise there are m ≥ 2 deficient events (one would carry deficit 1/9 and probability 0). By step 2 each has a
     B-neighbour, so they all have the same B-neighbourhood. Their columns in the B × C overlap matrix,
     3√c_c (√c_b [b ∈ N(c)])_b, are then proportional. That matrix has rank dim Π_B S_C = 9 (ψ and the eight trine
     blocks), so 9 ≤ (10 − m) + 1 and m = 2.
   Either way the positive C-events fall into nine classes of mass 1/9 (the saturated events, and the twin pair if
   m = 2), and every positive B-event is adjacent to exactly three classes.
5. By step 3 (for the twin class, take c saturated and c′ a twin), any two classes have a common B-neighbourhood of
   mass 1/12 > 0. So each of the C(9,2) = 36 pairs of classes is covered by a positive B-event, and each such event
   covers C(3,2) = 3 pairs. Hence there are at least 12 positive B-events. With exactly 12, each pair is covered once,
   so every B-event has mass 1/12 and the neighbourhoods form a Steiner triple system on 9 points, which is AG(2,3).
   Finally |B| = 9 + dim Q_AB ≥ 12 gives d = 17 + dim Q_AB + 1 ≥ 21. ∎

**Corollary 85 (dimension 20).** An extremal realization in dimension 20 (33 events) has contexts (9, 12, 12), and is
then H33 by Theorem 5, or contexts (11, 11, 11) with three one-dimensional pair sectors.

*Proof.* x + y + z = 3. Sectors (3, 0, 0) give (12, 12, 9). Sectors (2, 1, 0) give (12, 11, 10), whose ten-event
context would need d ≥ 21 by Theorem 84. Sectors (1, 1, 1) give (11, 11, 11). ∎

**Proposition 88 (edge blow-ups).** Let u ~ v be an edge between contexts X and Y of a realization, and e a unit
vector orthogonal to everything. Replace g_u by a g_u + b e and −b̄ g_u + ā e, and g_v by c g_v + d e and
−d̄ g_v + c̄ e (|a|² + |b|² = |c|² + |d|² = 1, all four coefficients nonzero, generic). The result is a realization with
n + 2 events in dimension d + 1, in which u and v are each replaced by two twins (same context, same neighbourhood) and
the four new events span a K_{2,2}. It is still triangle-free (blowing up vertices into independent twins cannot create
a triangle), θ is still 3, and all probabilities stay positive. So **extremal realizations with all probabilities
positive exist in every dimension d ≥ 20**: blow-ups of H33. The first blow-up of a point and a C-line through it has
contexts (10, 12, 13), exactly the shape that Theorem 84 forces (`search/extremal.py`, part (d)). ∎

**Lemma 89 (twins in extremal realizations).** Let u′, u″ be twins of positive probability in context X of an
extremal realization, s = √(c_u′ + c_u″), and h = (√c_u″ g_u′ − √c_u′ g_u″)/s, the direction of the twin pair that is
orthogonal to ψ. Then h lies in the pair sectors Q_XY ⊕ Q_XZ: it has no trine component. For an event y of Y outside the
common neighbourhood, ⟨y|Q_XY h⟩ = 0. The merged vector g = (√c_u′ g_u′ + √c_u″ g_u″)/s satisfies ‖Qg‖² = 1 − 9s².

*Proof.* For y ∈ Y outside the neighbourhood, ⟨y|h⟩ = 0. For y inside it, the edge formula for u′ and for u″ gives
⟨y|h⟩ = ⟨y|Q_XY h⟩, since the 3√(c c_y) terms cancel. Hence ‖Π_Y h‖² = Σ_y |⟨y|h⟩|² ≤ ‖Q_XY h‖². But Π_Y acts on S_X as
1 on ψ, as a contraction by 1/2 on the trine part and as 1 on Q_XY, so ‖Π_Y h‖² = (1/4)‖t_h‖² + ‖Q_XY h‖². So t_h = 0,
with equality in the inequality. The last claim adds ‖Qg_u′‖² + ‖Qg_u″‖² = 2 − 9s² (Lemma 3) over the orthonormal
change of basis (g_u′, g_u″) → (g, h). ∎

In a blow-up, h = e for both twin pairs. In Theorem 84, h = q_AC.

**Lemma 90 (at most nine saturated events per context).** In an extremal realization, the saturated events of a context
X (probability 1/9) number at most 9. With exactly 9, every positive event of each other context Y is adjacent to
exactly three of them.

*Proof.* A saturated x has Qg_x = 0, so its edge weights into Y are 3√(c_x c_y), and as in Theorem 84 its
Y-neighbourhood N_x has Y-mass 1/3, while two saturated x, x′ have common Y-mass 1/12. In L²(Y, c) the indicators
1_{N_x} and the constant 1 therefore have Gram matrix [[1, 1/3],[1/3, I/4 + J/12]]. Its Schur complement
I/4 − J/36 is PSD only for k ≤ 9 saturated events. For k = 9 it is singular, so Σ_x 1_{N_x} = 3 on every positive
event of Y. ∎

H33 attains Lemma 90 with its nine points.

**Lemma 91 (modules).** In an extremal realization, let S be a set of events of context X with a common
neighbourhood in one other context Y (every y ∈ Y is adjacent to all of S or to none). Then every combination
h = Σ_{x∈S} a_x g_x with ⟨ψ|h⟩ = 0 lies in the pair sectors Q_XY ⊕ Q_XZ. Hence |S| ≤ 1 + dim Q_X.

*Proof.* As for Lemma 89: for y adjacent to all of S the edge formula gives ⟨y|h⟩ = 3√c_y ⟨ψ|h⟩ + ⟨y|Q_XY h⟩
= ⟨y|Q_XY h⟩, and ⟨y|h⟩ = 0 otherwise. So (1/4)‖t_h‖² + ‖Q_XY h‖² = ‖Π_Y h‖² ≤ ‖Q_XY h‖², and t_h = 0. The
combinations span |S| − 1 dimensions. ∎

Lemma 89 is the case |S| = 2. In H33 the points (dim Q_A = 0) have pairwise distinct neighbourhoods in each line
context. **In an (11, 11, 11) realization, at most three events of a context share their neighbourhood in another
context.**

**Lemma 92 (the trine cocycle).** In an extremal realization, write s = (√c_i), R = (⟨Qg_i|Qg_j⟩) (rank ≤ x + y + z,
with R_ii = 1 − 9c_i), E for the adjacency matrix, and for contexts X ≠ Y

    M_XY = 2 (ss^T + R) ∘ (J − E) − 4 ss^T ∘ E      (restricted to X × Y),

the Gram block U_X*U_Y of the trine coordinates. Then, for all distinct X, Y, Z,

    M_XY M_YZ = M_XZ,    M_XY M_XY* = I − P_X,

where P_X is the projection onto span(s_X, sector coefficients of X) (rank 1 + dim Q_X).

*Proof.* The edge formula and the orthogonality of non-adjacent events give the entries of U_X*U_Y, as in the
consequences of Proposition 83. U_Y has orthonormal rows, so U_Y U_Y* = I_8, and U_X*U_X = I − P_X because
[s; U; sector rows] is unitary on each context. ∎

Lemma 92 is the whole system for an extremal realization in terms of the graph, the probabilities and the sector
coefficients: given E, s and R satisfying it, the trine coordinates, and hence the realization, can be rebuilt.
`search/extremal.py`, part (e), checks it on H33 to 10⁻¹⁴. A symmetric (11, 11, 11) example with Z_11 acting
regularly on each context would be a tri-Cayley graph over Z_11. The complete scan of §3.1 (all connection sets,
q ≤ 12) found none in any dimension.

**Theorem 93 (connected pair supports in the balanced equality case).** In a positive-probability
(11,11,11) realization in dimension 20, the actual non-orthogonality graph between each pair of
contexts is connected. The statement holds for complex event vectors.

*Proof.* Suppose the X–Y pair is disconnected. For a component D, the partial expansions of ψ on its
two sides give the same vector v_D (Theorem 43). These vectors are orthogonal, have positive squared
norms m_D summing to one, and lie in the two-dimensional intersection of the spans. Thus there are
exactly two components. Their normalized vectors form an orthonormal basis of the intersection.
Write m for the mass of one component and s_i = √c_i, in positive-state phases. Between opposite
sides of this component the intersection projector has entries s_i s_j/m. Subtracting the state
projector gives the shared sector projector. Proposition 83's edge formula therefore makes the
component cross Gram matrix G equal to L s_i s_j on its support, with L = 2 + 1/m. The state
expansions give neighbour mass 1/L for every vertex on either side.

By Proposition 83 the whole pair matrix has singular values 1 twice, 1/2 eight times and 0 once.
Each component has one unit singular direction, its normalized state vector. Its squared Frobenius
norm is L² times the sum of c_i c_j over edges, hence Lm = 1 + 2m. Thus its multiplicity k of
singular value 1/2 is 8m. The two positive integers k sum to eight.

Call a side full if its size is the component rank k+1. On a full side the diagonal of the pair
Gram product is both L c_i (by neighbour mass) and 1/4 + 3c_i/(4m) (by the singular values).
Hence every vertex there has mass m/(k+1), and the opposite vertices have integer degree
4(k+1)/(k+4) = 4 − 12/(k+4). For 1 ≤ k ≤ 7 this forces k = 2.
Each side of the entire pair has nullity one. If its two null directions (left and right) belonged
to different components, both components would have a full side, giving k+k′ = 4. Thus both null
directions lie in the same component. The other component has two full sides, k = 2, and is a
connected 2-regular graph on 3+3 vertices, a six-cycle. Its mass is 1/4 and each vertex has mass 1/12.

Let v denote its partial state. Since v − ψ/4 belongs to the X–Y sector, which is orthogonal to
the third context Z, we have ⟨z|v⟩ = s_z/4 for every z. Thus z has a neighbour on each side of the
six-cycle. The cycle is a complete bipartite graph minus a perfect matching. Triangle-freeness
forces z to see precisely one missing matched pair. This partitions Z into three groups. For the
X-vertex i of such a pair, the expansion of v on X gives ⟨z|i⟩ = s_z/(4s_i) in its group and zero
outside. Expanding ψ on Z then gives group mass 4c_i = 1/3. Each group needs at least three events
because c_z ≤ 1/9. As |Z| = 11, at least one group has just three, all saturated. By Theorem 21
three saturated events require at least twelve events in each other context. This contradiction
proves connectivity. ∎

**Corollary 94 (negative overlaps and small probabilities for real realizations).** In the setting
of Theorem 93, each pair whose cross Gram matrix is real in positive-state phases has a strictly
negative overlap. On some edge ij of that pair,

    (1/c_i − 9)(1/c_j − 9) > 9.

In particular, a real realization needs a probability strictly below 1/12 in at least two contexts.
This excludes the real flat distribution 1/11 and, more generally, two contexts both bounded below
by 1/12 in a real realization.

*Proof.* If the pair matrix G were nonnegative, the connected support would make GGᵀ irreducible:
its positive entries connect same-side vertices at distance two. Its largest eigenvalue 1 would
be simple by Perron–Frobenius, whereas the intersection gives multiplicity two. On a negative edge
Proposition 83 requires the shared sector term to have magnitude strictly greater than 3s_i s_j.
Its magnitude is at most √((1−9c_i)(1−9c_j)) by the sector norm identity. Squaring proves the
bound. Every real context pair must consequently touch a context with an event below 1/12. ∎

**Corollary 95 (at most one repeated neighbourhood pair per context).** Under Theorem 93's
hypotheses, fix X. Among unordered pairs of X-events, at most one pair has identical neighbourhoods
in Y or identical neighbourhoods in Z, counting a pair only once if both properties hold.

*Proof.* Each pair supplies a nonzero state-orthogonal vector supported exactly on its two events
in X-coordinates. Lemma 91 puts this vector in the two-dimensional sum of the sectors of X.
Two distinct pairs give linearly independent vectors by their distinct supports, even if the
equalities occur toward different contexts. They would span both sectors using at most four
X-coordinates. The other seven or more X-events would have zero sector projection, hence
probability 1/9. This contradicts Theorem 21. ∎

**Proposition 97 (one-dimensional pair sectors).** Take an extremal realization in positive-state phases,
s_x = ⟨ψ|g_x⟩ > 0. Let X, Y be contexts whose pair sector is spanned by one unit vector q, and write
α_x = ⟨q|g_x⟩ for x ∈ X and β_y = ⟨q|g_y⟩ for y ∈ Y.

(a) *Neighbourhood masses.* For x ∈ X put m_Y(x) = Σ_{y∈N_Y(x)} c_y and ν_x = Σ_{y∈N_Y(x)} |β_y|². Then

    m_Y(x) = 1/3 − |α_x|² (1 − ν_x) / (9 c_x),        ν_x ≥ |α_x|² / (3c_x + |α_x|²).

So **every neighbourhood across a one-dimensional sector has mass at most 1/3**, with equality iff α_x = 0 or ν_x = 1.

(b) *Edge mass.* The edge mass e = Σ_{x~y} c_x c_y of the pair satisfies Σ_{x~y} |α_x|²|β_y|² = 9e − 2 and
**1/4 ≤ e ≤ 1/3**. If the X–Y support is connected, then e > 1/4.

(c) *Disjoint neighbourhoods, case (11,11,11).* Let α′_x be the coefficient of g_x on the other sector of X. If
x ≠ x′ have disjoint Y-neighbourhoods, then 3(s_x s_x′ + α_x ᾱ_x′) = α′_x ᾱ′_x′. Take a set S of X-events with pairwise
disjoint Y-neighbourhoods. Either |S| ≤ 3, or two events of S have the same coordinates (s, α, α′). Such a pair has
‖Π_Y g‖² = 1/4 and probability in [1/16, 1/12].

(d) *Rank-two identity (any extremal realization).* With K = 3ss^T + R as in Lemma 92,

    G_XZ + 2 G_XY G_YZ = K_XZ    for distinct X, Y, Z.

Here G_XZ lives on the X–Z edges and G_XY G_YZ on the X–Z non-edges, by triangle-freeness. Equivalently,
W² + W/2 = (I + K)/2, so the system of Lemma 92 says that "edges, plus twice the two-step paths" has rank two.

*Proof.*
1. (a) Expand ψ and q in the basis of Y and pair each with g_x, using the edge formula. With μ = Σ_{y∈N_Y(x)} s_y β_y:

       s_x = 3 s_x m_Y(x) + ᾱ_x μ,        ᾱ_x = 3 s_x μ̄ + ᾱ_x ν_x.

   The second equation gives μ = α_x(1 − ν_x)/(3s_x), and the first then gives the mass formula. The Cauchy–Schwarz
   inequality |μ|² ≤ m_Y(x) ν_x becomes |α_x|²(1 − ν_x) ≤ 3 c_x ν_x.
2. (b) Multiply the two equations of step 1 by s_x and by α_x, and sum over x ∈ X. With e′ = Σ_{x~y} s_x s_y ᾱ_x β_y and
   e″ = Σ_{x~y} |α_x|²|β_y|², this gives 1 = 3e + e′ and 1 = 3ē′ + e″. So e′ = 1 − 3e is real and e″ = 9e − 2.
   * Cauchy–Schwarz over the edges gives (1 − 3e)² = |e′|² ≤ e e″ = e(9e − 2), that is, e ≥ 1/4.
   * e″ ≤ Σ_{x,y} |α_x|²|β_y|² = 1 gives e ≤ 1/3.
   * Equality e = 1/4 forces ᾱ_x β_y = (e′/e) s_x s_y = s_x s_y on every edge. Then G_XY = 4 s s^T ∘ E is entrywise
     positive on its support. With connected support, Perron–Frobenius makes its largest singular value simple. But
     S_X ∩ S_Y = span(ψ, q) gives the singular value 1 twice (Proposition 83).
3. (c) Pairing the rows x, x′ of G_XY G_XY* = I/4 + (3/4)(ss^T + αα*) − (1/4)α′α′* gives the identity, because
   the left side vanishes when N_Y(x) ∩ N_Y(x′) = ∅. So the vectors v_x = (s_x, α_x, α′_x), x ∈ S, are pairwise
   orthogonal for the form diag(3, 3, −1) of signature (2, 1).
   * Pairwise orthogonal non-null vectors are independent, so there are at most 3 of them.
   * Two non-proportional orthogonal null vectors would span a totally isotropic plane, which signature (2, 1) does
     not allow.
   * A null vector orthogonal to two independent non-null ones lies in their orthogonal complement. That complement is
     a non-degenerate line, so it contains no null vector.
   * Hence |S| ≥ 4 forces two proportional vectors, v_x′ = λ v_x with λ = s_x′/s_x > 0. Write
     ζ_x = (α_x, α′_x)/s_x. Lemma 3 reads 1 − 9c_x = |α_x|² + |α′_x|², so c_x = 1/(9 + ‖ζ_x‖²). Proportional vectors
     have the same ζ, hence c_x = c_x′ and λ = 1.
   * Two equal vectors are orthogonal only if they are null, which means ‖Π_Y g_x‖² = 3c_x + |α_x|² = 1/4. With
     |α_x|² + |α′_x|² = 1 − 9c_x this is |α_x|² = (1 − 12c_x)/4 ≥ 0, so c_x ≤ 1/12.
   * Their trine parts satisfy ⟨u_x|u_x′⟩ = −(1 − 8c_x) and ‖u_x‖² = 8c_x, so c_x ≥ 1/16.
4. (d) This is the off-diagonal block of the spectral identity (W + I)(W − I/2) = (3/2)ss^T + R/2 of Proposition 83,
   using R_XZ = Σ ⟨Qg_x|Qg_z⟩ and the edge formula. ∎

In an (11,11,11) realization all three pairs have one-dimensional sectors, and Theorem 93 makes them connected. So
**every event has mass at most 1/3 toward each other context, and every pair has edge mass strictly between 1/4 and
1/3** (H33's line–line pair, with its three-dimensional sector, has only 1/6). These conditions do not close the case
alone. The tri-Cayley pattern over Z_11 with connection set {1, 2, 3} in every pair is triangle-free, has uniform
masses 3/11 ≤ 1/3 and edge mass 3/11 > 1/4, and is excluded only by the separate scan of §3.1. The remaining
obstruction therefore has to come from the trine part, i.e. the eight singular values 1/2. `search/extremal_pair.py`
checks (a), (b) and (d) to 10⁻¹⁵ on the (10, 12, 13) blow-up of Proposition 88, whose A–C sector is one-dimensional.
There e = 1/3 is attained.

**What this leaves.**
* d = 20, 33 events: the (11, 11, 11) case. Every pair of contexts then shares a two-dimensional subspace
  span(ψ, q_kl), and the counting argument of Theorem 84 does not apply. Theorem 93 requires connected pair supports,
  Corollaries 94–95 constrain signs, probabilities and repeated neighbourhoods, and Proposition 97 bounds neighbourhood
  masses by 1/3 and pair edge masses to (1/4, 1/3]. Lemma 92 gives the remaining weighted system. Every identity that
  is linear in the neighbourhood measures turns out to be a consequence of the spectral identity. So a closure has to
  use inequalities that involve the trine part, the eight singular values 1/2 of each pair. If all its probabilities are positive, such a realization would be twin-free in the blow-up sense: it
  is not a blow-up of anything, since that would be a realization with 31 positive-probability events in dimension
  19, excluded by Theorem 31. So it would be a
  genuinely new extremal graph.
* Is every extremal realization obtained from H33 by edge blow-ups and zero-probability paddings? In dimension 20
  this is the (11, 11, 11) question. In dimension 21, Theorem 84 and Lemma 89 show that a ten-event context always
  carries a twin pair whose difference vector is the sector vector q_AC.
* **Numerical evidence against (11, 11, 11)** (`search/extremal_binary.py`, log `search/extremal_binary.log`). By the
  edge formula, every cross Gram entry in the normal form is either 0 or exactly K_xy = 3√(c_x c_y) + ⟨Qx|Q_kl|Qy⟩. The
  search minimises Σ |G|² |G − K|² over three orthogonal matrices from random starts. A zero with no triangles is an
  exact extremal realization.

  | sectors | contexts | d | starts | exact solutions |
  |---|---|---|---|---|
  | (0, 0, 3) | (9, 12, 12) | 20 | 80 | 16, all H33 (96 edges) |
  | (0, 1, 3) | (10, 12, 13) | 21 | 40 | 4, with the 110 edges of an edge blow-up of H33 |
  | (1, 1, 1) | (11, 11, 11) | 20 | 125 | **0**, every run stuck at f ≈ 0.020 (dense, about 360 edges) |
  | (2, 1, 0) | (12, 11, 10) | 20 | 25 | 0 (impossible by Corollary 85) |
  | (0, 0, 3), complex | (9, 12, 12) | 20 | 20 | 3, all H33 |
  | (1, 1, 1), complex | (11, 11, 11) | 20 | 40 | **0**, every run stuck at f ≈ 0.020 |

  With the less symmetric blow-ups found in 10% of starts, 0 of 125 would have probability about 0.9¹²⁵ ≈ 2·10⁻⁶ if
  the (11, 11, 11) basins were comparable. This is evidence, not a proof: a solution with a very small basin is not
  excluded. The complex rows use unitary bases (`search/extremal_binary_complex.py`, log
  `search/extremal_binary_complex.log`).
  Three earlier penalties failed even on H33 and were not kept: Σ G_ab² G_bc² G_ca²; a smoothed ℓ¹ penalty,
  which collapses onto one event; and the same with Lemma 3 imposed.
* Lemma 92 adds nothing beyond the spectral identity. Expanding M_AB M_BC = M_AC with the orthonormality relations gives
  back W² + W/2 − I/2 = (3/2)ss^T + R/2, so the system is exactly "spectrum of H33 plus a triangle-free support".

**Reproduction.** `python3 search/extremal.py` (log `search/extremal.log`); the searches above with
`python3 search/extremal_binary.py x y z starts seed`. It checks the multiplicity algebra of
Proposition 83 and that p(W) = 0 holds exactly for H33, and it builds and checks the degenerate examples for d = 21, 22
and 23, the edge blow-ups of Proposition 88 and Lemma 92 on H33. Theorem 84, Corollary 85 and Lemmas 89–92 are
proved above without computation.
