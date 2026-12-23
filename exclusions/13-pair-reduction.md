# Two contexts at a time: the pair reduction and the pair-intersection bound

Full proofs for [RESULTS.md](../RESULTS.md) §3.10.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).

**Statements:** Proposition 3.52, Theorem 3.53, Lemma 3.54, Theorem 3.55, Corollary 3.56, Proposition 3.57,
Conjecture 3.58.

**Computation files used:**

* `search/pair_reduction.py`, `search/pair_reduction.log` (pair SDP, PG(2,3) census, third-context elimination)
* `search/pair_intersection.py` (checks of Theorem 3.53, Lemma 3.54's hypothesis and the slack identities)
* `search/pair_examples/` (exact certificates of Proposition 3.57, `verify_cert.py`, `exactcert.py`)

Notation as in [01-basic-bounds](01-basic-bounds.md): events g_x, state ψ, probabilities c_x = |⟨ψ|g_x⟩|², rephased so
that s_x = ⟨g_x|ψ⟩ = √c_x; S_k = span of context k, Π_k its projector, P = ψψ†, F = Π_1 + Π_2 + Π_3,
E = F − 3/2 − (3/2)P. Contexts are written X, Y, Z (or A, B, C) and |X| is the number of events of X.

---
## 1. The pair reduction

Let Γ be a bipartite graph with sides A and B. Let **H_Γ** be Γ together with one new vertex v_R for every maximal
independent set R of Γ, joined to the vertices of R. Call Γ **extendable** if θ(complement of H_Γ) = 3.

**Proposition 3.52 (pair reduction).** There is a three-context GHZ graph H with contexts A, B, C and H[A ∪ B] = Γ if
and only if Γ is extendable. More precisely:

1. H_Γ is triangle-free and properly 3-coloured by A, B and C_Γ = {v_R}. Hence θ(complement H_Γ) ≤ 3, and Γ is
   extendable iff H_Γ is a GHZ graph with contexts A, B, C_Γ.
2. If H is a GHZ graph with contexts A, B, C and H[A ∪ B] = Γ, then fixing A ∪ B and sending each c ∈ C to v_R, for a
   maximal independent set R ⊇ N(c), is a homomorphism H → H_Γ. Hence 3 = θ(complement H) ≤ θ(complement H_Γ) ≤ 3.
3. Every GHZ graph H is a spanning subgraph of a GHZ graph H' with the same realizations in which every neighbourhood
   N(c), c ∈ C, is a maximal independent set of H[A ∪ B] (the third context is *saturated*).

*Proof.*
1. Γ is bipartite, two vertices v_R are never adjacent, and a triangle through v_R would need an edge of Γ inside the
   independent set R. So H_Γ is triangle-free and (A, B, C_Γ) is a proper colouring. θ(complement G) ≤ χ(G) for every
   graph G.
2. N(c) is independent in Γ: an edge ab with a, b ∈ N(c) would close the triangle abc. So a maximal R(c) ⊇ N(c)
   exists. Edges inside A ∪ B are kept, an edge cx goes to v_{R(c)}x with x ∈ R(c), and there are no edges inside C, so
   the map is a homomorphism. θ of the complement is the strict vector chromatic number (the least k such that unit
   vectors with inner product −1/(k − 1) on every edge exist), and a strict vector colouring of the target pulls back
   along a homomorphism. So θ(complement H) ≤ θ(complement H_Γ).
3. Add the edges cx, x ∈ R(c) ∖ N(c). A new triangle would contain c and two vertices of R(c), which are not adjacent.
   Adding edges removes orthogonality constraints, so every realization of H realizes H' and θ(complement H') = 3. ∎

**Dual form: what an exclusion of a pair must exhibit.** θ(complement H_Γ) < 3 iff there are κ > 1/2 and unit vectors
u_x (x ∈ A ∪ B) with ⟨u_a|u_b⟩ = −κ on every edge of Γ such that every maximal independent set R admits a unit
vector at inner product −κ with all u_x, x ∈ R; equivalently κ² 1ᵀG_R⁺1 ≤ 1 for the Gram matrix G_R of (u_x)_{x∈R},
with 1 in its range. So excluding the context sizes (p, q) at pair level means producing such a colouring for every
bipartite Γ on p + q vertices.

**Primal form (used by the code).** θ(complement H) = min ‖y_0‖² over vectors with ⟨y_0|y_v⟩ = ‖y_v‖² = 1 and
y_v ⊥ y_w on every edge of H. A vertex v_R can be added iff dist(y_0, span{y_x : x ∈ R}) ≥ 1, which by a Schur
complement is the linear matrix inequality Y[{0} ∪ R] − e_0e_0ᵀ ⪰ 0 on the Gram matrix Y of (y_0, y_x)_{x∈A∪B}.
So θ(complement H_Γ) is a semidefinite program on |A| + |B| + 1 points with one small block per maximal independent
set; `search/pair_reduction.py` solves it by cutting planes. It returns 3.000000000 for H33's pairs (9,12) (points ×
lines, 197 maximal independent sets) and (12,12) (625 sets).

**What the reduction says about the open partitions.** By Theorem 1.2 a GHZ graph with fewer than 33 events has
contexts (10,10,10), (10,10,11), (10,10,12) or (10,11,11). So n_min ≤ 32 iff some extendable Γ with sides (10,10)
admits a third context of at most 12 events or some extendable Γ with sides (10,11) admits one of at most 11 events.
Dimension 19 forces (10,10,10) (Theorem 1.6), so d_min = 19 needs an extendable (10,10) pair.

## 2. The pair-intersection bound

For two contexts X, Y let k = dim(S_X ∩ S_Y) and let X' = S_X ⊖ ψ, Y' = S_Y ⊖ ψ inside ψ^⊥. The two-subspace
decomposition of (X', Y') consists of the **cap** X' ∩ Y' (dimension k − 1), the **sectors** X' ∩ Y'^⊥ and
Y' ∩ X'^⊥, the joint complement, and two-dimensional **blocks** span(u_j, v_j) with u_j ∈ X', v_j ∈ Y' orthonormal
families and ⟨u_j|v_j⟩ = κ_j ∈ (0, 1) (phases chosen). Put
p_j = (u_j + v_j)/√(2(1 + κ_j)) and m_j = (u_j − v_j)/√(2(1 − κ_j)), M = span(m_j), and σ_XY = Σ_j κ_j(1 − κ_j) − 2.

**Theorem 3.53 (pair-intersection bound).** Let Z be the third context.

(a) (Slack identity.)
Σ_j κ_j(1 − κ_j)(1 − ⟨m_j|Π_Z|m_j⟩) + Σ_j κ_j(1 + κ_j)⟨p_j|Π_Z|p_j⟩ + 2 tr(Π_Z P_cap) = σ_XY.
In particular σ_XY ≥ 0, so there are at least 8 blocks.

(b) k ≤ min(|X|, |Y|) − 8.

(c) If |X| ≤ |Y| and k = |X| − 8, then there are exactly 8 blocks, all with κ_j = 1/2, X' has no sector, and
Π_Z m_j = m_j, Π_Z p_j = 0, Π_Z ⊥ cap. On each block the three lines u_j, v_j, m_j are real and at 60° to each
other, so Π_X + Π_Y + Π_Z = 3/2 there (a trine).

(d) (Per event.) Every event g of Z satisfies
Σ_j κ_j(1 − κ_j)|⟨m_j|g⟩|² = 2c_g + Σ_j κ_j(1 + κ_j)|⟨p_j|g⟩|² + 2‖P_cap g‖².
Hence 9c_g + r_g ≤ 1, where r_g = ‖(1 − P − P_M)g‖² is the weight of g outside ψ ⊕ M, and
|Z| ≥ 9 + tr(Π_Z(1 − P − P_M)).

*Proof.* Put X' = Π_X − P etc. (projectors on ψ^⊥).
1. Triangle-freeness gives tr(Π_XΠ_YΠ_Z) = 0 in both cyclic orders, and (Π_X − P)(Π_Y − P)(Π_Z − P) =
   Π_XΠ_YΠ_Z − P. So tr(X'Y'Z') = tr(Y'X'Z') = −1, i.e. tr(Z'(X'Y' + Y'X')) = −2.
2. In the decomposition, X'Y' + Y'X' is 2 on the cap, 0 on the sectors and the joint complement, and on block j it is
   κ_j[(1 + κ_j)|p_j⟩⟨p_j| − (1 − κ_j)|m_j⟩⟨m_j|]. (Write u = √((1+κ)/2) p + √((1−κ)/2) m and
   v = √((1+κ)/2) p − √((1−κ)/2) m.) All these vectors are orthogonal to ψ, where Z' = Π_Z. Rearranging 1 gives (a).
   Every term on the left of (a) is ≥ 0 because 0 ≤ Π_Z ≤ 1, so Σ_j κ_j(1 − κ_j) ≥ 2, and κ(1 − κ) ≤ 1/4 gives at least
   8 blocks.
3. X' has dimension |X| − 1 and contains the cap (dimension k − 1), the X-sector and one vector u_j per block. So the
   number of blocks is at most |X| − k, and with 2 this is (b) (and symmetrically for Y).
4. If k = |X| − 8 the number of blocks is exactly 8 = |X| − k, so the X-sector is 0, and Σ_j κ_j(1 − κ_j) ≥ 2 with
   8 terms ≤ 1/4 forces κ_j = 1/2 and σ_XY = 0. Then every term on the left of (a) vanishes: ⟨m_j|Π_Z|m_j⟩ = 1,
   ⟨p_j|Π_Z|p_j⟩ = 0 and tr(Π_Z P_cap) = 0, which for a projector Π_Z means Π_Z m_j = m_j, Π_Z p_j = 0, Π_Z ⊥ cap.
   With κ = 1/2, u = (√3/2)p + m/2, v = (√3/2)p − m/2 and m are real unit vectors at 60° to each other, and three such
   projectors sum to 3/2 on the plane. This is (c).
5. For an event g of Z, N(g) ∩ (X ∪ Y) is independent, so Π_X g and Π_Y g lie in the orthogonal spans of its X- and
   Y-neighbours, and ⟨g|Π_XΠ_Y + Π_YΠ_X|g⟩ = 0. Since Π_XΠ_Y + Π_YΠ_X = 2P + (X'Y' + Y'X') and ⟨g|P|g⟩ = c_g, step 2
   gives the identity in (d). With κ(1 − κ) ≤ 1/4 it gives 8c_g ≤ ‖P_M g‖² = 1 − c_g − r_g. Summing the identity over
   Z gives back (a); with κ(1 − κ) ≤ 1/4 it gives tr(Π_Z P_M) ≥ 8, and |Z| = tr Π_Z = 1 + tr(Π_Z P_M) +
   tr(Π_Z(1 − P − P_M)). ∎

*Remarks.* (b) improves Lemma 3.47 (dim(S_k ∩ S_l) ≤ 1 + (|I_k| + |I_l| − 18)/2) when the two contexts have different
sizes. Through d ≥ dim(S_X + S_Y) = |X| + |Y| − k it reproves d ≥ max|I_k| + 8 (Corollary 1.5); the gain is the
equality case (c), which is local: it needs no extremality of the realization.
`search/pair_intersection.py` checks (a)–(d) on H33, on its three edge blow-ups (Proposition 1.10) and on the three
certified examples of Proposition 3.57 (errors ≤ 5e-15). Equality k = min − 8 holds for every pair of H33 and for
the pairs (10,13), (12,13), (9,13), (13,13) of the blow-ups, and for no pair of the three new examples (there k = 1).

## 3. A counting lemma for ten-event contexts

**Lemma 3.54 (ten-event counting).** Let A be a context with 10 events, W another context, and V the third. Assume
**(H)**: there is a unit vector q ∈ S_A with q ⊥ S_W such that
(i) Π_AΠ_WΠ_A = P + (1/4)(Π_A − P − |q⟩⟨q|);
(ii) E g_a ⊥ S_W for every a ∈ A;
(iii) E g_a = 0 implies ⟨q|g_a⟩ = 0.
Then W contains at least 12 events of positive probability. If it contains exactly 12, each has probability 1/12
and their A-neighbourhoods form the 12 lines of AG(2,3) on nine classes of A.

*Proof.* This is the counting argument of Theorem 1.8, with (H) in place of extremality.
1. *Edge formula.* Let a ∈ A and w ∈ W. If a ~ w, no v ∈ V is adjacent to both, so ⟨a|Π_V|w⟩ = 0 and
   ⟨a|F|w⟩ = 2⟨a|w⟩. With F = 3/2 + (3/2)P + E this gives ⟨a|w⟩ = 3s_as_w + 2⟨Eg_a|g_w⟩ = 3s_as_w by (ii). So the
   W × A overlap matrix is O_wa = 3s_ws_a[w ~ a] (overlaps of non-adjacent pairs vanish), and an event of probability
   0 has no A–W overlap.
2. *Masses.* ψ ∈ S_W gives s_a = Σ_w ⟨a|w⟩s_w = 3s_a Σ_{w~a} c_w, so an event a with c_a > 0 has W-neighbourhood
   mass 1/3. Likewise a positive w has A-neighbourhood mass 1/3.
3. *Common neighbourhoods.* For a ≠ a' in A, (i) gives ⟨a|Π_W|a'⟩ = (3/4)s_as_{a'} − (1/4)⟨a|q⟩⟨q|a'⟩, and by 1,
   ⟨a|Π_W|a'⟩ = 9s_as_{a'} Σ_{w~a,a'} c_w. If a is rigid (c_a = 1/9, i.e. Eg_a = 0 by Lemma 1.1) then ⟨q|g_a⟩ = 0 by
   (iii), so a rigid a and a positive a' have common W-neighbourhood mass exactly 1/12.
4. *Classes.* The deficits δ_a = 1/9 − c_a are ≥ 0 and sum to 1/9. A positive w with k = |N_A(w)| has
   Σ_{a∈N_A(w)} δ_a = (k − 3)/9 ∈ [0, 1/9], so N_A(w) is either three rigid events or four events containing every
   deficient event. By (i), rank O = rank(Π_AΠ_WΠ_A) = 9.
   * If some event of A has probability 0, it carries the whole deficit and the other nine are rigid.
   * Otherwise let m ≥ 1 be the number of deficient events; m = 1 would give that event probability 0, so m ≥ 2. A
     deficient event has a positive W-neighbour, whose neighbourhood then has four events and contains all deficient
     events. So all deficient events have the same W-neighbourhood, their columns of O are proportional, and
     9 = rank O ≤ (10 − m) + 1 gives m = 2.
   In both cases the positive events of A form nine classes of mass 1/9 (rigid singletons and at most one twin pair),
   and every positive w meets exactly three classes.
5. *Counting.* Of two classes at least one is a rigid singleton, so by 3 some positive w is adjacent to both. There
   are 36 pairs of classes and each w covers three, so W has at least 12 positive events. With exactly 12, each pair of
   classes is covered once: a Steiner triple system on nine points, i.e. AG(2,3). Then each w is the whole common
   neighbourhood of a pair, so c_w = 1/12. ∎

**Theorem 3.55 (the equality cases of Theorem 3.53).** Let |X| ≤ |Y|, k = dim(S_X ∩ S_Y) = |X| − 8, and let Z be the
third context.
(a) If |X| = 10, then Z has at least 12 events of positive probability (exactly 12 only in the AG(2,3) pattern).
(b) If |Z| = 10, then |X| ≥ 12, i.e. k ≥ 4.

*Proof.* Use Theorem 3.53(c): eight blocks with κ = 1/2, u_j = (√3/2)p_j + m_j/2, v_j = (√3/2)p_j − m_j/2, no X-sector,
Π_Z m_j = m_j, Π_Z p_j = 0, Π_Z ⊥ cap. Then Π_Y u_j = v_j/2, Π_X v_j = u_j/2, Π_X m_j = u_j/2, Π_Y m_j = −v_j/2
and Π_Z u_j = m_j/2.

(a) The cap is spanned by one unit vector q, and S_X = Cψ ⊕ Cq ⊕ span(u_1, …, u_8). Now F u_j = u_j + v_j/2 + m_j/2
= (3/2)u_j, F q = 2q (q ∈ S_X ∩ S_Y and Π_Z q = 0) and Fψ = 3ψ, so E g_x = (1/2)⟨q|g_x⟩q for x ∈ X. Check (H) with
A = X, W = Z: q ⊥ S_Z; Π_XΠ_ZΠ_X fixes ψ, kills q and sends u_j to Π_X(m_j/2) = u_j/4; E g_x ∈ Cq ⊥ S_Z; and
E g_x = 0 forces ⟨q|g_x⟩ = 0. Lemma 3.54 applies.

(b) S_Z ⊇ ψ ⊕ M (dimension 9) and S_Z ⊥ p_j, cap. As X' has no sector, S_Z lies in
ψ ⊕ M ⊕ (Y-sector) ⊕ (S_X + S_Y)^⊥, so |Z| = 10 gives S_Z = Cψ ⊕ M ⊕ CL with a unit vector L in the last two
summands; in particular L ⊥ S_X. Then F m_j = m_j + u_j/2 − v_j/2 = (3/2)m_j and F L = L + Π_Y L, so
E g_z = ⟨L|g_z⟩e with e = Π_Y L − L/2. Here Π_Y L lies in the Y-sector, so e ⊥ S_X, and ‖e‖² = 1/4. Check (H)
with A = Z, W = X, q = L: L ⊥ S_X; Π_ZΠ_XΠ_Z fixes ψ, kills L and sends m_j to Π_Z(u_j/2) = m_j/4; E g_z ∈ Ce ⊥ S_X;
and E g_z = 0 forces ⟨L|g_z⟩ = 0. Lemma 3.54 gives |X| ≥ 12. ∎

The edge blow-ups of H33 attain both cases: their (10,13) pair has k = 2 and a third context of 12 events, and their
(12,13) pair has k = 4 and a third context of 10 events. `search/pair_intersection.py` confirms (H) exactly for
the 10-event context and the 12-event context there.

## 4. Consequences for the open partitions

**Corollary 3.56.** In any dimension and with any probabilities:
1. If A is a 10-event context and another context B has at most 11 events, then S_A ∩ S_C = Cψ for the third
   context C. Hence d ≥ |C| + 9.
2. **(10,10,12) needs d ≥ 21.** So no 32-event realization with contexts (10,10,12) exists in dimension 20
   (previously d ≥ 20).
3. In (10,10,10) and (10,10,11), all three intersections S_X ∩ S_Y equal Cψ.
4. In (10,11,11), with A the 10-event context: S_A ∩ S_B = S_A ∩ S_C = Cψ and dim(S_B ∩ S_C) ≤ 2. In dimension 20,
   S_A + S_B = S_A + S_C = C^20 and dim(S_B ∩ S_C) = 2.

*Proof.* 1. |C| ≥ 10, since a 9-event context would force |B| ≥ 12 (Theorem 1.2). Theorem 3.53(b) gives
dim(S_A ∩ S_C) ≤ 2. If it were 2, Theorem 3.55(a) with X = A, Y = C would give |B| ≥ 12. So it is 1, and
d ≥ dim(S_A + S_C) = 10 + |C| − 1.
2. Apply 1 with B the other 10-event context.
3. 1 gives S_A ∩ S_C = S_B ∩ S_C = Cψ. For (A, B), dimension 2 would give |C| ≥ 12 by Theorem 3.55(a).
4. 1, applied with each 11-event context as B, gives the first two equalities. Theorem 3.53 gives dim(S_B ∩ S_C) ≤ 3,
   and 3 would be its equality case with third context A of 10 events, so |B| ≥ 12 by Theorem 3.55(b). In dimension 20,
   dim(S_B + S_C) = 22 − dim(S_B ∩ S_C) ≤ 20 and dim(S_A + S_B) = 20. ∎

So in all four open partitions every pair involving a 10-event context meets only in Cψ, i.e. it is in the
"near-rigid" regime σ ≤ 1/4 of Theorem 3.53(a) without the local normal form that Lemma 3.54 needs. A stability
version of Lemma 3.54 (common-neighbourhood masses 1/12 up to an error below 1/12) would exclude (10,10,12) and
probably (10,11,11).

## 5. Which pairs extend

**Proposition 3.57 (computer-assisted, exact certificates).** There are three-context GHZ graphs with contexts
(10,11,29) (50 events), (11,11,16) (38 events) and (11,11,14) (36 events), all events of positive probability.

*Certificates.* `search/pair_examples/ghz_*.json` give the graph and rational edge values y_e. Put B_ij = y_ij on
edges, B_ii = the (equal) sums of B_ij over the neighbours of i in each other context, and B = 0 elsewhere. Then B
kills the context-difference vectors, ⟨J, B⟩ = 3 tr B, and B is positive semidefinite (exact LDLᵀ of its compression
to the vectors with equal context sums, all pivots positive). Normalised, B is feasible for the Lovász program with
value 3, so θ(complement H) ≥ 3, and the 3-colouring gives equality. `verify_cert.py` checks this in exact rational
arithmetic, together with triangle-freeness and B_ii > 0. The graphs come from pieces of PG(2,3): the (10,11) piece
is the 9 points of AG(2,3) plus one point at infinity P, against the 12 affine lines minus one line not through P;
the (11,11) piece is PG(2,3) minus two points, the line through them and one more line through one of them. Their
third contexts were found by
greedy elimination of maximal independent sets (`pair_reduction.py shrink`) and, for 14, by two-for-one swaps.
Factorising the certificates gives realizations of dimension 48, 36 and 34.

So **two contexts of 10 and 11 events, or 11 and 11, do occur in GHZ graphs**: no pair-level argument can exclude
(10,11,11) or (11,11,11), and a proof that n_min = 33 must use the size of the third context.

**Census of PG(2,3) pieces (numerical).** `search/pair_reduction.py pieces P L` lists the pieces of PG(2,3) with P
points and L lines removed, up to isomorphism, and computes θ(complement H_Γ) (tolerance 1e-8; values below 3 are not
certified):

| pair | pieces | extendable | best value below 3 |
|---|---|---|---|
| (9,12) | 9 | 1: AG(2,3) (4 collinear points and their line removed) | 2.97533 |
| (10,10) | 38 | none | 2.99450 (remove a triangle and its three sides) |
| (10,11) | 15 | 1: remove 3 collinear points, their line, and one more line through one of them | 2.99999 (remove a triangle and two of its sides) |
| (11,11) | 7 | 5: those with a removed point on a removed line | 2.99665 |
| (10,12) | 6 | 4: those with a removed point on the removed line | 2.99726 |
| (11,12) | 3 | 3 | — |

The (9,12) row agrees with Theorem 1.2. The best (10,10) piece misses by 0.0055. Its optimal third context has about
56 events of probability about 0.024, although each single event could reach about 0.1 (the bound c ≤ D(R) below):
the third context is limited collectively, by mutual orthogonality.

**Conjecture 3.58.** Any two contexts of a three-context GHZ graph have at least 21 events together. With
Theorem 1.2 this reads: a 9-event context forces 12, a 10-event context forces 11. It would give d_min = 20 and leave
(10,11,11) as the only partition below 33 events.

## 6. Smaller facts and routes that do not close

* **Reflection form of Lemma 1.1.** For an event x of context k let Q_x be the projector onto
  span{g_y : y ∈ N_l(x)} ⊕ span{g_y : y ∈ N_m(x)} and R_x = 2Q_x − 1. Then (Π_l + Π_m)g_x = Q_x g_x, so
  E g_x = ½(R_x g_x − 3s_xψ), and ψ̃_x = R_xψ = 2ψ_l^x + 2ψ_m^x − ψ (ψ_l^x = Σ_{y∈N_l(x)} s_y g_y) is a unit vector
  with ⟨ψ̃_x|g_x⟩ = 3s_x. This proves c_x ≤ 1/9 in one line, with equality iff g_x = ψ̃_x.
* **Lemma 1.4 for contractions.** 8 Re tr(ABC) ≥ tr A + tr B + tr C − 2D for Hermitian 0 ≤ A, B, C ≤ 1: the difference
  is affine in each argument, so its minimum over the convex set {0 ≤ A ≤ 1} is at an orthogonal projection; replace A,
  B, C in turn. No new bound came out of weighted or compressed applications.
* **Single-event bound.** If c ∈ C has neighbourhood R, then g_c ⊥ g_x for x ∈ (A ∪ B) ∖ R, and ψ̃_c ≡ 3ψ modulo
  span{g_x : x ∉ R}, so c_c ≤ D(R) := ‖P_{V_R}ψ‖² with V_R = {g_x : x ∈ (A ∪ B) ∖ R}^⊥. In dimension 19 any 19 of
  the 20 vectors of two contexts form a basis, so dim V_R = |R| − 1.
* **Third contexts of a fixed pair (K-form).** For a realized pair (A, B) with S = S_A + S_B (projector Q) and
  k = dim(S_A ∩ S_B), the vectors y_c = Q g_c lie in W_{N(c)} = S ∩ {g_x : x ∉ N(c)}^⊥, and K = QΠ_CQ = Σ y_cy_c†
  satisfies 0 ≤ K ≤ Q, Kψ = ψ and tr K = (|A| + |B|)/2 + 3/2 − (3/2)k + tr(QE), with tr K ≤ |C| ≤ tr K + d − dim S.
  Conversely any family y_c ∈ W_{R_c} with Σ y_cy_c† ≤ Q and ⟨ψ|Σ y_cy_c†|ψ⟩ = 1 lifts to a third context. The trace
  route cannot count, though: for the (10,11) pair of Proposition 3.57 the minimum of tr K over all compatible third
  contexts is 10.34 (11,11: 10.30), while the third context needs far more events (27–29 found numerically).
* **Spectral moments** (Σf = n − 3 and Σf(f − 3/2)² = (n − 27)/4 on ψ^⊥) admit the spectrum {2, (3/2)^18} for n = 32,
  d = 20, so they alone exclude nothing.
