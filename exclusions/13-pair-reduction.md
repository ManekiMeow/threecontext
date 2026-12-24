# Two contexts at a time: the pair reduction and the pair-intersection bound

Full proofs for [RESULTS.md](../RESULTS.md) §3.10.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).

**Statements:** Proposition 3.52, Theorem 3.53, Lemma 3.54, Theorem 3.55, Corollary 3.56, Lemma 3.59, Theorem 3.60,
Proposition 3.61, Corollary 3.62, Lemma 3.63, Corollary 3.64, Lemma 3.65, Corollary 3.66, Proposition 3.67, Lemma 3.68,
Lemma 3.69, Theorem 3.70, Theorem 3.71, Proposition 3.57, Conjecture 3.58, Proposition 3.72.

**Computation files used:**

* `search/pair_reduction.py`, `search/pair_reduction.log` (pair SDP, PG(2,3) census, third-context elimination)
* `search/pair_intersection.py` (checks of Theorem 3.53, Lemma 3.54's hypothesis and the slack identities)
* `search/pair_examples/` (exact certificates of Proposition 3.57, `verify_cert.py`, `exactcert.py`)
* `search/s18_patterns.py` (the finite pattern check in step 8 of Theorem 3.60, exact fractions)
* `search/minimality_work/round3/twoten/split_check.py` (vertex splits and merges, Lemma 3.63)
* `search/minimality_work/round3/verify-d20/` (referee checks of Section 6 and Proposition 3.72 on 21 test realizations
  built by `rlz.py`: `verify_P.py` for Lemma 3.65 and Corollary 3.66, `verify_D1.py` for Proposition 3.67,
  `verify_T.py` for Lemma 3.68 and Theorems 3.70–3.71, `verify_P1M.py` and `verify_D8.py` for Proposition 3.72 and the
  (i-gen) identities; logs `*.log`)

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

So in all four open partitions every pair involving a 10-event context meets only in Cψ (for the two 10-event contexts
of (10,10,12) this needs Corollary 3.62 or 3.66(d)), i.e. it is in the regime σ ≤ 1/4 of Theorem 3.53(a) without the
local normal form that Lemma 3.54 needs. Section 5 removes the remaining case with eight blocks: only nine blocks
are left (Corollary 3.62).

## 5. Ten-event contexts: the frame, the eight-block case and the nine-block regime

In this section all events have positive probability. This is no loss for the minimality question: deleting the
events of probability 0 leaves a realization with no larger contexts, again one of the open partitions by
Theorem 1.2. Write u_x = 1 − 9c_x = 4‖Eg_x‖² (Lemma 1.1); an event is rigid if u_x = 0, and a 10-event context A has
Σ_{a∈A} u_a = 1.

**Lemma 3.59 (frame of a ten-event context).** Let A be a context with 10 events. The vectors
y_a = (3s_a, 2Eg_a) ∈ C ⊕ C^d are unit vectors with Σ_A y_ay_a† = 9 ⊕ Ω, where Ω = 4EΠ_AE ≥ 0 has trace 1. For an
event w outside A put x_w = (s_w, g_w). Then y_a†x_w = ⟨g_a|g_w⟩ for every a ∈ A adjacent to w, and
Λ_{N_A(w)} x_w = (3s_w, 2EΠ_Ag_w), where Λ_N = Σ_{a∈N} y_ay_a†. Finally
Σ_{a<b} (|y_a†y_b|² − 1 + u_a + u_b) = (tr Ω² − 1)/2 ≤ 0, with equality iff Ω has rank one.

*Proof.* ‖y_a‖² = 9c_a + 4‖Eg_a‖² = 1 by Lemma 1.1. The off-diagonal block is 6Σ_a s_a(Eg_a)† = 6(EΠ_Aψ)† = 0, and
tr Ω = Σ_a u_a = 1. For a ~ w the edge formula (step 1 of the proof of Lemma 3.54, which uses only triangle-freeness)
gives ⟨g_a|g_w⟩ = 3s_as_w + 2⟨Eg_a|g_w⟩ = y_a†x_w. Non-adjacent events are orthogonal, so
Λ_{N_A(w)}x_w = Σ_{a∈A} y_a⟨g_a|g_w⟩ = (3⟨ψ|Π_Ag_w⟩, 2EΠ_Ag_w) = (3s_w, 2EΠ_Ag_w). Last,
81 + tr Ω² = tr(9 ⊕ Ω)² = 10 + 2Σ_{a<b}|y_a†y_b|² and Σ_{a<b}(u_a + u_b − 1) = 9 − 45; and tr Ω² ≤ (tr Ω)² = 1. ∎

In the certified (10,11,29) graph of Proposition 3.57, tr Ω² = 0.17 for the 10-event context.

**Theorem 3.60 (eight blocks and a sector).** Let A be a 10-event context and Y another context with S_A ∩ S_Y = Cψ,
whose two-subspace decomposition has eight blocks and an A-sector Cq (q ⊥ S_Y). Let Z be the third context. Then Z
has at least 12 events, and at least 13 if A has at least five non-rigid events.

*Proof.*
1. *Normal form.* In Theorem 3.53(a), σ_AY = Σ_{j≤8} κ_j(1 − κ_j) − 2 ≤ 0, so σ_AY = 0, every κ_j = 1/2 and every
   slack term vanishes: Π_Z m_j = m_j and Π_Z p_j = 0. Each block T_j = span(p_j, m_j) carries a trine (A, Y and Z
   restrict to the lines of u_j, v_j, m_j), so F = 3/2 on T = ⊕_j T_j and E = 0 on Cψ ⊕ T. These subspaces and
   R = (Cψ ⊕ T)^⊥ reduce all three projectors; on R, Π_A = qq†, Π_Y = P_Q (Q the Y-sector, Q ⊥ q) and Π_Z = P_{Z''}.
   Put α_a = ⟨q|g_a⟩, r = Π_Zq and t = ‖r‖² = ⟨q|r⟩. Then Eg_a = α_a(r − q/2) and ‖r − q/2‖² = 1/4, so |α_a|² = u_a
   by Lemma 1.1, and Σ_a s_aα_a = ⟨q|ψ⟩ = 0. The edge formula gives ⟨g_a|g_y⟩ = 3s_as_y + 2ᾱ_aθ_y with θ_y = ⟨r|g_y⟩
   (as q ⊥ S_Y), and ⟨g_a|g_z⟩ = 3s_as_z + ᾱ_aβ_z with β_z = ⟨q|g_z⟩. Also Σ_y|θ_y|² = ‖P_Qr‖² ≤ ‖r − tq‖² = t(1 − t).
2. *Neighbourhoods in C².* The vectors y_a = (3s_a, α_a) ∈ C² are unit vectors with Σ_A y_ay_a† = diag(9, 1) (this is
   Lemma 3.59 with Ω of rank one), and expanding ψ and q in S_A gives Λ_{N(z)}(s_z, β_z) = (3s_z, β_z) for z ∈ Z and
   Λ_{N(y)}(s_y, 2θ_y) = (3s_y, 0) for y ∈ Y. A 2 × 2 Hermitian matrix with a non-zero kernel vector w is its trace
   times kk† for a unit k ⊥ w. So Λ_{N(z)} = diag(3, 1) − (4 − |N(z)|)kk† and Λ_{N(y)} = diag(3, 0) + (|N(y)| − 3)k′k′†.
   Positivity of Λ_N and of Λ_A − Λ_N, with s > 0, gives: |N_A(z)| ∈ {2, 3}, or |N_A(z)| = 4 and N_A(z) contains
   every non-rigid event; and |N_A(y)| ≥ 3, with equality only for three rigid events.
3. *Deficiency vectors.* Let n_a ∈ R³ be the Bloch vector of y_a (y_ay_a† = (1 + n_a·σ)/2) and d_a = ẑ − n_a. Then
   |d_a − ẑ| = 1 and |d_a|² = 2(1 − n_{a,z}) = 4u_a; diag(9, 1) gives Σ_A n_a = 8ẑ, so Σ_A d_a = 2ẑ and, as
   Σ_A|d_a|² = 4, Σ_{a<b} d_a·d_b = 0. Two points x, y of the sphere |x − ẑ| = 1 with midpoint M satisfy
   x·y = 2|M|² − 2M_z ≥ 2|M|(|M| − 1) ≥ −1/2. In this language step 2 says: if |N(z)| = 3 then Σ_{a∈N(z)} d_a = ẑ + κ
   with |κ| = 1, so |Σ_{N(z)} d_a|² = 2(1 + κ_z) = Σ_{N(z)}|d_a|² and the pair sum Σ_{a<b in N(z)} d_a·d_b vanishes; if
   N(z) = {a, b} then d_a + d_b = 2κ, so d_a·d_b = 2 − 2(u_a + u_b), and d_a·d_b ≤ 4√(u_au_b) gives u_a + u_b ≥ 1/2.
4. *Uncovered pairs.* The normal form gives Π_AΠ_ZΠ_A = P + P_U/4 + t qq† (P_U the projector onto span(u_j)), so for
   a ≠ b, ⟨g_a|Π_Z|g_b⟩ = (3/4)s_as_b + (t − 1/4)ᾱ_aα_b = (1/4)y_a†G_ty_b with G_t = diag(1/3, 4t − 1). A pair with no
   common Z-neighbour ("uncovered") is therefore G_t-orthogonal. Write y_a = (cos θ_a, e^{iφ_a} sin θ_a), so
   u_a = sin²θ_a. For t > 1/4 a G_t-orthogonal pair has opposite phases and tan θ_a tan θ_b = T := 1/(3(4t − 1)); then
   d_a·d_b = −w_ab with w_ab = 4T(1 − T)(1 − u_a)(1 − u_b) ≤ 4T(1 − T)/(1 + T)² ≤ 1/2, the last step being
   (3T − 1)² ≥ 0. The partners of a lie on the line (G_ty_a)^⊥, so the G_t-orthogonal pairs form a disjoint union U* of
   complete bipartite graphs between classes of equal y; a rigid event (y = e_1) is in none.
5. *t = 1 forces three rigid events.* If t = 1 then r = q, so θ_y = 0, the A–Y edge overlaps are 3s_as_y, and
   expanding s_a = ⟨ψ|g_a⟩ in S_Y gives m_Y(a) := Σ_{y~a} c_y = 1/3. Step 2 with k′ ⊥ (s_y, 0) gives
   Λ_{N(y)} = diag(3, |N(y)| − 3), so λ_y := Σ_{a∈N(y)} u_a = |N(y)| − 3 ∈ {0, 1}. Then
   Σ_y c_yλ_y = Σ_a u_am_Y(a) = 1/3, so Y-events of total mass 2/3 have λ_y = 0: their neighbourhoods are three rigid
   events.
6. *t ≤ 1/2, at least five non-rigid events.* For t ≠ 1/4 a G_t-orthogonal pair has tan θ_a tan θ_b = T′ with
   T′ = 1/(3|1 − 4t|) ≥ 1/3 (equal phases if t < 1/4), so u_a + u_b ≥ min(1, 2T′/(1 + T′)) ≥ 1/2; for t = 1/4 there
   is no such pair. Two disjoint uncovered pairs, or one with u_a + u_b ≥ 1, would use the whole budget Σu = 1 and
   leave at most four non-rigid events. So the uncovered pairs form a star or a triangle. A star with nine edges has
   nine equal leaves y_1, and y_0y_0† + 9y_1y_1† = diag(9, 1) forces det(diag(9, 1) − y_0y_0†) = 8 cos²θ_0 = 0, i.e.
   s_0 = 0. Hence |U_Z| ≤ 8. By step 2 every |N_A(z)| ≤ 3, so each z covers at most 3 of the 45 pairs, 3|Z| ≥ 37 and
   |Z| ≥ 13.
7. *Over-coverage count (t > 1/3, at least five non-rigid events).* Let c(P) be the number of Z-events covering the
   pair P, X = Σ_{P covered}(c(P) − 1) and E₂ = #{z : |N_A(z)| = 2}. Counting pairs inside neighbourhoods gives
   X + 2E₂ = 3|Z| − 45 + |U_Z|. Summing the identities of step 3 over Z and subtracting Σ_{a<b} d_a·d_b = 0 gives
   Σ_{P∈U_Z} w_P = Σ_{N(z)={a,b}}(2 − 2u_a − 2u_b) − Σ_{P covered}(c(P) − 1)d_P ≤ E₂ + X/2, by step 3. Hence
   Σ_{P∈U_Z}(1 − 2w_P) ≥ 45 − 3|Z|.
8. *t ∈ [1/2, 1], at least five non-rigid events.* Now T ∈ [1/9, 1/3], 8T(1 − T) ≥ 64/81 and
   w_P ≥ 4T(1 − T)(1 − u_a − u_b), so 1 − 2w_P ≤ (17 + 64(u_a + u_b))/81. Summing over U*,
   Φ := Σ_{P∈U*}(1 − 2w_P) ≤ (17|U*| + 64Δ)/81, where Δ is the maximum degree of U* (Σ_a deg(a)u_a ≤ Δ). Every term of
   Φ is ≥ 0 and U_Z ⊆ U*, so Φ ≥ Σ_{P∈U_Z}(1 − 2w_P). Over all disjoint unions of complete bipartite graphs on at
   most ten vertices the bound (17|U*| + 64Δ)/81 is at most 805/81 < 10, and it is ≥ 9 with |U*| ≥ 10 only for one
   spanning block K(p, 10 − p), 2 ≤ p ≤ 5 (`search/s18_patterns.py`, exact fractions); if |U*| ≤ 9 then
   Φ < |U*| ≤ 9, since every w_P > 0. A spanning block has two classes f, f′ with pff† + (10 − p)f′f′† = diag(9, 1),
   so √p D^{−1/2}f and √(10 − p) D^{−1/2}f′ (D = diag(9, 1)) are orthonormal; this gives tan θ tan θ′ = 1/9 = T,
   i.e. t = 1, with no rigid event, contradicting step 5. So Φ < 9, and step 7 gives 45 − 3|Z| < 9, i.e. |Z| ≥ 13.

With at least five non-rigid events, steps 6 and 8 give |Z| ≥ 13 for all t. Otherwise A has at least six rigid events
and Theorem 3.1 gives |Z| ≥ 12. ∎

The edge blow-ups of H33 attain |Z| = 13: their (10,12) pair is of this type, with t = 1 and eight rigid events. They
are the only instances among the test realizations, and every identity above holds there to 4·10⁻¹⁴ (round-2 scripts
in `search/minimality_work/round2/stability/`).

**Proposition 3.61 (two-dimensional intersections of a ten-event context).** If |A| = 10 and dim(S_A ∩ S_Y) = 2 for
another context Y, then A has at least eight rigid events and both other contexts have at least 12 events.

*Proof.* Theorem 3.53(b) gives |Y| ≥ 10, so k = |A| − 8 with |A| ≤ |Y|, and the proof of Theorem 3.55(a) verifies (H)
for A and the third context. Step 4 of the proof of Lemma 3.54 uses only (H): the positive events of A form nine
classes of mass 1/9, rigid singletons and at most one twin pair (or nine rigid events and one of probability 0). So A
has at least eight rigid events, and Theorem 3.1 gives at least 12 events in each other context. ∎

**Corollary 3.62 (only the nine-block regime remains).** In every realization of (10,10,10), (10,10,11), (10,10,12)
or (10,11,11), every pair (A, Y) with |A| = 10 has S_A ∩ S_Y = Cψ, and its two-subspace decomposition has exactly
nine blocks and no sector on A's side: A ⊖ ψ = span(u_1, …, u_9), Σ_j(κ_j − 1/2)² = 1/4 − σ_AY and σ_AY ∈ [0, 1/4].
In particular the two 10-event contexts of (10,10,12) also meet only in Cψ.

*Proof.* Theorem 3.53(b) gives dim(S_A ∩ S_Y) ≤ 2. Dimension 2 would need, by Proposition 3.61, at least 12 events in
both other contexts of A, but one of them has at most 11 (in (10,10,12), the other 10-event context). So the
intersection is Cψ, A ⊖ ψ (dimension 9) is spanned by one vector per block and the A-sector, and there are at least
eight blocks; eight blocks means an A-sector, the case of Theorem 3.60. A has at most two rigid events (Corollary 3.2;
in (10,11,11) three would force 12 events in the 11-event contexts by Theorem 3.1), hence at least eight non-rigid
ones, and Theorem 3.60 would give the third context at least 13 events, more than any context of an open partition
has. Finally Σ_j(κ_j − 1/2)² = 9/4 − Σ_jκ_j(1 − κ_j) = 1/4 − σ_AY. ∎

The nine-block regime is not empty for ten-event contexts in general: in the certified (10,11,29) graph the 10-event
context meets both other contexts only in ψ, with nine blocks (σ = 0.12 and 0.17). Two routes are known not to close
it. Perturbation in σ alone fails: the nine-block family with σ = 0 still has nine free angles κ_j and is far from the
trine normal form, and the error terms of the edge formula are as large as its main terms. Near-rigidity alone fails
too: the 10-event context of (10,11,29) has all u_a in [0.064, 0.136], next to an 11-event context.

## 6. Vertex splits, exact pairs and one-line tails; dimension 20

This section reduces the open partitions to (10,10,12) and (10,11,11), shows that no pair of contexts of a realization
with at most 32 events is exact (Π_ZEΠ_X = 0), and excludes eight common trine planes in dimension 20 except in one
sub-case of (10,11,11). Notation as before: s_x = ⟨g_x|ψ⟩ = √c_x, f_Y(x) = Σ_{y∈N_Y(x)} c_y is the neighbourhood
mass of x in the context Y, X_+ is the set of events of X of positive probability, and two events of one context are
**twins** if they have the same neighbourhood. A partition is **realizable** if some realization with all
probabilities positive, in some dimension, has these context sizes.

**Lemma 3.63 (vertex splitting).** Let (g_x) be a realization in C^d, u an event of a context X, e a unit vector
orthogonal to C^d, and a, b non-zero complex numbers with |a|² + |b|² = 1. Replace g_u by g_u′ = a g_u + b e and add
g_u″ = −b̄ g_u + ā e to X. The result is a realization in dimension d + 1 in which X has one more event and the other
contexts are unchanged; u′ and u″ are twins with the neighbourhood of u, c_u′ = |a|²c_u, c_u″ = |b|²c_u, and the new E
is E ⊕ (−1/2) on C^d ⊕ Ce. Conversely, twins x′, x″ of one context with c_x′ + c_x″ > 0 can be merged into the single
event g = (s_x′g_x′ + s_x″g_x″)/√(c_x′ + c_x″) of probability c_x′ + c_x″: this gives a realization with one event
fewer in that context, the other contexts unchanged, in dimension at most d.

*Proof.*
1. *Split.* g_u′ and g_u″ are unit vectors with ⟨g_u′|g_u″⟩ = −āb̄ + b̄ā = 0, and both are orthogonal to the other
   events of X, which are orthogonal to g_u and to e. Since g_u = ā g_u′ − b g_u″ and e = b̄ g_u′ + a g_u″, the new X
   spans S_X ⊕ Ce ∋ ψ, and all events span C^d ⊕ Ce. For an event y of another context, ⟨g_y|g_u′⟩ = a⟨g_y|g_u⟩ and
   ⟨g_y|g_u″⟩ = −b̄⟨g_y|g_u⟩, so u′ and u″ have the neighbourhood of u. They are not adjacent to each other, so a
   triangle through one of them would be a triangle through u. As ψ ⊥ e, c_u′ = |a|²c_u and c_u″ = |b|²c_u. Finally
   Π_X becomes Π_X + ee†, so F becomes F ⊕ 1, P is unchanged, and E becomes E ⊕ (1 − 3/2).
2. *Merge.* g is a unit vector orthogonal to the other events of the context, ⟨g|ψ⟩ = √(c_x′ + c_x″) and
   √(c_x′ + c_x″) g = s_x′g_x′ + s_x″g_x″, so ψ keeps its expansion Σ s_x g_x in the new context. g is orthogonal to
   every event outside the common neighbourhood N of x′ and x″, and N is independent (else a triangle through x′), so no
   triangle appears. The span does not grow. ∎

Merging twins is the contraction of Propositions 3.13–3.14 for one pair: twins are joined by no path x′–y–z–x″ through
the other contexts, since such a path would close the triangle x′yz.
`search/minimality_work/round3/twoten/split_check.py` checks both operations on the seven test realizations (single,
double and two-context splits with complex coefficients, and the merge back): errors ≤ 6·10⁻¹⁵, and each split adds
exactly one eigenvalue −1/2 to E.

**Corollary 3.64 (upward closure).** Splitting one event of the context that grows turns a realization of (10,10,10)
into one of (10,10,11), and one of (10,10,11) into one of (10,10,12) or of (10,11,11), with one more dimension and all
probabilities positive. Hence:
1. n_min ≤ 32 iff (10,10,12) or (10,11,11) is realizable; n_min ≤ 31 iff (10,10,11) is realizable; n_min = 30 iff
   (10,10,10) is realizable.
2. (10,10,12) is not realizable iff in every realization with two 10-event contexts (all probabilities positive) the
   third context has at least 13 events. Excluding (10,10,12) excludes (10,10,11), excluding (10,10,11) excludes
   (10,10,10), and excluding (10,10,10) gives d_min = 20.
3. The bounds d ≥ 20 for (10,10,11) and d ≥ 21 for (10,10,12) of Corollary 3.56 are attained by one and two splits of a
   (10,10,10) realization in dimension 19, if there is one. So improving either bound by one would prove d_min = 20.
4. A realization with the least possible number of events is twin-free. In a realization of (10,10,11), (10,10,12) or
   (10,11,11) with all probabilities positive, no two events of a 10-event context are twins, and merging twins of an
   11- or 12-event context gives a realization of a smaller open partition. So, once the smaller open partitions are
   excluded, only twin-free realizations of a larger one remain to be excluded.

*Proof.* The first sentence is Lemma 3.63.
1. Take a realization of a GHZ graph with n ≤ 32 events and delete the events of probability 0 (ψ is orthogonal to
   them, so the contexts stay orthonormal with ψ in their spans). By Lemma 1.1 every context keeps at least 9 events,
   and a context with exactly 9 would force at least 12 in each other context (Theorem 1.2), i.e. 33 events. So the
   partition is (10,10,10), (10,10,11), (10,10,12) or (10,11,11). At most two splits give (10,10,12) or (10,11,11);
   if n ≤ 31 the partition is (10,10,10) or (10,10,11) and at most one split gives (10,10,11); if n = 30 it is
   (10,10,10). The converse directions are clear.
2. A (10,10,12) realization has two 10-event contexts and 12 events in the third. Conversely, if a realization with
   two 10-event contexts has r ≤ 12 events in the third, then r ≥ 10 (r = 9 would force 12 events in the 10-event
   contexts, Theorem 1.2), and 12 − r splits give (10,10,12). The chain of exclusions follows from the first sentence,
   and the last step from Theorem 1.6: after deleting the events of probability 0, a realization in dimension 19 has
   contexts (10,10,10), still in dimension 19 by Corollary 1.5.
3. By the same deletion, a realization in dimension 19 gives a (10,10,10) realization in dimension 19. One split of a
   C-event gives (10,10,11) in dimension 20 = |C| + 9, and a second one (10,10,12) in dimension 21 = |C| + 9. A proof of
   d ≥ 21 for (10,10,11) or of d ≥ 22 for (10,10,12) would exclude these, hence dimension 19.
4. If a realization with the least number of events had twins, both would have positive probability (an event of
   probability 0 could be deleted), and Lemma 3.63 would merge them into a realization with one event fewer. In an open
   partition every 10-event context has another context of at most 11 events beside it, so merging two of its events
   would leave a 9-event context next to a context of fewer than 12 events, against Theorem 1.2. Merging twins of an 11-
   or 12-event context gives (10,10,11) → (10,10,10), (10,10,12) → (10,10,11) or (10,11,11) → (10,10,11). ∎

So every exclusion of a larger open partition excludes the smaller ones, and an argument for (10,10,11), (10,10,12) or
(10,11,11) must survive the splits of a hypothetical dimension-19 realization: excluding any of them proves d_min = 20.
The edge blow-up below gives (10,11,11) already in dimension 20.

**Lemma 3.65 (exact pairs).** In any realization (probability 0 allowed), call two contexts X, Z an **exact pair** if
Π_ZEΠ_X = 0, i.e. E S_X ⊥ S_Z; the condition is symmetric, as (Π_ZEΠ_X)† = Π_XEΠ_Z. Let (X, Z) be an exact pair and Y
the third context. Then:
(a) ⟨g_x|g_z⟩ = 3s_xs_z on every edge x ~ z (and 0 on the other X–Z pairs);
(b) f_Z(x) = 1/3 for every x ∈ X_+, and f_X(z) = 1/3 for every z ∈ Z_+;
(c) Σ_{z∈Z} c_z|N_{X_+}(z)| = |X_+|/3, and every z ∈ Z_+ has |N_{X_+}(z)| ≥ 3, with equality iff these three
    neighbours are rigid;
(d) if |X_+| ≤ 11, some z ∈ Z_+ has exactly three neighbours in X_+, all rigid; so X has at least three rigid events,
    and by Theorem 3.1 each of Y and Z has at least 12 events of positive probability. The same holds with X and Z
    exchanged.

(c) and (d) only need f_Z(x) ≤ 1/3 for x ∈ X_+ and f_X(z) ≥ 1/3 for z ∈ Z_+ (one-sided version). **In a realization
with at most 32 events of positive probability, no pair of contexts is exact.**

*Proof.*
1. (a) For an edge x ~ z no event of Y is adjacent to both, so ⟨g_x|Π_Y|g_z⟩ = 0 and ⟨g_x|F|g_z⟩ = 2⟨g_x|g_z⟩. With
   F = 3/2 + (3/2)P + E this is the edge formula ⟨g_x|g_z⟩ = 3s_xs_z + 2⟨g_x|E|g_z⟩ (step 1 of Lemma 3.54), and
   ⟨g_x|E|g_z⟩ = ⟨g_x|Π_XEΠ_Z|g_z⟩ = 0. Non-adjacent events are orthogonal.
2. (b) Expanding ψ in the basis of Z, s_x = Σ_z ⟨g_x|g_z⟩s_z = 3s_xf_Z(x); divide by s_x > 0. Likewise for z ∈ Z_+,
   expanding ψ in the basis of X.
3. (c) Σ_z c_z|N_{X_+}(z)| = Σ_{x∈X_+} Σ_{z∈N_Z(x)} c_z = Σ_{x∈X_+} f_Z(x) = |X_+|/3. For z ∈ Z_+,
   1/3 = f_X(z) = Σ_{x∈N_{X_+}(z)} c_x ≤ |N_{X_+}(z)|/9 by Lemma 1.1, with equality iff all these c_x equal 1/9.
4. (d) As Σ_z c_z = 1, the c-weighted mean of |N_{X_+}(z)| over Z_+ is |X_+|/3 ≤ 11/3 < 4, so some z ∈ Z_+ has exactly
   three neighbours in X_+, all rigid. Theorem 3.1 gives the rest (its counting only uses events of positive
   probability). In the one-sided version step 3 gives Σ_z c_z|N_{X_+}(z)| ≤ |X_+|/3 and |N_{X_+}(z)| ≥ 3 in the same
   way.
5. With at most 32 events of positive probability, every context has at least 10 of them (Lemma 1.1 and Theorem 1.2),
   so the two contexts of a pair have at most 22 together and one of them at most 11. If the pair were exact, (d) would
   give at least 10 + 12 + 12 = 34 events of positive probability. ∎

*Instances.* (i) In Lemma 3.54, hypothesis (H)(ii) says that (A, W) is exact, so (H)(ii) alone gives W (and V) at least
12 events of positive probability. (ii) In Theorem 1.8 the realization is extremal, so E = Q/2 (Proposition 1.7), and
for g ∈ S_C, Eg = (1/2)P_{Q_AC} g (Q_BC = 0, and Q_AB ⊥ S_C), which is orthogonal to S_B: (C, B) is exact, and |C| = 10
gives at least 12 events of positive probability in B (and in A). (iii) The equality case of Theorem 3.53
(Corollary 3.66). So Lemma 3.65 re-proves the inequality parts of Theorem 1.8, Lemma 3.54 and Theorem 3.55 by a double
count, but not their descriptions of the equality case (the AG(2,3) pattern at 12 events).
`search/minimality_work/round3/verify-d20/verify_P.py` (log `verify_P.log`) checks (a)–(d) on 21 test realizations,
including degenerate ones with an event of probability 0 inside an exact pair: every exact pair
(‖Π_ZEΠ_X‖ ≤ 6·10⁻¹⁵) has the exact edge formula and all masses 1/3 to 2·10⁻¹⁵, and all 28 predictions of (d) hold.

**Corollary 3.66 (the equality case of Theorem 3.53 is an exact pair).** Let |X| ≤ |Y|, dim(S_X ∩ S_Y) = |X| − 8, and
let Z be the third context. Then Eg_x = (1/2)P_cap g_x for every x ∈ X, so (X, Z) is an exact pair. Hence:
(a) if |X_+| ≤ 11 (in particular if |X| ≤ 11), then Y and Z have at least 12 events of positive probability each, and X
    has at least three rigid events;
(b) if |Z_+| ≤ 11, then X and Y have at least 12 events of positive probability each;
(c) two contexts with at most 11 events each satisfy dim(S_X ∩ S_Y) ≤ min(|X|, |Y|) − 9;
(d) in particular any two 11-event contexts (for example in (11,11,11)) meet in dimension at most 2, in every
    dimension, and the two 10-event contexts of (10,10,12) meet only in Cψ.

*Proof.* By Theorem 3.53(c) there are eight blocks with κ_j = 1/2, X′ has no sector, and Π_Zm_j = m_j, Π_Zp_j = 0,
Π_Z ⊥ cap. X′ has dimension |X| − 1 = (k − 1) + 8 and contains the cap and one u_j per block, so
S_X = Cψ ⊕ cap ⊕ span(u_1, …, u_8). Now Eψ = 0. The cap lies in S_X ∩ S_Y and is orthogonal to S_Z, so F = 2 and
E = 1/2 there. Each block plane is invariant under the three projections, which form a trine on it, so F = 3/2 and
E = 0 there. Hence Eg_x = (1/2)P_cap g_x ∈ cap ⊥ S_Z. Lemma 3.65(d), applied to (X, Z) and to (Z, X), gives (a) and (b).
(c): if |X| ≤ |Y| ≤ 11 and dim(S_X ∩ S_Y) = |X| − 8, (a) would give |Y| ≥ 12; with Theorem 3.53(b) the dimension is at
most |X| − 9. (d) is (c) for two contexts of 11, resp. 10, events. ∎

Corollary 3.66 contains the inequality parts of Theorem 3.55 ((a) with |X| = 10, (b) with |Z| = 10) and re-proves
Corollary 3.56(1), (3), (4) without the counting of Lemma 3.54 (in 3.56(4), dimension 3 for the two 11-event contexts
is excluded by (c)). Its statement on (10,10,12) is the last sentence of Corollary 3.62, here without Proposition 3.61;
Corollary 3.56 does not give it. In the test realizations every equality pair of Theorem 3.53 has
‖Eg_x − P_cap g_x/2‖ ≤ 3·10⁻¹⁵, including the new cases |X| = 11 (pair (11,14), third context 12) and |Z| = 11 (pair
(12,14), third context 11) of a double blow-up; the only pairs with both sides at most 11 are the (10,11) and (11,11)
pairs of the certified examples, all with k = 1 (`verify_P.py`).

**Proposition 3.67 (blow-up reduction).** If there is a realization in dimension 19, then there is a realization with
contexts (10,11,11) and all probabilities positive in dimension 20: blow up any B–C edge (Proposition 1.10). Its new
direction e lies in S_B ∩ S_C and is orthogonal to S_A, and its pairs are: (A, B) nine blocks and the B-sector Ce,
(A, C) nine blocks and the C-sector Ce, (B, C) nine blocks and the cap Ce. Hence a proof that (10,11,11) has no
realization in dimension 20 would prove d_min = 20.

*Proof.*
1. By Theorem 1.6 and Corollary 1.5, deleting the events of probability 0 leaves a realization with contexts (10,10,10)
   in dimension 19, all probabilities positive. Every event has a neighbour in each other context Y, since
   s_x = Σ_{y∈Y} ⟨g_x|g_y⟩s_y ≠ 0. So there is an edge u ~ v with u ∈ B, v ∈ C.
2. Take a unit vector e ⊥ C^19 and replace g_u by a g_u + b e and −b̄ g_u + ā e, and g_v by c g_v + d e and
   −d̄ g_v + c̄ e, with |a|² + |b|² = |c|² + |d|² = 1 and all four coefficients non-zero. As in step 1 of
   Lemma 3.63, the new B and C are orthonormal with spans S_B ⊕ Ce and S_C ⊕ Ce, both containing ψ; A is unchanged;
   all events span C^20; the twins have the neighbourhoods of u, resp. v, among the old events; and the probabilities
   |a|²c_u, … are positive. A triangle contains at most one twin of u and one of v. If it contains both, its third
   vertex is a common neighbour of u and v in A, and uv was an edge: an old triangle. Otherwise it is an old triangle
   through u or v. (A vanishing overlap between new events only removes an edge.) So this is a positive (10,11,11)
   realization in dimension 20, and e = b̄ g_u′ + a g_u″ = d̄ g_v′ + c g_v″ lies in S_B ∩ S_C and is orthogonal to
   S_A ⊂ C^19.
3. *Pairs.* By Theorem 3.7 the original realization has shape (ii) of Lemma 3.5: each pair of A′, B′, C′ ⊂ C^19 ⊖ ψ
   consists of nine blocks, without sectors or cap. The new reduced spaces are A′, B′ ⊕ Ce and C′ ⊕ Ce, with e
   orthogonal to A′, B′ and C′. So every pair keeps its nine blocks, e is a B-sector of (A, B) and a C-sector of (A, C),
   and (B′ ⊕ Ce) ∩ (C′ ⊕ Ce) = Ce: if b + αe = c + βe with b ∈ B′ and c ∈ C′, then b − c ∈ C^19 is a multiple of e, so
   b = c ∈ B′ ∩ C′ = 0 and α = β. ∎

Vertex splits (Corollary 3.64) give (10,11,11) from (10,10,10) only in dimension 21; the edge blow-up spends one new
direction on two events. `search/minimality_work/round3/verify-d20/verify_D1.py` checks the pair structure on B–C
blow-ups (complex coefficients) of H33 and of a point blow-up: all κ_j are unchanged, e enters the cap of (B, C) and the
B- and C-sectors of (A, B), (A, C), and Π_Ae = 0.

**Lemma 3.68 (one-line tail).** In a realization with all probabilities positive, let A be a context with 10 events, X
another context with |X| ≤ 11, and Y the third context (of any size). Assume
(T1) there are a unit vector l ∈ S_A ⊖ ψ and a vector h with Eg = ⟨l|g⟩h for every g ∈ S_A;
(T2) Π_AΠ_XΠ_A = P + (1/4)(Π_A − P − ll†) + ν ll† for a real number ν;
(T3) Π_X(2h − l) = 0.
Then ν = 1, i.e. l ∈ S_A ∩ S_X. So (T1)–(T3) cannot hold when S_A ∩ S_X = Cψ. This is the case for every pair (A, X)
with |A| = 10 and |X| ≤ 11 of every realization of an open partition: by Corollary 3.56(3), (4) in (10,10,10),
(10,10,11) and (10,11,11), and by Corollary 3.66(d) for the two 10-event contexts of (10,10,12).

*Proof.* Put λ_a = ⟨l|g_a⟩ for a ∈ A, v = 2Π_Xh, which equals Π_Xl by (T3), and φ_x = ⟨v|g_x⟩ for x ∈ X. Note
|X| ≥ 10, since a 9-event context would force 12 events in A (Theorem 1.2).
1. *Normalisation.* (g_a) is an orthonormal basis of S_A ∋ l, ψ, so Σ_a|λ_a|² = 1 and Σ_a s_aλ_a = ⟨l|ψ⟩ = 0. By (T1)
   and Lemma 1.1, |λ_a|²‖h‖² = ‖Eg_a‖² = (1 − 9c_a)/4; summing over the 10 events of A gives ‖h‖² = 1/4. So
   |λ_a|² = 1 − 9c_a, and a is rigid iff λ_a = 0.
2. *Edge formula.* For an edge a ~ x, step 1 of Lemma 3.54 gives ⟨g_a|g_x⟩ = 3s_as_x + 2⟨Eg_a|g_x⟩
   = 3s_as_x + 2λ̄_a⟨Π_Xh|g_x⟩ = 3s_as_x + λ̄_aφ_x. By (T2), Π_AΠ_XΠ_Al = νl, so
   Σ_x|φ_x|² = ‖Π_Xl‖² = ⟨l|Π_AΠ_XΠ_A|l⟩ = ν and ⟨v|g_a⟩ = ⟨Π_AΠ_XΠ_Al|g_a⟩ = νλ_a.
3. *Row and column signs.* Fix a ∈ A and put N = N_X(a), Σ_1 = Σ_{x∈N} s_xφ_x. Expanding in the basis of X,
   s_a = ⟨g_a|ψ⟩ = 3s_af_X(a) + λ̄_aΣ_1 and νλ_a = ⟨v|g_a⟩ = 3s_aΣ_1 + λ_aΣ_{x∈N}|φ_x|². Multiplying the first identity
   by 3s_a and inserting the second,
   3c_a(1 − 3f_X(a)) = |λ_a|² Σ_{x∉N}|φ_x|² ≥ 0.
   Fix x ∈ X and put N = N_A(x), Σ_2 = Σ_{a∈N} s_aλ_a. By (T3), ⟨l|g_x⟩ = ⟨Π_Xl|g_x⟩ = φ_x. Expanding in the basis of
   A, s_x = ⟨g_x|ψ⟩ = 3s_xf_A(x) + φ̄_xΣ_2 and φ_x = ⟨l|g_x⟩ = 3s_xΣ_2 + φ_xΣ_{a∈N}|λ_a|². Hence
   3c_x(1 − 3f_A(x)) = |φ_x|²(1 − Σ_{a∈N}|λ_a|²) ≥ 0.
   So f_X(a) ≤ 1/3 and f_A(x) ≤ 1/3 for all a ∈ A, x ∈ X.
4. *Degrees.* By Theorem 3.1, A has at most two rigid events (three would force 12 events in X) and X at most one (two
   would force 11 events in A). The deficits δ = 1/9 − c sum to 1/9 over A and to (|X| − 9)/9 ≤ 2/9 over X, and k
   events of total probability at most 1/3 carry deficit at least (k − 3)/9. By step 3 this applies to N_A(x) and
   N_X(a). If such a set carries the whole deficit of its context, the events outside it are rigid. Hence:
   (H1) |N_A(x)| ≤ 3 for every x ∈ X: five or more A-neighbours would carry deficit more than 1/9, and four would
   carry all of it and leave six rigid events in A;
   (H2) |N_X(a)| ≤ 3 if |X| = 10, by the same argument; if |X| = 11, then |N_X(a)| ≤ 4 (six or more neighbours would
   carry deficit more than 2/9, and five would leave six rigid events in X), and |N_X(a)| = 4 means deficit at least
   1/9 on N_X(a).
5. *Connectivity.* Let D_X be the graph on A joining a and a′ when N_X(a) ∩ N_X(a′) = ∅. Suppose D_X has a component S
   with s = |S| ≤ 5. The s(10 − s) pairs between S and A ∖ S have common X-neighbours, and by (H1) an event of X is a
   common neighbour of at most two such pairs, so s(10 − s) ≤ 2|X|. Moreover every a ∈ S has a common X-neighbour with
   each of the 10 − s events outside S, and reaches at most 2|N_X(a)| events through its X-neighbours.
   * |X| = 11: s ≤ 3, so 7 ≤ 2|N_X(a)| and |N_X(a)| = 4 for every a ∈ S. s = 1 is impossible (9 > 8). If s ≥ 2, S
     contains a D_X-edge aa′, whose two disjoint X-neighbourhoods carry deficit at least 2/9, all of X's deficit; then
     the other three events of X are rigid, a contradiction.
   * |X| = 10: s ≤ 2, and 8 ≤ 2|N_X(a)| ≤ 6 is impossible.
   So D_X is connected, and every event of A lies on a D_X-edge.
6. *Phases.* For a D_X-edge aa′, ⟨g_a|Π_X|g_a′⟩ = 0, while (T2) gives
   ⟨g_a|Π_X|g_a′⟩ = (3/4)s_as_a′ + (ν − 1/4)λ̄_aλ_a′. So ν ≠ 1/4, and with r_a = λ_a/s_a and K = 3/(4ν − 1),
   r̄_ar_a′ = −K on every D_X-edge; in particular every r_a ≠ 0. If K < 0, r has the same phase at both ends of every
   edge, hence a single phase on A, and Σ_a c_ar_a = Σ_a s_aλ_a = 0 is impossible. If K > 0, the phase flips along
   every edge, so D_X is bipartite with r = Rη on one side (probability mass P) and r = −Sη on the other (mass Q),
   R, S > 0, |η| = 1, RS = K. Then Σ_a c_ar_a = 0 and Σ_a c_a|r_a|² = Σ_a|λ_a|² = 1 give PR = QS and
   1 = PR² + QS² = RS(P + Q) = RS. So K = 1, i.e. ν = 1. ∎

*Remarks.* (1) For ν = 0, (T2) and (T3) are the hypotheses (H)(i) and (H)(ii) of Lemma 3.54 with W = X and q = l
(q ⊥ S_X because ‖Π_Xl‖² = ν = 0, and Eg_a = λ_ah with Π_Xh = Π_Xl/2 = 0), and (T1) implies (H)(iii) by step 1. So at
ν = 0 the lemma is Lemma 3.54 under the additional rank-one hypothesis (T1). (T1) holds in the proof of
Theorem 3.55(a) (there Eg_x = (1/2)⟨q|g_x⟩q), so for positive realizations Lemma 3.68 re-proves |Z| ≥ 12 there, by
connectivity and phases instead of counting; Lemma 3.54 itself, without (T1), is not re-proved this way.
(2) Lemma 3.68 gives a new proof of Theorem 3.7, including the tail endpoints that Theorem 3.7 leaves to
Proposition 3.6. In shape (i) of Lemma 3.5 name the contexts so that ℓ_B ⊥ ℓ_C. Then E = 0 on ψ and on the eight trines,
and E = ℓ_Aℓ_A† + ℓ_Bℓ_B† + ℓ_Cℓ_C† − 3/2 = ℓ_Aℓ_A† − 1/2 on the tail. So (T1) holds with l = ℓ_A and h = ℓ_A/2, (T3)
holds for every X, and (T2) holds for X = B with ν = |⟨ℓ_A|ℓ_B⟩|² (Π_AΠ_BΠ_A is 1/4 on the trine lines of A). Lemma 3.68
with |A| = |B| = 10 gives ℓ_A ∈ S_B, against S_A ∩ S_B = Cψ (Corollary 3.56(3)).
(3) |X| ≤ 11 cannot be relaxed: the 10-event context of each point blow-up (10,12,13), and of the split (10,12,12) of a
point of H33, satisfies (T1)–(T3) with ν = 0 for a 12-event X. In the blow-ups A has eight rigid events, some
|N_A(x)| = 4 and D_X has no edges: exactly the steps that need |X| ≤ 11 fail.
`search/minimality_work/round3/verify-d20/verify_T.py` (part 1) checks (T1)–(T3) and the identities of the proof on
these realizations, to 10⁻¹⁴.

**Lemma 3.69 (shape lemma for (10,11,11) in dimension 20).** Take a realization with contexts (10,11,11) in dimension
20, all probabilities positive, A the 10-event context, W = ψ^⊥ and X′ = Π_X − P as in Section 2.
(a) A′ ⊕ B′ = A′ ⊕ C′ = W (direct sums), B′ ∩ C′ = Cq for a unit vector q, and B′ + C′ = W.
(b) Every pair of contexts has eight or nine blocks.
(c) If some pair has eight blocks, the three projections have eight **common trine planes**: planes T_1, …, T_8 ⊂ W,
    invariant under Π_A, Π_B and Π_C, on each of which the three act as projections onto real lines at 60° to each
    other. Then W = T_1 ⊕ … ⊕ T_8 ⊕ T with dim T = 3, T is invariant, A′, B′, C′ restrict on T to the projectors onto a
    line A_T = Cl and planes B_T, C_T with B_T ∩ C_T = Cq, and tr(A_TB_TC_T) = tr(A_TC_TB_T) = 0 (same letters for
    the projectors).
(d) In (c) choose an orthonormal basis e_1 = q, e_2, e_3 of T with B_T = span(e_1, e_2) and C_T = span(e_1, c),
    c = g e_2 + h e_3, g ≥ 0, h > 0, g² + h² = 1, and write l = x_1e_1 + x_2e_2 + x_3e_3 and z = ⟨c|l⟩. Then the trace
    condition reads |x_1|² + g x̄_2 z = 0.

*Proof.*
(a) By Corollary 3.56(4), S_A ∩ S_B = S_A ∩ S_C = Cψ, S_A + S_B = S_A + S_C = C^20 and dim(S_B ∩ S_C) = 2. So
A′ ∩ B′ = 0 and dim A′ + dim B′ = 9 + 10 = 19 = dim W, i.e. A′ ⊕ B′ = W, and likewise for C. B′ ∩ C′ = (S_B ∩ S_C) ⊖ ψ
is a line Cq, and dim(B′ + C′) = 10 + 10 − 1 = 19.
(b) Theorem 3.53(a) gives at least eight blocks. A pair (A, X) has at most dim A′ = 9 blocks, and (B, C) at most
dim B′ − dim(B′ ∩ C′) = 9, since B′ contains the cap and one u_j per block.
(c) Eight blocks give Σ_j κ_j(1 − κ_j) ≥ 2 with eight terms of at most 1/4, so κ_j = 1/2 and σ = 0, and every term on
the left of Theorem 3.53(a) vanishes: Π_Zm_j = m_j and Π_Zp_j = 0 for the third context Z (and Π_Z ⊥ cap). So each
block plane is invariant under all three projections, which form a trine on it (step 4 of the proof of
Theorem 3.53). The complement T of the eight planes in W is invariant, of dimension 19 − 16 = 3, and A′, B′, C′ have
ranks 9 − 8 = 1, 10 − 8 = 2, 10 − 8 = 2 on it. On each plane B′ and C′ restrict to different lines, so
B′ ∩ C′ = B_T ∩ C_T and q ∈ T. Triangle-freeness gives tr(A′B′C′) = tr(B′A′C′) = −1 (step 1 of the proof of
Theorem 3.53). On a trine plane, with unit vectors a, b, c along the three lines, either order contributes
⟨a|b⟩⟨b|c⟩⟨c|a⟩ = −1/8 (each overlap is ±1/2, and the product does not depend on the signs of a, b, c). The eight
planes give −1, so the tail traces vanish.
(d) Such a basis exists: B_T ∩ C_T = Ce_1 and B_T ≠ C_T, so a unit vector c ∈ C_T ⊖ e_1 is not a multiple of e_2;
choose the phase of c so that g ≥ 0 and the phase of e_3 so that h > 0. Then
B_TC_T = e_1e_1† + g e_2c†, so tr(A_TB_TC_T) = ⟨l|B_TC_T|l⟩ = |x_1|² + g x̄_2 z, and tr(A_TC_TB_T) is its complex
conjugate. ∎

**Theorem 3.70 ((10,11,11) in dimension 20).** In a realization with contexts (10,11,11) in dimension 20 and all
probabilities positive, every pair of contexts has exactly nine blocks: (A, B) nine blocks and a one-dimensional
B-sector, (A, C) nine blocks and a one-dimensional C-sector, (B, C) nine blocks and the cap Cq. If the three
projections have eight common trine planes at all, then, in the coordinates of Lemma 3.69(d), x_1 = ⟨q|l⟩ ≠ 0 and g,
x_2, z are non-zero; after rephasing all tail coordinates are real, with x_1, x_2 > 0 and z < 0. This sub-case, called
**(i-gen)**, is open.

*Proof.* By Lemma 3.69(b), (c), if no eight common trine planes exist, every pair has nine blocks. Suppose they exist.
The eight planes are blocks of every pair, and the other blocks of a pair lie in T:
* (A, B): l ∈ B_T is impossible (A′ ∩ B′ = 0). If l ⊥ B_T, i.e. x_1 = x_2 = 0, there is no block in T (l spans an
  A-sector); otherwise there is one.
* (A, C): no block in T iff l ⊥ C_T, i.e. x_1 = z = 0.
* (B, C): B_T ∩ C_T = Ce_1 is the cap; there is one block (spanned by e_2 and c) iff g = ⟨e_2|c⟩ > 0, none iff g = 0.
As |x_1|² = −g x̄_2 z, x_1 = 0 iff g x_2 z = 0 iff some pair has eight blocks. It remains to exclude x_1 = 0. Apply
Lemma 3.68 to A and X ∈ {B, C}:
* (T1): E = 0 on ψ and on the trine planes (F = 3/2 there), and T is E-invariant. S_A = Cψ ⊕ (the A-lines of the
  planes) ⊕ Cl, so Eg = ⟨l|g⟩El for g ∈ S_A: (T1) with h = El = E_Tl.
* (T2): Π_AΠ_XΠ_A is 1 on ψ, 1/4 on the A-lines of the planes (lines at 60°), and maps l to ⟨l|X_T|l⟩l. So (T2)
  holds with ν = ν_X := ‖X_Tl‖².
* (T3): on T, E_T = ll† + B_T + C_T − 3/2, so 2X_TE_Tl = X_Tl + 2X_TY_Tl for {X, Y} = {B, C}; (T3) for X holds iff
  X_TY_Tl = 0. Now B_TC_Tl = x_1e_1 + g z e_2 and C_TB_Tl = x_1e_1 + g x_2 c.
If x_1 = 0, then g x̄_2 z = 0: for g = 0 both vanish, for z = 0 take X = B, for x_2 = 0 take X = C. Lemma 3.68
(|A| = 10, |X| = 11) then gives l ∈ S_A ∩ S_X with l ⊥ ψ, contradicting Corollary 3.56(4). So x_1 ≠ 0, and g, x_2, z
≠ 0. Rephase l so that x_1 > 0, and e_2, e_3, c by a common phase so that x_2 > 0 (this keeps g, h ≥ 0); then
z = −x_1²/(g x_2) < 0 and h x_3 = z − g x_2 is real. Finally, with nine blocks the dimension counts of
Lemma 3.69(a) leave no A-sector, a one-dimensional B-sector (C-sector) for (A, B) (for (A, C)) and no joint complement,
and for (B, C) the cap Cq and no sectors. ∎

The nine-block case without common trine planes contains every blow-up of Proposition 3.67 (there q = e ⊥ S_A, so
⟨q|l⟩ = 0 for every l ∈ S_A, and by the theorem there are no common trine planes), so it cannot be closed without
settling dimension 19. `verify_T.py` (part 2) checks
the tail formulas, (T1)–(T3) and the block, cap and sector counts on the projector model Cψ ⊕ eight trines ⊕ C³ with
random complex tails in all four sub-cases (100 each, errors ≤ 10⁻¹⁵): in (i-gen) all pairs have nine blocks, and
g = 0, x_1 = z = 0, x_1 = x_2 = 0 give eight blocks in (B, C), (A, C), (A, B) respectively.

**Theorem 3.71 ((10,10,11) and (10,10,10) in dimension 20).** A realization with contexts (10,10,11) in dimension 20
and all probabilities positive (A_1, A_2 the 10-event contexts, C the third) has no eight common trine planes, and
every pair has exactly nine blocks: (A_1, A_2) nine blocks and a one-dimensional joint complement J, (A_i, C) nine
blocks and a one-dimensional C-sector. A realization with contexts (10,10,10) in dimension 20 also has no eight common
trine planes, and every pair has nine blocks.

*Proof.* By Corollary 3.56(3) all three intersections are Cψ. For (A_1, A_2) with b blocks, 2b + 2(9 − b) + dim J = 19,
so dim J = 1. For (A_i, C), the sectors have dimensions 9 − b and 10 − b and 2b + (9 − b) + (10 − b) = 19, so there is
no joint complement. Theorem 3.53(a) gives b ≥ 8, and b ≤ 9; b = 8 gives eight common trine planes, as in
Lemma 3.69(c). So it suffices to exclude eight common trine planes. If they exist, their complement T in W has
dimension 3, and A_1, A_2, C restrict on T to lines Cl_1, Cl_2 and a plane C_T; the trace condition (as in
Lemma 3.69(c)) is tr(A_{1,T}A_{2,T}C_T) = ⟨l_1|l_2⟩⟨l_2|C_Tl_1⟩ = 0. (T1) and (T2) hold for A = A_1 as in Theorem 3.70,
with h = E_Tl_1 and E_T = l_1l_1† + l_2l_2† + C_T − 3/2.
* If l_1 ⊥ l_2, take X = C (11 events): 2C_TE_Tl_1 = C_Tl_1 + 2⟨l_2|l_1⟩C_Tl_2 = C_Tl_1, which is (T3).
* If ⟨l_2|C_Tl_1⟩ = 0, take X = A_2 (10 events): ⟨l_2|E_Tl_1⟩ = ⟨l_2|l_1⟩/2 + ⟨l_2|C_Tl_1⟩, so
  2P_{l_2}E_Tl_1 = ⟨l_2|l_1⟩l_2 = P_{l_2}l_1, which is (T3).
In both cases Lemma 3.68 gives l_1 ∈ S_{A_1} ∩ S_X with l_1 ⊥ ψ, contradicting Corollary 3.56(3).
For (10,10,10) in dimension 20 the tail consists of three lines Cl_1, Cl_2, Cl_3 in T with
⟨l_1|l_2⟩⟨l_2|l_3⟩⟨l_3|l_1⟩ = 0, so l_i ⊥ l_j for some i ≠ j. Let k be the third index; with A = A_i and X = A_k,
⟨l_k|E_Tl_i⟩ = ⟨l_k|l_i⟩/2 + ⟨l_k|l_j⟩⟨l_j|l_i⟩ = ⟨l_k|l_i⟩/2, so 2P_{l_k}E_Tl_i = P_{l_k}l_i, and the same
contradiction follows. ∎

Splitting a C-event of a dimension-19 realization (Corollary 3.64) gives a (10,10,11) realization in dimension 20 of the
remaining kind: nine blocks in every pair, and the new direction e spans J and lies in S_C, so it is the C-sector of
both (A_1, C) and (A_2, C). `verify_T.py` (part 3) checks the (T3) computations on 300 random complex tails of each kind
(errors ≤ 3·10⁻¹⁵). No test realization has these partitions in dimension 20.

## 7. Which pairs extend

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

## 8. Smaller facts and routes that do not close

**Proposition 3.72 (3-path coupling and the cubic identity).** In any realization, in any dimension, let
δ_x = 1/9 − c_x.
(a) For events x ≠ x′ of one context X, with Y and Z the other contexts, put T_xx′ = ⟨g_x|Π_YΠ_Z + Π_ZΠ_Y|g_x′⟩, the
    sum over the paths x–y–z–x′ and x–z–y–x′ (y ∈ Y, z ∈ Z) of the products of overlaps. Then
    T_xx′ = ⟨Eg_x|Eg_x′⟩ + (9/4)s_xs_x′, hence |T_xx′ − (9/4)s_xs_x′| ≤ (9/4)√(δ_xδ_x′).
(b) If no such path joins x and x′, then c_x + c_x′ ≤ 1/9.
(c) Let G = I + Y be the Gram matrix of all events and s = (s_x). Then
    M := (⟨Eg_x|Eg_y⟩)_{x,y} = I/4 − (3/4)Y + Y³ − (9/4)ss^T   (no Y² term).
    Its diagonal is (9/4)δ_x (Lemma 1.1), and its 2 × 2 minors on one context are (a). For events a, b of different
    contexts with Y_ab = (Y³)_ab = 0 (non-adjacent, no walk of length 3), c_a + c_b ≤ 1/9.

*Proof.* With EP = PE = 0 and F = E + 3/2 + (3/2)P, (F − 1)(F − 2) = E² − 1/4 + (9/4)P. For g, g′ ∈ S_X,
(F − 1)g = (Π_Y + Π_Z)g, so ⟨g|(F − 1)(F − 2)|g′⟩ = ⟨g|(Π_Y + Π_Z)² − (Π_Y + Π_Z)|g′⟩ = ⟨g|Π_YΠ_Z + Π_ZΠ_Y|g′⟩. For
g = g_x, g′ = g_x′ this gives T_xx′ = ⟨Eg_x|Eg_x′⟩ − ⟨g_x|g_x′⟩/4 + (9/4)s_xs_x′ with ⟨g_x|g_x′⟩ = 0, and Cauchy–Schwarz
with ‖Eg‖² = (1 − 9c)/4 = (9/4)δ (Lemma 1.1) gives (a). In (b), T_xx′ = 0, so c_xc_x′ ≤ δ_xδ_x′, i.e. c_x + c_x′ ≤ 1/9.
(c) Fψ = 3ψ gives E = (F − 3/2)(1 − P) and E² = (F − 3/2)² − (9/4)P. With V the matrix whose columns are the g_x,
V†F^kV = G^{k+1} and V†PV = ss^T, so M = p(G) − (9/4)ss^T with p(t) = t(t − 3/2)², and p(1 + y) = y³ − (3/4)y + 1/4.
(Y³)_xx = 0 by triangle-freeness. Within X, Y_xx′ = 0 and (Y³)_xx′ = T_xx′ (a walk x–w–w′–x′ has w, w′ in the two other
contexts). For a, b as stated, M_ab = −(9/4)s_as_b, and M ≥ 0 gives (81/16)c_ac_b ≤ (81/16)δ_aδ_b, i.e.
c_a + c_b ≤ 1/9. ∎

(b) also follows from the contraction argument of Propositions 3.13–3.14: merging x and x′ creates no triangle, and
Lemma 1.1 applies to the merged event of probability c_x + c_x′. The new content is the quantitative form (a), whose
error is of order δ, not √δ. M ≥ 0 carries no information beyond G ≥ 0: Gs = 3s and the spectrum of G lies
in [0, 3], so M = p(G)(1 − ss^T/3) is positive semidefinite for every realization; all its information is in the zero
pattern of Y and Y³. The same holds for every cubic f without y² term that is ≥ 0 on [−1, 2] ⊇ spec Y: the matrix
f(Y) − (f(2)/3)ss^T is positive semidefinite, with diagonal f(0) − (f(2)/3)c_x. Such cubics form a cone with extreme
rays f_r = (y − r)²(y + 2r) = y³ − 3r²y + 2r³, r ∈ [1/2, 2], and (2 − y)(1 + y)² (an extreme member has a double root in
[−1, 2] or vanishes at both ends, and its roots sum to 0). M is f_{1/2}; for f_r the diagonal is 2r³ − κ_rc_x with
κ_r = (2 − r)²(2 + 2r)/3, which vanishes at rigid events only for r = 1/2, and a pair a, b as in (c) gets
c_a + c_b ≤ 2r³/κ_r = 3r³/((2 − r)²(1 + r)). This bound increases with r, so M gives the strongest one, 1/9.
`search/minimality_work/round3/verify-d20/verify_P1M.py` checks (a) on 21 test realizations (attained by some pairs of
H33 and of its blow-ups and splits, strict with margin at least 0.009 on the certified examples) and (c) to 2·10⁻¹⁵;
pairs as in (c) occur only in the degenerate realizations with an event of probability 0, and satisfy the bound.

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
* **Spectral moments** (Σf = n − 3 and Σf(f − 3/2)² = (n − 27)/4 on ψ^⊥; the second is equivalent to
  Σf(f − 1)(f − 2) = 6 Re tr(A′B′C′) = −6) admit the spectrum {1, 2, 2, (3/2)^16} for n = 32, d = 20, so they alone
  exclude nothing.
* **The sub-case (i-gen) of Theorem 3.70.** In the coordinates of Lemma 3.69(d), with v_1 = B_Tl, v_2 = 2B_TE_Tl,
  ν_B = ‖v_1‖² (and likewise for C), Δ_X = ‖v_2‖² − ν_X and h = E_Tl, the following hold and close nothing:
  x_1² ≤ 1/8 (Theorem 3.53(a) for (B, C), whose only non-trine block is span(e_2, c), gives 2x_1² ≤ g(1 − g));
  Δ_B = 4x_1² + 4g²z², Δ_C = 4x_1² + 4g²x_2², and ‖v_2‖ ≤ 2‖h‖ = 1; the tail component of every B-event is real up to
  one phase, and 1 − 9c_b = α² + β² + 2εαβ for its coordinates α, β along v_1/‖v_1‖ and the unit vector of the
  B-sector of (A, B), with ε = 4x_1ν_B/x_2 ≤ 1; f_X(a) ≤ (2c_a + Δ_X(1 − 9c_a))/(6c_a + Δ_X(1 − 9c_a)) for a ∈ A
  and X ∈ {B, C}; and 3c_a(2 − 3f_B(a) − 3f_C(a)) = |λ_a|²(ν_B + ν_C − 4‖Q_ah‖²), with Q_a the projector onto
  span{g_y : y ∈ N_B(a) ∪ N_C(a)}, so f_B(a) + f_C(a) ≤ 2/3 when ν_B + ν_C ≥ 1. Proofs:
  `search/minimality_work/round2/d20/NOTES.md` (entry 8) and the referee's re-derivation in
  `search/minimality_work/round3/verify-d20/VERDICTS.md`; `verify_P1M.py` checks them on 20000 random tails and
  `verify_D8.py` the last identity on the realizations with a one-line E-image.
