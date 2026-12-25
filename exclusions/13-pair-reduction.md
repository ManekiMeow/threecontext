# Two contexts at a time: the pair reduction and the pair-intersection bound

Full proofs for [RESULTS.md](../RESULTS.md) §3.10.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).

**Statements:** Proposition 3.52, Theorem 3.53, Lemma 3.54, Theorem 3.55, Corollary 3.56, Lemma 3.59, Theorem 3.60,
Proposition 3.61, Corollary 3.62, Lemma 3.63, Corollary 3.64, Lemma 3.65, Corollary 3.66, Proposition 3.67, Lemma 3.68,
Lemma 3.69, Theorem 3.70, Theorem 3.71, Lemma 3.73, Lemma 3.74, Proposition 3.75, Theorem 3.76, Theorem 3.77,
Proposition 3.78, Proposition 3.79, Theorem 3.80, Theorem 3.81, Proposition 3.82, Proposition 3.83, Proposition 3.84,
Corollary 3.85, Proposition 3.86, Proposition 3.87, Theorem 3.88, Proposition 3.57, Conjecture 3.58, Proposition 3.72.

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
* `search/minimality_work/round3/twoten/` (`sector_check.py`, `zbound_check.py`, `trine_check.py`, `kyfan_check.py`,
  `nbhd_check.py`, `small_facts_check.py`, `final_checks.py`; Lemmas 3.73–3.74, Theorems 3.76–3.77, Proposition 3.82)
* `search/minimality_work/round4/rank1/` (`check_rank1.py`, `check_gp8.py`, `synth7.py`; Lemma 3.74 to
  Proposition 3.78), `search/minimality_work/round4/aligned/` (`check1.py`, `check2.py`, `neariso.py`;
  Propositions 3.79–3.81), `search/minimality_work/round4/dim19/` (`check_blocks.py`, `check_deg1.py`, `check_hall19.py`,
  `check_global.py`; Lemma 3.73(d), Propositions 3.82–3.83, Section 9)
* the referee checks of Section 7: `search/minimality_work/round4/verify-twoten/` (`ref_checks.py`, `ref_nt_model.py`,
  `ref_tail.py`, `ref_fk.py`), `verify-rank1/` (`verify_rank1.py`, `verify_rowcol_general.py`, `verify_char.py`,
  `verify_synth.py`), `verify-aligned/` (`v_gen3path.py`, `v_synth.py`, `v_s18.py`, `v_s3.py`, `v_boundary.py`,
  `v_al3u3.py`, `v_neariso.py`) and `verify-dim19/` (`ref_blocks.py`, `ref_deg1.py`, `ref_deg1E_exact.py`, `ref_hall.py`,
  `ref_global.py`, `ref_global_synth.py`), each with its `VERDICTS.md`
* `search/minimality_work/round5/seven/` (`synth_bc.py`, `check_bc.py`, `check_rowid.py`; Proposition 3.84 and
  the identity for Π_ZE + EΠ_Z in Section 9), `search/minimality_work/round5/eightplanes/` (`check_tail.py`,
  `check_degphi.py`, `check_local.py`; Proposition 3.86), `search/minimality_work/round5/aligned2/` (`check_mix.py`,
  `check_pair.py`, `count_mix.py`, `count_mix2.py`, `check_m7.py`, with logs; Proposition 3.87 and Theorem 3.88)
* the referee checks of these results: `search/minimality_work/round5/verify-seven/` (`ref_synth.py`, `ref_check.py`,
  `ref_rowid.py`, `ref_comb.py`, `ref_half8.py`, `ref_r19.py`), `verify-eightplanes/` (`ref_synth.py`,
  `ref_events.py`, `ref_algebra.py`) and `verify-aligned2/` (`vcheck.py`, `vgenuine.py`), each with its `VERDICTS.md`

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
too: the 10-event context of (10,11,29) has all u_a in [0.064, 0.136], next to an 11-event context. Section 7 splits
the nine-block regime by the rank of Ω, the number of common trine planes and σ, and closes some of the pieces.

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

## 7. Sub-cases of the nine-block regime

By Corollary 3.62, in the four open partitions every pair (A, Y) with |A| = 10 has S_A ∩ S_Y = Cψ, exactly nine
blocks and no A-sector. This section splits that regime by the rank r of Ω = 4EΠ_AE (Lemma 3.59), by the number of
common trine planes and by σ_AY, and closes some of the pieces:
* a 10-event context of (10,10,10), (10,10,11) or (10,10,12) never has eight common trine planes (Theorem 3.76);
* the sector vectors of (10,10,11) are correlated with the (A, B) blocks (Theorem 3.77);
* rank one forces the seven-plane normal form of Proposition 3.78;
* an aligned pair (σ_AY = 0) obeys a strict positivity (Theorem 3.80) and is excluded near the isoclinic configuration
  (Theorem 3.81);
* a 10-event context has at most one event with a single neighbour in another context (Proposition 3.83);
* in the seven-plane case of (10,10,x) the other two contexts have eight principal cosines 1/2, and some event of one
  of them has at least four neighbours in the other (Proposition 3.84, Corollary 3.85);
* the tail of the remaining eight-plane case of (10,11,11) is explicit (Proposition 3.86);
* an aligned pair whose principal cosines are all 1/3 or 2/3 is excluded if |Z| = 10, and for some multiplicities if
  |Z| is 11 or 12 (Proposition 3.87, Theorem 3.88).

As in Section 5 all events have positive probability. A is a context with 10 events unless said otherwise, Y and Z
are the other two, X′ = S_X ⊖ ψ (also its projector), W = ψ^⊥ and u_x = 1 − 9c_x = 4‖Eg_x‖² (Lemma 1.1). N_X(w),
f_X(w) and twins are as in Section 6, D_X is the graph of step 5 of Lemma 3.68 (a ~ a′ iff N_X(a) ∩ N_X(a′) = ∅), and
for a subset N of a context, m(N) = Σ_{x∈N} c_x. The proofs come from `search/minimality_work/round3/twoten/`,
`search/minimality_work/round4/rank1/`, `aligned/`, `dim19/` and `search/minimality_work/round5/seven/`,
`eightplanes/`, `aligned2/`. The referee reports are `search/minimality_work/round4/verify-*/VERDICTS.md` and
`search/minimality_work/round5/verify-*/VERDICTS.md`, which also list the corrections applied below.

**Lemma 3.73 (sectors and the block form of Lemma 1.1).** Let X ≠ Y be contexts of any sizes, Z the third, and
Q_Y^X = S_Y ∩ S_X^⊥ the Y-sector of the pair (X, Y).
(a) For q ∈ Q_Y^X, Eq = Π_Zq − q/2. Hence ⟨Eq′|Eq⟩ = ⟨q′|q⟩/4 for q, q′ ∈ Q_Y^X, and ⟨q|Eg_z⟩ = ⟨q|g_z⟩/2 for z ∈ Z.
(b) ‖P_Qg_z‖² = 4‖P_QEg_z‖² ≤ u_z for every z ∈ Z, where Q = Q_Y^X.
(c) Let V = Q_Y^X + Q_Y^Z ⊆ S_Y, and let (a_i, b_i) be the principal pairs of (Q_Y^X, Q_Y^Z) with cosine
    c_i = ⟨a_i|b_i⟩ ∈ (0, 1) (unit vectors a_i ∈ Q_Y^X, b_i ∈ Q_Y^Z, phases chosen, the planes span(a_i, b_i) pairwise
    orthogonal). Put t_i = c_i Re⟨a_i|Π_ZΠ_X|b_i⟩/(1 − c_i²), which is Re(⟨b|a⟩⟨a|Π_ZΠ_X|b⟩)/(1 − |⟨a|b⟩|²) for
    (a, b) = (a_i, b_i) in any phases. Then 4 tr(P_VE²) = dim V − 8Σ_i t_i ≤ |Y| − 9, and t_i ≤ 1/8 for every i.
(d) Let (k_j, p_j, m_j) be the blocks of the pair (Y, Z) (p_j, m_j the unit eigenvectors of Y′ + Z′ for 1 ± k_j), and
    for x ∈ X put w_x = g_x − s_xψ. Then
    u_x = Σ_j ((2k_j + 1)²|⟨p_j|g_x⟩|² + (2k_j − 1)²|⟨m_j|g_x⟩|²) + ‖P_sec w_x‖² + 9‖P_cap w_x‖² + ‖P_0 w_x‖²,
    with P_sec, P_cap, P_0 the projectors onto the two sectors of (Y, Z), onto Y′ ∩ Z′ and onto W ⊖ (Y′ + Z′). So u_x is
    at least the block sum, and in a realization of dimension 19 it equals the block sum for every event.

*Proof.* (a) Pq = 0, Π_Xq = 0 and Π_Yq = q, so Eq = q + Π_Zq − 3q/2. Then
⟨Eq′|Eq⟩ = ⟨q′|Π_Z|q⟩ − ⟨q′|Π_Z|q⟩/2 − ⟨q′|Π_Z|q⟩/2 + ⟨q′|q⟩/4 = ⟨q′|q⟩/4, and ⟨q|Eg_z⟩ = ⟨Eq|g_z⟩ = ⟨q|g_z⟩/2.
(b) For an orthonormal basis (q_i) of Q, (a) gives ‖P_Qg_z‖² = Σ_i|⟨q_i|g_z⟩|² = 4Σ_i|⟨q_i|Eg_z⟩|² ≤ 4‖Eg_z‖² = u_z.
(c) By (a) for the pairs (X, Y) and (Z, Y), Ea = Π_Za − a/2 and Eb = Π_Xb − b/2 for a ∈ Q_Y^X, b ∈ Q_Y^Z. For a
principal pair (a, b) with cosine c, Π_Zb = 0 and Π_Xa = 0, so ⟨Ea|Eb⟩ = ⟨a|Π_ZΠ_X|b⟩ + c/4. With
G = [[1, c], [c, 1]] the Gram matrix of (a, b) and M the Gram matrix of (Ea, Eb) (diagonal 1/4 by (a)),
tr(P_{span(a,b)}E²) = tr(G⁻¹M) = (1/2 − 2c Re⟨a|Π_ZΠ_X|b⟩ − c²/2)/(1 − c²), i.e. 4 tr = 2 − 8t. Vectors of
Q_Y^X ∩ Q_Y^Z (Ev = −v/2) and vectors of one subspace orthogonal to the other contribute 1 each by (a), and the trace
adds over the orthogonal decomposition of V. This gives 4 tr(P_VE²) = dim V − 8Σt_i. As P_V ≤ Π_Y and E² ≥ 0,
4 tr(P_VE²) ≤ 4 tr(Π_YE²) = Σ_{y∈Y} u_y = |Y| − 9. Finally the compression of 4E² to span(a_i, b_i) is positive
semidefinite with ⟨a_i|4E²|a_i⟩ = 1, so its trace 2 − 8t_i is at least 1.
(d) For g_x ∈ S_X, Eg_x = (Π_Y + Π_Z − 1/2)g_x − (3/2)s_xψ, and (Π_Y + Π_Z − 1/2)ψ = (3/2)ψ, so
Eg_x = (Π_Y + Π_Z − 1/2)w_x = (Y′ + Z′ − 1/2)w_x. On W, Y′ + Z′ is 1 ± k_j on p_j, m_j, 1 on the sectors, 2 on the cap
and 0 on W ⊖ (Y′ + Z′); as p_j, m_j ⊥ ψ, ⟨p_j|w_x⟩ = ⟨p_j|g_x⟩. This gives the formula. In dimension 19 the partition
is (10,10,10) (Theorem 1.6 and Corollary 1.5, as in step 1 of Proposition 3.67), Y′ ∩ Z′ = 0 (Corollary 3.56(3)) and
dim Y′ + dim Z′ = 18 = dim W, so there is no cap and no joint complement; Corollary 3.62, applied with Y and with Z as
the 10-event context, excludes both sectors. ∎

Summed over a 10-event context X, (d) reads 4 tr(X′E²) = 1. Checks: `search/minimality_work/round3/twoten/sector_check.py`
and `zbound_check.py`, and the referee's `search/minimality_work/round4/verify-twoten/ref_checks.py` (sector) on 21 test
realizations: (a) to 4·10⁻¹⁵, (c) to 1.3·10⁻¹³ (in (10,11,29) with Y the 29-event context, dim V = 28,
4 tr(P_VE²) = 20 = |Y| − 9 and max t_i = 0.1207); (b) is an equality in H33 and its blow-ups and splits, with slack
0.025–0.08 on the certified examples. (d): `search/minimality_work/round4/dim19/check_blocks.py` and the referee's
`search/minimality_work/round4/verify-dim19/ref_blocks.py` (7.2·10⁻¹⁵).

A **common trine plane** is a plane T that reduces Π_A, Π_Y and Π_Z, on which the three act as the projectors onto
three lines at 60° to each other (as in Lemma 3.69(c)).

**Lemma 3.74 (common trine planes).**
(a) Every common trine plane T is orthogonal to ψ, and F = 3/2, E = 0 on T. Conversely, if u ∈ S_A and v ∈ S_Y are
    unit vectors orthogonal to ψ with Π_Yu = v/2 and Π_Av = u/2, and w = u − v lies in S_Z with S_Z ⊖ Cw ⊥ span(u, v),
    then span(u, v) is a common trine plane; in particular Eu = Ev = Ew = 0.
(b) Let |A| = 10, r the rank of E on S_A (the rank of Ω), U = ker E ∩ A′ (dimension 9 − r) and L = A′ ⊖ U. For
    u ∈ U put p_u = (Π_Y − Π_Z)u. Then (Π_Y + Π_Z)u = u/2, (Π_Y + Π_Z)p_u = (3/2)p_u, ⟨p_u′|p_u⟩ = (3/4)⟨u′|u⟩,
    p_u ⊥ U, p_u ⊥ ψ, and
    Π_Yu = u/4 + p_u/2,  Π_Zu = u/4 − p_u/2,  Π_Yp_u = (3/8)u + (3/4)p_u,  Π_Zp_u = −(3/8)u + (3/4)p_u;
    in particular ⟨u′|Π_Y|u⟩ = ⟨u′|Π_Z|u⟩ = ⟨u′|u⟩/4 for u, u′ ∈ U.
(c) Let U_0 = {u ∈ U : Π_Ap_u = 0} and n_t = dim U_0. Then 9 − 2r ≤ n_t ≤ 9 − r. For an orthonormal basis
    u_1, …, u_{n_t} of U_0 the planes span(u_k, p_{u_k}) are pairwise orthogonal common trine planes, and every common
    trine plane meets S_A in a line of U_0. So n_t is the largest number of pairwise orthogonal common trine planes, the
    **number of common trine planes** of A. Eight of them force r = 1, and r = 1 gives n_t ∈ {7, 8}.
(d) (Triple identity.) tr(P_LΠ_YΠ_Z) = (1 − r)/8. If r = 1 and L = Cl, then ⟨l|Π_YΠ_Z|l⟩ = 0, i.e. Π_Yl ⊥ Π_Zl, and
    with ν_X = ‖Π_Xl‖²: ν_Y + ν_Z ≤ 1, with equality iff El = l/2, and ⟨l|El⟩ = ν_Y + ν_Z − 1/2.

*Proof.* (a) P_T commutes with the three projectors, so P_Tψ ∈ S_A ∩ S_Y ∩ T = 0 (on T, Π_A and Π_Y project onto
different lines). The Bloch vectors n_A, n_Y, n_Z of the three lines satisfy n_i·n_j = 2·(1/4) − 1 = −1/2, so their
sum has squared length 3 − 3 = 0, and F = Σ_i(1 + n_i·σ)/2 = 3/2 on T. As T ⊥ ψ, E = F − 3/2 = 0 there. Conversely,
⟨v|u⟩ = ⟨v|Π_Yu⟩ = ⟨v|v⟩/2 = 1/2, so ‖w‖ = 1, ⟨w|u⟩ = 1/2 and ⟨w|v⟩ = −1/2, and Π_Zu = w/2, Π_Zv = −w/2. So span(u, v)
is invariant under Π_A, Π_Y, Π_Z, which act on it as the projectors onto Cu, Cv, Cw, with overlaps of modulus 1/2.
(b) Eu = 0 and u ∈ A′ give (Π_Y + Π_Z)u = u/2. The operators S = Π_Y + Π_Z − 1 and D = Π_Y − Π_Z satisfy
S² + D² = 1 and SD = −DS. Su = −u/2, so Sp_u = SDu = −DSu = p_u/2, and ⟨p_u′|p_u⟩ = ⟨u′|D²|u⟩ = ⟨u′|1 − S²|u⟩
= (3/4)⟨u′|u⟩. p_u lies in the eigenspace of S for 1/2, U in that for −1/2 and ψ in that for 1, so p_u ⊥ U, ψ. The
four formulas follow from Π_Y = (1 + S + D)/2, Π_Z = (1 + S − D)/2 and Dp_u = D²u = (3/4)u.
(c) For u ∈ U, Π_Ap_u is orthogonal to ψ and to U (⟨u′|Π_Ap_u⟩ = ⟨u′|p_u⟩ = 0), so it lies in L, and U_0 is the kernel
of the linear map u ↦ Π_Ap_u from U (dimension 9 − r) to L (dimension r). For a unit u ∈ U_0 the plane span(u, p_u)
is invariant under Π_A (Π_Ap_u = 0) and, by (b), under Π_Y and Π_Z; in the orthonormal basis (u, (2/√3)p_u) the three
are the projectors onto (1, 0), (1/2, √3/2) and (1/2, −√3/2). For orthonormal u_k, u_l ∈ U_0, ⟨u_k|p_{u_l}⟩ = 0 and
⟨p_{u_k}|p_{u_l}⟩ = 0, so the planes are orthogonal. Conversely, let T be a common trine plane and Cu = T ∩ S_A. By
(a), u ⊥ ψ and Eu = 0, so u ∈ U; p_u ∈ T (T is invariant) and p_u ⊥ u, so p_u spans the line of T that Π_A kills, and
u ∈ U_0. Orthogonal common trine planes have orthogonal A-lines, which gives the maximality. With eight of them E
vanishes on ψ and on eight orthonormal vectors of A′, so r ≤ 1, and r ≥ 1 since tr Ω = 1 (Lemma 3.59).
(d) Triangle-freeness gives tr(Π_AΠ_YΠ_Z) = Σ_{a,y,z}⟨g_a|g_y⟩⟨g_y|g_z⟩⟨g_z|g_a⟩ = 0. Split Π_A = P + P_U + P_L:
⟨ψ|Π_YΠ_Z|ψ⟩ = 1, and by (b) ⟨u|Π_YΠ_Z|u⟩ = ⟨Π_Yu|Π_Zu⟩ = 1/16 − (1/4)(3/4) = −1/8 for a unit u ∈ U. So
0 = 1 − (9 − r)/8 + tr(P_LΠ_YΠ_Z). For r = 1 this is ⟨Π_Yl|Π_Zl⟩ = 0. The orthogonal vectors Π_Yl, Π_Zl satisfy
⟨Π_Xl|l⟩ = ν_X, so Bessel's inequality gives ν_Y + ν_Z ≤ 1, with equality iff l = Π_Yl + Π_Zl. Since l ⊥ ψ and
l ∈ S_A, El = (Π_Y + Π_Z)l − l/2, which gives the equality case and ⟨l|El⟩. ∎

Checks: `search/minimality_work/round3/twoten/trine_check.py` and `ref_checks.py` (trine; ‖Eu‖, ‖Ev‖, ‖Ew‖ ≤ 2·10⁻¹⁵);
(b)–(d) in `search/minimality_work/round4/rank1/check_rank1.py` on all 10-event contexts of the 22 test realizations of
`round3/verify-d20/rlz.py` (errors ≤ 10⁻¹⁴) and in the referee's `search/minimality_work/round4/verify-rank1/verify_rank1.py`
(≤ 7.7·10⁻¹⁵).

**Proposition 3.75 (rank-one calculus).** Let |A| = 10 and r = 1, L = Cl, U = A′ ⊖ Cl and h = El. For X ∈ {Y, Z} let
X^c be the other context and put ν_X = ‖Π_Xl‖², κ_X = P_U(Π_X − Π_{X^c})l, v_1 = Π_Xl, w_X = 2Π_XΠ_{X^c}l, v_2 = 2Π_Xh
and φ_x = ⟨v_2|g_x⟩ for x ∈ X. Then Eg = ⟨l|g⟩h for g ∈ S_A, ‖h‖ = 1/2, and λ_a = ⟨l|g_a⟩ satisfies |λ_a|² = u_a and
Σ_a s_aλ_a = 0 (this is (T1) of Lemma 3.68). Moreover:
(a) P_UΠ_Xl = κ_X/2, κ_{X^c} = −κ_X, and Π_AΠ_XΠ_A = P + P_U/4 + ν_X ll† + (κ_Xl† + lκ_X†)/2. Also v_2 = v_1 + w_X with
    w_X ⊥ v_1, ‖v_2‖² = ν_X + ‖w_X‖², and Π_Av_2 = ν_Xl + κ_X.
(b) (Edges.) ⟨g_a|g_x⟩ = 3s_as_x + λ̄_aφ_x for every edge a ~ x with x ∈ X.
(c) (Rows.) 3c_a(1 − 3f_X(a)) = |λ_a|²(ν_X − Σ_{x∈N_X(a)}|φ_x|²) + λ̄_a⟨κ_X|g_a⟩ for a ∈ A.
(d) (Columns.) 3c_x(1 − 3f_A(x)) = φ̄_x⟨v_1|g_x⟩ − |φ_x|²Σ_{a∈N_A(x)}|λ_a|² for x ∈ X.
(e) (Reality.) λ̄_a⟨κ_X|g_a⟩ and ⟨w_X|g_x⟩⟨g_x|v_1⟩ are real.
(f) (Gram.) If a ≠ a′ have no common X-neighbour, then
    (3/4)s_as_a′ + (ν_X − 1/4)λ̄_aλ_a′ + (⟨g_a|κ_X⟩λ_a′ + λ̄_a⟨κ_X|g_a′⟩)/2 = 0.
(g) (Eight or seven planes.) The following are equivalent: n_t = 8; κ_Y = 0; κ_Z = 0; l is an eigenvector of
    Π_AΠ_YΠ_A; 1/2 is a principal cosine of (A′, Y′) of multiplicity at least 8. Then the multiplicity is 9 if
    ν_Y = 1/4 and 8 otherwise, and (T2) of Lemma 3.68 holds for X = Y and X = Z with ν = ν_X. If n_t = 7, then
    U = U_0 ⊕ Cm for a unit vector m, κ_Y = k_Ym with k_Y = ⟨p_m|l⟩ ≠ 0, and the principal cosines of (A′, Y′) are 1/2
    (seven times) and κ_8, κ_9, where κ_8², κ_9² are the eigenvalues of [[ν_Y, k̄_Y/2], [k_Y/2, 1/4]]; neither is 1/2.

*Proof.* E vanishes on ψ and on U, so Eg = ⟨l|g⟩El for g ∈ S_A, and step 1 of the proof of Lemma 3.68 (which uses only
(T1) and Lemma 1.1) gives ‖h‖ = 1/2 and |λ_a|² = u_a; Σ_a s_aλ_a = ⟨l|ψ⟩ = 0.
(a) For u ∈ U, (Π_Y + Π_Z)u = u/2 (Lemma 3.74(b)), so ⟨u|(Π_Y + Π_Z)l⟩ = ⟨u|l⟩/2 = 0. Hence P_UΠ_Yl = −P_UΠ_Zl,
which gives the first two claims. In S_A = Cψ ⊕ U ⊕ Cl, Π_AΠ_XΠ_A is 1 on ψ (decoupled, as Π_Xψ = ψ), P_U/4 on U
(Lemma 3.74(b)) and ν_X on l, and P_UΠ_Xl = κ_X/2 couples U and l. Next h = (Π_Y + Π_Z)l − l/2, so
v_2 = Π_Xl + 2Π_XΠ_{X^c}l = v_1 + w_X, and ⟨v_1|w_X⟩ = 2⟨l|Π_XΠ_{X^c}|l⟩ = 0 by Lemma 3.74(d). Finally
Π_Av_1 = Π_AΠ_XΠ_Al = ν_Xl + κ_X/2. For Π_Aw_X: ⟨ψ|w_X⟩ = 2⟨ψ|l⟩ = 0, ⟨l|w_X⟩ = 0 by Lemma 3.74(d), and for u ∈ U
Lemma 3.74(b) gives Π_{X^c}Π_Xu = −u/8 ± p_u/4 (+ for X = Y), so ⟨u|w_X⟩ = 2⟨Π_{X^c}Π_Xu|l⟩ = ±⟨p_u|l⟩/2
= ±⟨u|(Π_Y − Π_Z)l⟩/2 = ⟨u|κ_X⟩/2. So Π_Aw_X = κ_X/2 and Π_Av_2 = ν_Xl + κ_X.
(b) Step 1 of Lemma 3.54 gives ⟨g_a|g_x⟩ = 3s_as_x + 2⟨Eg_a|g_x⟩, and 2⟨Eg_a|g_x⟩ = 2λ̄_a⟨h|Π_Xg_x⟩ = λ̄_aφ_x.
(c) As in step 3 of Lemma 3.68, with N = N_X(a) and Σ_1 = Σ_{x∈N}s_xφ_x, expanding in the basis of X gives
s_a = 3s_af_X(a) + λ̄_aΣ_1 and ⟨v_2|g_a⟩ = 3s_aΣ_1 + λ_aΣ_{x∈N}|φ_x|², while ⟨v_2|g_a⟩ = ⟨Π_Av_2|g_a⟩
= ν_Xλ_a + ⟨κ_X|g_a⟩ by (a). Multiply the first identity by 3s_a and insert the second.
(d) With N = N_A(x) and Σ_2 = Σ_{a∈N}s_aλ_a, expanding in the basis of A gives s_x = 3s_xf_A(x) + φ̄_xΣ_2 and
⟨v_1|g_x⟩ = ⟨l|g_x⟩ = 3s_xΣ_2 + φ_xΣ_{a∈N}|λ_a|². Multiply the first identity by 3s_x and insert the second.
(e) In (c) and (d) everything else is real, so λ̄_a⟨κ_X|g_a⟩ and φ̄_x⟨v_1|g_x⟩ = |⟨v_1|g_x⟩|² + ⟨g_x|w_X⟩⟨v_1|g_x⟩ are
real.
(f) ⟨g_a|Π_X|g_a′⟩ = Σ_x⟨g_a|g_x⟩⟨g_x|g_a′⟩ = 0. By (a) it equals s_as_a′ + ⟨g_a|P_U|g_a′⟩/4 + ν_Xλ̄_aλ_a′
+ (⟨g_a|κ_X⟩λ_a′ + λ̄_a⟨κ_X|g_a′⟩)/2, and ⟨g_a|P_U|g_a′⟩ = −s_as_a′ − λ̄_aλ_a′ since P_U = Π_A − P − ll†.
(g) For u ∈ U, Π_Ap_u ∈ L (Lemma 3.74(c)), so Π_Ap_u = ⟨l|p_u⟩l, and ⟨p_u|l⟩ = ⟨u|(Π_Y − Π_Z)l⟩ = ⟨u|κ_Y⟩. So
U_0 = U ∩ κ_Y^⊥: n_t = 8 iff κ_Y = 0 iff κ_Z = 0; otherwise n_t = 7, U ⊖ U_0 = Cm and κ_Y = ⟨p_m|l⟩m with
⟨p_m|l⟩ ≠ 0. By (a), Π_AΠ_YΠ_Al = ν_Yl + κ_Y/2 with κ_Y ⊥ l, so l is an eigenvector iff κ_Y = 0. The squared principal
cosines of (A′, Y′) are the eigenvalues of the compression M of Π_Y to A′, and by (a)
M − 1/4 = (ν_Y − 1/4)ll† + (κ_Yl† + lκ_Y†)/2 on A′. For κ_Y = 0 this has rank at most one and vanishes iff
ν_Y = 1/4. For κ_Y ≠ 0 its matrix in the basis (l, κ_Y/‖κ_Y‖) is [[ν_Y − 1/4, ‖κ_Y‖/2], [‖κ_Y‖/2, 0]], of negative
determinant, so 1/4 has multiplicity 7; in the basis (l, m) the non-trivial block of M is [[ν_Y, k̄_Y/2], [k_Y/2, 1/4]],
and det(block − 1/4) = −|k_Y|²/4 ≠ 0. For κ_X = 0, (a) is (T2), as P_U = Π_A − P − ll†. ∎

Positivity is not used in (a)–(f). Checks: `search/minimality_work/round4/rank1/check_rank1.py` (only κ = 0 occurs in
the test set) and the referee's `verify_rank1.py`, `verify_rowcol_general.py` (a form of (c) for any rank) and
`verify_char.py` ((g) on subspace configurations with ν_Y = 1/4 and with seven planes), all in
`search/minimality_work/round4/verify-rank1/`, errors ≤ 7.7·10⁻¹⁵.

**Theorem 3.76 (eight common trine planes).**
(a) In a realization of (10,10,10), (10,10,11) or (10,10,12), in any dimension, no 10-event context has eight common
    trine planes. So a 10-event context of these partitions with r = 1 has exactly seven.
(b) Let A be a 10-event context of a realization of an open partition whose events span C^d, with eight common trine
    planes T_1, …, T_8 (so r = 1 and L = Cl), and R = (Cψ ⊕ T_1 ⊕ … ⊕ T_8)^⊥. Then the partition is (10,11,11), A is
    its 10-event context, and for its 11-event contexts Y, Z:
    (1) Π_YΠ_Zl ≠ 0 ≠ Π_ZΠ_Yl, 0 < ν_Y, ν_Z < 1 and ν_Y + ν_Z ≤ 1;
    (2) R = Cl + Y_R + Z_R with Y_R = R ∩ S_Y = span(Π_Yl, Π_YΠ_Zl) and Z_R = R ∩ S_Z = span(Π_Zl, Π_ZΠ_Yl), both
        orthogonal bases, and Π_Yl ⊥ Π_Zl;
    (3) d = 17 + dim R ∈ {20, 21, 22}, and the unit vectors ŷ_1, ŷ_2, ẑ_1, ẑ_2 along the vectors of (2), suitably
        rephased, satisfy ⟨ŷ_1|l⟩ = √ν_Y, ⟨ẑ_1|l⟩ = √ν_Z, ⟨ŷ_2|l⟩ = ⟨ẑ_2|l⟩ = 0, ⟨ŷ_1|ẑ_1⟩ = 0, τ_Y = ⟨ŷ_2|ẑ_1⟩ > 0
        and τ_Z = ⟨ẑ_2|ŷ_1⟩ > 0;
    (4) the R-component a_yŷ_1 + b_yŷ_2 of every Y-event has b_yā_y real, and likewise for Z.
    In dimension 20 this is exactly the sub-case (i-gen) of Theorem 3.70.
(c) Let |A| = 10, X another context of any size, and assume (T2) of Lemma 3.68 for a unit vector l ∈ A′ and a real ν.
    If D_X is connected, then ν = 1. In particular, in (b) both D_Y and D_Z are disconnected.

*Proof.* (c) This is step 6 of the proof of Lemma 3.68, which uses only (T2), positivity, Σ_a|λ_a|² = 1 and
Σ_a s_aλ_a = ⟨l|ψ⟩ = 0 for λ_a = ⟨l|g_a⟩, and that every event of A lies on a D_X-edge, which holds when D_X is
connected. In (b), (T2) holds with ν = ν_X < 1 (Proposition 3.75(g)), so D_X is disconnected.
(a), (b) Let A have eight common trine planes. By Lemma 3.74(c) and Proposition 3.75(g), r = 1, n_t = 8 and
κ_Y = κ_Z = 0, so (T1) and (T2) of Lemma 3.68 hold for (A, X), X ∈ {Y, Z}, with h = El and ν = ν_X, and (T3) reads
Π_X(2h − l) = v_2 − v_1 = w_X = 0. R reduces all three projectors, S_A ∩ R = Cl (the vectors p_{u_k} are orthogonal
to S_A), X_R = R ∩ S_X has dimension |X| − 9, and Π_Xl, Π_XΠ_{X^c}l ∈ X_R. ν_X > 0: otherwise l ⊥ S_X spans an
A-sector of (A, X), against Corollary 3.62. If |X| = 10, X_R = Cb is a line with ⟨b|l⟩ ≠ 0, and Lemma 3.74(d) gives
0 = ⟨l|Π_XΠ_{X^c}|l⟩ = ⟨l|b⟩⟨b|Π_{X^c}l⟩, so w_X = 2b⟨b|Π_{X^c}l⟩ = 0. Then (T1)–(T3) hold, and Lemma 3.68
(|X| ≤ 11) gives l ∈ S_A ∩ S_X, against S_A ∩ S_X = Cψ (Corollary 3.56(3) in (10,10,10) and (10,10,11),
Corollary 3.66(d) or the last sentence of Corollary 3.62 for the two 10-event contexts of (10,10,12)). In
(10,10,10), (10,10,11) and (10,10,12) A has a 10-event partner X, which proves (a); so the partition is (10,11,11)
with A its 10-event context. If w_X = 0 for X = Y or Z, Lemma 3.68 (|X| = 11) again gives l ∈ S_A ∩ S_X, against
Corollary 3.56(4). So w_Y ≠ 0 ≠ w_Z; ν_X < 1 as l ∉ S_X, and ν_Y + ν_Z ≤ 1 by Lemma 3.74(d). This is (1).
(2) Π_Yl and Π_YΠ_Zl are non-zero vectors of the plane Y_R, orthogonal since ⟨Π_Yl|Π_YΠ_Zl⟩ = ⟨l|Π_YΠ_Z|l⟩ = 0;
likewise for Z, and Π_Yl ⊥ Π_Zl is Lemma 3.74(d). As the events span C^d and R reduces each Π_X,
R = P_R(S_A + S_Y + S_Z) = Cl + Y_R + Z_R. (3) d = 1 + 16 + dim R, and 3 ≤ dim R ≤ 5 since l ∉ Y_R (else
l ∈ S_A ∩ S_Y). Take ŷ_1 = Π_Yl/√ν_Y, ẑ_1 = Π_Zl/√ν_Z and ŷ_2, ẑ_2 along Π_YΠ_Zl, Π_ZΠ_Yl. Then ⟨ŷ_1|l⟩ = √ν_Y,
⟨ŷ_2|l⟩ ∝ ⟨l|Π_ZΠ_Y|l⟩ = 0 and ⟨ŷ_1|ẑ_1⟩ ∝ ⟨Π_Yl|Π_Zl⟩ = 0, and likewise for Z. So
Π_YΠ_Zl = √ν_Z Π_Yẑ_1 = √ν_Z τ_Y ŷ_2, which is non-zero; the phases of ŷ_2 and ẑ_2 are free, which makes τ_Y, τ_Z > 0.
(4) is Proposition 3.75(e) with v_1 = √ν_Y ŷ_1 and w_Y = 2√ν_Z τ_Y ŷ_2. In dimension 20, dim R = 3 and Y_R ≠ Z_R
(else Π_YΠ_Zl = Π_Yl and ν_Y = ⟨l|Π_YΠ_Z|l⟩ = 0), so Y_R ∩ Z_R = Cq; in the coordinates of Lemma 3.69(d),
B_TC_Tl = x_1e_1 + g z e_2 and C_TB_Tl = x_1e_1 + g x_2 c with |x_1|² = −g x̄_2 z (proof of Theorem 3.70), so (1) holds
iff x_1 ≠ 0. ∎

A direct proof of (a) that avoids Proposition 3.75 is in `search/minimality_work/round3/twoten/NOTES.md`. Checks:
`search/minimality_work/round3/twoten/trine_check.py`; the referee's `search/minimality_work/round4/verify-twoten/ref_nt_model.py`
(200 random models with eight common trine planes, d = 20, …, 26, the operator identities of the proof to 9.7·10⁻¹⁵) and
`ref_tail.py` (the one-line-tail identities on every test realization with a one-line E-image, to 10⁻¹⁴); (b) and (c)
in `search/minimality_work/round4/rank1/check_rank1.py`, `check_gp8.py` and `verify-rank1/verify_rank1.py`. No test
realization has a D_X-edge in the setting of (c), so `check_gp8.py` is vacuous.

**Theorem 3.77 (sector correlation).** In a realization of (10,10,11) with 10-event contexts A, B and 11-event context
C, let q_A and q_B be unit vectors spanning the lines S_C ∩ S_A^⊥ and S_C ∩ S_B^⊥, and J = (S_A + S_B)^⊥. Either
q_A ∥ q_B, which happens iff S_C ∩ J ≠ 0, or
  t = Re(⟨q_B|q_A⟩⟨q_A|Π_BΠ_A|q_B⟩)/(1 − |⟨q_A|q_B⟩|²)
satisfies 0 < t ≤ 1/8, and the sum of the eight smallest of the nine numbers (κ_j − 1/2)² over the blocks of (A, B)
is at most 2t. In particular q_A is never orthogonal to q_B. In (10,10,12), with C the 12-event context and
V = (S_C ∩ S_A^⊥) + (S_C ∩ S_B^⊥) (dim(S_C ∩ J) = 2 is the analogue of q_A ∥ q_B): if dim(S_C ∩ J) = 1, the same
holds with t defined by the principal pair of V ⊖ (S_C ∩ J); if S_C ∩ J = 0, the two principal pairs of V have
t_1 + t_2 ≥ 1/8, and equality forces seven common trine planes.

*Proof.* 1. By Corollary 3.62 the pairs (A, C), (B, C) have nine blocks and no sector on the 10-event side, so P_A
maps S_C onto S_A and dim(S_C ∩ S_A^⊥) = |C| − 10, and likewise for B; (A, B) has nine blocks, no sectors and no cap.
(S_C ∩ S_A^⊥) ∩ (S_C ∩ S_B^⊥) = S_C ∩ J, so for |C| = 11, q_A ∥ q_B iff S_C ∩ J ≠ 0.
2. Let |C| = 11 and q_A ∦ q_B, V = span(q_A, q_B). Lemma 3.73(c) (Y = C, X = A, Z = B) gives 4 tr(P_VE²) = 2 − 8t,
also when ⟨q_A|q_B⟩ = 0 (then t = 0), and t ≤ 1/8. Σ_{c∈C}u_c = |C| − 9 = 2, so with S_C^0 = S_C ⊖ (Cψ ⊕ V), of
dimension 8, and Eψ = 0: 4 tr(P_{S_C^0}E²) = 8t. In particular t ≥ 0.
3. As in the proof of Lemma 3.73(d), Eg = (A′ + B′ − 1/2)g =: Tg for g ∈ S_C ⊖ ψ, so
tr(P_{S_C^0}E²) = tr(P_{S_C^0}T²). On W, T² is (κ_j − 1/2)² on m_j, (κ_j + 1/2)² on p_j and 1/4 on J, so its eight
smallest eigenvalues are the eight smallest (κ_j − 1/2)² ≤ 1/4. Ky Fan's minimum principle for the 8-dimensional
S_C^0 gives Σ_{8 smallest}(κ_j − 1/2)² ≤ tr(P_{S_C^0}T²) = 2t.
4. Suppose t = 0. Then eight κ_j equal 1/2 and S_C^0 ⊆ ker T = span{m_j : κ_j = 1/2}. If all nine κ_j are 1/2, the
block basis can be chosen freely (u ↦ u − 2Π_Bu is then an isometry of A′ onto M, and every orthonormal basis (u_j)
of A′ gives blocks), so in either case S_C^0 = span(m_1, …, m_8) for eight blocks with κ_j = 1/2. For j ≤ 8,
v_j = u_j − m_j, and every q ∈ V is orthogonal to S_C^0 ∋ m_j and to u_j (if q ⊥ S_A) or to v_j (if q ⊥ S_B); so
q_A, q_B ⊥ u_j, v_j, hence p_j ⊥ S_C = Cψ ⊕ V ⊕ S_C^0. So T_j = span(p_j, m_j) reduces Π_A, Π_B and Π_C, which act on
it as the projectors onto u_j, v_j, m_j, at 60° to each other: eight common trine planes, against Theorem 3.76(a). So
t > 0, and by its formula ⟨q_A|q_B⟩ ≠ 0.
5. (10,10,12). V has dimension 4 − dim(S_C ∩ J). If dim(S_C ∩ J) = 1, V consists of S_C ∩ J (cosine 1) and one
principal pair, 4 tr(P_VE²) = 3 − 8t against Σ_C u_c = 3, and S_C^0 has dimension 12 − 1 − 3 = 8: steps 2–4 apply
verbatim (step 4 uses only V ⊥ S_C^0 and V ⊆ S_A^⊥ + S_B^⊥, spanned by vectors orthogonal to S_A or to S_B). If
S_C ∩ J = 0, 4 tr(P_VE²) = 4 − 8(t_1 + t_2) ≤ 3, and S_C^0 has dimension 7 with 4 tr(P_{S_C^0}E²) = 8(t_1 + t_2) − 1.
At equality E = 0 on S_C^0, and step 4 with seven in place of eight gives seven common trine planes. ∎

Checks: `search/minimality_work/round3/twoten/kyfan_check.py` and the referee's `ref_checks.py` (kyfan) on 21 test
realizations and each choice of the third context: E = T on S_C ⊖ ψ to 8·10⁻¹⁵, and the trace identities and the Ky Fan
step in all 63 cases. The case q_A ∥ q_B contains every split of a dimension-19 realization (there the new direction
spans S_C ∩ J).

**Proposition 3.78 (seven common trine planes; splits).** Let |A| = 10, r = 1 and n_t = 7, with U = U_0 ⊕ Cm and
κ_Y = k_Ym as in Proposition 3.75(g), T_1, …, T_7 the common trine planes over an orthonormal basis of U_0, and
R = (Cψ ⊕ T_1 ⊕ … ⊕ T_7)^⊥.
(a) (Near-trine plane.) Put p = (Π_Y − Π_Z)m, p̂ = (2/√3)p and N = span(m, p̂) ⊆ R. Π_Y and Π_Z leave N invariant and
    act on it as the projectors onto y_N = m/2 + (√3/2)p̂ and z_N = m/2 − (√3/2)p̂ (⟨y_N|z_N⟩ = −1/2), but N does not
    reduce Π_A: l = αp̂ + l_⊥ with l_⊥ ⊥ N and α = ⟨p̂|l⟩ ≠ 0, made positive by rephasing m. Moreover
    R ∩ S_Y = Cy_N ⊕ Y_1 and R ∩ S_Z = Cz_N ⊕ Z_1 with Y_1, Z_1 ⊥ N of dimensions |Y| − 9, |Z| − 9, and if the events
    span C^d, then d = 17 + dim span(l_⊥, Y_1, Z_1).
(b) ⟨l_⊥|P_{Y_1}P_{Z_1}|l_⊥⟩ = −(3/8)α²; in particular P_{Y_1}l_⊥ ≠ 0 ≠ P_{Z_1}l_⊥.
(c) ν_X = (3/4)α² + ‖P_{X_1}l_⊥‖² for X ∈ {Y, Z}, κ_Y = (√3/2)αm = −κ_Z, and
    v_1 = (√3/2)αy_N + P_{Y_1}l_⊥,  w_Y = (√3/2)αy_N + 2P_{Y_1}P_{Z_1}l_⊥   (X = Y),
    v_1 = −(√3/2)αz_N + P_{Z_1}l_⊥,  w_Z = −(√3/2)αz_N + 2P_{Z_1}P_{Y_1}l_⊥   (X = Z).
    So w_Y ≠ 0 ≠ w_Z: (T3) of Lemma 3.68 fails for both X = Y and X = Z.
(d) (A, X) has the seven trine blocks and two blocks in R with κ_8² + κ_9² = ν_X + 1/4 and κ_8κ_9 = ‖P_{X_1}l_⊥‖/2;
    both cosines lie in (0, 1).
(e) With ζ_a = (λ_a, μ_a), μ_a = ⟨m|g_a⟩: Σ_a ζ_aζ_a† = I_2, Σ_a s_aζ_a = 0, λ_aμ̄_a is real, and on every D_X-edge
    ζ_a†H_Xζ_a′ = −(3/4)s_as_a′ with H_Y = [[ν_Y − 1/4, (√3/4)α], [(√3/4)α, 0]] and
    H_Z = [[ν_Z − 1/4, −(√3/4)α], [−(√3/4)α, 0]]. If D_X is connected, all ζ_a lie in one real plane e^{iθ}R².
(f) In (10,10,x) with Y = B the other 10-event context and Z = C: Y_1 = Cb′ with β = ⟨b′|l_⊥⟩ > 0 after rephasing,
    ⟨b′|P_{C_1}l_⊥⟩ = −(3/8)α²/β, Ey_N = (√3/2)αl and Eb′ = βl + (P_{C_1} − 1/2)b′. So E has rank two on S_B and B
    has exactly the seven common trine planes T_1, …, T_7. Moreover α² ≤ 1/3 and ν_B ≤ β.
(g) (Splits.) Splitting an event of Y or Z (Lemma 3.63), or blowing up a Y–Z edge (Proposition 3.67), leaves E on S_A,
    U, U_0 and n_t unchanged. So a 10-event context with r = 1 and seven planes in a realization of dimension 19 would
    give such contexts in (10,10,11), (10,10,12) and (10,11,11), in dimensions 20, 21 and 20. In dimension 19,
    Y_1 = Cb′, Z_1 = Cc′ and span(l_⊥, b′, c′) is two-dimensional.

*Proof.* (a) m, l ∈ R (they are orthogonal to ψ, to U_0 and to the vectors p_{u_k}, which are orthogonal to S_A), and R
reduces Π_Y, Π_Z, so p ∈ R. Lemma 3.74(b) for u = m gives Π_Ym = m/4 + (√3/4)p̂ and Π_Yp̂ = (√3/4)m + (3/4)p̂, the
projector onto y_N, and the same for Z with p̂ replaced by −p̂. ⟨p|l⟩ = ⟨m|(Π_Y − Π_Z)l⟩ = ⟨m|κ_Y⟩ = k_Y ≠ 0
(Proposition 3.75(g)), so α = (2/√3)k_Y ≠ 0. Since N is invariant under Π_Y, so is R ⊖ N, and
R ∩ S_Y = Cy_N ⊕ Y_1 with Y_1 = R ∩ S_Y ⊖ y_N ⊥ N; dim(R ∩ S_Y) = |Y| − 8 because S_Y = Cψ ⊕ (seven Y-lines) ⊕
(R ∩ S_Y). S_A ∩ R = span(l, m), so R = P_R(S_A + S_Y + S_Z) = N ⊕ span(l_⊥, Y_1, Z_1) when the events span C^d, and
d = 1 + 14 + 2 + dim span(l_⊥, Y_1, Z_1).
(b) Π_Yl = (√3/2)αy_N + P_{Y_1}l_⊥ and Π_Zl = −(√3/2)αz_N + P_{Z_1}l_⊥, since ⟨y_N|p̂⟩ = √3/2, ⟨z_N|p̂⟩ = −√3/2 and
l_⊥ ⊥ N. Lemma 3.74(d) gives 0 = ⟨Π_Yl|Π_Zl⟩ = −(3/4)α²⟨y_N|z_N⟩ + ⟨l_⊥|P_{Y_1}P_{Z_1}|l_⊥⟩ (Y_1, Z_1 ⊥ N).
(c) ν_X = ‖Π_Xl‖² from (b); v_1 = Π_Xl; Π_Yz_N = −y_N/2 and Π_Zy_N = −z_N/2 give w_Y = 2Π_YΠ_Zl and w_Z = 2Π_ZΠ_Yl as
stated (on R ⊖ N, Π_Y = P_{Y_1} and Π_Z = P_{Z_1}); κ_Y = ⟨m|(Π_Y − Π_Z)l⟩m = ⟨p|l⟩m = (√3/2)αm. The components
±(√3/2)α ≠ 0 of w_Y, w_Z along y_N, z_N are orthogonal to the rest.
(d) Outside the seven trine planes, A′ ∩ R = span(l, m), and by Proposition 3.75(g) the compression of Π_Y to it is
[[ν_Y, k_Y/2], [k_Y/2, 1/4]] with k_Y = (√3/2)α: trace ν_Y + 1/4 and determinant (ν_Y − (3/4)α²)/4 = ‖P_{Y_1}l_⊥‖²/4 > 0
by (b) and (c). A cosine 1 would give a vector λl + μm ∈ R ∩ S_Y = Cy_N ⊕ Y_1; then λ ≠ 0 and l_⊥ ∈ Y_1, and (b) would
give ⟨l_⊥|P_{Z_1}|l_⊥⟩ < 0. The same holds for Z.
(e) (λ_a, μ_a) are the coordinates of g_a along the orthonormal l, m ∈ S_A, which gives the frame identities (ψ ⊥ l, m).
Proposition 3.75(e) with κ_Y = (√3/2)αm makes λ̄_aμ_a real, and Proposition 3.75(f) with κ_X = ±(√3/2)αm is the Gram
identity. So ζ_a = e^{iθ_a}ξ_a with ξ_a real, and on a D_X-edge e^{i(θ_a′ − θ_a)}ξ_a^T H_X ξ_a′ = −(3/4)s_as_a′ ≠ 0
forces e^{i(θ_a′ − θ_a)} = ±1; along a connected D_X the phase is constant up to sign.
(f) dim Y_1 = 1, and β ≠ 0 by (b). (b) reads ⟨l_⊥|b′⟩⟨b′|P_{C_1}l_⊥⟩ = −(3/8)α². On R, Π_A is the projector onto
span(l, m), so Π_Ay_N = (√3/2)αl + m/2 and Π_Ab′ = βl; with Π_Cy_N = −z_N/2, Π_Cb′ = P_{C_1}b′ and y_N + z_N = m this
gives Ey_N = (√3/2)αl and Eb′ = βl + (P_{C_1} − 1/2)b′. As (P_{C_1} − 1/2)b′ ≠ 0 is orthogonal to N and l is not, E
has rank two on S_B (it vanishes on ψ and on the seven B-lines of the planes). Lemma 3.74(c) for B gives
5 ≤ n_t(B) ≤ 7, and T_1, …, T_7 are common trine planes, so n_t(B) = 7. The pair (B, C) has the seven trine blocks,
the block (y_N, −z_N) with cosine 1/2, m_BC = m and p_BC = p̂, and one more block of cosine κ_9 = ‖P_{C_1}b′‖. In
Theorem 3.53(a) for (B, C) (third context A) the term of the N-block is (1/2)(3/2)⟨p̂|Π_A|p̂⟩ = (3/4)α², so
(3/4)α² ≤ σ_BC = κ_9(1 − κ_9) ≤ 1/4. Finally v_2 = v_1 + w_B = √3αy_N + ((β² − (3/4)α²)/β)b′ has
‖v_2‖² = (ν_B/β)², with ν_B = (3/4)α² + β², and ‖v_2‖ = 2‖Π_Bh‖ ≤ 1.
(g) A split adds a direction e orthogonal to the old space to S_Y or S_Z, and a blow-up adds it to both (Lemma 3.63,
Proposition 3.67), so E becomes E + ee† or E + 2ee† with e ⊥ S_A; E on S_A, U, the vectors p_u and Π_Ap_u do not change.
Corollary 3.64 and Proposition 3.67 give the partitions and dimensions. In dimension 19 the partition is (10,10,10)
(Theorem 1.6 and Corollary 1.5), so dim Y_1 = dim Z_1 = 1, and (a) gives dim span(l_⊥, b′, c′) = 2. ∎

The referee found and corrected the signs of the Z-formulas in (c). Checks: `search/minimality_work/round4/rank1/synth7.py`
and the referee's `verify-rank1/verify_synth.py` on 60 synthetic configurations (Cψ ⊕ seven trines ⊕ N ⊕ a tail
solving (b); not realizations), errors ≤ 3.2·10⁻¹⁵. No known realization has seven planes, so (e) has no event-level
test.

The next three statements concern an **aligned** pair: A a 10-event context of a realization of an open partition and
Y another context with σ_AY = 0, Z the third. Write (u_j, v_j, κ_j), j = 1, …, 9, for the blocks of (A, Y)
(Corollary 3.62), λ_j = √((1 − κ_j)/2), q_j = κ_j(1 − κ_j)/2 (so Σ_j q_j = 1 by σ_AY = 0, and q_j ≤ 1/8),
q_− = min_j q_j > 0, q_+ = max_j q_j, κ_− = min_j κ_j and κ_+ = max_j κ_j. On S_A, with matrices in the basis (g_a),
put C = Σ_jκ_ju_ju_j†, K = P − C, C̃ = Σ_j((1 − κ_j)/(2κ_j))u_ju_j† and Q = Σ_jq_ju_ju_j† = (C − C²)/2 (in these three
statements C is an operator; the contexts are A, Y, Z), and let I be the identity of S_A.

**Proposition 3.79 (aligned pairs: calculus).**
(a) Π_Zm_j = m_j and Π_Zp_j = 0. With T_j = span(u_j, v_j) and R = (Cψ ⊕ T_1 ⊕ … ⊕ T_9)^⊥: S_A = Cψ ⊕ span(u_j),
    S_Y = Cψ ⊕ span(v_j) ⊕ Y_s and S_Z = Cψ ⊕ span(m_j) ⊕ Z_s with Y_s (the Y-sector) and Z_s in R. Each T_j and R
    reduce the three projectors; on T_j they project onto u_j, v_j, m_j, with ⟨u_j|m_j⟩ = λ_j and ⟨v_j|m_j⟩ = −λ_j, and
    Π_A = 0 on R.
(b) Write g_a = s_aψ + Σ_ja_ju_j, g_y = s_yψ + Σ_jb_jv_j + r_y and g_z = s_zψ + Σ_jc_jm_j + r_z (r_y ∈ Y_s, r_z ∈ Z_s).
    For every event x of A, Y or Z, with block coefficients x_j,
    (L)  c_x = Σ_j q_j|x_j|².
(c) Π_AΠ_ZΠ_A = P + Σ_jλ_j²u_ju_j† = (I + K)/2, Π_AΠ_YΠ_A = P + C² = K², and
    Γ := Π_AΠ_YΠ_ZΠ_A = Π_AΠ_ZΠ_YΠ_A = P − Q = (I + K)/2 + K²/2 − I/2; by (L), Q_aa = c_a.
(d) For x ∈ Y ∪ Z let η_x = Π_Ag_x, N = N_A(x), V_N = span{g_a : a ∈ N} and s_N = Σ_{a∈N}s_ag_a. Then N ≠ A, η_x ∈ V_N,
    the compressions C_N, C̃_N of C, C̃ to V_N are positive definite, and
    η_z = s_zC_N⁻¹s_N with s_N†C_N⁻¹s_N = 1 (z ∈ Z),   η_y = s_yC̃_N⁻¹s_N with s_N†C̃_N⁻¹s_N = 1 (y ∈ Y).
(e) (Compact forms.) Let G_AY = (⟨g_a|g_y⟩), Φ = (⟨g_a|(2Π_Z − 1)|g_y⟩) (10 × |Y|), B_Y the 0/1 adjacency matrix of A
    and Y, and ∘ the entrywise product. Then ΦΦ† = I, Φs_Y = s_A and G_AY = KΦ = −(B_Y∘Φ). For G = G_AZ,
    GG† = (I + K)/2, and, given this, G = 2B_Z∘(GG†G) holds iff ⟨g_a|Π_Y|g_z⟩ = 0 on every A–Z edge, which
    triangle-freeness implies.
(f) (Splits.) Splitting an event of Y or of Z (Lemma 3.63) keeps the pair aligned. So every aligned configuration of an
    open partition splits into one with (|Y|, |Z|) ∈ {(10, 12), (12, 10), (11, 11)}. Split realizations have twins in Y
    or Z, so an exclusion of these three cases may assume A twin-free but not Y or Z.

*Proof.* (a) With σ_AY = 0 every term of Theorem 3.53(a) vanishes, so Π_Zm_j = m_j and Π_Zp_j = 0. There are no
A-sector and no cap (Corollary 3.62), and the Y-sector is orthogonal to A′ and to the v_j, hence lies in R. S_Z
contains ψ and the m_j and is orthogonal to the p_j, so S_Z ∩ T_j = Cm_j and Z_s = S_Z ⊖ (Cψ ⊕ span(m_j)) ⊆ R. The
overlaps follow from m_j = (u_j − v_j)/√(2(1 − κ_j)).
(b) On T_j, F = u_ju_j† + v_jv_j† + m_jm_j† = (1 + κ_j)p_jp_j† + (2 − κ_j)m_jm_j†, so E = (κ_j − 1/2)(p_jp_j† − m_jm_j†)
and E² = (κ_j − 1/2)² there. On R, E = P_{Y_s} + P_{Z_s} − 3/2, so ‖Er‖² = ‖(P_{Z_s} − 1/2)r‖² = ‖r‖²/4 for r ∈ Y_s, and
likewise for Z_s. Hence u_x = Σ_j(2κ_j − 1)²|x_j|² + ‖r_x‖², while 1 − c_x = Σ_j|x_j|² + ‖r_x‖². Subtracting,
−8c_x = −4Σ_jκ_j(1 − κ_j)|x_j|².
(c) On T_j, u_j ↦ λ_jm_j under Π_Z and u_j ↦ κ_jv_j under Π_Y, and Π_Am_j = λ_ju_j, Π_Av_j = κ_ju_j, Π_Ym_j = −λ_jv_j,
Π_Zv_j = −λ_jm_j. So Π_AΠ_ZΠ_A u_j = λ_j²u_j, Π_AΠ_YΠ_A u_j = κ_j²u_j, and both Π_AΠ_YΠ_ZΠ_A and Π_AΠ_ZΠ_YΠ_A map u_j to
−κ_jλ_j²u_j = −q_ju_j. Check the identities on ψ and on u_j (λ_j² + κ_j²/2 − 1/2 = −q_j). Q_aa = Σ_jq_j|a_j|² = c_a.
(d) η_x = Σ_a⟨g_a|g_x⟩g_a ∈ V_N. By (c)'s block maps, θ_z := Π_AΠ_Yg_z = s_zψ − Σ_jκ_jλ_jc_ju_j = Kη_z and
θ_y := Π_AΠ_Zg_y = s_yψ − Σ_jλ_j²b_ju_j = (P − C̃)η_y. Triangle-freeness gives ⟨g_a|θ_z⟩ = Σ_y⟨g_a|g_y⟩⟨g_y|g_z⟩ = 0 for
a ∈ N_A(z), so P_{V_N}Kη_z = 0, i.e. P_{V_N}Cη_z = P_{V_N}Pη_z = s_zs_N, and likewise P_{V_N}C̃η_y = s_ys_N. If N = A,
then θ_x ⊥ S_A, and K, P − C̃ are invertible on S_A (eigenvalues 1, −κ_j and 1, −(1 − κ_j)/(2κ_j)), so η_x = 0, against
⟨ψ|η_x⟩ = s_x > 0. For N ≠ A, ψ ∉ V_N (all s_a > 0), and C, C̃ are positive on S_A ⊖ ψ with kernel Cψ, so C_N, C̃_N are
positive definite. This gives η_x, and ⟨s_N|η_x⟩ = ⟨ψ|η_x⟩ = s_x gives the normalisation.
(e) R_Z = 2Π_Z − 1 maps ψ to ψ and u_j to 2λ_jm_j − u_j = −v_j, so R_Z maps S_A isometrically into S_Y and
ΦΦ† = (⟨R_Zg_a|R_Zg_b⟩) = I; Φs_Y = (⟨g_a|R_Zψ⟩) = s_A. R_Z maps v_j to −u_j and Y_s into R, so
Π_AR_Zg_y = s_yψ − Σ_jb_ju_j and KΠ_AR_Zg_y = s_yψ + Σ_jκ_jb_ju_j = η_y; so (KΦ)_{ay} = ⟨g_a|η_y⟩ = ⟨g_a|g_y⟩.
Φ = 2(⟨g_a|Π_Z|g_y⟩) − G_AY, and ⟨g_a|Π_Z|g_y⟩ = 0 on A–Y edges (triangle-freeness), so Φ = −G_AY on edges and
G_AY = 0 off edges. For G = G_AZ: GG† = Π_AΠ_ZΠ_A = (I + K)/2 by (c), and the column of G at z is η_z, so by (d)
KG = (⟨g_a|θ_z⟩) = (⟨g_a|Π_Y|g_z⟩). Then 2GG†G = G + KG, and since G vanishes off edges,
2B_Z∘(GG†G) = G + B_Z∘(KG); so the cubic identity holds iff KG vanishes on edges.
(f) By Lemma 3.63 a split leaves S_A unchanged and adds to S_Y (or S_Z) a direction e orthogonal to the old space. The
blocks of (A, Y) and σ_AY do not change (e joins the Y-sector, or does not enter (A, Y)), and Π_Zm_j = m_j,
Π_Zp_j = 0 persist since e ⊥ m_j, p_j. The open partitions with a 10-event context A have
(|Y|, |Z|) ∈ {(10, 10), (10, 11), (11, 10), (10, 12), (12, 10), (11, 11)}. ∎

**Theorem 3.80 (aligned pairs: positivity).** For events a, b of a context A of any realization, with Y, Z the other
contexts, put Γ_ab = ⟨g_a|Π_YΠ_Z|g_b⟩.
(a) (3-paths, any realization.) Γ_ab = Σ_{z∈N_Z(b)∖N_Z(a)}⟨g_a|Π_Y|g_z⟩⟨g_z|g_b⟩ = Σ_{y∈N_Y(a)∖N_Y(b)}⟨g_a|g_y⟩⟨g_y|Π_Z|g_b⟩.
    So Γ_aa = 0, and Γ_ab = 0 if N_Z(b) ⊆ N_Z(a) or N_Y(a) ⊆ N_Y(b).
In the rest, (A, Y) is aligned as above.
(b) (Positivity.) For a ≠ b in A, q_−(c_a + c_b) ≤ 2s_as_b Re Γ_ab ≤ q_+(c_a + c_b); in particular Re Γ_ab ≥ q_− > 0.
(c) The ten sets N_Z(a), a ∈ A, are distinct and none contains another, and the same holds for the ten sets N_Y(a);
    every pair of events of A has a common neighbour in Y or in Z; and every ordered pair (a, b), a ≠ b, is joined by
    paths a ~ y ~ z ~ b and a ~ z′ ~ y′ ~ b.
(d) If N_A(z) ⊆ N_A(z′) for z, z′ ∈ Z, then N_A(z) = N_A(z′) and η_z′ = (s_z′/s_z)η_z; the same holds in Y. The
    vectors (s_z, c_1, …, c_9), z ∈ Z, form a Parseval frame of C^10. So the Z-events have at least ten distinct
    A-neighbourhoods, Σ_N(k_N − 1) ≤ |Z| − 10 where k_N is the number of Z-events with A-neighbourhood N, and k
    Z-events with one A-neighbourhood force dim Z_s ≥ k − 1. The same holds for Y with (s_y, b_1, …, b_9) and Y_s.
(e) For z ≠ z′ in Z with N_A(z) ≠ N_A(z′), N_Y(z′) ⊄ N_Y(z); for y ≠ y′ in Y with N_A(y) ≠ N_A(y′),
    N_Z(y) ⊄ N_Z(y′). If |Y| = 10, every pair of Y-events has a common neighbour in Z or in A.
(f) (Degrees.) |N_A(y)|, |N_A(z)|, |N_Y(a)|, |N_Z(a)|, |N_Y(z)| and |N_Z(y)| are all at least 2.

*Proof.* (a) ⟨g_z|g_b⟩ = 0 unless z ∈ N_Z(b), and ⟨g_a|Π_Y|g_z⟩ = Σ_y⟨g_a|g_y⟩⟨g_y|g_z⟩ = 0 if a ~ z (otherwise a
triangle a, y, z). The second expansion is symmetric.
(b) Γ is the matrix of P − Q (Proposition 3.79(c)). For a ≠ b, w = s_bg_a − s_ag_b is orthogonal to ψ with
‖w‖² = c_a + c_b, and ⟨w|Q|w⟩ = c_bQ_aa + c_aQ_bb − 2s_as_bRe Q_ab = 2c_ac_b − 2s_as_bRe Q_ab = 2s_as_bRe Γ_ab. Now use
q_−(I − P) ≤ Q ≤ q_+(I − P) and c_a + c_b ≥ 2s_as_b.
(c) By (a) and (b), N_Z(b) ⊄ N_Z(a) and N_Y(a) ⊄ N_Y(b) for all a ≠ b; use both orders. By Proposition 3.79(c),
Γ = M_Z + M_Y/2 − I/2 with M_X = Π_AΠ_XΠ_A, whose off-diagonal entries vanish for pairs without a common X-neighbour;
so Γ_ab ≠ 0 gives a common neighbour. A non-zero term of (a) is a path a ~ y ~ z ~ b, and Γ is also the matrix of
Π_AΠ_ZΠ_YΠ_A, which gives the paths a ~ z′ ~ y′ ~ b.
(d) By Proposition 3.79(d), η_z/s_z is the unique minimiser of ⟨w|C|w⟩ on {w ∈ V_N : ⟨ψ|w⟩ = 1} (C_N is positive
definite), with minimum 1/(s_N†C_N⁻¹s_N) = 1. If N ⊆ N′ = N_A(z′), the minimum over V_N′ is also 1 and is attained at
η_z/s_z, so η_z/s_z = η_z′/s_z′, and N′ = {a : ⟨g_a|η_z′⟩ ≠ 0} = N. For Y use C̃. The vectors (s_z, c_j) are the
coordinates of g_z in the orthonormal basis (ψ, m_1, …, m_9) of S_Z ⊖ Z_s, so they form a Parseval frame. In the basis
(ψ, u_j) they are M_Z^{−1/2}η_z, so events with one A-neighbourhood have parallel frame vectors; the frame spans C^10,
so there are at least ten neighbourhoods. If g_{z_i} = t_iζ + r_i (i = 1, …, k) with one unit coordinate vector ζ and
r_i ∈ Z_s, orthonormality gives Gram(r_i) = I − tt†, of rank at least k − 1.
(e) The matrices Γ^Y = (⟨g_y|Π_ZΠ_A|g_y′⟩) and Γ^Z = (⟨g_z|Π_AΠ_Y|g_z′⟩) are those of P − Σ_jq_jv_jv_j† on S_Y and of
P − Σ_jq_jm_jm_j† on S_Z (on T_j, v_j ↦ κ_ju_j ↦ κ_jλ_jm_j ↦ −q_jv_j and m_j ↦ −λ_jv_j ↦ −λ_jκ_ju_j ↦ −q_jm_j; both
vanish on R), with diagonals c_y, c_z by (L). For y ≠ y′ with N_A(y) ≠ N_A(y′), w = s_y′g_y − s_yg_y′ has a non-zero
component in ⊕_jT_j (otherwise η_y/s_y = η_y′/s_y′ and the neighbourhoods coincide), so as in (b) Re Γ^Y_yy′ > 0, and
likewise for Z. As in (a), Γ^Y_yy′ = Σ_{z∈N_Z(y)∖N_Z(y′)}⟨g_y|g_z⟩⟨g_z|Π_A|g_y′⟩ and
Γ^Z_zz′ = Σ_{y∈N_Y(z′)∖N_Y(z)}⟨g_z|Π_A|g_y⟩⟨g_y|g_z′⟩, which gives the non-containments. If |Y| = 10, Y_s = 0 and
Γ^Y = Π_YΠ_ZΠ_Y + Π_YΠ_AΠ_Y/2 − 1/2 on S_Y (on v_j: λ_j² + κ_j²/2 − 1/2 = −q_j), and (c)'s argument applies.
(f) Let x′ be an event of X ∈ {A, Y, Z} and x an event of another of the three contexts with N_X(x) = {x′} (the six
cases). Then Π_Xg_x = ⟨g_x′|g_x⟩g_x′,
and applying ⟨ψ| gives ⟨g_x′|g_x⟩ = s_x/s_x′, so g_x′ = (s_x′/s_x)Π_Xg_x. By the block maps in (c), Π_X sends the
T_j-component of g_x to μ_j times the X-line of T_j with μ_j ∈ {±κ_j, ±λ_j}, and sector parts to R. So
x′_j = (s_x′/s_x)μ_jx_j, and (L) for x′ and for x gives Σ_jκ_j(1 − κ_j)μ_j²|x_j|² = 2c_x = Σ_jκ_j(1 − κ_j)|x_j|². As
μ_j² < 1, every x_j = 0, so c_x = 0 by (L): a contradiction. ∎

Checks: `search/minimality_work/round4/aligned/check1.py` ((a) on 22 test realizations in all six orders, 7·10⁻¹⁶;
Proposition 3.79(c) on synthetic aligned subspace configurations, 3·10⁻¹⁶) and `check2.py` (the boundary realizations
with κ_9 = 0, where Γ = P − Q and the identity of (b) hold; in the certified (10,11,29), which is not aligned, Γ ≠ P − Q
by 10⁻²); the referee's `v_gen3path.py`, `v_synth.py`, `v_s18.py`, `v_s3.py`, `v_boundary.py` in
`search/minimality_work/round4/verify-aligned/`. No aligned realization with nine blocks is known.

**Theorem 3.81 (aligned pairs near the isoclinic configuration; computer-assisted).** Let (A, Y) be aligned as above.
(a) κ_−/(1 + κ_−) ≤ f_A(z) ≤ κ_+/(1 + κ_+) for z ∈ Z, (1 − κ_+)/(1 + κ_+) ≤ f_A(y) ≤ (1 − κ_−)/(1 + κ_−) for y ∈ Y,
    and q_−/(1 + q_−) ≤ c_a ≤ q_+/(1 + q_+) for a ∈ A.
(b) If a ≠ b have no common Y-neighbour, (C²)_ab = −s_as_b; if they have no common Z-neighbour, C_ab = s_as_b. Hence
    Σ_{Y-uncovered pairs} c_ac_b ≤ B_Y := min_{t<1} Σ_j(κ_j² − t)²/(2(1 − t)²) and
    Σ_{Z-uncovered pairs} c_ac_b ≤ B_Z := min_{t>−1} Σ_j(κ_j − t)²/(2(1 + t)²).
(c) Put c_− = q_−/(1 + q_−), F_Y = (1 − κ_−)/(1 + κ_−) and F_Z = κ_+/(1 + κ_+). If for some integer n ≥ 2
    F_Y < (n + 1)c_−, k_n := 45 − |Y|n(n − 1)/2 > 0 and k_nc_−² > B_Y, there is no aligned configuration; likewise with
    F_Z, |Z| and B_Z.
(d) There is no aligned configuration with all κ_j ∈ [2/3 − 0.079, 2/3 + 0.079], nor with all
    κ_j ∈ [1/3 − 0.118, 1/3 + 0.118].
(e) (Isoclinic case.) If all κ_j are equal, then κ_j = 2/3, c_a = 1/10 for a ∈ A, every y ∈ Y has two A-neighbours
    with ⟨g_a|g_y⟩ = 5s_as_y, every z ∈ Z has four with ⟨g_a|g_z⟩ = (5/2)s_as_z, and |Y| ≥ 45. So an open partition has
    no isoclinic aligned pair; for |Z| = 10 integrality alone excludes it.

*Proof.* (a) κ_−(I − P) ≤ C ≤ κ_+(I − P) on S_A, and the compression of I − P to V_N is I_N − s_Ns_N†, invertible as
f = ‖s_N‖² = f_A(z) < 1 (Proposition 3.79(d)). Inverting, (I_N − s_Ns_N†)⁻¹/κ_+ ≤ C_N⁻¹ ≤ (I_N − s_Ns_N†)⁻¹/κ_−, and
s_N†(I_N − s_Ns_N†)⁻¹s_N = f/(1 − f). So s_N†C_N⁻¹s_N = 1 gives κ_− ≤ f/(1 − f) ≤ κ_+. For y ∈ Y the eigenvalues of C̃
on S_A ⊖ ψ lie between (1 − κ_+)/(2κ_+) and (1 − κ_−)/(2κ_−), and x ↦ x/(1 + x) maps (1 − κ)/(2κ) to
(1 − κ)/(1 + κ). For a ∈ A, (L) gives c_a = Σ_jq_j|a_j|² with Σ_j|a_j|² = 1 − c_a.
(b) (Π_AΠ_YΠ_A)_ab = s_as_b + (C²)_ab and (Π_AΠ_ZΠ_A)_ab = (s_as_b − C_ab)/2 for a ≠ b (Proposition 3.79(c)), and they
vanish without a common Y-, resp. Z-neighbour. For t < 1 the matrix of C² − t(I − P) has the entry −(1 − t)s_as_b at
each Y-uncovered pair, and its squared Frobenius norm is Σ_j(κ_j² − t)²; so 2(1 − t)²Σ_{Y-unc}c_ac_b ≤ Σ_j(κ_j² − t)².
Likewise C − t(I − P) has the entry (1 + t)s_as_b at Z-uncovered pairs and norm² Σ_j(κ_j − t)².
(c) By (a), c_a ≥ c_− for all a ∈ A and f_A(y) ≤ F_Y < (n + 1)c_−, so |N_A(y)| ≤ n and y covers at most n(n − 1)/2 of
the 45 pairs of A. So at least k_n pairs are Y-uncovered and Σ_{Y-unc}c_ac_b ≥ k_nc_−² > B_Y, against (b). The same
for Z.
(d) In an open partition |Y|, |Z| ≤ 12. On the first box (half-width d = 0.079), q_j ≥ q(2/3 + d) with
q(κ) = κ(1 − κ)/2, F_Y ≤ (1/3 + d)/(5/3 − d), and t = 4/9 gives B_Y ≤ 9d²(4/3 + d)²·81/50; then
F_Y ≤ 0.259710 < 3c_− = 0.259833 and 33c_−² = 0.24755 > 0.18151 ≥ B_Y, so (c) applies with n = 2. On the second box
(d = 0.118), q_j ≥ q(1/3 − d), F_Z ≤ (1/3 + d)/(4/3 + d), and t = 1/3 gives B_Z ≤ 9d²·9/32; then
F_Z ≤ 0.3109784 < 4c_− = 0.3116047 and 9c_−² = 0.05462 > 0.03525 ≥ B_Z, so (c) applies with n = 3. These
inequalities are checked in exact rational arithmetic; the largest half-widths that work are about 0.07909 and
0.11843.
(e) Σ_j(κ_j − 1/2)² = 1/4 (Corollary 3.62 with σ_AY = 0) with equal κ_j gives κ = 1/2 ± 1/6, and q_j = 1/9, so (L)
gives c_a = (1 − c_a)/9, i.e. c_a = 1/10. Now C = κ(I − P), so C_N⁻¹s_N = s_N/(κ(1 − f)), and s_N†C_N⁻¹s_N = 1
gives f_A(z) = κ/(1 + κ) and η_z = s_z(1 + κ)s_N/κ. For κ = 1/3 this is f_A(z) = 1/4, i.e. 5/2 neighbours of
probability 1/10: impossible. So κ = 2/3, f_A(z) = 2/5 (four neighbours) and η_z = (5/2)s_zs_N; with C̃ = (I − P)/4
the same computation gives f_A(y) = 1/5 (two neighbours) and η_y = 5s_ys_N; and ⟨g_a|g_x⟩ = ⟨g_a|η_x⟩.
Π_AΠ_YΠ_A = P + C² = (5/9)P + (4/9)I has off-diagonal entries 1/18 ≠ 0, so every pair of A has a common Y-neighbour,
and each y covers one pair: |Y| ≥ 45. If |Z| = 10, the frame vectors of Theorem 3.80(d) form an orthonormal basis;
they are M_Z^{−1/2}η_z with M_Z = Π_AΠ_ZΠ_A = P + (I − P)/6, so for z ≠ z′ with neighbourhoods N, N′,
0 = 6⟨s_N|s_N′⟩ − 5(2/5)², i.e. |N ∩ N′|/10 = ⟨s_N|s_N′⟩ = 2/15: not an integer number of events. ∎

(d) is a stability version of (e). Checks: `search/minimality_work/round4/aligned/neariso.py`, the referee's
`v_neariso.py` (exact rationals, also for the rounded Z-box [0.215, 0.451]) and `v_al3u3.py` ((a) and (b) on synthetic
configurations), in `search/minimality_work/round4/verify-aligned/`; the isoclinic case is entry 4 of
`search/minimality_work/round3/frame/NOTES.md`.

**Proposition 3.82 (connectivity and Hall conditions).**
(a) In any realization (probability 0 allowed), the support graph between two contexts X and Y has at most
    dim(S_X ∩ S_Y) connected components that carry positive probability, and an isolated vertex has probability 0. So
    in a realization of an open partition with all probabilities positive, every pair support involving a 10-event
    context is connected, in any dimension.
(b) In a realization of (10,10,x), x ≤ 12, with 10-event contexts A, B and third context C: the A–B support has a perfect
    matching; |N_A(S)| ≥ |S| − (|C| − 10) for every S ⊆ C; |N_A(c)| + |N_B(c)| ≤ 10 for c ∈ C; and
    |N_B(a)| + |N_C(a)| ≤ |C| for a ∈ A.
(c) Let X, Y be contexts with |X| = |Y| = 10, Z the third, with invertible overlap matrix Y_XY = (⟨g_x|g_y⟩) and
    S_X ∩ S_Y = Cψ (this holds for every pair of a realization of dimension 19). Let R ⊆ X and S = N_Y(R) with
    |R| = |S| = r, 1 ≤ r ≤ 9. Then Y_XY[R, S] and Y_XY[X ∖ R, Y ∖ S] are invertible, m(R) < m(S), and every z ∈ Z has
    |N_X(z) ∩ R| + |N_Y(z) ∩ S| ≤ r and |N_X(z) ∖ R| + |N_Y(z) ∖ S| ≤ 10 − r. In any pair and any dimension,
    m(R) ≤ m(N_Y(R)) for every R ⊆ X.

*Proof.* (a) For a component (X_i, Y_i) put v_i = Σ_{x∈X_i}s_xg_x and w_i = Σ_{y∈Y_i}s_yg_y. For y ∈ Y_i,
⟨g_y|v_i⟩ = ⟨g_y|Π_Xψ⟩ = s_y (the other events of X are orthogonal to g_y), and ⟨g_y|v_i⟩ = 0 for y ∉ Y_i; so
Π_Yv_i = w_i, and likewise Π_Xw_i = v_i. So v_i = Π_XΠ_Yv_i, hence v_i ∈ S_X ∩ S_Y and v_i = w_i (the argument of
Theorem 3.16). The v_i are pairwise orthogonal, and v_i ≠ 0 iff the component carries positive probability. An
isolated x gives v = s_xg_x and w = 0, so s_x = 0. With all probabilities positive and |X| = 10 in an open
partition, S_X ∩ S_Y = Cψ (Corollary 3.62), so there is one component.
(b) For S ⊆ X, P_Sψ = Σ_y s_yP_Sg_y = P_SP_{N_Y(S)}ψ, so m(S) ≤ m(N_Y(S)) (this is also the last claim of (c)). In
(10,10,x) no event is rigid (Corollary 3.2), so m(N) < |N|/9 for N ≠ ∅, and m(S) = 1 − m(X ∖ S) > (|S| − |X| + 9)/9
for S ⊊ X. For S ⊊ A this gives |N_B(S)| > |S| − 1, and Hall's theorem gives the matching; for S ⊊ C it gives
|N_A(S)| > |S| − |C| + 9; S = X is trivial (m(N_Y(X)) = 1 forces N_Y(X) = Y). For c ∈ C the block N_A(c) × N_B(c) of
the A–B support is empty (triangle-freeness), and a 10 × 10 support with a perfect matching has no empty r × s block
with r + s > 10 (Frobenius–König). For a ∈ A, B is matched into C by the same argument (|N_C(S)| ≥ |S| for S ⊆ B), and
the empty block N_B(a) × N_C(a) of the 10 × |C| B–C support gives |N_B(a)| + |N_C(a)| ≤ |C| (König: an empty r × s
block with r + s > |C| caps the matching at 10 − r + |C| − s < 10).
(c) With orthonormal bases (ψ, u_j) of S_X and (ψ, v_j) of S_Y along the principal vectors, Y_XY = Ê diag(1, κ_j) F̂†
with unitary Ê, F̂ whose first columns are s_X and s_Y; under the hypotheses all nine κ_j lie in (0, 1). Y_XY[R, Y ∖ S]
= 0 by definition of S, so det Y_XY = det Y_XY[R, S]·det Y_XY[X ∖ R, Y ∖ S], which gives the invertibility. Rows R of
Y_XY s_Y = s_X give Y_XY[R, S]s_S = s_R, so m(R) ≤ ‖Y_XY[R, S]‖²m(S) ≤ m(S). Equality would make x = s_Y·1_S (s_Y
restricted to S) satisfy ‖Y_XYx‖ = ‖x‖, so x would be a right singular vector for the singular value 1, which is
simple (dim(S_X ∩ S_Y) = 1) with singular vector s_Y; but s_Y has positive entries on Y ∖ S ≠ ∅. Here all events of X
and Y are positive: a 10-event context with an event of probability 0 has nine positive events, which by Theorem 1.2
forces at least 12 events in the other contexts. For z ∈ Z, Y_XY[N_X(z), N_Y(z)] = 0 (triangle-freeness); its parts in
the invertible r × r and (10 − r) × (10 − r) blocks are empty p × q blocks, and p linearly independent rows supported
on n − q columns need p + q ≤ n. In dimension 19 the hypotheses hold for every pair by Theorem 1.6, Corollary 1.5,
Corollary 3.56(3) and Corollary 3.62. ∎

Checks: (a) `ref_checks.py` (conn) in `search/minimality_work/round4/verify-twoten/`, which also shows that (a) fails
literally with probability-0 events (degenerate splits in `rlz.py`); (b) `ref_checks.py` (hall) and `ref_fk.py` (the
Frobenius–König degree bound for every event and pair of contexts of the 21 test realizations, no violation); (c)
`search/minimality_work/round4/dim19/check_hall19.py` and the referee's `ref_hall.py` (all pairs of the test
realizations with |R| ≤ 3, and 40 synthetic dimension-19 pairs with planted Hall-tight sets).

**Proposition 3.83 (events with one neighbour in a context).** Let x, y be events of different contexts X, Y with
N_Y(x) = {y}, and Z the third context.
(a) ⟨g_y|g_x⟩ = s_x/s_y, and c_x < c_y.
(b) c_x/(1 − c_x) ≤ c_y(1 − 9c_y)/(1 − 3c_y)² ≤ 1/24; so c_x ≤ 1/25 and u_x ≥ 16/25.
(c) c_x(1 + 3c_y) ≤ c_y(1 − c_y).
(d) A context X has at most 25(|X| − 9)/16 events with a single neighbour in some other context: at most one if
    |X| = 10 and at most three if |X| = 11.
(e) If |X| = 10, U′ = X′ ∩ w_x^⊥ (w_x = g_x − s_xψ) is an 8-dimensional subspace of span{g_x′ : x′ ∈ X ∖ x}, and
    tr(P_U′E²) = 2c_x/(1 − c_x) ≤ 1/12.
(f) In a realization of dimension 19 (contexts A, B, C), let N_B(a) = {b}. Then |N_A(b)| ≥ 2;
    C^19 = Cg_a ⊕ U_A ⊕ U_B with U_A = span{g_a′ : a′ ≠ a} and U_B = span{g_b′ : b′ ≠ b} (direct, g_a ⊥ U_A + U_B);
    Y_AB[A ∖ a, B ∖ b] is invertible, and every C-event adjacent to neither a nor b has |N_A(c)| + |N_B(c)| ≤ 9; and
    Σ_{a′≠a}u_a′ = 9c_a ≤ 9/25.

*Proof.* (a) Π_Yg_x = ⟨g_y|g_x⟩g_y, and ⟨ψ|Π_Yg_x⟩ = s_x gives ⟨g_y|g_x⟩s_y = s_x. So c_x ≤ c_y, and equality would give
g_x = g_y; then a Z-neighbour of x would be a common neighbour of the adjacent x and y, so x has none and
s_x = Σ_z⟨g_x|g_z⟩s_z = 0, a contradiction.
(b) x ~ y, and ⟨g_x|Π_Z|g_y⟩ = 0 (triangle-freeness), so the edge formula gives
⟨g_x|E|g_y⟩ = ⟨g_x|g_y⟩/2 − (3/2)s_xs_y = (s_x/(2s_y))(1 − 3c_y). As Eψ = 0, ⟨g_x|E|g_y⟩ = ⟨w_x|Eg_y⟩ with
‖w_x‖² = 1 − c_x and ‖Eg_y‖² = (1 − 9c_y)/4, and Cauchy–Schwarz gives (c_x/c_y)(1 − 3c_y)² ≤ (1 − c_x)(1 − 9c_y). The
function c(1 − 9c)/(1 − 3c)² has derivative proportional to (1 − 15c)/(1 − 3c)³, so its maximum on [0, 1/9] is 1/24, at
c = 1/15; and c/(1 − c) ≤ 1/24 means c ≤ 1/25.
(c) Cauchy–Schwarz the other way, |⟨Ew_x|w_y⟩| ≤ ‖Eg_x‖‖w_y‖, gives c_x(1 − 3c_y)² ≤ c_y(1 − c_y)(1 − 9c_x), and
(1 − 3c)² + 9c(1 − c) = 1 + 3c.
(d) Σ_{x∈X}u_x = |X| − 9, u ≥ 0, and each such event has u_x ≥ 16/25 by (b).
(e) w_x ∈ X′ is non-zero, so dim U′ = 8, and v ∈ U′ has ⟨g_x|v⟩ = s_x⟨ψ|v⟩ + ⟨w_x|v⟩ = 0, so U′ ⊆ S_X ∩ g_x^⊥ =
span{g_x′ : x′ ≠ x}. This span is U′ ⊕ C(ψ − s_xg_x) orthogonally, and E(ψ − s_xg_x) = −s_xEg_x, so
tr(P_U′E²) = Σ_{x′≠x}u_x′/4 − c_xu_x/(4(1 − c_x)) = 9c_x/4 − c_x(1 − 9c_x)/(4(1 − c_x)) = 2c_x/(1 − c_x), which is at
most 1/12 for c_x ≤ 1/25.
(f) The partition is (10,10,10) and all probabilities are positive (Theorem 1.6, Corollary 1.5). If N_A(b) = {a}, (a)
for both directions gives c_a < c_b < c_a. g_a ⊥ U_A (orthonormality) and g_a ⊥ U_B (N_B(a) = {b}); U_A ∩ U_B ⊆
S_A ∩ S_B = Cψ (Corollary 3.56(3)) and ψ ∉ U_A (⟨g_a|ψ⟩ ≠ 0), so dim(U_A + U_B) = 18 = dim g_a^⊥. The third claim is
Proposition 3.82(c) with R = {a}, S = {b}, and the last is Σ_A u = 1 with u_a = 1 − 9c_a and (b). ∎

In a C-split of a dimension-19 realization (dimension 20) only the direct sum in (f) fails. Checks:
`search/minimality_work/round4/dim19/check_deg1.py` and the referee's `ref_deg1.py` (the edge identity and both
Cauchy–Schwarz forms on all 5572 directed edges of the 21 test realizations, to 1.9·10⁻¹⁵; no test realization has a
positive event with a single neighbour in a context), `ref_deg1E_exact.py` ((e)) and `ref_hall.py` ((f), planted
degree-one events), in `search/minimality_work/round4/verify-dim19/`.

**Proposition 3.84 (half-cosines, and the pair (B, C) of the seven-plane case).**
(a) (Half-cosines.) Let X and Y be two contexts of a realization with |X|, |Y| ≥ 10 and S_X ∩ S_Y = Cψ, and let 1/2
    be a principal cosine of (X′, Y′) of multiplicity at least |X| − 2. Then (T2) of Lemma 3.68 holds for (X, Y):
    Π_XΠ_YΠ_X = P + (1/4)(Π_X − P − ll†) + ν ll† for a unit vector l ∈ X′ and a real number ν. The graph on X that
    joins two events iff they have no common Y-neighbour is disconnected, and some event of X or of Y has at least
    four neighbours in the other of these two contexts.
In (b)–(f), A is a 10-event context with r = 1 of a realization of (10,10,x), x ∈ {10, 11, 12}, in any dimension;
so A has exactly seven common trine planes (Theorem 3.76(a)). B is the other 10-event context, C the third context,
and the notation is that of Proposition 3.78 with Y = B and Z = C: R ∩ S_B = Cy_N ⊕ Cb′, R ∩ S_C = Cz_N ⊕ C_1 and
β = ⟨b′|l_⊥⟩ > 0. Put w = P_{C_1}b′ and ν_BC = ‖w‖².
(b) (One-line form.) 0 < ν_BC < 1, and
    Π_BΠ_CΠ_B = P + (1/4)(Π_B − P − b′b′†) + ν_BC b′b′†,
    Π_CΠ_BΠ_C = P + (1/4)(Π_C − P − P_{C_1}) + ww†.
    So (T2) of Lemma 3.68 holds for (B, C), with b′ in the role of l. The principal cosines of (B′, C′) are √ν_BC and
    eight times 1/2, on the blocks of T_1, …, T_7 and on the block (y_N, −z_N), whose vectors p_j and m_j are p̂ and
    m. If x = 10, then C_1 = Cc′ for a unit vector c′, ww† = |⟨b′|c′⟩|²c′c′†, and (T2) also holds for (C, B), with c′
    in the role of l.
(c) (Common C-neighbours.) There is a non-empty set S of at most five events of B such that every event of S has a
    common C-neighbour with every event of B ∖ S. If x = 10, the same holds with B and C exchanged. More precisely,
    put ω_b = ⟨b′|g_b⟩ and r_b = ω_b/s_b for b ∈ B. If ν_BC = 1/4, any two events of B have a common C-neighbour.
    Otherwise let K = 3/(4ν_BC − 1); then r̄_br_b″ = −K for any two events b, b″ of B without a common C-neighbour. So
    the graph of these pairs is contained in the disjoint union of the complete bipartite graphs between the classes
    {r_b = ρ} and {r_b = −K/ρ̄} and, if K < 0, of the complete graphs on the classes with |ρ|² = −K; and an event with
    ω_b = 0 has a common C-neighbour with every other event of B.
(d) (Edges.) Let e_C = (P_{C_1} − 1/2)b′ and λ_b = ⟨l|g_b⟩. Then Eg = ⟨l|g⟩l + ⟨b′|g⟩e_C for g ∈ S_B and
    ⟨e_C|g⟩ = ⟨b′|g⟩/2 for g ∈ S_C. So ⟨g_b|g_c⟩ = 3s_bs_c + 2λ̄_b⟨l|g_c⟩ + ω̄_b⟨b′|g_c⟩ on every edge b ~ c
    between B and C.
(e) (Rows.) Put ν_C = ‖Π_Cl‖², γ = β + 3α²/(4β) and δ = β − 3α²/(4β). For g ∈ S_B with λ = ⟨l|g⟩ and ω = ⟨b′|g⟩,
    Δ(g) := 2⟨g|Π_CE|g⟩ − 4‖Π_CEg‖² = (1 − 4ν_C)|λ|² − γω̄λ + (3α²/(2β)) Re(ω̄λ).
    For every b ∈ B, ω̄_bλ_b is real and, with ⟨g_c|Eg_b⟩ = λ_b⟨g_c|l⟩ + ω_b⟨g_c|b′⟩/2,
    3c_b(1 − 3f_C(b)) = (1 − 4ν_C)|λ_b|² − δω̄_bλ_b + 4Σ_{c∈C∖N_C(b)}|⟨g_c|Eg_b⟩|².
    The real quadratic form (1 − 4ν_C)λ² − δωλ is indefinite unless δ = 0, so this identity gives no sign
    for 1 − 3f_C(b).
(f) (Dimension 19.) In dimension 19 the configuration is real: in a suitable orthonormal basis of C^19 the subspaces
    S_A, S_B and S_C are spanned by real vectors, and the R-component of every event is a real vector times a phase.

*Proof.* (a) Since Π_Yψ = ψ and ψ ⊥ X′, Π_XΠ_YΠ_X = P + M, where M is the compression of Π_Y to X′. The squares of
the principal cosines of (X′, Y′) are eigenvalues of M, so there is an (|X| − 2)-dimensional subspace V of X′ on which
M is 1/4. Let l be a unit vector spanning X′ ⊖ V. M is Hermitian and leaves V invariant, so it maps Cl to itself,
and M = (1/4)P_V + ν ll† with ν real and P_V = Π_X − P − ll†. Let D be the graph in question and λ_x = ⟨l|g_x⟩, so
Σ_x|λ_x|² = 1 and Σ_x s_xλ_x = ⟨l|ψ⟩ = 0. If D were connected, every event of X would lie on a D-edge, and step 6 of
the proof of Lemma 3.68 would give ν = 1: it uses only these two identities, (T2) and positivity, and not |X| = 10
(compare Theorem 3.76(c)). Then ‖Π_Yl‖² = ⟨l|M|l⟩ = 1, so l ∈ S_X ∩ S_Y = Cψ, against l ⊥ ψ.
For the last claim suppose that every event of X and of Y has at most three neighbours in the other of the two
contexts, and put n = |X|. Every event has a neighbour in the other context (s_y = Σ_{x∈X}⟨g_y|g_x⟩s_x ≠ 0, and
likewise for x). As D is disconnected, it has a component S with s = |S| ≤ n/2, and each of the s(n − s) pairs
between S and X ∖ S has a common Y-neighbour. An event y with k = |N_X(y)| ∈ {1, 2, 3} is a common neighbour of at
most ⌊k²/4⌋ ≤ k − 1 of these pairs. So s(n − s) ≤ Σ_y(|N_X(y)| − 1) ≤ 3n − |Y| ≤ 3n − 10 < 3(n − 3), hence s ≤ 2. But
an event of S has a common Y-neighbour with each of the n − s ≥ 8 events of X ∖ S, while through its at most three
Y-neighbours it reaches at most 3·2 = 6 other events of X: a contradiction.
(b) Cψ, the planes T_k and R reduce Π_B and Π_C, and both sides of each formula are 1 on ψ. On T_k the B-line
and the C-line are at 60°, so Π_BΠ_CΠ_B is 1/4 on the B-line and Π_CΠ_BΠ_C is 1/4 on the C-line. On R, b′
and C_1 are orthogonal to N, and ⟨y_N|z_N⟩ = −1/2 (Proposition 3.78(a)); so Π_Cy_N = −z_N/2, Π_Bz_N = −y_N/2,
Π_Cb′ = w, Π_Bw = ν_BC b′, and Π_CΠ_Bv = ⟨b′|v⟩Π_Cb′ = w⟨w|v⟩ for v ∈ C_1. So Π_BΠ_C maps y_N to y_N/4 and b′
to ν_BC b′, and Π_CΠ_B maps z_N to z_N/4 and is ww† on C_1. This proves both formulas. By Proposition 3.78(f),
⟨w|l_⊥⟩ = ⟨b′|P_{C_1}l_⊥⟩ = −(3/8)α²/β < 0. So w ≠ 0, and b′ ∉ C_1, since b′ ∈ C_1 would make this number β > 0;
hence 0 < ν_BC < 1. As S_B ∩ S_C = Cψ (Corollary 3.62), the squares of the nine principal cosines of (B′, C′) are the
eigenvalues of Π_BΠ_CΠ_B on B′. For the block (y_N, −z_N), p_j = (y_N − z_N)/√3 = p̂ and m_j = y_N + z_N = m.
(c) By (b), part (a) applies to (X, Y) = (B, C), since |B| = 10 and 1/2 has multiplicity at least 8, and
for x = 10 also to (C, B). A disconnected graph on ten vertices has a component with at most five vertices;
take it for S. If b ≠ b″ have no common C-neighbour, then ⟨g_b|Π_C|g_b″⟩ = 0, and by (b) this reads
(3/4)s_bs_b″ + (ν_BC − 1/4)ω̄_bω_b″ = 0. So ν_BC ≠ 1/4, ω_b, ω_b″ ≠ 0 and r̄_br_b″ = −K. As K is real, ρ ↦ −K/ρ̄ is an
involution of the non-zero complex numbers, and its fixed points are the ρ with |ρ|² = −K.
(d) E vanishes on ψ and on the T_k (Lemma 3.74(a)), Ey_N = (√3/2)αl and Eb′ = βl + e_C (Proposition 3.78(f)).
For g ∈ S_B put ξ = ⟨y_N|g⟩ and ω = ⟨b′|g⟩. Then Eg = ((√3/2)αξ + βω)l + ωe_C, and ⟨l|g⟩ = (√3/2)αξ + βω
because l = αp̂ + l_⊥. For g ∈ S_C, ⟨b′|g⟩ = ⟨b′|P_{C_1}g⟩ (b′ is orthogonal to ψ, to the T_k and to z_N), so
⟨e_C|g⟩ = ⟨b′|g⟩ − ⟨b′|g⟩/2. Insert this in the edge formula ⟨g_b|g_c⟩ = 3s_bs_c + 2⟨Eg_b|g_c⟩ (step 1 of Lemma 3.54).
(e) First a row identity for any realization. Let x be an event of a context X, Z another context, N = N_Z(x)
and e_z = ⟨g_z|Eg_x⟩ for z ∈ Z. For z ∈ N the edge formula reads ⟨g_x|g_z⟩ = 3s_xs_z + 2ē_z. Expanding ψ in the
basis of Z, s_x = 3s_xf_Z(x) + 2Σ_{z∈N}s_zē_z; so Σ_{z∈N}s_ze_z = s_x(1 − 3f_Z(x))/2 is real, and 2⟨g_x|Π_ZE|g_x⟩
= 2Σ_{z∈N}⟨g_x|g_z⟩e_z = 3c_x(1 − 3f_Z(x)) + 4Σ_{z∈N}|e_z|². Subtracting 4‖Π_ZEg_x‖² = 4Σ_{z∈Z}|e_z|² gives
  (RI)  3c_x(1 − 3f_Z(x)) = Δ(g_x) + 4Σ_{z∈Z∖N_Z(x)}|⟨g_z|Eg_x⟩|²,  Δ(g) := 2⟨g|Π_ZE|g⟩ − 4‖Π_ZEg‖².
In particular Δ(g_x) is real. Now let X = B, Z = C, g, ξ, ω as in (d), λ = ⟨l|g⟩ and τ = 3α²/(8β). By
Proposition 3.78(c), Π_Cl = −(√3/2)αz_N + P_{C_1}l_⊥, and Π_Ce_C = w/2, so Π_CEg = λΠ_Cl + (ω/2)w. The R-component of
Π_Cg is −(ξ/2)z_N + ωw, and ⟨w|P_{C_1}l_⊥⟩ = −τ (see (b)). Hence
  4‖Π_CEg‖² = 4ν_C|λ|² − 4τ Re(ω̄λ) + ν_BC|ω|²,  2⟨g|Π_CE|g⟩ = (√3/2)αξ̄λ − 2τω̄λ + ν_BC|ω|²,
and (√3/2)αξ̄ = λ̄ − βω̄, γ = β + 2τ and 3α²/(2β) = 4τ give the formula for Δ(g). For g = g_b, Δ(g_b) is real, so
γ Im(ω̄_bλ_b) = 0 and ω̄_bλ_b is real. With −γ + 4τ = −δ, (RI) is the row formula of (e), and (d) gives ⟨g_c|Eg_b⟩.
The determinant of the quadratic form is −δ²/4.
(f) In dimension 19 the partition is (10,10,10), and R ⊖ N = span(l_⊥, b′, c′) is two-dimensional
(Proposition 3.78(a), (g)). By Proposition 3.78(b), ⟨l_⊥|b′⟩⟨b′|c′⟩⟨c′|l_⊥⟩ = −(3/8)α² < 0. So none of the three
overlaps is 0, and b′ is not a multiple of l_⊥ (otherwise the product would be |⟨c′|l_⊥⟩|² ≥ 0). Rephase c′ so
that ⟨b′|c′⟩ > 0; then ⟨c′|l_⊥⟩ < 0. Let e = l_⊥/‖l_⊥‖ and let f ⊥ e be the unit vector of R ⊖ N with b′ = cos
θ e + sin θ f, 0 < θ < π/2. In c′ = c_1e + c_2f, c_1 = ⟨e|c′⟩ is real and so is ⟨b′|c′⟩ = cos θ c_1 + sin θ c_2;
hence c_2 is real. Take the orthonormal basis of C^19 that consists of ψ, of an orthonormal basis of each T_k
in which its three lines are real, and of m, p̂, e, f. In it l = αp̂ + ‖l_⊥‖e, m, y_N, z_N, b′ and c′ are real.
The R-component of g_a is λ_al + μ_am with λ_aμ̄_a real (Proposition 3.78(e)). That of g_b is ξ_by_N + ω_bb′
with ξ_b = ⟨y_N|g_b⟩, and (√3/2)αξ_bω̄_b = λ_bω̄_b − β|ω_b|² is real by (e). That of g_c is ξ_cz_N + ω_cc′ with
ξ_c = ⟨z_N|g_c⟩ and ω_c = ⟨c′|g_c⟩. With t = −⟨c′|l_⊥⟩ > 0 and k = 2β⟨c′|b′⟩ > 0, Proposition 3.78(c) for X = C
reads v_1 = −(√3/2)αz_N − tc′ and w_C = −(√3/2)αz_N + kc′, and ⟨w_C|g_c⟩⟨g_c|v_1⟩ is real (Proposition 3.75(e)). Its
imaginary part is (√3/2)α(t + k) Im(ξ_cω̄_c), so ξ_cω̄_c is real. ∎

An exclusion of the seven-plane case along the lines of Lemma 3.68 lacks a degree bound for the pair
(B, C): (e) gives no sign for 1 − 3f_C(b), and the column direction, f_B(c) ≤ 1/3, is not analysed. Checks:
`search/minimality_work/round5/seven/check_bc.py` (with `synth_bc.py`; (b), (d) and the formula for Δ(g) on
60 synthetic seven-plane configurations with |C| ∈ {10, 11, 12} and real or complex tails, to 7.4·10⁻¹⁵) and
`check_rowid.py` ((RI) for all 1592 event–context pairs of the 21 test realizations, to 5.1·10⁻¹⁵). The referee's
scripts are in `search/minimality_work/round5/verify-seven/`: `ref_check.py` (70 independent generic configurations
from `ref_synth.py`, ≤ 1.2·10⁻¹⁴), `ref_rowid.py`, `ref_r19.py` ((f) on 40 configurations with d = 19, to 4.5·10⁻¹⁴),
`ref_comb.py` (the count in (a) on 9985 random bipartite graphs) and `ref_half8.py`: eight ordered pairs of contexts
of 10 and 12 or 13 events in the test realizations satisfy the hypothesis of (a), with ν = 0; there the graph of (a)
has no edges, and degrees 4 and 5 occur. No realization with seven planes is known, so the statements on events in
(c), (e) and (f) have no event-level test.

**Corollary 3.85 (seven planes need a degree of at least 4).** Let A be a 10-event context with r = 1 of a realization
of (10,10,10), (10,10,11) or (10,10,12), in any dimension, B the other 10-event context and C the third context. Then
some event of B or of C has at least four neighbours in the other of these two contexts. So rank one on a 10-event
context is excluded in these partitions if all degrees between the other two contexts are at most 3, and in (10,10,10)
also if f_C(b) ≤ 1/3 for all b ∈ B and f_B(c) ≤ 1/3 for all c ∈ C.

*Proof.* By Proposition 3.84(b), part (a) of that proposition applies to (B, C). In (10,10,10) no event is
rigid (Corollary 3.2), so the deficits 1/9 − c of the ten events of a context are positive, and their sum is
1/9. If k events of a context have total probability at most 1/3, then k ≤ 9 and their deficits sum to at least
(k − 3)/9; for k ≥ 4 this leaves nothing for the other events. So the two mass conditions make all degrees between
B and C at most 3. ∎

**Proposition 3.86 (eight common trine planes in (10,11,11): the tail).** Let A, Y, Z, l, R, Y_R, ν_Y, ν_Z, ŷ_1, ŷ_2,
ẑ_1, ẑ_2 and τ_Y be as in Theorem 3.76(b), and let h = El, φ_y = 2⟨h|g_y⟩ and λ_a = ⟨l|g_a⟩ as in Proposition 3.75.
For y ∈ Y let a_y = ⟨ŷ_1|g_y⟩ = e^{iθ_y}A_y and b_y = ⟨ŷ_2|g_y⟩ = e^{iθ_y}B_y with A_y, B_y real (Theorem 3.76(b)(4)),
and put χ = 2√ν_Z τ_Y > 0, Φ_y = e^{−iθ_y}φ_y, n_y = |N_A(y)| and U_y = Σ_{a∈N_A(y)}u_a. For a ∈ A put n_a = |N_Y(a)|
and U_a = Σ_{y∈N_Y(a)}u_y. Then the following holds, and likewise with Y and Z exchanged.
(a) (Tail.) h = −l/2 + √ν_Y ŷ_1 + √ν_Z ẑ_1, 2Π_Yh = √ν_Y ŷ_1 + χŷ_2, ⟨l|g_y⟩ = √ν_Y a_y and φ_y = √ν_Y a_y + χb_y. So
    Φ_y = √ν_Y A_y + χB_y is real, and Σ_yΦ_y² = ν_Y + χ² ≤ 1. Moreover
    u_y = A_y² + B_y² + 4√ν_Y χA_yB_y = A_y² + (1 − 4χ²)B_y² + 4χB_yΦ_y,
    and the component of g_y in T_1 ⊕ … ⊕ T_8 has squared norm 1 − c_y − A_y² − B_y². The matrix G = [[1, 2√ν_Y χ],
    [2√ν_Y χ, 1]] is positive semidefinite, the vectors (3s_y, G^{1/2}(a_y, b_y)) ∈ C³ are unit vectors, and their
    projectors sum to diag(9, G).
(b) (Gram matrix of Y.) Π_YΠ_AΠ_Y = P + (1/4)(Π_Y − P − P_{Y_R}) + ν_Y ŷ_1ŷ_1†. So for y ≠ y′ in Y,
    Σ_{a∈N_A(y)∩N_A(y′)}⟨g_y|g_a⟩⟨g_a|g_y′⟩ = (3/4)s_ys_y′ + (ν_Y − 1/4)ā_ya_y′ − (1/4)b̄_yb_y′.
(c) (Kernel.) The 10 × 11 matrix (⟨g_a|g_y⟩) has rank 10, and its kernel is spanned by the vector (b̄_y)_y. For
    a ∈ A and N = N_Y(a),
    3s_aΣ_{y∈N}s_yb̄_y + λ̄_aΣ_{y∈N}φ_yb̄_y = 0,  3s_aΣ_{y∈N}s_yā_y + λ̄_aΣ_{y∈N}φ_yā_y = √ν_Y λ̄_a.
    With W_a = Σ_{y∈N}B_yΦ_y the first identity reads 3s_aΣ_{y∈N}s_ye^{−iθ_y}B_y = −λ̄_aW_a.
(d) (Columns and rows.) For y ∈ Y and a ∈ A,
    c_y(n_y − 3 − U_y) + (1 − U_y)Φ_y² = χB_yΦ_y,  c_a(n_a − 3 − U_a) = u_a(Σ_{y∈N_Y(a)}Φ_y² − ν_Y).
    So B_yΦ_y ≤ 0 implies n_y ≤ 3, i.e. n_y ≥ 4 implies χB_yΦ_y = c_y(n_y − 3 − U_y) + (1 − U_y)Φ_y² > 0. Moreover
    Σ_yB_yΦ_y = χ > 0, so B_yΦ_y > 0 for some y ∈ Y.
(e) (Degrees.) Put Ψ_y = (1 − U_y)Φ_y − χB_y. Then n_y ≤ 9 and
    c_y(n_y − 3 − U_y) = −Φ_yΨ_y,  Ψ_y² ≤ c_y(n_y − U_y)U_y,  Ψ_y² ≤ c_y(9 − n_y + U_y)(1 − U_y).
    So for n = n_y ≥ 4, Φ_y² ≥ c_y(n − 3 − U_y)²/min{(n − U_y)U_y, (9 − n + U_y)(1 − U_y)} ≥ ρ_nc_y with ρ_4 = 0,
    ρ_5 = 1, ρ_6 = 49/15, ρ_7 = 25/3, ρ_8 = 24 and ρ_9 = 120. In particular Σ_{n_y≥5}ρ_{n_y}c_y ≤ ν_Y + χ² ≤ 1.
(f) (Phases.) If a ≠ a′ in A have no common X-neighbour, X ∈ {Y, Z}, then ν_X ≠ 1/4, λ_a, λ_a′ ≠ 0 and
    r̄_ar_a′ = −3/(4ν_X − 1) for r_a = λ_a/s_a. So the phase of r_a is constant modulo π along every component
    of the union of D_Y and D_Z. If y ≠ y′ in Y have no common A-neighbour, then ε = e^{i(θ_y′ − θ_y)} is ±1 and
    (ν_Y − 1/4)A_yA_y′ − B_yB_y′/4 = −(3/4)εs_ys_y′ ≠ 0. So along every component of the graph of these pairs the
    vectors (a_y, b_y) are real up to one common phase. An edge y ~ z between Y and Z has no common A-neighbour.
    If y ∈ Y and z ∈ Z are not adjacent and have no common A-neighbour, then
    ⟨g_y|E|g_z⟩ = ⟨g_y|l⟩⟨l|g_z⟩ + ⟨P_Rg_y|P_Rg_z⟩/2 = −(3/2)s_ys_z.
(g) (Local identity.) For a ∈ A, N = N_Y(a) and W_a as in (c),
    χW_a = 9Σ_{a′≠a}c_a′m(N ∩ N_Y(a′)) − (2 + u_a)f_Y(a) + Σ_{y∈N}(1 − U_y)Φ_y².

*Proof.* E vanishes on ψ and on the planes T_j (Lemma 3.74(a)). R reduces the three projectors; on R, P = 0,
Π_A = ll†, Π_Y = P_{Y_R} and Π_Z = P_{Z_R}.
(a) By Theorem 3.76(b)(3), Π_Yl = √ν_Y ŷ_1, Π_Zl = √ν_Z ẑ_1 and Π_Yẑ_1 = ⟨ŷ_1|ẑ_1⟩ŷ_1 + ⟨ŷ_2|ẑ_1⟩ŷ_2 = τ_Yŷ_2.
So h = l + Π_Yl + Π_Zl − (3/2)l is as stated and 2Π_Yh = −√ν_Y ŷ_1 + 2√ν_Y ŷ_1 + 2√ν_Z τ_Yŷ_2 = √ν_Y ŷ_1 + χŷ_2.
⟨l|g_y⟩ = ⟨Π_Yl|g_y⟩ and φ_y = ⟨2Π_Yh|g_y⟩ give the next two formulas, and Σ_y|φ_y|² = ‖2Π_Yh‖² ≤ 4‖h‖² = 1
(Proposition 3.75). Let v = a_yŷ_1 + b_yŷ_2 be the R-component of g_y. Then u_y = 4‖Eg_y‖² = 4‖Ev‖² and
Ev = (Π_A + Π_Z − 1/2)v. As (Π_A + Π_Z − 1/2)² = 1/4 + Π_AΠ_Z + Π_ZΠ_A, u_y = ‖v‖² + 8 Re⟨Π_Av|Π_Zv⟩. Here
Π_Av = √ν_Y a_yl and ⟨l|Π_Zv⟩ = √ν_Z⟨ẑ_1|v⟩ = √ν_Z τ_Yb_y, so u_y = |a_y|² + |b_y|² + 4√ν_Y χ Re(ā_yb_y), the
first form; √ν_Y A_y = Φ_y − χB_y gives the second. The trine part of g_y has squared norm 1 − c_y − ‖v‖². Finally
G ≥ 0 because 2√ν_Y χ ≤ ν_Y + χ² ≤ 1; 9c_y + (a_y, b_y)†G(a_y, b_y) = 9c_y + u_y = 1 (Lemma 1.1); and Σ_y(s_y, a_y,
b_y)(s_y, a_y, b_y)† is the identity of C³, because ψ, ŷ_1, ŷ_2 are orthonormal vectors of S_Y.
(b) On T_j the A-line and the Y-line are at 60°, so Π_YΠ_AΠ_Y is 1/4 on the Y-line; on R it is
Π_Yll†Π_Y = ν_Y ŷ_1ŷ_1†; and S_Y is the sum of Cψ, the Y-lines and Y_R. Take the entry at (y, y′), with
⟨g_y|g_y′⟩ = 0; in ⟨g_y|Π_A|g_y′⟩ = Σ_a⟨g_y|g_a⟩⟨g_a|g_y′⟩ only common A-neighbours contribute.
(c) ŷ_2 = Σ_yb̄_yg_y and Π_Aŷ_2 = ⟨l|ŷ_2⟩l = 0, so (b̄_y) lies in the kernel. The matrix times its adjoint is
the matrix of Π_AΠ_YΠ_A = P + P_U/4 + ν_Y ll† (Proposition 3.75(a) with κ_Y = 0, by (g) there), whose eigenvalues
1, 1/4 (eight times) and ν_Y are positive; so the rank is 10. Insert the edge formula of Proposition 3.75(b) in
Σ_y⟨g_a|g_y⟩b̄_y = 0 and in Σ_y⟨g_a|g_y⟩ā_y = ⟨g_a|ŷ_1⟩ = ⟨g_a|l⟩⟨l|ŷ_1⟩ = √ν_Y λ̄_a, and use φ_yb̄_y = B_yΦ_y.
(d) Use Proposition 3.75(c) and (d) with κ_Y = 0, |λ_a|² = u_a, 9f_A(y) = n_y − U_y, 9f_Y(a) = n_a − U_a and
φ̄_y⟨v_1|g_y⟩ = Φ_y√ν_Y A_y = Φ_y(Φ_y − χB_y). Note U_y ≤ Σ_au_a = 1. If n_y = 4, then U_y < 1, since U_y = 1 would
make the six events of A outside N_A(y) rigid, against Theorem 3.1 (|Y| = 11). So n_y ≥ 4 gives n_y − 3 − U_y > 0, and
the first identity gives χB_yΦ_y > 0. Finally Σ_yB_yΦ_y = Σ_yφ_yb̄_y = ⟨2Π_Yh|ŷ_2⟩ = χ.
(e) Let x_a = (3s_a, λ_a) ∈ C², so Σ_{a∈A}x_ax_a† = diag(9, 1) (as Σ_as_aλ_a = 0 and Σ_a|λ_a|² = 1). Put
f = f_A(y), σ = Σ_{a∈N_A(y)}s_aλ_a and Λ = Σ_{a∈N_A(y)}x_ax_a† = [[9f, 3σ̄], [3σ, U_y]]. The edge formula reads
⟨g_a|g_y⟩ = x_a†(s_y, φ_y), so Λ(s_y, φ_y) = Σ_{a∈N_A(y)}x_a⟨g_a|g_y⟩ = (3s_y, ⟨l|g_y⟩) (compare Lemma 3.59). The
second row gives 3σs_y = √ν_Y a_y − U_yφ_y = e^{iθ_y}Ψ_y, and the first row times s_y gives 9fc_y + Φ_yΨ_y = 3c_y,
which is the first formula. As Λ ≥ 0 and diag(9, 1) − Λ ≥ 0, |σ|² ≤ fU_y and |σ|² ≤ (1 − f)(1 − U_y); with
Ψ_y² = 9c_y|σ|² these are the two bounds. n_y = 10 is impossible, since Λ = diag(9, 1) would give 9s_y = 3s_y. For
n = n_y ≥ 4 the left side of the first formula is positive by (d), so Φ_yΨ_y ≠ 0; squaring this formula and inserting
the two bounds on Ψ_y² gives the first bound on Φ_y². For the second one minimise over U ∈ [0, 1) the larger of the
quotients (n − 3 − U)²/((n − U)U) and (n − 3 − U)²/((9 − n + U)(1 − U)), which are equal at U = (9 − n)/8. For n = 5,
6, 7 the minimum is there and equals (9n − 33)²/((9n − 9)(9 − n)); for n = 8 and n = 9 it is the minimum of the second
quotient, at U = 1/5 and U = 6/11; for n = 4 the infimum 0 is approached as U → 1. Now use Σ_yΦ_y² = ν_Y + χ².
(f) The first claim is Proposition 3.75(f) with κ_X = 0. If y ≠ y′ have no common A-neighbour, the left side of the
formula in (b) is 0, so (3/4)s_ys_y′ + ε((ν_Y − 1/4)A_yA_y′ − B_yB_y′/4) = 0 with a real bracket; hence the bracket
is not 0, and ε is real. An edge y ~ z has no common A-neighbour by triangle-freeness. If y and z are not adjacent
and have no common A-neighbour, then ⟨g_y|F|g_z⟩ = 2⟨g_y|g_z⟩ + ⟨g_y|Π_A|g_z⟩ = 0, so ⟨g_y|E|g_z⟩ = −(3/2)s_ys_z.
On the other hand only the R-components P_Rg_y ∈ Y_R and P_Rg_z ∈ Z_R contribute to ⟨g_y|E|g_z⟩, and
E = ll† + P_{Y_R} + P_{Z_R} − 3/2 on R.
(g) Sum the first identity of (d) over y ∈ N. Here Σ_{y∈N}c_yn_y = f_Y(a) + Σ_{a′≠a}m(N ∩ N_Y(a′)),
Σ_{y∈N}c_yU_y = u_af_Y(a) + Σ_{a′≠a}u_a′m(N ∩ N_Y(a′)) and 1 − u_a′ = 9c_a′. ∎

By Theorem 3.76(c), eight common trine planes in (10,11,11) are excluded as soon as D_Y or D_Z is shown to be
connected. For this every proper component of one of the two graphs must be excluded; isolated vertices are one case.
Whether the column sign f_A(y) ≤ 1/3, i.e. Φ_yΨ_y ≥ 0, or the degree bound n_y ≤ 3 fails for some y is not decided:
(d) only shows that the sufficient condition B_yΦ_y ≤ 0 fails for some y. In the rigid pattern of Lemma 3.54 (nine
events of probability 1/9 any two of which have common neighbours of total probability 1/12, with f_Y = 1/3 and Φ = 0)
the right side of (g) is 0.

Checks: `search/minimality_work/round5/eightplanes/check_tail.py` ((a)–(c) on 12 synthetic tails with d = 20,
21, 22, to 2.6·10⁻¹⁴, and the general forms of (b)–(d) on the 12 rank-one cases of the test realizations,
to 9.1·10⁻¹⁵), `check_degphi.py` ((e), to 2.2·10⁻¹⁵) and `check_local.py` ((g), to 4.1·10⁻¹⁵); the referee's
`search/minimality_work/round5/verify-eightplanes/ref_synth.py` ((a)–(c) and the operator part of (f) on 30
independent models with χ between 0.095 and 0.777, to 1.4·10⁻¹⁴), `ref_events.py` (own code for the identities
on events, to 9.1·10⁻¹⁵) and `ref_algebra.py` (the substitutions with χ and the values ρ_n, exactly). In the test
realizations the terms with χ vanish, so these have no event-level test.

The last two statements concern an aligned pair (A, Y) again, in the notation of Propositions 3.79–3.81 (C is an
operator). Put K̃ = P − C̃, so that Kη_z = Π_AΠ_Yg_z and K̃η_y = Π_AΠ_Zg_y (proof of Proposition 3.79(d)), and
M_X = Π_AΠ_XΠ_A for X ∈ {Y, Z}. Vectors of S_A are identified with their coordinate columns in the basis (g_a), and
1_N is the indicator vector of N ⊆ A. The pair has a **mixed profile** if every κ_j is 1/3 or 2/3 and both values
occur. Then m is the number of j with κ_j = 1/3 (1 ≤ m ≤ 8), and P_1, P_2 are the projectors onto the spans of the
u_j with κ_j = 1/3 and with κ_j = 2/3; so I = P + P_1 + P_2, C = P_1/3 + (2/3)P_2 and C̃ = P_1 + P_2/4. For every m
the condition Σ_j(κ_j − 1/2)² = 1/4 of Corollary 3.62 (σ_AY = 0) holds, and no mixed profile lies in a box of
Theorem 3.81(d). As q_j = 1/9 for all j, (L) gives c_a = (1 − c_a)/9 for a ∈ A, i.e. c_a = 1/10 and ψ = 1_A/√10.

**Proposition 3.87 (aligned pairs: cross pairs, zero blocks, mixed profile).** Let (A, Y) be aligned.
(a) (Cross pairs.) For a ∈ A, y ∈ Y and z ∈ Z,
    ⟨g_a|g_y⟩ = s_as_y + Σ_jκ_jā_jb_j,  ⟨g_a|Π_Z|g_y⟩ = s_as_y − Σ_jλ_j²ā_jb_j;
    ⟨g_a|g_z⟩ = s_as_z + Σ_jλ_jā_jc_j,  ⟨g_a|Π_Y|g_z⟩ = s_as_z − Σ_jκ_jλ_jā_jc_j;
    ⟨g_y|g_z⟩ = s_ys_z − Σ_jλ_jb̄_jc_j + ⟨r_y|r_z⟩,  ⟨g_y|Π_A|g_z⟩ = s_ys_z + Σ_jκ_jλ_jb̄_jc_j.
    In each line the first number is 0 if the two events are not adjacent, and the second is 0 if they are.
    So for every a ∈ A, ⟨g_a|η_z⟩ = 0 or ⟨g_a|Kη_z⟩ = 0, and ⟨g_a|η_y⟩ = 0 or ⟨g_a|K̃η_y⟩ = 0. Moreover
    ⟨g_y|g_z⟩ = ⟨η_y|K⁻¹|η_z⟩ + ⟨r_y|r_z⟩.
(b) (Zero blocks.) |N_A(z)| + |N_Y(z)| ≤ |Y| for z ∈ Z, |N_A(y)| + |N_Z(y)| ≤ |Z| for y ∈ Y, and
    |N_Y(a)| + |N_Z(a)| ≤ |Y| + |Z| − 10 + min(dim Y_s, dim Z_s) for a ∈ A. The last bound is 12 if (|Y|, |Z|) is
    (10, 12) or (12, 10), and 13 if it is (11, 11).
In (c) and (d) the profile is mixed.
(c) (Low-rank form.) Let T_Y be the 10 × |Y| matrix with the entries ⟨g_a|g_y⟩ on the A–Y edges and 4⟨g_a|Π_Z|g_y⟩
    elsewhere, and T_Z the 10 × |Z| matrix with the entries 2⟨g_a|g_z⟩ on the A–Z edges and 3⟨g_a|Π_Y|g_z⟩ elsewhere.
    With G_AY, G_AZ and Φ as in Proposition 3.79(e), T_Y = (5P − 3P_1)G_AY = (5P + P_1)Φ and T_Z = (5P + P_1)G_AZ.
    Both matrices have rank m + 1, and their columns span the sum of C·1_A and the range of P_1.
(d) (Sets of size 4.) Consider the sets N ⊆ A with |N| = 4 and P_1 1_N = 0; by Theorem 3.88(b) every A-neighbourhood
    of size 4 of a Z-event is one. The vectors 1_A and 1_N lie in ker P_1, which has dimension 10 − m. For m = 8 there
    is at most one such set. For m = 7 there are at most two, and if there are two, N_1 ≠ N_2, then ker P_1 is spanned
    by 1_A, 1_{N_1} and 1_{N_2}, so P_1 is determined.

*Proof.* (a) By the block maps in the proof of Proposition 3.79(c), Π_Zg_y = s_yψ − Σ_jλ_jb_jm_j + P_{Z_s}r_y,
Π_Yg_z = s_zψ − Σ_jλ_jc_jv_j + P_{Y_s}r_z and Π_Ag_z = s_zψ + Σ_jλ_jc_ju_j. With ⟨u_j|v_j⟩ = κ_j, ⟨u_j|m_j⟩ = λ_j
and ⟨v_j|m_j⟩ = −λ_j this gives the six formulas. The first number of a line is the overlap of the two events; the
second is a sum over their common neighbours in the third context, and adjacent events have none. The entries of
Kη_z and of K̃η_y at a are ⟨g_a|Π_Y|g_z⟩ and ⟨g_a|Π_Z|g_y⟩. The last formula follows from K⁻¹ = P − Σ_jκ_j⁻¹u_ju_j†,
η_y = s_yψ + Σ_jκ_jb_ju_j and η_z = s_zψ + Σ_jλ_jc_ju_j.
(b) Let V_A, V_Y and V_Z be the matrices with ten rows and with the columns (s_a, a_1, …, a_9), (s_y, b_1, …, b_9)
and (s_z, c_1, …, c_9). V_A is unitary, and V_Y, V_Z have orthonormal rows (coordinates of orthonormal vectors of S_Y,
S_Z), so their kernels have dimensions |Y| − 10 and |Z| − 10. For index sets S ⊆ A and T ⊆ Y, V_A[S] and V_Y[T] denote
the submatrices with these columns. If no event of S is adjacent to one of T, then V_A[S]†diag(1, κ_j)V_Y[T] = 0
by (a), so rank V_Y[T] ≤ 10 − |S|. Since rank V_Y[T] ≥ |T| − (|Y| − 10), |S| + |T| ≤ |Y|. By triangle-freeness
this applies to S = N_A(z) and T = N_Y(z). The same argument with diag(1, λ_j) and V_Z gives the second bound. For
T = N_Y(a) and T′ = N_Z(a), (a) gives V_Y[T]†diag(1, −λ_j)V_Z[T′] = −(⟨r_y|r_z⟩)_{y∈T, z∈T′}, a matrix of rank at most
ρ = min(dim Y_s, dim Z_s). By Sylvester's inequality rank V_Y[T] + rank V_Z[T′] ≤ 10 + ρ, and the two ranks are at
least |T| − |Y| + 10 and |T′| − |Z| + 10; this is the third bound. Here dim Y_s = |Y| − 10 and dim Z_s = |Z| − 10, so
ρ is 0, 0 and 1 in the three cases (10, 12), (12, 10) and (11, 11).
(c) K = P − C = (5/3)P − (2/3)I + P_1/3 and 4K̃ = 5P − I − 3P_1. The columns of G_AY are the η_y, so
K̃G_AY = (⟨g_a|Π_Z|g_y⟩), which vanishes on the edges, while G_AY vanishes off the edges; hence T_Y = G_AY + 4K̃G_AY
= (5P − 3P_1)G_AY. In the same way KG_AZ = (⟨g_a|Π_Y|g_z⟩) and T_Z = 2G_AZ + 3KG_AZ = (5P + P_1)G_AZ. As G_AY = KΦ
(Proposition 3.79(e)) and K = −1/3 on the range of P_1, (5P − 3P_1)K = 5P + P_1. G_AY and G_AZ have rank 10, because
G_AYG_AY† = K² and G_AZG_AZ† = (I + K)/2 are invertible (Proposition 3.79(c)). So both ranks are m + 1, and both
column spaces are the range of 5P + P_1.
(d) P_1 1_A = √10 P_1ψ = 0. Let m = 8. Then ker P_1 ⊖ C·1_A is a line, and it contains 1_N − (2/5)1_A for each of
the sets. For two of the sets one of these vectors is a multiple t of the other; both have exactly the entries 3/5
and −2/5, so t = 1, and the sets are equal. Let m = 7 and N_1 ≠ N_2. Since |N_1 ∪ N_2| ≤ 8, the vectors 1_A, 1_{N_1},
1_{N_2} are linearly independent, so they span ker P_1. The indicator vector of a third set of this kind is therefore
constant on N_1 ∩ N_2, N_1 ∖ N_2, N_2 ∖ N_1 and A ∖ (N_1 ∪ N_2), with values p, q, r, s and p + s = q + r. The
solutions with values 0 and 1 are ∅, N_1, N_2, A ∖ N_1, A ∖ N_2 and A, and only N_1 and N_2 have four elements. If
N_1 ∩ N_2 = ∅, there is no value p and no condition, but the only union of the sets N_1, N_2 and A ∖ (N_1 ∪ N_2), of
sizes 4, 4 and 2, with four elements is again N_1 or N_2. ∎

**Theorem 3.88 (aligned pairs with a mixed profile; (h) and (i) computer-assisted).** Let (A, Y) be aligned with a
mixed profile. Then |Z| ≠ 10; if (|Y|, |Z|) = (11, 11), then m ∈ {3, 4, 5, 6}; and if (|Y|, |Z|) = (10, 12), then
m ≤ 6. In detail, let U(m) = min(⌊2m − m²/5⌋, ⌊(25/8)((9 − m) − (9 − m)²/10)⌋), i.e. U(1), …, U(8) = 1, 3, 4, 4, 5, 4,
4, 2. Let c_z^{(1)} and b_y^{(1)} be the vectors of the c_j, resp. b_j, with κ_j = 1/3, and c_z^{(2)}, b_y^{(2)} those
with κ_j = 2/3. F_4 is the set of the z ∈ Z with |N_A(z)| = 4, and n_4 = |F_4|.
(a) (Closed forms.) 10c_x = 1 − ‖r_x‖² for x ∈ Y ∪ Z, M_Z = (5/6)P + I/6 + P_1/6, M_Y = (5/9)P + (4/9)I − P_1/3 and
    Γ = (10/9)P − I/9.
(b) (A-neighbourhoods of Z-events.) |N_A(z)| ∈ {3, 4}. If N = N_A(z) has four events, then P_1 1_N = 0 and
    η_z = (5/2)s_zs_N. For z, z′ ∈ F_4 with k = |N_A(z) ∩ N_A(z′)| the frame vectors ζ_z = (s_z, c_1, …, c_9)
    of Theorem 3.80(d) satisfy ⟨ζ_z|ζ_z′⟩ = (5/8)s_zs_z′(6k − 8). If a ≠ b in A have no common Z-neighbour, then
    (P_1)_ab = −1/2 and (P_2)_ab = 2/5; there are at most U(m) such pairs.
(c) (Size 4 and size 3.) |N_A(z)| = 4 iff c_z^{(1)} = 0 iff η_z = (5/2)s_zs_N with N = N_A(z), and |N_A(z)| = 3
    implies ‖c_z^{(1)}‖² ≥ 5c_z. So the Z-events with three A-neighbours have total probability at most m/5,
    n_4 ≥ 10 − 2m, and 3|Z| + 3n_4 ≥ 45 − U(m); in particular n_4 ≥ 2 if |Z| = 12, and n_4 ≥ 3 if |Z| = 11.
(d) (A-neighbourhoods of Y-events.) |N_A(y)| ∈ {2, 3, 4, 5}. With N = N_A(y): |N| = 2 iff b_y^{(1)} = 0, and then
    P_1 1_N = 0 and η_y = 5s_ys_N; |N| = 5 iff b_y^{(2)} = 0, and then P_2 1_N = 0 and η_y = 2s_ys_N. For the vectors
    ω_y = (s_y, −b_1, …, −b_9) of two such events with k common A-neighbours, ⟨ω_y|ω_y′⟩ is (5/2)s_ys_y′((9/4)k − 1/2)
    if both have two A-neighbours, (2/5)s_ys_y′(9k − 20) if both have five, and s_ys_y′ if one has two and the other
    five; it is never 0. So if |Y| = 10, at most one Y-event has two or five A-neighbours.
(e) (Mass of F_4.) If n_4 ≥ 2, then, with k_zz′ = |N_A(z) ∩ N_A(z′)| and the sum over the pairs {z, z′} ⊆ F_4,
    10Σ_{z∈F_4}c_z ≤ (1/(n_4 − 1))Σ_{{z,z′}}16/(8 + |4 − 3k_zz′|) ≤ (8/9)n_4. Hence n_4 ≥ (45/4)(1 − m/5).
(f) (Two classes.) Let |Z| = 11, let e be a unit vector spanning Z_s, and put τ_z = ⟨e|g_z⟩/√(10c_z) for z ∈ F_4. Then
    τ̄_zτ_z′ = (4 − 3k_zz′)/8 for z ≠ z′ in F_4, and F_4 is the disjoint union of two classes (one may be empty) such
    that z ≠ z′ are in the same class iff k_zz′ ≤ 1. A class has at most five events, and if one has five, the other
    is empty. The class sizes n_+ and n_− satisfy (3 − n_+)(3 − n_−) ≤ U(m) − 3. With T_z = |τ_z|², ε_z = ±1 on the
    two classes, n_3 = 11 − n_4 and X_3 = Σ_{|N_A(z)|=3}c_z, (1/10)(Σ_{z∈F_4}ε_z√T_z/(1 + T_z))² ≤ X_3(n_3 − 10X_3).
(g) There is no mixed profile with |Z| = 10. So the case (12, 10) is excluded for every m.
(h) (Computer-assisted.) In the case (11, 11) there is no mixed profile with m ∈ {1, 2, 7, 8}.
(i) (Computer-assisted.) Let (|Y|, |Z|) = (10, 12). Then c_y = 1/10 for y ∈ Y, and (Y, A) is aligned with the same
    κ_j, so all statements hold with A and Y exchanged. For z ∈ Z, |N_Y(z)| = 4 iff |N_A(z)| = 4, and then the unitary
    matrix Φ of Proposition 3.79(e) maps the indicator vector of N_Y(z) to that of N_A(z), and T_Y maps it to 2·1_A.
    There is no mixed profile with m ∈ {7, 8}.
Open are the case (11, 11) with m = 3, …, 6 and the case (10, 12) with m = 1, …, 6.

*Proof.* (a) By (L), 9c_x = Σ_j|x_j|² = 1 − c_x − ‖r_x‖². With P_2 = I − P − P_1, C = (2/3)(I − P) − P_1/3, and
Proposition 3.79(c) gives M_Z = (I + P − C)/2, M_Y = P + C² = P + P_1/9 + (4/9)P_2 and Γ = P − (I − P)/9.
(b) Theorem 3.81(a) with κ_− = 1/3 and κ_+ = 2/3 gives f_A(z) ∈ [1/4, 2/5], and c_a = 1/10, so |N_A(z)| ∈ {3, 4}.
Let |N| = 4, so f = ‖s_N‖² = 2/5. As C ≤ (2/3)(I − P), C_N ≤ B_N := (2/3)(I_N − s_Ns_N†), and both are positive
definite. So C_N⁻¹ ≥ B_N⁻¹ and 1 = s_N†C_N⁻¹s_N ≥ s_N†B_N⁻¹s_N = (3/2)f/(1 − f) = 1 (Proposition 3.79(d)). Equality
gives C_N⁻¹s_N = B_N⁻¹s_N = (5/2)s_N, so η_z = (5/2)s_zs_N. Then ⟨s_N|C|s_N⟩ = (2/5)f = 4/25 = (2/3)(f − f²)
= ⟨s_N|(2/3)(I − P)|s_N⟩, and (2/3)(I − P) − C = P_1/3 ≥ 0 gives P_1s_N = 0. In the basis (ψ, u_j), ζ_z
= M_Z^{−1/2}η_z (proof of Theorem 3.80(d)) and M_Z⁻¹ = P + 3P_1 + 6P_2. For N = N_A(z) and N′ = N_A(z′), 1_N†P 1_N′
= 16/10, P_1 1_N′ = 0 and 1_N†P_2 1_N′ = k − 16/10; so ⟨ζ_z|ζ_z′⟩ = (25/4)s_zs_z′(1/10)(16/10 + 6(k − 16/10)).
For a ≠ b without a common Z-neighbour 0 = (M_Z)_ab = 1/12 + (P_1)_ab/6, and (P_2)_ab = −1/10 − (P_1)_ab. Each such
pair contributes 2·(1/4) to Σ_{a≠b}|(P_1)_ab|² = m − Σ_a(P_1)_aa² ≤ m − m²/10, and 2·(4/25) to the same sum for P_2,
which is at most (9 − m) − (9 − m)²/10. This gives U(m).
(c) η_z = s_zψ + Σ_jλ_jc_ju_j with λ_j² = 1/3 for κ_j = 1/3 and 1/6 for κ_j = 2/3. If |N| = 4, then P_1η_z = 0
by (b), i.e. c_z^{(1)} = 0. If c_z^{(1)} = 0, then Kη_z = (5/3)s_zψ − (2/3)η_z, which vanishes on N by
Proposition 3.87(a); so η_z = (5/2)s_zs_N. And η_z = (5/2)s_zs_N gives s_z = ⟨ψ|η_z⟩ = (5/2)s_zf_A(z), so |N| = 4. Now
‖c_z^{(1)}‖² + ‖c_z^{(2)}‖² = 9c_z gives ‖η_z‖² = c_z + ‖c_z^{(1)}‖²/3 + ‖c_z^{(2)}‖²/6 = (5/2)c_z + ‖c_z^{(1)}‖²/6,
and Σ_{a∈N}⟨g_a|g_z⟩ = √10 Σ_as_a⟨g_a|g_z⟩ = √10 s_z. If |N| = 3, Cauchy–Schwarz gives 10c_z ≤ 3‖η_z‖²,
i.e. ‖c_z^{(1)}‖² ≥ 5c_z. Since the m_j lie in S_Z, Σ_z‖c_z^{(1)}‖² = m, which gives the bound m/5; the rest
1 − m/5 of the probability lies on F_4, where c_z ≤ 1/10 by (a). Say that z covers the pairs of events of A
in N_A(z); these are three or six pairs. By (b) at least 45 − U(m) ≥ 40 of the 45 pairs of A are covered, so
3(|Z| − n_4) + 6n_4 ≥ 45 − U(m).
(d) Theorem 3.81(a) gives f_A(y) ∈ [1/5, 1/2], so 2 ≤ |N_A(y)| ≤ 5. Proceed as in (b) with (1/4)(I − P) ≤ C̃ ≤ I − P.
For |N| = 2, f = 1/5, 1 = s_N†C̃_N⁻¹s_N ≤ 4f/(1 − f) = 1, so C̃_N⁻¹s_N = 5s_N, and C̃ − (I − P)/4 = (3/4)P_1
gives P_1s_N = 0. For |N| = 5, f = 1/2, 1 ≥ f/(1 − f) = 1, so C̃_N⁻¹s_N = 2s_N, and (I − P) − C̃ = (3/4)P_2 gives
P_2s_N = 0. As η_y = s_yψ + Σ_jκ_jb_ju_j, b_y^{(1)} = 0, resp. b_y^{(2)} = 0. Conversely K̃η_y is (5/4)s_yψ − η_y/4 if
b_y^{(1)} = 0 and 2s_yψ − η_y if b_y^{(2)} = 0. It vanishes on N, so η_y = 5s_ys_N, resp. 2s_ys_N, and s_y = ⟨ψ|η_y⟩
gives f = 1/5, resp. 1/2. ω_y is the coordinate vector of K⁻¹η_y, and K⁻² = P + 9P_1 + (9/4)P_2; insert η_y, with
1_N†P 1_N′ = |N||N′|/10 and 1_N†1_N′ = k. If |Y| = 10, then Y_s = 0 and the ω_y are orthonormal.
(e) For z ∈ F_4 let r̂_z = r_z/√(10c_z) and T_z = ‖r̂_z‖²; then c_z = 1/(10(1 + T_z)) by (a). For z ≠ z′ in
F_4, 0 = ⟨g_z|g_z′⟩ = ⟨ζ_z|ζ_z′⟩ + ⟨r_z|r_z′⟩ and (b) give ⟨r̂_z|r̂_z′⟩ = (4 − 3k_zz′)/8. This is a non-zero
number of modulus at most 1, so T_zT_z′ ≥ (4 − 3k_zz′)²/64. For t, t′ > 0 with tt′ = p, 1/(1 + t) + 1/(1 + t′)
= (2 + t + t′)/(1 + p + t + t′). This is at most 1 if p ≥ 1; if p ≤ 1, it does not increase with t + t′ ≥ 2√p, so it
is at most 2/(1 + √p). So 10(c_z + c_z′) = 1/(1 + T_z) + 1/(1 + T_z′) ≤ 16/(8 + |4 − 3k_zz′|) ≤ 16/9 for every pair.
Sum over the pairs, where every z occurs n_4 − 1 times, and use Σ_{z∈F_4}c_z ≥ 1 − m/5 from (c).
(f) Here r̂_z = τ_ze, so τ̄_zτ_z′ = (4 − 3k_zz′)/8 is real and not 0, and by (c) n_4 ≥ 3. So τ_z = ε_z√T_z e^{iθ}
with one phase θ and ε_z = ±1, and ε_zε_z′ is the sign of 4 − 3k_zz′; the classes are the two values of ε_z. For
sets of four in the ten events of A that pairwise meet in at most one event, let r_p be the number of the sets
that contain p ∈ A. Six such sets would have Σ_pr_p = 24, so Σ_pr_p(r_p − 1)/2 ≥ 18, but this sum counts pairs of
sets, at most 15. For five such sets Σ_pr_p = 20 and Σ_pr_p(r_p − 1)/2 ≤ 10 force r_p = 2 for all p; then a further
set N′ of four events meets them in Σ_{p∈N′}r_p = 8 < 5·2 events in total, so it does not meet all five in at
least two events. This proves the claims on classes of size five. A pair of A lies in at most one neighbourhood of
each class. Two events of different classes have a common pair, and a pair that lies in two of the neighbourhoods
determines the two events. So the events of F_4 cover at most 6n_4 − n_+n_− pairs of A, all Z-events cover
at most 6n_4 − n_+n_− + 3(11 − n_4) = 42 − (3 − n_+)(3 − n_−), and by (b) this is at least 45 − U(m). Finally
ψ ⊥ e gives Σ_zs_z⟨e|g_z⟩ = 0. For z ∈ F_4, s_z⟨e|g_z⟩ = √10 c_zτ_z = τ_z/(√10(1 + T_z)). For the other events
|⟨e|g_z⟩|² = 1 − 10c_z, so by Cauchy–Schwarz |Σ_{|N_A(z)|=3}s_z⟨e|g_z⟩|² ≤ X_3(n_3 − 10X_3).
(g) If |Z| = 10, then Z_s = 0 and the ζ_z are orthonormal. By (b) two events of F_4 would need 6k = 8, so n_4 ≤ 1, and
Z covers at most 6 + 9·3 = 33 pairs of A. So at least 12 pairs have no common Z-neighbour, against U(m) ≤ 5.
(h) Let n_+ ≥ n_−. For m = 1, n_4 ≥ 8 by (c), so n_+ = n_− = 4 by (f), and 1 ≤ U(1) − 3 = −2 is false. For m = 2,
n_4 ≥ 7 by (e), so (n_+, n_−) is (4, 4) or (4, 3). (4, 4) violates 1 ≤ U(2) − 3 = 0. For (4, 3), nine pairs
of F_4 lie in one class, with |4 − 3k_zz′| ≥ 1, and twelve pairs do not, with |4 − 3k_zz′| ≥ 2; so (e) gives
10Σ_{z∈F_4}c_z ≤ (1/6)(9·16/9 + 12·16/10) = 88/15 < 6, while (c) gives at least 10 − 2m = 6. For m = 7 and m = 8 the
events of F_4 have at most two, resp. one, A-neighbourhoods (Proposition 3.87(d)), and Σ_N(k_N − 1) ≤ |Z| − 10 = 1
(Theorem 3.80(d)). So n_4 ≤ 3, resp. n_4 ≤ 2, while n_4 ≥ 3 by (c). It remains m = 7 and n_4 = 3. (n_+, n_−) = (2, 1)
violates 2 ≤ U(7) − 3 = 1. So the three events form one class; their neighbourhoods pairwise meet in at most one
event, so they are three distinct sets: a contradiction. `count_mix.py` and `count_mix2.py` run through all (m, n_+,
n_−) in exact arithmetic. The first one excludes m = 1, the second one m = 1 and m = 2. For m = 7 and n_4 = 3 they
leave only (n_+, n_−) = (3, 0); so m = 7 and m = 8 rest on the argument above and not on the scripts.
(i) Y_s = 0, so c_y = 1/10 by (a). The blocks of (Y, A) are (v_j, u_j, κ_j) with the vectors p_j and −m_j, there
are no sectors, and σ = 0. So (Y, A) is aligned with the same profile, and c_z^{(1)} only changes its sign; by
(c) for both pairs, |N_Y(z)| = 4 iff |N_A(z)| = 4. For z ∈ F_4, (c) gives Σ_{a∈N_A(z)}g_a = (2√10/(5s_z))η_z and
Σ_{y∈N_Y(z)}g_y = (2√10/(5s_z))Π_Yg_z. As Π_A(2Π_Z − 1) maps ψ to ψ and v_j to −u_j (proof of Proposition 3.79(e)),
it maps Π_Yg_z = s_zψ − Σ_jλ_jc_jv_j to η_z; this is the claim on Φ. (5P + P_1) 1_{N_A(z)} = 5·(4/10)·1_A gives the
claim on T_Y = (5P + P_1)Φ. For m, let n = |N_A(y)|. As in (c), ‖η_y‖² = c_y + ‖b_y^{(1)}‖²/9 + (4/9)‖b_y^{(2)}‖²
= 5c_y − ‖b_y^{(1)}‖²/3 and 10c_y ≤ n‖η_y‖², so ‖b_y^{(1)}‖² ≤ 15(1 − 2/n)c_y, which is 0, 1/2, 3/4, 9/10 for n = 2,
3, 4, 5. By (d) at most one y has n ∈ {2, 5}, so m = Σ_y‖b_y^{(1)}‖² ≤ 9·(3/4) + 9/10 = 153/20 < 8.
Let m = 7. By Proposition 3.87(d) the events of F_4 have at most two A-neighbourhoods, and n_4 ≥ 2 by (c). Z covers at
least 45 − U(7) = 41 pairs of A. With one neighbourhood it would cover at most 6 + 30 = 36, and with two and n_4 ≥ 3
at most 12 + 27 = 39. So n_4 = 2, the two neighbourhoods N_1 ≠ N_2 are different, and 12 − k(k − 1)/2 + 30 ≥ 41 gives
k = |N_1 ∩ N_2| ≤ 2. By Proposition 3.87(d), I − P_1 is the projector onto the span of 1_A, 1_{N_1}, 1_{N_2}, and by
(b) a pair without a common Z-neighbour has (P_1)_ab = −1/2. For k = 0 the span is that of the indicator vectors of
N_1, N_2 and the set A_0 of the other two events. So P_1 has the off-diagonal entries −1/4 within N_1 and within N_2,
−1/2 at the pair A_0, and 0 otherwise; the 32 pairs between different ones of N_1, N_2 and A_0 must be covered by
the ten Z-events with three A-neighbours, which cover at most 30 pairs. For k = 1 and k = 2 the off-diagonal entries
of P_1 are ±1/18, ±1/6, −5/18 and ±1/14, ±1/7, −3/14, −5/14 (`check_m7.py`, exact), so all 45 pairs must be covered,
but at most 42 are. ∎

Checks: `search/minimality_work/round5/aligned2/check_mix.py` (Proposition 3.87(a) on 60 synthetic aligned
configurations, to 3.4·10⁻¹⁶, and the identities for mixed profiles, to 10⁻¹⁴), `check_pair.py` (the inequality
in (e)), and the exact scripts `count_mix.py`, `count_mix2.py` and `check_m7.py`, each with its log. The referee's
`search/minimality_work/round5/verify-aligned2/vcheck.py` re-implements all of this independently (40 synthetic
aligned configurations, 1.5·10⁻¹⁵; the exact case checks of (h) and (i); the packing argument of (f) by brute
force), and `vgenuine.py` checks the general consequences of triangle-freeness that the proofs use on the 21 test
realizations (4.1·10⁻¹⁵). No aligned realization with nine blocks is known, so the statements on neighbourhoods have
no event-level test.

**Open questions.** Rank one on a 10-event context of an open partition is not excluded, and the conjecture that it
never occurs is open. What remains is seven planes in all four partitions (smallest instance: dimension 19), where
(10,10,x) needs an event of degree at least 4 between the other two contexts (Corollary 3.85), and the eight-plane
case of (10,11,11) (Theorem 3.76(b), Proposition 3.86), which is excluded as soon as D_Y or D_Z is shown to be
connected. The aligned case is open outside the boxes of Theorem 3.81, except for the mixed profiles excluded in
Theorem 3.88; mixed profiles are open in the case (11, 11) for m = 3, …, 6 and in the case (10, 12) for m = 1, …, 6.
The sector case q_A ∥ q_B of Theorem 3.77 contains every split of a dimension-19 realization. It is also open whether
every cross degree is at least 2 in dimension 19; Proposition 3.83 gives the quantitative constraints.

## 8. Which pairs extend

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

## 9. Smaller facts and routes that do not close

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
  `verify_D8.py` the last identity on the realizations with a one-line E-image. Theorem 3.76(b) identifies (i-gen)
  with the eight-plane case of (10,11,11) and adds the reality of the tails and, by Theorem 3.76(c), that D_B and D_C
  are disconnected.
* **A global identity for three overlap matrices.** For contexts A, B, C with overlap matrices Y_XY = (⟨g_x|g_y⟩) and
  D = Y_AC − Y_ABY_BC,
  I − Y_BC†Y_BC = D†(I − Y_ABY_AB†)⁺D + (⟨P_Jg_c|P_Jg_c′⟩)_{c,c′},  J = (S_A + S_B)^⊥,
  with ⁺ the Moore–Penrose inverse. The left side is the Gram matrix of the (1 − Π_B)g_c; (1 − Π_B)S_A =
  (S_A + S_B) ⊖ S_B is the range of F = (1 − Π_B)V_A (V_A the matrix with columns g_a), F†F = I − Y_ABY_AB† and
  F†(1 − Π_B)g_c is the column of D at c. Triangle-freeness splits D: it is Y_AC on A–C edges and −Y_ABY_BC elsewhere.
  In dimension 19 the last term vanishes in all six orderings; in a C-split it is a rank-one block on the two twins,
  non-zero only in the orderings with C last. Since F†F ≤ I, the diagonal gives
  ‖Π_Ag_c‖² + ‖Π_AΠ_Bg_c‖² = ‖D_c‖² ≤ 1 − ‖Π_Bg_c‖². Checks: `search/minimality_work/round4/dim19/check_global.py`,
  `verify-dim19/ref_global.py` and `ref_global_synth.py` (the identity needs no GHZ structure; to 3·10⁻¹³).
* **A compressed identity for Π_ZE + EΠ_Z.** In any realization and for contexts X ≠ Z,
  Π_X(Π_ZE + EΠ_Z)Π_X = Π_XE²Π_X + Π_XΠ_ZΠ_X − Π_X/4 − (3/4)P. Indeed, with Y the third context, Π_ZE + EΠ_Z
  = (Π_ZΠ_X + Π_XΠ_Z) + (Π_ZΠ_Y + Π_YΠ_Z) − Π_Z − 3P, and Π_X(Π_YΠ_Z + Π_ZΠ_Y)Π_X = Π_X(E² − 1/4 + (9/4)P)Π_X (proof
  of Proposition 3.72). So the defect Δ in the row identity 3c_x(1 − 3f_Z(x)) = Δ(g_x) + 4Σ_{z∈Z∖N_Z(x)}|⟨g_z|Eg_x⟩|²
  ((RI) in the proof of Proposition 3.84(e)) is Δ(g_x) = ‖Eg_x‖² + ‖Π_Zg_x‖² − 1/4 − (3/4)c_x − 4‖Π_ZEg_x‖²
  = ‖Π_Zg_x‖² − 3c_x − 4‖Π_ZEg_x‖² (Lemma 1.1). In Lemma 3.68, Δ = 0. The row identity is equivalent to the edge
  formula, so all its content is in Δ. Checks: `search/minimality_work/round5/seven/check_rowid.py` and the referee's
  `search/minimality_work/round5/verify-seven/ref_rowid.py` (21 test realizations, 1592 event–context pairs, to
  5.1·10⁻¹⁵; the operator identity to 3.6·10⁻¹⁴).
* **Parseval frames of the third context.** In (10,10,x) with 10-event contexts A, B, put J = (S_A + S_B)^⊥,
  S = S_A + S_B and Q_C^X = S_C ∩ S_X^⊥. Then Q_C^A ∩ Q_C^B = S_C ∩ J, and J ⊆ S_C iff d = |C| + 9 and Q_C^A = Q_C^B
  (both are then J; dim J = d − 19 ≥ |C| − 10 = dim Q_C^A by Corollaries 3.56 and 3.62). In that case
  S_C = (S_C ∩ S) ⊕ J, the f_c = P_Sg_c form a Parseval frame of the 10-dimensional S_C ∩ S with the A- and B-overlaps
  of the g_c, and Ej = −j/2 on J gives u_c ≥ ‖P_Jg_c‖² = 1 − ‖f_c‖², i.e. c_c ≤ ‖f_c‖²/9; two parallel f_c are twins.
  The splits of H33 are instances. Check: `ref_checks.py` (parseval) in `search/minimality_work/round4/verify-twoten/`.
* **Merging and minimal counterexamples.** Join two events of one context in the 3-path graph if a path x–y–z–x′ through
  the other two contexts connects them. A non-adjacent pair (twins in particular) can be merged by the contraction of
  Proposition 3.13, and several classes can be contracted at once; conversely splits create twins. So (10,10,10) is
  realizable iff some (10,10,11) realization has a non-adjacent pair in its 11-event context, and similarly one level up;
  and if n_min < 33, every realization with n_min events is twin-free and its three 3-path graphs are complete.
  Check: `ref_checks.py` (merge; every non-adjacent pair of the test realizations contracts to a valid realization).
* **The per-event slack identities alone do not constrain S_C.** For T = Π_AΠ_B + Π_BΠ_A, any subspace S_C with
  tr(Π_CT) = 0 has an orthonormal basis with ⟨g_c|T|g_c⟩ = 0 for every c, even ⟨g_c|Π_AΠ_B|g_c⟩ = 0 (Fillmore: a
  trace-zero matrix is unitarily similar to one with zero diagonal); by Schur–Horn every diagonal majorized by the
  spectrum occurs. So these identities add nothing to tr(Π_CT) = 0 as far as admissible subspaces go. They do restrict
  probabilities and overlaps (Theorem 3.53(d)); a contradiction must also use the zero pattern. Check: `ref_checks.py`
  (nogo).
