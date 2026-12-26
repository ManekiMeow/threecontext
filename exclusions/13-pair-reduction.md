# Two contexts at a time: the pair reduction and the pair-intersection bound

Full proofs for [RESULTS.md](../RESULTS.md) §3.10.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).

**Statements:** Proposition 3.52, Theorem 3.53, Lemma 3.54, Theorem 3.55, Corollary 3.56, Lemma 3.59, Theorem 3.60,
Proposition 3.61, Corollary 3.62, Lemma 3.63, Corollary 3.64, Lemma 3.65, Corollary 3.66, Proposition 3.67, Lemma 3.68,
Lemma 3.69, Theorem 3.70, Theorem 3.71, Lemma 3.73, Lemma 3.74, Proposition 3.75, Theorem 3.76, Theorem 3.77,
Proposition 3.78, Proposition 3.79, Theorem 3.80, Theorem 3.81, Proposition 3.82, Proposition 3.83, Proposition 3.84,
Corollary 3.85, Proposition 3.86, Proposition 3.87, Theorem 3.88, Proposition 3.89, Proposition 3.90, Proposition 3.91,
Proposition 3.92, Proposition 3.93, Theorem 3.94, Proposition 3.95, Proposition 3.96, Proposition 3.97, Lemma 3.98,
Theorem 3.99, Proposition 3.100, Proposition 3.101, Proposition 3.102, Theorem 3.103, Proposition 3.104,
Proposition 3.105, Lemma 3.106, Lemma 3.107, Proposition 3.108, Proposition 3.109, Proposition 3.110, Lemma 3.111,
Proposition 3.112, Theorem 3.113, Proposition 3.114, Proposition 3.115, Proposition 3.116, Proposition 3.117,
Proposition 3.118, Proposition 3.119, Proposition 3.57, Conjecture 3.58, Proposition 3.72.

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
* `search/minimality_work/round6/rank2/` (`check_rk2.py`, `synth_rk2.py`, `check_56.py`, `check_dual.py`,
  `check_degplus.py`, `check_degplus_def.py`, `check_tail3.py`, `bb_tail.py`, `bb_two.py`, `bb_sum.py`, `bb_control2.py`,
  `opt_two.py`, `opt_sum.py`, `opt_nt.py`, `opt_56sum.py`, logs `bb_hard.log`, `bb_sum183.log`, `bb_sum_rr186.log`;
  Propositions 3.89, 3.90, 3.95, 3.96, Lemma 3.98, Theorem 3.99), `search/minimality_work/round6/seven2/`
  (`check_s2.py`; Propositions 3.91 and 3.97), `search/minimality_work/round6/d19/` (`cert_path.py` with
  `cert_path.json`, `cert_multi.py`, `check_ord.py`, `check_sets.py`, `check_far.py`, `check_final.py`, `check_min.py`,
  `check_z9.py`, `check_z9d.py`; Propositions 3.92–3.93, Theorem 3.94, Proposition 3.100) and
  `search/minimality_work/round6/connect8/` (`check_rays.py`, `check_c8.py`, `check_robust.py`, `check_fifty.py`,
  `omega_probe.py`, `check_three.py`, `check_pmc.py`, `neg_detail.py`, `pair_probe.py`, `pair_probe_cx.py`;
  Propositions 3.101–3.104)
* the referee checks of these results: `search/minimality_work/round6/verify-rank2/` (`ref_bb.cpp`, `ref_bb_iv.cpp`
  with `ref_bb_iv.log`, `ref_sound.py`, `ref_hunt.py`, `ref_misc.py`, `ref_pairs.py`, `ref_ident.py`, `ref_degplus.py`),
  `verify-seven2/` (`ref_budget.py`, `ref_shape.py`, `ref_zcomb.py`, `ref_events.py`, `ref_e1.py`), `verify-d19/`
  (`v_cert.py`, `v_cover.py`, `v_far_count.py`, `v_min.py`, `v_misc.py`, `v_models.py`) and `verify-connect8/`
  (`s2_tail.py`, `s2_mix.py`, `s2_tw.py`, `s2_extra.py`, `s2_pm.py`, `ref_exact.py`, `ref_adversary.py`), each with its
  `VERDICTS.md`
* `search/minimality_work/round7/seven3/` (`check_cd.py`, `check_korth.py`, `check_zb.py`, `h0_point.py`, `opt_h0.py`,
  `opt_p.py`, `opt_mt.py`, with logs; Propositions 3.105, 3.108–3.110), `search/minimality_work/round7/rank56/`
  (`check_str.py`, `check_dual56.py`, `check_tail3le.py`, `opt_eps.py`, `opt_eig.py`, `opt_nt_r6copy.py`, `opt_r3.py`,
  logs `bb_0535_rr.log` and `bb_0535_other.log` of `round6/verify-rank2/ref_bb_iv.cpp`; Lemmas 3.106, 3.107, 3.111,
  Proposition 3.112, Theorem 3.113), `search/minimality_work/round7/d19b/` (`check_deg1.py`, `check_kf19.py`,
  `check_line.py`, `check_colb.py`, `consts.py`, with logs; Propositions 3.114–3.116) and
  `search/minimality_work/round7/eight3/` (`check_sign.py`, `check_synth.py`, `check_yz.py`, `nearmiss.py`,
  `nm_inspect.py`, `nm_twoa.py`, `fixsup.py`, `resid_map.py`; Propositions 3.117–3.119)
* the referee checks of these results: `search/minimality_work/round7/verify-seven3/` (`ref_checks.py`, `ref_h0.py`,
  `ref_mt.py`, `ref_mt2.py`), `verify-rank56/` (`ref_bb_iv_copy.cpp` with `v_0535_rr.log` and `v_0535_other.log`,
  `ref_str.py`, `ref_nt.py`, `ref_hunt_le.py`, `ref_hunt_tilt.py`), `verify-d19b/` (`ref_kf19.py`, `ref_deg1.py`,
  `ref_nb.py`, `ref_alg.py`) and `verify-eight3/` (`ref_synth8.py`, `ref_genuine8.py`, `ref_ineq8.py`), each with its
  `VERDICTS.md`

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
  |Z| is 11 or 12 (Proposition 3.87, Theorem 3.88);
* general tools: half-cosines from ker E, a lower bound on Σ_j|κ_j² − 1/4| by a deficiency of the graph D_X, the row
  budget of a pair, ordered 3-paths and far-apart events, and the bound c > 1/1050 (c > 1/326 if the other two contexts
  have 10 events) in a 10-event context of (10,10,10), (10,10,11) and (10,11,11) (Propositions 3.89–3.93, Theorem 3.94;
  parts of 3.92 are computer-assisted);
* in (10,10,x), seven pairwise orthogonal common trine planes force an event with at least four neighbours in another
  context, also for r = 2 (Propositions 3.95–3.97, Lemma 3.98 and Theorem 3.99, computer-assisted);
* in dimension 19, every probability exceeds 1/132 by [Theorem 3.94a](19-small-probabilities.md), and the matrices Y_XY − Y_XZY_ZY have rank 9 with all 9 × 9 minors
  non-zero (Proposition 3.100);
* in the eight-plane case of (10,11,11), the graph D_X has at most five edges, forming one star, if ν_X ≤ 1/2, and
  ν_X + χ_X² > 1/50 (Propositions 3.101–3.102, Theorem 3.103); two conditional bounds (Proposition 3.104);
* general tools: a duality bound for tr|Θ_XY| that uses Θ_XYs_X = 0, a zero-block identity for the neighbourhoods of an
  event of the third context, a trace-norm bound for block operators, and the equality of the number of common trine
  planes of the two 10-event contexts of (10,10,x) (Proposition 3.105, Lemmas 3.106–3.107);
* with seven common trine planes in (10,10,x): a covering bound, by which some event shares neighbours with at least
  five others in a pair with ϑ_XY < 0.54 (such a pair exists by Lemma 3.98(a)), a Gram identity for each pair of
  contexts, and the structure of an exact-trine pair (Propositions 3.108–3.110);
* for r = 2 with five or six common trine planes in (10,10,x): an extension of Lemma 3.98(a) to contractions
  (computer-assisted), the exact structure of the tail, and an event with at least four neighbours in another context
  when the tilt ε is at most 0.0028 (n_t = 6) or 0.0014 (n_t = 5) (Lemma 3.111, Proposition 3.112, Theorem 3.113,
  computer-assisted);
* in dimension 19: a Ky Fan bound on the principal cosines of a pair for every event of the third context, the
  coupling of two events of a 10-event context, and constraints on an event with a single neighbour in another context
  (Propositions 3.114–3.116);
* in the eight-plane case of (10,11,11): the signed overlap matrix of (A, X), antichain and degree constraints on the
  A-neighbourhoods, ν_X < 0.995, and the invertibility of Y_YZ with a perfect matching of Y–Z edges with disjoint
  A-neighbourhoods (Propositions 3.117–3.119).

As in Section 5 all events have positive probability. A is a context with 10 events unless said otherwise, Y and Z
are the other two, X′ = S_X ⊖ ψ (also its projector), W = ψ^⊥ and u_x = 1 − 9c_x = 4‖Eg_x‖² (Lemma 1.1). N_X(w),
f_X(w) and twins are as in Section 6, D_X is the graph of step 5 of Lemma 3.68 (a ~ a′ iff N_X(a) ∩ N_X(a′) = ∅), and
for a subset N of a context, m(N) = Σ_{x∈N} c_x. The proofs come from `search/minimality_work/round3/twoten/`,
`search/minimality_work/round4/rank1/`, `aligned/`, `dim19/`, `search/minimality_work/round5/seven/`,
`eightplanes/`, `aligned2/`, `search/minimality_work/round6/rank2/`, `seven2/`, `d19/`, `connect8/` and
`search/minimality_work/round7/seven3/`, `rank56/`, `d19b/`, `eight3/`. The referee reports are
`search/minimality_work/round4/verify-*/VERDICTS.md`, `search/minimality_work/round5/verify-*/VERDICTS.md`,
`search/minimality_work/round6/verify-*/VERDICTS.md` and `search/minimality_work/round7/verify-*/VERDICTS.md`, which also
list the corrections applied below.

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

The next six statements are general tools: they hold in any realization or any open partition. For contexts X ≠ Y
put Θ_XY = Π_XΠ_YΠ_X − Π_X/4 − (3/4)P. It vanishes on ψ and on S_X^⊥, and on X′ it is the compression of Π_Y minus
1/4; so its eigenvalues there are κ_j² − 1/4 for the |X| − 1 principal cosines κ_j of (X′, Y′), zeros included, and
tr|Θ_XY| = Σ_j|κ_j² − 1/4|. D_Y denotes the graph on X in which x ≠ x′ are adjacent iff N_Y(x) ∩ N_Y(x′) = ∅ (as
for a 10-event context X), and N_D(I) is the set of D_Y-neighbours of I ⊆ X.

**Proposition 3.89 (half-cosines from ker E, and a duality bound).**
(a) In any realization let X be a context, Y and Z the other two, and U_X = ker E ∩ X′. For w ∈ U_X put
    p_w = (Π_Y − Π_Z)w. Then N_w = span(w, p_w) reduces Π_Y and Π_Z, which act on it as the projectors onto unit
    vectors y_w, z_w with ⟨y_w|z_w⟩ = −1/2, and orthogonal vectors w give orthogonal planes N_w. So 1/2 is a principal
    cosine of (Y′, Z′) of multiplicity at least dim U_X. N_w is a common trine plane iff Π_Xp_w = 0.
(b) Let X, Y be two contexts of a realization with all probabilities positive. Then
    tr|Θ_XY| ≥ (3/4)Σ_{a,a′∈X}V_aa′s_as_a′
    for every real symmetric matrix V with non-negative entries, supported on the edges of D_Y and of operator norm at
    most 1. In particular tr|Θ_XY| ≥ (3/4)Σ_{a,a′}w_aa′ for every symmetric w ≥ 0 supported on the edges of D_Y with
    row sums Σ_{a′}w_aa′ ≤ c_a, and the best bound of this kind is (3/4)(1 − def(X, Y)), where the **deficiency** is
    def(X, Y) = max{m(I) − m(N_D(I)) : I ⊆ X independent in D_Y} ≥ 0 (I = ∅ allowed).

*Proof.* (a) Lemma 3.74(b) uses only Ew = 0 and w ∈ X′, so it holds for every context: Π_Yw = w/4 + p_w/2,
Π_Yp_w = (3/8)w + (3/4)p_w, Π_Zw = w/4 − p_w/2, Π_Zp_w = −(3/8)w + (3/4)p_w, ‖p_w‖² = (3/4)‖w‖² and p_w ⊥ w, ψ. In
the orthonormal basis (w, (2/√3)p_w)/‖w‖ of N_w, Π_Y and Π_Z are the projectors onto (1/2, √3/2) and (1/2, −√3/2).
For orthogonal w, w′ ∈ U_X, ⟨w|p_w′⟩ = 0 (w and p_w′ are eigenvectors of Π_Y + Π_Z − 1 for −1/2 and 1/2) and
⟨p_w|p_w′⟩ = (3/4)⟨w|w′⟩ = 0, so N_w ⊥ N_w′. Over an orthonormal basis of U_X the vectors y_w are therefore orthonormal
vectors of Y′ (N_w ⊥ ψ), and P_{Y′}Π_Zy_w = −P_{Y′}z_w/2 = y_w/4; this gives the multiplicity. If Π_Xp_w = 0, N_w
also reduces Π_X, which projects onto Cw, at 60° to y_w and z_w: a common trine plane. Conversely Π_Xw = w, so in a
common trine plane N_w the X-line is Cw, and Π_X vanishes on the orthogonal line Cp_w.
(b) On a D_Y-edge aa′, ⟨g_a|Π_Y|g_a′⟩ = Σ_y⟨g_a|g_y⟩⟨g_y|g_a′⟩ = 0, so ⟨g_a|Θ_XY|g_a′⟩ = −(3/4)s_as_a′. Regard V as an
operator on S_X in the orthonormal basis (g_a). Then tr|Θ_XY| ≥ |tr(VΘ_XY)| = (3/4)Σ_{a,a′}V_aa′s_as_a′. Given w, put
V_aa′ = w_aa′/(s_as_a′). Then (Vs)_a = (Σ_{a′}w_aa′)/s_a ≤ s_a with s > 0 entrywise, so ‖V‖ ≤ 1 by the Schur test, and
Σ_{a,a′}V_aa′s_as_a′ = Σ_{a,a′}w_aa′. By max-flow min-cut on the bipartite double cover of D_Y with capacities c_a on
both sides (a non-symmetric optimum can be symmetrised, which keeps the row sums and the total), the largest total is
1 − max_{S′⊆X}[m(S′) − m(N_D(S′))]. For I = S′ ∖ N_D(S′), I is independent and N_D(I) ⊆ N_D(S′) ∖ S′, so
m(S′) − m(N_D(S′)) = m(I) − m(N_D(S′) ∖ S′) ≤ m(I) − m(N_D(I)); and an independent S′ = I gives equality. ∎

Checks: `search/minimality_work/round6/rank2/check_rk2.py` (the multiplicity in (a) for all three pairs of 40
synthetic models with r = 2 and seven planes) and `check_56.py` (24 models with n_t = 6 and 5); for (b) `check_dual.py`
on 114 ordered context pairs of the test realizations (|X| ≤ 22): the bound holds in all, is non-trivial in 80 and is
an equality (3/4 = 3/4) for H33 with X the 12-event and Y the 9-event context; the LP optimum equals 1 − def(X, Y) to
3·10⁻¹⁵. The referee re-derived both parts (`search/minimality_work/round6/verify-rank2/ref_ident.py`).

**Proposition 3.90 (small degrees force a large tr|Θ_AX|).** Let A be a 10-event context of a realization of an open
partition with all probabilities positive, X another context, and κ_1, …, κ_9 the principal cosines of (A′, X′), so
that tr|Θ_AX| = Σ_j|κ_j² − 1/4|. No hypothesis on r is needed.
(a) If |N_X(a)| ≤ 3 for every a ∈ A and |N_A(x)| ≤ 3 for every x ∈ X, then tr|Θ_AX| > 7/12.
(b) If Σ_{x∈N_X(a)}(|N_A(x)| − 1) ≤ 4 for every a ∈ A (for example if |N_X(a)| ≤ 2 and |N_A(x)| ≤ 3 throughout), then
    def(A, X) = 0 and tr|Θ_AX| ≥ 3/4.

*Proof.* Write D = D_X (a graph on A), B_ab = |N_X(a) ∩ N_X(b)| and δ_a = 1/9 − c_a ≥ 0, so Σ_aδ_a = 1/9 and
δ(S) = Σ_{a∈S}δ_a ≤ 1/9. A has at most two rigid events (δ_a = 0; see the proof of Corollary 3.62), and the A–X
support is connected (Proposition 3.82(a)). For every a, Σ_{b≠a}B_ab = Σ_{x∈N_X(a)}(|N_A(x)| − 1), and B_ab ≥ 1
unless ab is a D-edge.
(b) Every D-degree is at least 9 − 4 = 5. Let I ≠ ∅ be D-independent, i = |I| and j = |N_D(I)| ≥ 5; I and N_D(I) are
disjoint, so i ≤ 5. If i ≤ j − 1, then m(I) ≤ i/9 ≤ (j − 1)/9 ≤ j/9 − δ(N_D(I)) = m(N_D(I)). If i = j = 5, then
A = I ∪ N_D(I) and every a ∈ I, having at least five D-neighbours, all in N_D(I), is D-adjacent to every event of
N_D(I); so no X-event is adjacent to events of both parts, and the support is disconnected. So def(A, X) = 0, and
Proposition 3.89(b) gives tr|Θ_AX| ≥ 3/4.
(a) 1. Here Σ_{b≠a}B_ab ≤ 6 for every a.
2. If def(A, X) < 2/9, Proposition 3.89(b) gives tr|Θ_AX| > (3/4)(7/9) = 7/12. Otherwise take a D-independent I with
S = N_D(I), i = |I|, j = |S| and m(I) − m(S) ≥ 2/9. For a ∈ I, B_ab ≥ 1 for the 9 − j events b ∉ S ∪ {a}, so j ≥ 3
by step 1. Also 2/9 ≤ m(I) − m(S) ≤ (i − j)/9 + δ(S), so i ≥ j + 1; if δ(S) = 1/9, all events outside S are rigid,
among them the i ≥ 4 events of I, which is impossible. So δ(S) < 1/9 and i ≥ j + 2, and i + j ≤ 10 leaves
(j, i) ∈ {(3, 5), (3, 6), (3, 7), (4, 6)}.
3. j = 3. Put T = A ∖ S (seven events, I ⊆ T). For a ∈ I, Σ_{b∈T∖a}B_ab ≥ 6, so equality holds in step 1, with
B_ab = 1 for b ∈ T ∖ {a} and B_ab = 0 for b ∈ S: a has three X-neighbours, each with three A-neighbours, all in T.
An event t ∈ T ∖ I (there are at most two) shares exactly one X-neighbour with each a ∈ I, and its A-neighbourhood is
a triple inside T that contains t and at most two events of I. Covering the i ≥ 5 events of I takes at least three
such X-neighbours of t, which are then all X-neighbours of t. So no X-event is adjacent to both T and S, and the
support is disconnected: a contradiction.
4. (j, i) = (4, 6), so T = I = A ∖ S. For a ∈ T let τ_a, q_a, μ_a be the numbers of X-neighbours x of a with
|N_A(x) ∩ T| = 3, 2, 1. Then 5 ≤ Σ_{b∈T∖a}B_ab = 2τ_a + q_a ≤ 6 and τ_a + q_a + μ_a ≤ 3, so (τ_a, q_a, μ_a) is
(2, 1, 0) or (3, 0, 0). The X-events with exactly two A-neighbours in T therefore give n_2 disjoint pairs, those with
three give n_3 triples inside T, and 3n_3 = Σ_aτ_a = 18 − 2n_2 gives n_2 ∈ {0, 3}. If n_2 = 0, no X-event meets both T
and S. So T = P_1 ∪ P_2 ∪ P_3 (pairs), with X-events x_k such that N_A(x_k) = P_k or P_k ∪ {s_k}, s_k ∈ S; these are
the only X-events adjacent to both T and S, so D contains all pairs of T × S except those of P_k × {s_k}. If
s_1 = s_2 = s_3 = s, the three X-neighbours of s are x_1, x_2, x_3, and T ∪ {s} is not connected to S ∖ {s}: a
contradiction. Choosing a missing s_k suitably (this only shrinks the set of pairs used below), we may assume that
either (α) s_1, s_2, s_3 are distinct and S = {s_0, s_1, s_2, s_3}, or (β) s_1 = s_2 = s ≠ s_3 and S = {s, s_3, s′, s″}.
5. For V as in Proposition 3.89(b), the bound (3/4)Σ_{a,b}V_ab√(c_ac_b) is concave in c, so its minimum over the
simplex {δ ≥ 0, Σδ = 1/9} is attained at a vertex, where one c_v is 0 and the other nine are 1/9:
tr|Θ_AX| ≥ (1/12)min_v(ΣV − 2r_v), with ΣV = Σ_{a,b}V_ab and r_v = Σ_bV_vb. Let B_V be the S × T block of V (V is
bipartite between S and T). In case (α) take V = x on the pairs s_k–(T ∖ P_k), k = 1, 2, 3, V = 2x/3 on the pairs
s_0–T, and x² = 3/32. Then B_VB_V^T has the eigenvector (1, 1, 1, 1) with eigenvalue 32x²/3 = 1, and its other
eigenvalues are 2x² and 0, so ‖V‖ = 1; ΣV = 32x and max_v r_v = 4x, so tr|Θ_AX| ≥ 2x = √(3/8) = 0.6124 > 7/12. In
case (β) take V = 29/50 on the pairs s–P_3, 3/10 on s_3–(P_1 ∪ P_2) and 1/5 on s′–T and s″–T. B_V^TB_V vanishes on
the vectors orthogonal to the indicator vectors of P_3 and P_1 ∪ P_2, and on their span it has the matrix
[[0.8328, 0.32], [0.16, 0.68]], with the eigenvalues of [[0.8328, 0.16√2], [0.16√2, 0.68]]; these are at most 1
because (1 − 0.8328)(1 − 0.68) = 0.053504 ≥ 0.0512. ΣV = 9.52 and max_v r_v = 1.2, so tr|Θ_AX| ≥ 7.12/12 = 89/150 > 7/12. ∎

Checks: `search/minimality_work/round6/rank2/check_degplus.py` (1400 random connected supports with degrees ≤ 3:
def(A, X) ≥ 2/9 never occurs, smallest bound 0.6667; the structures (α) and (β) planted: norms 1.000000 and 0.997609,
bounds 0.61237 and 0.59333) and `check_degplus_def.py`. The referee's `verify-rank2/ref_degplus.py` enumerates the cases
of steps 3 and 4 exhaustively (for j = 3 the 30 labelled Fano planes on T; for (4, 6) the Pasch configuration plus three
pairs, or six triples) and computes the bound in (β) exactly. No realization with such small degrees is known, so the
conclusions have no event-level test.

**Proposition 3.91 (the row budget of a pair of contexts).** In any realization (probability 0 allowed) let X ≠ Y be
contexts. For g ∈ S_X put Δ_Y(g) = 2⟨g|Π_YE|g⟩ − 4‖Π_YEg‖² (the Δ(g) of (RI) in the proof of Proposition 3.84(e),
with Y in place of Z), and for x ∈ X write e_y = ⟨g_y|Eg_x⟩ (y ∈ Y).
(a) 3c_x(1 − 3f_Y(x)) = Δ_Y(g_x) + 4Σ_{y∈Y∖N_Y(x)}|e_y|², and Δ_Y(g_x) = ‖Π_Yg_x‖² − 3c_x − 4‖Π_YEg_x‖² is real.
(b) If c_x > 0, then f_Y(x) < 1 and Δ_Y(g_x) ≤ 2c_x(1 − 3f_Y(x))/(1 − f_Y(x)). If c_x = 0, then Δ_Y(g_x) ≤ 0.
(c) The **pair defect** Δ_XY := −Σ_{x∈X}Δ_Y(g_x) = 4 tr(Π_XEΠ_YE) − 2 Re tr(Π_XΠ_YE) satisfies Δ_XY = Δ_YX.
(d) Σ_{x∈X, c_x>0} c_x/(1 − f_Y(x)) ≤ 3/2 + Δ_XY/4.
(e) With m_XY = Σ_{x~y}c_xc_y (sum over the X–Y edges),
    9m_XY = 3 + Δ_XY − 4Σ_{x∈X, y∈Y, x≁y}|⟨g_y|Eg_x⟩|²  and  1/tr(Π_XΠ_Y) ≤ m_XY ≤ (2 + Δ_XY)/(6 + Δ_XY).
(f) If |Y| = 10, put n_x = |N_Y(x)|, U_x = Σ_{y∈N_Y(x)}u_y and ξ_x = n_x − 3 − U_x. Then
    Σ_{x∈X, c_x>0} c_x·6ξ_x/(6 − ξ_x) ≤ Δ_XY.
(g) Let |X| = |Y| = 10, |N_X(y)| ∈ {3, 4} for every y ∈ Y and |N_Y(x)| ≤ 4 for every x ∈ X, and let Y contain an event
    with 0 < u_y < 1 (in an open partition this holds by positivity and Corollary 3.2). Let k be the number of y with
    |N_X(y)| = 4 and e the number of edges of D_Y (the pairs of X without a common Y-neighbour). Then 9Δ_XY > k − 5,
    k ≥ 5 − e/3, and k ≥ 6 if e = 0. So e ≤ 2 implies Δ_XY > 0, and e = 0 implies Δ_XY > 1/9.

*Proof.* (a) is (RI), whose derivation uses only the edge formula and the expansion of ψ in the basis of Y, and so
holds in any realization; the second formula is the compressed identity for Π_YE + EΠ_Y in Section 9.
(b) Eψ = 0 gives Σ_{y∈Y}s_ye_y = ⟨ψ|Eg_x⟩ = 0, and the proof of (RI) gives Σ_{y∈N_Y(x)}s_ye_y = s_x(1 − 3f)/2 with
f = f_Y(x). So Σ_{y∉N_Y(x)}s_ye_y = −s_x(1 − 3f)/2. If f = 1, every y ∉ N_Y(x) has s_y = 0, so s_x = 0; hence c_x > 0
forces f < 1. Cauchy–Schwarz gives c_x(1 − 3f)²/4 ≤ (1 − f)Σ_{y∉N_Y(x)}|e_y|², and inserting this in (a) gives
Δ_Y(g_x) ≤ 3c_x(1 − 3f) − c_x(1 − 3f)²/(1 − f) = 2c_x(1 − 3f)/(1 − f). If c_x = 0, (a) gives Δ_Y(g_x) = −4Σ|e_y|² ≤ 0.
(c) Σ_x⟨g_x|Π_YE|g_x⟩ = tr(Π_XΠ_YE) and Σ_x‖Π_YEg_x‖² = tr(Π_XEΠ_YE), which is real; so is the sum of the Δ_Y(g_x).
By cyclicity tr(Π_XEΠ_YE) = tr(Π_YEΠ_XE), and the complex conjugate of tr(Π_XΠ_YE) is tr(EΠ_YΠ_X) = tr(Π_YΠ_XE).
(d) 2(1 − 3f)/(1 − f) = 6 − 4/(1 − f). Summing (b) over x gives −Δ_XY ≤ Σ_{c_x>0}c_x(6 − 4/(1 − f_Y(x)))
= 6 − 4Σ_{c_x>0}c_x/(1 − f_Y(x)).
(e) Σ_x3c_x(1 − 3f_Y(x)) = 3 − 9m_XY, so summing (a) gives the identity. As t ↦ 1/(1 − t) is convex and the c_x with
c_x > 0 sum to 1, Jensen gives Σ_{c_x>0}c_x/(1 − f_Y(x)) ≥ 1/(1 − m_XY), and (d) gives 1 − m_XY ≥ 4/(6 + Δ_XY). For the
lower bound, 1 = ⟨ψ|ψ⟩ = Σ_{x~y}s_xs_y⟨g_x|g_y⟩ ≤ (m_XY Σ_{x,y}|⟨g_x|g_y⟩|²)^{1/2} = (m_XY tr(Π_XΠ_Y))^{1/2}.
(f) 9f_Y(x) = Σ_{y~x}(1 − u_y) = n_x − U_x, so 1 − f_Y(x) = (6 − ξ_x)/9 > 0 for c_x > 0. Multiply (d) by 4 and
subtract 6 = 6Σ_{c_x>0}c_x, using 36/(6 − ξ) − 6 = 6ξ/(6 − ξ).
(g) By (e), 81m_XY ≤ 27 + 9Δ_XY. On the other hand there are Σ_y|N_X(y)| = 30 + k edges, Σ_Xu = Σ_Yu = 1, and all
degrees are at most 4, so 81m_XY = Σ_{x~y}(1 − u_x)(1 − u_y) ≥ 30 + k − Σ_xu_x|N_Y(x)| − Σ_yu_y|N_X(y)|
+ Σ_{x~y}u_xu_y ≥ 22 + k. Hence 9Δ_XY ≥ k − 5. Equality would force Σ_{x≁y}|⟨g_y|Eg_x⟩|² = 0, Σ_{x~y}u_xu_y = 0, and
|N_X(y)| = 4 whenever u_y > 0. By the first, the proof of (b) for y against X gives s_y(1 − 3f_X(y)) = 0, so
9f_X(y) = |N_X(y)| − U_y = 3 for every y (U_y = Σ_{x∈N_X(y)}u_x). For y_0 with 0 < u_{y_0} < 1 this gives
|N_X(y_0)| = 4 and U_{y_0} = 1, so some x ~ y_0 has u_x > 0, against Σ_{x~y}u_xu_y = 0. So 9Δ_XY > k − 5. Next,
Σ_y C(|N_X(y)|, 2) = 30 + 3k is at least the number 45 − e of pairs of X with a common Y-neighbour, so k ≥ 5 − e/3,
and k ≥ 5 if e ≤ 2. If e = 0 and k = 5, the ten sets N_X(y) cover every pair of X exactly once, i.e. they decompose
K_10 into five K_4 and five K_3. A vertex in a_x of the K_4 and b_x of the K_3 has 3a_x + 2b_x = 9, so (a_x, b_x) is
(3, 0) or (1, 3); Σa_x = 20 and Σb_x = 15 give five vertices of each type. The five edge-disjoint triangles then lie
on the five vertices of type (1, 3) and need 15 edges among them, but there are only 10. So k ≥ 6 if e = 0. ∎

In the rigid pattern of Lemma 3.54 every event has f_Y = 1/3, and in Lemma 3.68 Δ_Y(g_x) = 0 (Section 9). Checks:
`search/minimality_work/round6/seven2/check_s2.py` (part 1) on the 21 test realizations of
`search/minimality_work/round3/verify-d20/rlz.py`, all 126 ordered pairs of contexts and 1592 positive events: (a) to
2.7·10⁻¹⁵, (c) to 1.8·10⁻¹⁵, the identity in (e) to 2.1·10⁻¹⁴; (b), (d), (e) hold with equality attained in H33-type
realizations. The referee's `search/minimality_work/round6/verify-seven2/ref_budget.py` repeats this on 84
realizations (504 ordered pairs) and runs the exact cover search of (g) (14834 nodes, no decomposition with k = 5). No
test realization has two 10-event contexts with the degrees of (g).

**Proposition 3.92 (ordered 3-paths; (b)–(d) computer-assisted).** In any realization, in any dimension, let X be a
context and Y, Z the other two, in this order. A **3-path** x–Y–Z–x′ is a path x–y–z–x′ with y ∈ Y and z ∈ Z.
(a) Let v, v′ ∈ S_X be orthogonal with m = ⟨ψ|v⟩ and m′ = ⟨ψ|v′⟩ real, w = v − mψ, w′ = v′ − m′ψ, h = Ew, h′ = Ew′
    and D = Π_Y − Π_Z. Then
    ⟨v|Π_YΠ_Z|v′⟩ = (9/8)mm′ + ⟨h|h′⟩/2 − (⟨h|Dw′⟩ − ⟨Dw|h′⟩)/4  and  ⟨w|D|w′⟩ = ⟨h|Dw′⟩ + ⟨Dw|h′⟩.
    If |X| = 10 and R, S ⊆ X are disjoint sets without a 3-path r–Y–Z–s (r ∈ R, s ∈ S), then
    8m(R)m(S) + m(R) + m(S) ≤ 1.
(b) For events x ≠ x′ of X, c_x + c_x′ < 8/45 + 6s_xs_x′ Re⟨g_x|Π_YΠ_Z|g_x′⟩. So if there is no 3-path x–Y–Z–x′,
    then c_x + c_x′ < 8/45, i.e. u_x + u_x′ > 2/5; this is the case, for example, if N_Y(x) ⊆ N_Y(x′).
Call a pair {x, x′} of X **good** if both 3-paths x–Y–Z–x′ and x′–Y–Z–x exist, and **bad** otherwise; exchanging Y and
Z reverses all 3-paths, so this does not depend on the order.
(c) A bad pair has u_x + u_x′ > 2/5; two bad pairs with a common event have u > 3/5 on their three events in total;
    three pairwise bad events have u > 3/4 in total.
(d) Let |X| = 10 and all probabilities be positive. Then two events of X meet all bad pairs, so at least eight
    events of X are pairwise good. Either the bad pairs form a star (possibly empty), so that nine events are pairwise
    good, or three or four events carry more than 3/4 of Σ_Xu = 1. If some x ∈ X has only one neighbour in Y or
    only one in Z, all pairs in X ∖ {x} are good.
(e) The two events of a good pair have incomparable Y-neighbourhoods and incomparable Z-neighbourhoods.
In dimension 19, (d) and (e) hold in all three contexts.

*Proof.* (a) Let S = Π_Y + Π_Z − 1, so that S² + D² = 1 and SD + DS = 0 (proof of Lemma 3.74(b)), and
Π_YΠ_Z = (1 + S + D)(1 + S − D)/4 = (S + S² − SD)/2. Sψ = ψ and Dψ = 0. For w ∈ S_X with w ⊥ ψ,
Sw = (F − 2)w = Ew − w/2. So ⟨w|S|w′⟩ = ⟨w|h′⟩ − ⟨w|w′⟩/2 and ⟨w|S²|w′⟩ = ⟨h|h′⟩ − ⟨h|w′⟩/2 − ⟨w|h′⟩/2 + ⟨w|w′⟩/4;
as ⟨h|w′⟩ = ⟨w|h′⟩ and ⟨w|w′⟩ = −mm′, ⟨w|S + S²|w′⟩ = ⟨h|h′⟩ + mm′/4. From SD + DS = 0,
0 = ⟨Sw|Dw′⟩ + ⟨Dw|Sw′⟩ = ⟨h|Dw′⟩ + ⟨Dw|h′⟩ − ⟨w|D|w′⟩, the second formula; hence
⟨w|SD|w′⟩ = ⟨h|Dw′⟩ − ⟨w|D|w′⟩/2 = (⟨h|Dw′⟩ − ⟨Dw|h′⟩)/2. Adding the ψ-part mm′ (ψ is fixed by Π_Y and Π_Z, and
w, w′ ⊥ ψ) gives the first formula. For the set version take v = P_Rψ and v′ = P_Sψ, so m = m(R) = ‖v‖²,
m′ = m(S) and ‖w‖² = m(1 − m), ‖w′‖² = m′(1 − m′). The positive operator Π_XE²Π_X kills ψ and has trace
Σ_Xu/4 = 1/4, so ‖Ew‖² ≤ ‖w‖²/4 for w ∈ S_X; also ‖D‖ ≤ 1. ⟨g_r|Π_YΠ_Z|g_s⟩ is a sum over the 3-paths r–Y–Z–s, so
⟨v|Π_YΠ_Z|v′⟩ = 0, and (9/8)mm′ ≤ ‖h‖‖h′‖/2 + (‖h‖‖w′‖ + ‖w‖‖h′‖)/4 ≤ (3/8)√(m(1 − m)m′(1 − m′)), i.e.
9mm′ ≤ (1 − m)(1 − m′).
(b) Let x̂ = s_xg_x and x̂′ = s_x′g_x′, and let G be the real part of the Gram matrix of ψ, x̂, x̂′, Π_Yx̂, Π_Zx̂,
Π_Yx̂′, Π_Zx̂′; G ≥ 0 and G_00 = 1. Its entries satisfy the linear relations ⟨ψ|x̂⟩ = ⟨ψ|Π_Yx̂⟩ = ⟨ψ|Π_Zx̂⟩ = ‖x̂‖² = c_x
and likewise for x̂′; ⟨x̂|x̂′⟩ = 0; ⟨x̂|Πx̂⟩ = ‖Πx̂‖² and ⟨x̂|Πx̂′⟩ = ⟨Πx̂|x̂′⟩ = ⟨Πx̂|Πx̂′⟩ for Π = Π_Y, Π_Z; and
⟨Π_Yx̂|Π_Zx̂⟩ = ⟨Π_Yx̂′|Π_Zx̂′⟩ = 0 (such a term is a sum over triangles). The file
`search/minimality_work/round6/d19/cert_path.json` gives rational multipliers λ_1, …, λ_17 for these relations and
λ_18 = −6 for the entry ⟨Π_Yx̂|Π_Zx̂′⟩ such that Q = (8/45)E_00 − E_11 − E_22 − Σ_kλ_kA_k is positive definite (exact
rational LDL^T, seven positive pivots, the smallest 4.5·10⁻⁵; A_k the matrix of the k-th relation). As Q > 0 and
G ≥ 0, G ≠ 0: 0 < tr(QG) = 8/45 − c_x − c_x′ + 6 Re⟨Π_Yx̂|Π_Zx̂′⟩, and ⟨Π_Yx̂|Π_Zx̂′⟩ = s_xs_x′⟨g_x|Π_YΠ_Z|g_x′⟩ is a
sum over the 3-paths x–Y–Z–x′. If N_Y(x) ⊆ N_Y(x′), a 3-path x–y–z–x′ would make x′, y, z a triangle.
(c) Write i → j if there is no 3-path x_i–Y–Z–x_j; then ⟨Π_Yx̂_i|Π_Zx̂_j⟩ = 0, and a pair is bad iff it carries an
arc. For m = 2 or 3 events use the 1 + 3m vectors ψ, x̂_i, Π_Yx̂_i, Π_Zx̂_i, the relations of (b) for every i and every
pair, and ⟨Π_Yx̂_i|Π_Zx̂_j⟩ = 0 for every chosen arc. The file `cert_multi.json` gives multipliers making
Q = μE_00 − Σ_iE_{x̂_ix̂_i} − Σ_kλ_kA_k positive definite (exact rational LDL^T) for one arc (μ = 8/45), a chain
i → j → k (μ = 4/15), an out-star j → i, j → k (μ = 4/15), and a cyclic and a transitive triangle (μ = 1/4). So
Σc_i < μ, i.e. Σu_i > m − 9μ, which is 2/5, 3/5, 3/5, 3/4 and 3/4. Exchanging Y and Z reverses all arcs and turns an
out-star into an in-star; choosing one arc on each bad pair, two bad pairs with a common event give a chain, an
out-star or an in-star, and three pairwise bad events give a cyclic or a transitive triangle.
(d) Σ_Xu = 1 and u ≥ 0. By (c), three disjoint bad pairs would need Σu > 6/5, a star with two edges and a bad pair
disjoint from it more than 3/5 + 2/5 = 1, and four pairwise bad events 3Σu > 4·(3/4) (sum the triangle bound over the
four triangles). If 12 and 34 are disjoint bad pairs, then no bad pair leaves {1, 2, 3, 4} (a pair 15 makes the star
{12, 15} disjoint from 34, a pair 56 makes three disjoint pairs), and some pair among 1, 2, 3, 4 is good, so the other
two of these events meet every bad pair. Otherwise no two bad pairs are disjoint, so they form a star or a triangle,
met by at most two events. If the bad pairs do not form a star, they contain a triangle (u > 3/4 on three events) or
two disjoint pairs (u > 4/5 on four events). Finally, an event with a single neighbour in a context has u_x ≥ 16/25
(Proposition 3.83(b)), and a bad pair in X ∖ {x} would give Σ_Xu > 16/25 + 2/5 > 1.
(e) For a 3-path x–y–z–x′, triangle-freeness gives y ≁ x′ and z ≁ x, so y ∈ N_Y(x) ∖ N_Y(x′) and
z ∈ N_Z(x′) ∖ N_Z(x); the 3-path from x′ to x gives the reverse non-inclusions. In dimension 19 the partition is
(10,10,10) with all probabilities positive (Theorem 1.6, Corollary 1.5). ∎

The certificates are exact; numerically, the optimum of the semidefinite program in (b) is 0.17766, so 8/45 = 0.17778
is essentially sharp for these vectors. Checks: `search/minimality_work/round6/d19/cert_path.py` and `cert_multi.py`
(exact verification of the six certificates), `check_ord.py` ((a) and (b) on 20592 ordered pairs of the test
realizations, slack at least 0.0378; the 138 ordered pairs without a 3-path have u + u′ ≥ 0.935), `check_sets.py` (the
set version on 3150 pairs of sets, 184 dominated pairs, none with a path) and `check_final.py`. The referee rebuilt the
certificates from the meaning of the relations (`search/minimality_work/round6/verify-d19/v_cert.py`: all leading
minors positive by integer Bareiss elimination, the relations on 21600 sampled Gram matrices) and checked (d) by
enumerating all graphs on six vertices (`v_cover.py`, `v_far_count.py`: every bad graph not met by two events, and every
non-star, forces the stated total).

**Proposition 3.93 (events far apart, and common neighbourhoods).**
(a) In any realization let x be an event and S a set of events of one context Y (possibly the context of x, with
    x ∉ S), all at distance at least 3 from x in the support graph. Then m(S) ≤ u_x = 1 − 9c_x; this sharpens
    Corollary 3.4 of [06](06-near-rigidity.md) (9c_xm(S) ≤ u_x). In particular two events at distance at least 3 have
    9c + c′ ≤ 1, c + 9c′ ≤ 1 and c + c′ ≤ 1/5.
(b) Let R be a set of events of a context X and S a set of events of a context Y, disjoint, with |X| = 10 or
    |Y| = 10, and every event of R at distance at least 3 from every event of S. Then 8m(R)m(S) + m(R) + m(S) ≤ 1.
    If |X| = |Y| = 10, all probabilities are positive and X and Y have no rigid events (for example in (10,10,10),
    (10,10,11), (10,10,12)), then non-empty R and S satisfy 8(r − 1)(s − 1) + 9(r + s − 2) < 81 with r = |R| and
    s = |S|: r = 1 allows s ≤ 9, r = 2 allows s ≤ 5, r = 3 allows s ≤ 3, r = 4, 5 allow s ≤ 2 and 6 ≤ r ≤ 9 only
    s = 1; R = X (and likewise S = Y) is impossible.
(c) Let A, B be contexts of any realization with all probabilities in B positive, p_b = ‖Π_Ag_b‖²,
    n_bb′ = |N_A(b) ∩ N_A(b′)|, x_bb′ = ⟨g_b|Π_A|g_b′⟩/(s_bs_b′) and K_4 = tr(B′A′B′)² = Σ_jκ_j⁴ (κ_j the principal
    cosines of (B′, A′)). Then
    Σ_{b≠b′}c_bc_b′n_bb′ = 1 + Σ_bp_b² − 2Σ_bc_bp_b − K_4 + Σ_{b≠b′, n_bb′≥1}c_bc_b′(|x_bb′ − 1|² + n_bb′ − 1),
    where the last sum is non-negative, and the sum of c_bc_b′ over the ordered pairs b ≠ b′ without a common
    A-neighbour is at most (16/9)[tr(B′A′B′ − B′/4)² − Σ_b(p_b − 1/4 − (3/4)c_b)²].
(d) If A consists of nine rigid events (and the probabilities in B are positive), then Σ_bc_b² ≤ 1/12, so |B| ≥ 12.
    This is a second proof of the counting step of Theorem 1.2.

*Proof.* (a) Let v = P_Sψ = Σ_{y∈S}s_yg_y and m = m(S) = ⟨ψ|v⟩ = ‖v‖². For y ∈ S and each context M,
⟨g_x|Π_M|g_y⟩ = 0: for the contexts of x and of y this is ⟨g_x|g_y⟩ = 0, and for any other context it is a sum over
common neighbours, of which there are none. So 0 = ⟨g_x|F|v⟩ = (3/2)⟨g_x|v⟩ + (3/2)s_xm + ⟨g_x|E|v⟩ with ⟨g_x|v⟩ = 0,
and as Eψ = 0, ⟨Eg_x|v − mψ⟩ = −(3/2)s_xm. Cauchy–Schwarz with ‖Eg_x‖² = u_x/4 and ‖v − mψ‖² = m(1 − m) gives
9c_xm ≤ u_x(1 − m), i.e. m(9c_x + u_x) ≤ u_x, and 9c_x + u_x = 1. For a pair take S = {y} and exchange the roles,
and add the two inequalities.
(b) The same computation with v_R = P_Rψ in place of g_x gives ⟨Ev_R|v_S − m(S)ψ⟩ = −(3/2)m(R)m(S). If |X| = 10,
‖Ev_R‖² ≤ m(R)(1 − m(R))/4 as in the proof of Proposition 3.92(a); otherwise exchange R and S. So
9m(R)m(S) ≤ (1 − m(R))(1 − m(S)). For the count, let 1 ≤ r ≤ 9: X ∖ R is non-empty and has no rigid event, so
m(X ∖ R) < (10 − r)/9 and m(R) > (r − 1)/9, and likewise m(S) > (s − 1)/9 for s ≤ 9; insert this in the increasing
function 8mm′ + m + m′. If R = X, then m(R) = 1 and the inequality forces m(S) = 0, which is impossible for a
non-empty S; the same holds for S = Y.
(c) x_bb′ = 0 when n_bb′ = 0, since ⟨g_b|Π_A|g_b′⟩ is a sum over common A-neighbours. So the last sum equals
Σ_{b≠b′}c_bc_b′(|x_bb′|² − 2 Re x_bb′ + n_bb′). Here Σ_{b≠b′}c_bc_b′|x_bb′|² = tr(Π_BΠ_AΠ_B)² − Σ_bp_b² = 1 + K_4 − Σ_bp_b²,
since Π_BΠ_AΠ_B = P + B′A′B′, and Σ_{b≠b′}c_bc_b′x_bb′ = ⟨ψ|Π_A|ψ⟩ − Σ_bc_bp_b = 1 − Σ_bc_bp_b. Rearranging gives the
identity. In the orthonormal basis (g_b) of S_B, B′A′B′ − B′/4 has the off-diagonal entries ⟨g_b|Π_A|g_b′⟩ − (3/4)s_bs_b′,
which are −(3/4)s_bs_b′ for pairs without a common A-neighbour, and the diagonal entries p_b − 1/4 − (3/4)c_b; compare
with its squared Frobenius norm.
(d) E = 0 on S_A (Lemma 1.1), so the edge formula reads ⟨g_a|g_b⟩ = 3s_as_b. Expanding ψ gives f_B(a) = 1/3 for every
a and |N_A(b)| = 3 for every b, and then p_b = 3c_b and x_bb′ = n_bb′. By (a) of Proposition 3.92 (second formula,
with h = h′ = 0) ⟨w|Π_B − Π_C|w′⟩ = 0 on A′, while (Π_B + Π_C)w = w/2 there; so A′B′A′ = A′/4 on the 8-dimensional A′
and K_4 = 8/16 = 1/2. Also Σ_{b≠b′}c_bc_b′n_bb′ = Σ_a(f_B(a)² − Σ_{b~a}c_b²) = 1 − 3Σ_bc_b². So (c) becomes
1/2 − 6Σ_bc_b² = Σ_{b≠b′}c_bc_b′n_bb′(n_bb′ − 1) ≥ 0, and 1 = (Σ_bc_b)² ≤ |B|Σ_bc_b² ≤ |B|/12. ∎

The referee found that the count in (b) as first stated missed the case R = X (where m(R) > (r − 1)/9 fails); the
version above is the corrected one. Checks: `search/minimality_work/round6/d19/check_far.py` ((a) on 2397 pairs of an
event and a context of the test realizations, 255 with a non-empty far set, equality attained; (b) on random sets;
the identity of (c) to 7.7·10⁻¹⁵ and the bound of (c) on all ordered pairs of contexts), `check_sets.py` ((d): with
nine rigid events 1/12 − Σc_b² is 0 for the 12-event contexts and at most 3.5·10⁻³ for the 13-event contexts) and
`check_z9d.py` (the admissible (r, s)); the referee's `search/minimality_work/round6/verify-d19/v_far_count.py`.

[Theorem 3.94a](19-small-probabilities.md) below strengthens the following bounds and includes (10,10,12).

**Theorem 3.94 (no small probabilities in a 10-event context).** Let A be a 10-event context of a realization with
all probabilities positive whose other two contexts B, C have at most 11 events each. Then every event of A has
probability c > 1/1050, and c > 1/326 if |B| = |C| = 10. This covers (10,10,10), (10,10,11) and the 10-event context
of (10,11,11), but not (10,10,12).

*Proof.* Fix a ∈ A and write c = c_a, ε = 9c = Σ_{x∈A_9}u_x with A_9 = A ∖ {a} (as Σ_Au = 1), P_9 for the projector onto
span{g_x : x ∈ A_9}, ψ_9 = P_9ψ (‖ψ_9‖² = 1 − c), D = Π_B − Π_C, e_x = ⟨g_x|E|g_x⟩ and t = tr(P_9E) = Σ_{x∈A_9}e_x. For
V ∈ {B, C} put n_V = |V| and T_V = P_9Π_VP_9; for v ∈ V, p_v = ‖P_9g_v‖², k_v = |N_A(v) ∩ A_9| and
F_v = m(N_A(v) ∩ A_9); for x ∈ A_9, G_x = f_B(x) + f_C(x) = 2/3 + γ_x and d_x = f_B(x) − f_C(x), and Γ = Σ_{x∈A_9}γ_x.
1. (Integrality.) For v, v′ ∈ V put ξ_vv′ = ⟨g_v|P_9|g_v′⟩ = Σ_{x∈A_9}⟨g_v|g_x⟩⟨g_x|g_v′⟩, which vanishes unless v
and v′ have common neighbours in A_9; let n_vv′ be their number (n_vv = k_v). Then
0 ≤ Σ_{v≠v′, n_vv′≥1}(|ξ_vv′ − s_vs_v′|² + (n_vv′ − 1)c_vc_v′) = Σ_{v≠v′}(|ξ_vv′|² − 2s_vs_v′ Re ξ_vv′ + n_vv′c_vc_v′),
and Σ_{v,v′}|ξ_vv′|² = tr T_V², Σ_{v,v′}s_vs_v′ξ_vv′ = ⟨ψ|P_9|ψ⟩ = 1 − c and Σ_{v,v′}n_vv′c_vc_v′ = Σ_{x∈A_9}f_V(x)². So
  (1)  tr T_V² + Σ_{x∈A_9}f_V(x)² ≥ 2(1 − c) + Σ_{v∈V}[(p_v − c_v)² + c_v²(k_v − 1)].
2. (Traces.) T_B + T_C = P_9(F − 1)P_9 = P_9/2 + (3/2)ψ_9ψ_9† + P_9EP_9 and T_B − T_C = P_9DP_9, and
⟨ψ_9|E|ψ_9⟩ = ce_a (ψ_9 = ψ − s_ag_a). So
Σ_V tr T_V² = 9/8 + (3/4)(1 − c) + (9/8)(1 − c)² + t/2 + (3/2)ce_a + tr(P_9EP_9)²/2 + tr(P_9DP_9)²/2. Here
e_a ≤ ‖Eg_a‖ ≤ 1/2, tr(P_9EP_9)² ≤ ‖EP_9‖_F² = Σ_{A_9}u_x/4 = ε/4, and P_9DP_9 = P_9(ED + DE)P_9 by the second
formula of Proposition 3.92(a) (Dψ = Eψ = 0), so ‖P_9DP_9‖_F ≤ 2‖EP_9‖_F = √ε. Hence
Σ_V tr T_V² ≤ 3 − 3c + (9/8)c² + t/2 + (3/4)c + (5/8)ε.
3. (Neighbourhoods of x ∈ A_9.) With ψ_V^x = Σ_{v∈N_V(x)}s_vg_v, the edge formula gives
Π_Vg_x = 3s_xψ_V^x + 2P_{N_V(x)}Eg_x, and pairing with ψ gives f_V(x) = 1/3 − (2/(3s_x)) Re⟨ψ_V^x|Eg_x⟩. The set
N = N_B(x) ∪ N_C(x) is independent (triangle-freeness), so ‖ψ_B^x ± ψ_C^x‖² = G_x ≤ 1, ⟨ψ|ψ_B^x + ψ_C^x⟩ = G_x and
⟨ψ|ψ_B^x − ψ_C^x⟩ = d_x. As Eg_x ⊥ ψ and ‖Eg_x‖² = u_x/4, Cauchy–Schwarz against ψ_B^x + ψ_C^x − G_xψ and
ψ_B^x − ψ_C^x − d_xψ gives γ_x² ≤ (u_x/(9c_x))G_x(1 − G_x) ≤ u_x/(4(1 − u_x)) and d_x² ≤ (u_x/(9c_x))(G_x − d_x²),
i.e. d_x² ≤ u_xG_x. From 3s_x(ψ_B^x + ψ_C^x) = (F − 1)g_x − 2P_NEg_x = g_x/2 + (3/2)s_xψ + Eg_x − 2P_NEg_x,
γ_x = −(2/(9c_x))(e_x/2 + u_x/4 − 2‖P_NEg_x‖²) ≤ (u_x/2 − e_x)/(1 − u_x), as ‖P_NEg_x‖² ≤ u_x/4. So
Σ_VΣ_{x∈A_9}f_V(x)² = Σ_x(G_x² + d_x²)/2 ≤ 2 + (2/3)Γ + (1/2)Σ_xγ_x² + ε/3 + (1/2)Σ_xu_xγ_x.
4. (Events of V.) The edge formula and Σ_{x∈A}s_x⟨g_x|g_v⟩ = s_v give p_v = 6c_v − y_v + r_v with y_v = 9c_vF_v and
r_v = 4Σ_{x∈N_A(v)∩A_9}|⟨g_x|Eg_v⟩|² − 6s_as_v Re⟨g_a|g_v⟩. Also k_v ≥ 9F_v (c_x ≤ 1/9). With q_v = y_v − r_v,
(p_v − c_v)² + c_v²(k_v − 1) ≥ (5c_v − q_v)² + c_vq_v + c_vr_v − c_v² = (q_v − 9c_v/2)² + (15/4)c_v² + c_vr_v. Here
Σ_vq_v = 3 + ζ_V − R_V with ζ_V = 9Σ_{x∈A_9}c_xf_V(x) − 3 and R_V = Σ_vr_v ≥ −6c (as Σ_vs_v⟨g_a|g_v⟩ = s_a). By
Cauchy–Schwarz and Σ_vc_v² ≥ 1/n_V, and with n = max(n_B, n_C) and (3/2 − z)² ≥ 9/4 − 3z,
Σ_v[(p_v − c_v)² + c_v²(k_v − 1)] ≥ ((3/2 − ζ_V + R_V)² + 15/4)/n + Σ_vc_vr_v ≥ (6 − 3(ζ_V − R_V))/n + Σ_vc_vr_v.
Put λ = 3/n. Then ζ_B + ζ_C = Σ_x(1 − u_x)G_x − 6 = Γ − (2/3)ε − Σ_xu_xγ_x. Writing c_v = 1/18 + (c_v − 1/18) with
|c_v − 1/18| ≤ 1/18, Σ_vc_vr_v ≥ −c/3 − (1/3)s_a√(p_V(a)) with p_V(a) = ‖Π_Vg_a‖², and
p_B(a) + p_C(a) = 1/2 + (3/2)c + e_a ≤ 1 + ε/6.
5. Sum (1) over V = B, C and insert steps 2–4 (R_B + R_C ≥ −12c, 12λc = (4/3)λε):
12/n − 1 ≤ t/2 + (2/3 + λ)Γ + (23/24)ε + (7/4)c + (9/8)c² + ε/(8(1 − ε)) + |1/2 − λ|(ε/2)√(ε/(1 − ε)) + (2/3)λε
+ (2/3)c + (√2/3)√c√(1 + ε/6),
using Σ_xγ_x² ≤ ε/(4(1 − ε)) and |γ_x| ≤ √(u_x/(4(1 − u_x))) with u_x ≤ ε. With k = 2/3 + λ, step 3 gives
t/2 + kΓ ≤ (k/(1 − ε) − 1/2)Σ_x|e_x| + (k/2)ε/(1 − ε), and |e_x| = |⟨g_x − s_xψ|Eg_x⟩| ≤ √(u_x(1 − c_x))/2 gives
Σ_x|e_x| ≤ √((8 + ε)ε)/2. Every term on the right is increasing in ε = 9c ∈ (0, 1). At c = 1/326 and n = 10 the right
side is 1/5 − 3.9·10⁻⁴ < 1/5 = 12/10 − 1, and at c = 1/1050 and n = 11 it is 1/11 − 4.2·10⁻⁴ < 1/11. So c ≤ 1/326,
respectively c ≤ 1/1050, is impossible. ∎

At c = 0 the final inequality reads 12/n − 1 ≤ 0, i.e. n ≥ 12, the bound of Theorem 1.2 (a remark of the referee,
not tested). Checks: `search/minimality_work/round6/d19/check_min.py` (the identities of steps 1–4 to 2.5·10⁻¹⁴ and
their inequalities on the 90 cases of a 10-event context and a removed event in the test realizations; there the
other contexts have more than 11 events, so only the steps are tested); the referee's
`search/minimality_work/round6/verify-d19/v_min.py` (own code, 270 cases including complex blow-ups and splits with
c_a down to 2.2·10⁻⁶, where both sides of step 5 tend to 0 with slack 7.3·10⁻⁴) and an interval evaluation of the
final inequality at 40 digits (1/5 − 3.871·10⁻⁴ and 1/11 − 4.186·10⁻⁴; c = 1/325 already fails).

The next five statements concern seven common trine planes. By Lemma 3.74(c) a 10-event context with seven common
trine planes has r = 1 or r = 2; r = 1 is the case of Propositions 3.78 and 3.84.

**Proposition 3.95 (rank two with seven common trine planes).** Let A be a 10-event context of a realization with all
probabilities positive, Y and Z the other contexts (any sizes), r = 2 and n_t = 7, with common trine planes
T_1, …, T_7, U = ker E ∩ A′ (dimension 7), L = A′ ⊖ U and R = (Cψ ⊕ T_1 ⊕ … ⊕ T_7)^⊥. For X ∈ {Y, Z} put
X_R = S_X ∩ R and Λ_X = P_LΠ_XP_L.
(a) R reduces Π_A, Π_Y and Π_Z; S_A ∩ R = L; dim X_R = |X| − 8; and E = P_L + P_{Y_R} + P_{Z_R} − 3/2 on R.
(b) Π_AΠ_XΠ_A = P + P_U/4 + Λ_X (no cross terms).
(c) T_L = P_LΠ_YΠ_ZP_L has tr T_L = −1/8, and G_L = P_LE²P_L = P_L/4 + T_L + T_L† is positive definite on L with
    tr G_L = 1/4; so T_L + T_L† is negative definite on L with eigenvalues in (−1/4, 0).
(d) ζ_a = P_Lg_a satisfies Σ_aζ_aζ_a† = P_L, Σ_as_aζ_a = 0, Eg_a = Eζ_a and u_a = ⟨ζ_a|4G_L|ζ_a⟩.
(e) If a ≠ a′ have no common X-neighbour, then (3/4)s_as_a′ + ⟨ζ_a|Λ_X − P_L/4|ζ_a′⟩ = 0.
(f) The rank-two analogue Π_X(2E − 1)P_L = 0 of (T3) of Lemma 3.68 fails for X = Y and for X = Z.
(g) Let the realization be of (10,10,x), x ∈ {10, 11, 12}, with B the other 10-event context and C the third (so
    {Y, Z} = {B, C}). Then T_1, …, T_7 are common trine planes for B and C as well, r_B ≤ 2 and r_C ≤ x − 8 (r_X the
    rank of E on S_X), and one of the following holds: (1) r_B = 1, so B is a rank-one context with exactly seven
    common trine planes (Theorem 3.76(a)), the case of Proposition 3.78 with B in the role of A; (2) ker E ∩ C_R ≠ 0,
    and then 1/2 is a principal cosine of (A′, B′) of multiplicity at least 8, Proposition 3.84(a) applies to (A, B)
    and to (B, A), both graphs of pairs without common neighbours are disconnected, and some event of A or B has at
    least four neighbours in the other (for x = 10 this case is exactly r_C = 1); (3) r_B = 2, n_t(B) = 7 and E is
    injective on C_R (for x = 10 all three contexts then have rank two and the same seven planes).

*Proof.* (a) By Lemma 3.74(c) the T_k are pairwise orthogonal, reduce the three projectors and are orthogonal to ψ
(Lemma 3.74(a)); so Cψ ⊕ ΣT_k and R reduce them. Here U_0 = U (dim U_0 = n_t = 7 = dim U), so U ⊆ ΣT_k. L is
orthogonal to ψ, to U and to every p_u (⟨l|p_u⟩ = ⟨l|Π_Ap_u⟩ = 0), so L ⊆ R, and S_A = Cψ ⊕ U ⊕ L gives S_A ∩ R = L.
Each T_k meets S_X in a line, so dim X_R = |X| − 8. As ψ ⊥ R, E = F − 3/2 on R.
(b) Π_Xψ = ψ; for u ∈ U, Π_Xu ∈ ΣT_k and ⟨u′|Π_X|u⟩ = ⟨u′|u⟩/4 (Lemma 3.74(b)); for l ∈ L, Π_Xl ∈ R ⊥ U.
(c) Lemma 3.74(d) with r = 2 gives tr T_L = −1/8. For l ∈ L, El = (Π_Y + Π_Z − 1/2)l and
(Π_Y + Π_Z − 1/2)² = Π_YΠ_Z + Π_ZΠ_Y + 1/4, so G_L = P_L/4 + T_L + T_L†. E is injective on L (r = 2), so G_L > 0, and
tr G_L = 1/2 − 1/4. The two eigenvalues of G_L are positive with sum 1/4; subtract 1/4.
(d) (g_a) is an orthonormal basis of S_A and P_Lψ = 0; E vanishes on ψ and on U; and u_a = 4‖Eg_a‖² (Lemma 1.1).
(e) ⟨g_a|Π_X|g_a′⟩ is a sum over common X-neighbours, so it is 0. By (b) it equals
s_as_a′ + ⟨g_a|P_U|g_a′⟩/4 + ⟨ζ_a|Λ_X|ζ_a′⟩, and ⟨g_a|P_U|g_a′⟩ = −s_as_a′ − ⟨ζ_a|ζ_a′⟩ since P_U = Π_A − P − P_L.
(f) For X = Y and l ∈ L, Π_Y(2E − 1)l = Π_Y(2Π_Y + 2Π_Z − 2)l = 2Π_YΠ_Zl, so the identity would give T_L = 0, against
tr T_L = −1/8. X = Z is the same.
(g) The T_k reduce all three projectors and carry trines, so E = 0 on them (Lemma 3.74(a)). S_B = Cψ ⊕ (seven
B-lines) ⊕ B_R with dim B_R = 2, and R reduces E, so r_B = rank(E|B_R) ≤ 2; likewise r_C ≤ dim C_R = x − 8. Lemma 3.74(c)
for B gives 7 ≤ n_t(B) ≤ 9 − r_B, and r_B ≥ 1 since tr Ω_B = 1 (Lemma 3.59). If r_B = 1, this is (1). If
ker E ∩ C_R ≠ 0, then ker E ∩ C′ contains the seven trine C-lines and an orthogonal vector of C_R, so it has
dimension at least 8, and Proposition 3.89(a) with X = C gives the multiplicity; S_A ∩ S_B = Cψ (Corollary 3.62), so
Proposition 3.84(a) applies in both directions. For x = 10, r_C ≤ 2 = dim C_R and r_C ≥ 1 (Lemma 3.59), so
ker E ∩ C_R ≠ 0 iff r_C = 1. Otherwise r_B = 2, so n_t(B) = 7, and E is injective on C_R; for x = 10 the same
argument applies to C. ∎

Checks: `search/minimality_work/round6/rank2/check_rk2.py` (40 synthetic subspace models with r = 2 and n_t = 7,
including real and complex tails and the pair (B, C) of the rank-one seven-plane model: all identities to 1.6·10⁻¹⁴,
T_L + T_L† negative definite with eigenvalues in (−1/4, 0), and the dimensions and multiplicities of (g)); the referee's
`search/minimality_work/round6/verify-rank2/ref_ident.py` (45 own complex models with n_t = 7, 6, 5, to 7.8·10⁻¹⁵). No
realization with r = 2 is known.

**Proposition 3.96 (two principal cosines different from 1/2).**
(a) Let A be a 10-event context and X another context of a realization with all probabilities positive and
    S_A ∩ S_X = Cψ, such that seven of the nine principal cosines of (A′, X′) are 1/2 and the other two, κ_8 and κ_9,
    are not, with unit principal vectors e_8, e_9 ∈ A′. Put h_j = κ_j² − 1/4, H = diag(h_8, h_9) and
    ρ_a = (⟨e_8|g_a⟩, ⟨e_9|g_a⟩)/s_a ∈ C². Then ρ_a†Hρ_b = −3/4 on every edge ab of D_X.
(b) In (a), if ρ_a ≠ ρ_a′, all common D_X-neighbours of a and a′ have the same ρ. So the graph on the classes of
    equal ρ, in which two classes are adjacent if D_X has an edge between them, contains no 4-cycle.
(c) In (a), no class K ≠ A of equal ρ (value ρ_K) satisfies ρ_K†Hρ_b = −3/4 for all b ∉ K. In particular no class
    is D_X-adjacent to every event outside it.
(d) Let A be a 10-event context of a realization of (10,10,x), x ∈ {10, 11, 12}, with all probabilities positive and
    r = 2 (so n_t ∈ {5, 6, 7}), U = ker E ∩ A′, L = A′ ⊖ U, B and C the other contexts, p_u = (Π_B − Π_C)u and
    p̂_u = p_u/‖p_u‖. Then 1/2 is a principal cosine of (B′, C′) of multiplicity at least 7; let κ_8, κ_9 be the other
    two.
(e) In (d), Θ_AB + Θ_AC = P_LEP_L on S_A and P_UΘ_ABP_U = 0. The operator Υ = P_UΠ_BP_L = −P_UΠ_CP_L has rank
    7 − n_t ≤ 2, and ‖Π_Ap̂_u‖² = (16/3)‖Υ†u‖² for every unit vector u ∈ U.
(f) In (d), 4‖Υ‖_HS² = (3/4)Σ_u‖Π_Ap̂_u‖² ≤ σ_BC = 1/4 − (κ_8 − 1/2)² − (κ_9 − 1/2)², the sum over an orthonormal
    basis of U.
(g) In (d), if all B–C degrees are at most 3, then |κ_8² − 1/4| + |κ_9² − 1/4| > 7/12, σ_BC < 0.1387,
    ‖Υ‖_HS² < 0.035 and Σ_u‖Π_Ap̂_u‖² < 0.186.

*Proof.* (a) Θ_AX = h_8e_8e_8† + h_9e_9e_9† (the half-cosine directions and ψ contribute 0), so
⟨g_a|Θ_AX|g_b⟩ = s_as_bρ_a†Hρ_b, and on a D_X-edge this is −(3/4)s_as_b (proof of Proposition 3.89(b)).
(b) For a common neighbour b, (ρ_a − ρ_a′)†Hρ_b = 0 and ρ_a†Hρ_b = −3/4. As H is invertible and ρ_a ≠ ρ_a′, the first
equation puts ρ_b on a line Cv, and the second fixes the multiple of v. Adjacent classes satisfy the same equation, so
two different classes adjacent to two others force these two to coincide.
(c) Put Q_ab = ρ_a†Hρ_b. Θ_AXψ = 0 gives Σ_bQ_abc_b = 0 for every a. Suppose K is as stated and put
z_K = ρ_K†Hρ_K. For a ∈ K this reads z_Km(K) = (3/4)(1 − m(K)). Let ξ = 1_K − m(K)1 (vectors indexed by A) and
v = Σ_bs_bξ_bg_b, a non-zero vector orthogonal to ψ. The g_a-coordinate of Θ_AXv is s_aΣ_bQ_abc_bξ_b
= s_aΣ_{b∈K}Q_abc_b, which is (3/4)s_a(1 − m(K)) for a ∈ K and −(3/4)s_am(K) for a ∉ K (there Q_ab is the complex
conjugate of Q_ba = −3/4). So Θ_AXv = (3/4)v, i.e. some κ_j equals 1, against S_A ∩ S_X = Cψ. The last claim follows by (a).
(d) Proposition 3.89(a) with X = A (dim U = 9 − r = 7).
(e) By Lemma 3.74(b), Π_Bu = u/4 + p_u/2, Π_Cu = u/4 − p_u/2 and ⟨u′|p_u⟩ = 0 for u, u′ ∈ U, so P_UΘ_ABP_U = 0.
(Π_B + Π_C)u = u/2 (Eu = 0) gives P_U(Π_B + Π_C)P_L = 0, and Θ_AB + Θ_AC = Π_A(F − 1)Π_A − Π_A/2 − (3/2)P = Π_AEΠ_A
= P_LEP_L. Π_Ap_u lies in L (proof of Lemma 3.74(c)), and ⟨l|p_u⟩ = 2⟨l|Π_Bu⟩ − ⟨l|u⟩/2 = 2⟨l|Υ†u⟩ for l ∈ L, so
Π_Ap_u = 2Υ†u; with ‖p_u‖² = 3/4 this gives the norm identity. N_u = span(u, p_u) is a common trine plane iff
Π_Ap_u = 0 iff Υ†u = 0 (Lemma 3.74(c)), so n_t = 7 − rank Υ, and rank Υ ≤ dim L = 2.
(f) Apply Theorem 3.53(a) to (B, C) with third context A. On a block span(u, p̂_u), κ_j = 1/2, m_j = u and p_j = p̂_u
((Π_B + Π_C)u = u/2, (Π_B + Π_C)p_u = (3/2)p_u); ⟨m_j|Π_A|m_j⟩ = 1, so the first sum gets nothing from it, and the
second gets (1/2)(3/2)‖Π_Ap̂_u‖². All other terms are non-negative, and σ_BC is given by Corollary 3.62 for the
10-event context B. The first equality is (e) summed over an orthonormal basis of U.
(g) Proposition 3.90(a) for the pair (B, C) with B as the 10-event context gives Σ_j|κ_j² − 1/4| > 7/12, and seven
terms vanish. Let q² = (κ_8 − 1/2)² + (κ_9 − 1/2)². If both cosines are at most 1/2, the sum is at most 1/2. If both
are at least 1/2, κ_8² + κ_9² > 13/12, and q² is smallest at κ_8 = κ_9 = √(13/24), where q² = 19/12 − 2√(13/24)
= 0.11137. If κ_8 = 1/2 − a and κ_9 = 1/2 + b with a, b ≥ 0, then 7/12 < (a − a²) + (b + b²) = (a − 2a²) + b + q²
≤ 1/8 + q + q², which fails for q² ≤ 0.1114 (the right side is then at most 0.5702). So σ_BC = 1/4 − q² < 0.1387, and
(f) gives the other two bounds. ∎

Checks: `search/minimality_work/round6/rank2/check_56.py` (the identity ⟨g_a|Θ_AX|g_b⟩ = s_as_bρ_a†Hρ_b in 24
synthetic pairs with seven half-cosines, to 2.6·10⁻¹⁵; 24 complex models with r = 2 and n_t = 6 or 5 for (d)–(f), to
2.6·10⁻¹⁵, with min(σ_BC − (3/4)Σ_u‖Π_Ap̂_u‖²) = 0.034; the grid minimum of q² in (g)); the referee's `ref_misc.py`
(the eigenvalue 3/4 of (c) on planted classes, the minimum of q²) and `ref_ident.py` in
`search/minimality_work/round6/verify-rank2/`. The statements on events have no instance (no realization with r = 2 is
known).

**Proposition 3.97 (the rank-one seven-plane case of (10,10,x): shape, and the graph of (B, C)).** Let A, B, C, α,
β, b′, l_⊥, C_1, w, ν_BC, K and r_b be as in Propositions 3.78 and 3.84 (A has r = 1 and seven common trine planes,
x ∈ {10, 11, 12}, all probabilities positive). Put a = α², τ = 3a/(8β), γ = β + 2τ, ν_B = (3/4)a + β² = ‖Π_Bl‖² and
ν_C = (3/4)a + ‖P_{C_1}l_⊥‖² = ‖Π_Cl‖² (Proposition 3.78(c)), and use Δ_Y(g) and Δ_XY of Proposition 3.91.
(a) Em = 0, and h = El = αp̂ + βb′ + P_{C_1}l_⊥ − l_⊥/2 (so Eg = ⟨l|g⟩h for g ∈ S_A). For g ∈ S_C,
    Eg = ⟨l|g⟩l + (P_{b′} − 1/2)P_{C_1}g.
(b) For g ∈ S_C with λ = ⟨l|g⟩, θ = ⟨l_⊥|P_{C_1}g⟩ and η = ⟨b′|g⟩, Δ_B(g) = (1 − 4ν_B)|λ|² − Re(λ̄(θ + 2βη)).
(c) Δ_AB = (3/4)a + 4τ² = γ² − ν_B > 0 and Δ_AC = (3/4)a + 4β²ν_BC > 0 (these are ‖w_B‖² and ‖w_C‖² of
    Proposition 3.78(c)), and Δ_BC = 4ν_Bν_C − (3/2)a.
(d) If x = 10, rephase c′ (C_1 = Cc′) so that β_C = ⟨c′|l_⊥⟩ > 0, and write β_B = β. Then ⟨b′|c′⟩ = −√ν_BC,
    β_Bβ_C√ν_BC = 3a/8, and the Gram determinant of (l_⊥, b′, c′) is (1 − ν_BC)(1 − a) − β_B² − β_C² − (3/4)a ≥ 0,
    with equality iff d = 19. Hence ν_B + ν_C + ν_BC ≤ 1 − a/4 + aν_BC.
(e) Let ν_BC ≠ 1/4 and let 𝒵_B be the graph on B in which b ~ b″ iff r̄_br_b″ = −K. Then 𝒵_B contains the graph of
    pairs of B without a common C-neighbour (Proposition 3.84(c)) and is disconnected. Each component of 𝒵_B with at
    least two vertices is either a full class {r_b = ρ} with |ρ|² = −K, which is a clique and occurs only if K < 0, or
    the complete bipartite graph between the full classes {r_b = ρ} and {r_b = −K/ρ̄}, with −K/ρ̄ ≠ ρ.
(f) If ν_BC ≤ 1/2, at most e(𝒵_B) ≤ 8 pairs of B have no common C-neighbour (none if ν_BC = 1/4). So at least 37 of
    the 45 pairs of B have a common C-neighbour, and Σ_{c∈C}C(|N_B(c)|, 2) ≥ 37.
(g) If every C-event has at most three B-neighbours, then ν_BC > ν_*(x), with ν_*(10) = (3 + 2√10)/12 = 0.7770,
    ν_*(11) = (3 + 2√6)/12 = 0.6582 and ν_*(12) = 7/12. For x = 10 the same holds with B and C exchanged.
(h) A C-event c with |N_B(c)| ≥ 4 has Δ_B(g_c) ≤ 0, i.e. (1 − 4ν_B)|λ_c|² ≤ Re(λ̄_c(θ_c + 2βη_c)) in the notation of
    (b), strictly unless |N_B(c)| = 4 and U_c = Σ_{b∈N_B(c)}u_b = 1.

*Proof.* On R, Π_A projects onto span(l, m), Π_B onto span(y_N, b′) and Π_C onto Cz_N ⊕ C_1; E vanishes on ψ and on
the T_k, and ⟨b′|P_{C_1}l_⊥⟩ = −τ (Proposition 3.78(a), (f)).
(a) Em = m + (m/4 + (√3/4)p̂) + (m/4 − (√3/4)p̂) − (3/2)m = 0. By Proposition 3.78(c),
Π_Bl + Π_Cl = (√3/2)α(y_N − z_N) + βb′ + P_{C_1}l_⊥ = (3/2)αp̂ + βb′ + P_{C_1}l_⊥, and h = l + Π_Bl + Π_Cl − (3/2)l
with l = αp̂ + l_⊥. On S_C: Ez_N = Π_Az_N + Π_Bz_N − z_N/2 = (−(√3/2)αl + m/2) − y_N/2 − z_N/2 = ⟨l|z_N⟩l, and for
g ∈ C_1 (orthogonal to N), Eg = ⟨l|g⟩l + ⟨b′|g⟩b′ − g/2.
(b) Π_BEg = λΠ_Bl + Π_B(P_{b′} − 1/2)P_{C_1}g = λv_1 + (η/2)b′ with v_1 = Π_Bl = (√3/2)αy_N + βb′, because
Π_BP_{C_1}g = ⟨b′|P_{C_1}g⟩b′ and ⟨b′|P_{C_1}g⟩ = ⟨b′|g⟩ = η. So ‖Π_BEg‖² = ν_B|λ|² + |η|²/4 + β Re(λ̄η). Next
⟨y_N|g⟩ = −⟨z_N|g⟩/2 and λ = −(√3/2)α⟨z_N|g⟩ + θ, so ⟨v_1|g⟩ = (λ − θ)/2 + βη and
2 Re⟨g|Π_BEg⟩ = |λ|² − Re(λ̄θ) + 2β Re(λ̄η) + |η|². Subtract 4‖Π_BEg‖².
(c) EΠ_A = hl†, so tr(Π_AEΠ_YE) = ‖Π_Yh‖² and tr(Π_AΠ_YE) = ⟨l|Π_Yh⟩. For Y = B, Π_Bh = (√3/2)αy_N + (β/2 − τ)b′
and ⟨l|Π_Bh⟩ = (3/4)a + β(β/2 − τ), so Δ_AB = (3/2)a − 2βτ + 4τ² = (3/4)a + 4τ² (βτ = 3a/8), and
γ² − ν_B = 4βτ + 4τ² − (3/4)a is the same number. For Y = C, Π_Ch = −(√3/2)αz_N + βw + P_{C_1}l_⊥/2, so
‖Π_Ch‖² = (3/4)a + (ν_C − 3a/4)/4 − βτ + β²ν_BC and ⟨l|Π_Ch⟩ = (3/4)a + (ν_C − 3a/4)/2 − βτ, which gives
Δ_AC = (3/2)a − 2βτ + 4β²ν_BC. The vectors w_B = (√3/2)αy_N − 2τb′ and w_C = −(√3/2)αz_N + 2βw of
Proposition 3.78(c) have these squared norms. For (B, C), E is non-zero on S_B only on span(y_N, b′), with
Ey_N = (√3/2)αl and Eb′ = βl + (P_{C_1} − 1/2)b′; Π_Cl has squared norm ν_C and Π_C(P_{C_1} − 1/2)b′ = w/2. So
tr(Π_BEΠ_CE) = ‖Π_CEy_N‖² + ‖Π_CEb′‖² = ν_Bν_C − βτ + ν_BC/4 and tr(Π_BΠ_CE) = ⟨Π_Cy_N|Ey_N⟩ + ⟨Π_Cb′|Eb′⟩
= 3a/8 − βτ + ν_BC/2 = ν_BC/2, whence Δ_BC = 4ν_Bν_C − 4βτ = 4ν_Bν_C − (3/2)a.
(d) By Proposition 3.78(a), (g), span(l_⊥, b′, c′) has dimension 2 iff d = 19 and 3 otherwise. Proposition 3.78(f)
reads ⟨b′|c′⟩β_C = −τ < 0, so ⟨b′|c′⟩ = −√ν_BC and β_Bβ_C√ν_BC = βτ = 3a/8. With ‖l_⊥‖² = 1 − a the real Gram
determinant is (1 − a)(1 − ν_BC) − β_B² − β_C² − 2β_Bβ_C√ν_BC. Add ν_B + ν_C = (3/2)a + β_B² + β_C².
(e) By Proposition 3.84(b), (T2) holds for (B, C) with b′ in the role of l, so a pair b ≠ b″ without a common
C-neighbour has r̄_br_b″ = −K (Proposition 3.84(c)). The map ρ ↦ −K/ρ̄ is an involution (K is real), so on a component
of 𝒵_B, r takes only two values ρ and ρ′ = −K/ρ̄. If ρ = ρ′ (|ρ|² = −K, so K < 0), any two vertices with r = ρ are
adjacent, and the component is the full class. If ρ ≠ ρ′, two ρ-vertices are never adjacent, and every ρ-vertex is
adjacent to every ρ′-vertex; so the component is complete bipartite between the full classes. Suppose 𝒵_B were
connected. Then every r_b ≠ 0, and Σ_bc_br_b = ⟨b′|ψ⟩ = 0, Σ_bc_b|r_b|² = ‖b′‖² = 1 (b′ is a unit vector of S_B
orthogonal to ψ). One class is impossible by the first sum. Two classes P, Q with values ρ, ρ′ give
m(P)ρ + m(Q)ρ′ = 0, i.e. |ρ|² = Km(Q)/m(P) with K > 0, and then 1 = m(P)|ρ|² + m(Q)K²/|ρ|² = K; so ν_BC = 1, against
ν_BC < 1 (Proposition 3.84(b)).
(f) If ν_BC = 1/4, ⟨g_b|Π_C|g_b″⟩ = (3/4)s_bs_b″ ≠ 0 for all b ≠ b″. Otherwise |K| ≥ 3, and |K| > 3 if K < 0
(0 < ν_BC < 1/4). Write 9m(T) = |T| − u(T) for T ⊆ B, with u(T) = Σ_{b∈T}u_b and u(B) = 1. By (e) and
Σ_bc_b|r_b|² = 1, a bipartite component with sides P_i, Q_i contributes m(P_i)|ρ|² + m(Q_i)K²/|ρ|²
≥ 2|K|√(m(P_i)m(Q_i)), and a clique class L_j contributes |K|m(L_j). Hence Σ_i2√(M_iN_i) + Σ_jL′_j ≤ 9/|K| ≤ 3, with
M_i = |P_i| − u(P_i), N_i = |Q_i| − u(Q_i), L′_j = |L_j| − u(L_j), and strict inequality if a clique occurs. On the line
x + y = t, (p − x)(q − y) is concave in x, so its minimum over x + y ≤ t is pq − t·max(p, q). Hence a component K_{p,q}
(p ≤ q) carrying deficit at most D costs at least 2√(q(p − D)), and a clique of size l at least l − D. (i) K_{p,q} with
2 ≤ p ≤ q and q ≥ 3 costs at least 2√((p − 1)q) ≥ 2√3 > 3. (ii) K_{2,2} with deficit D costs 2√(4 − 2D), and any
further non-trivial component, carrying deficit at most 1 − D, costs at least 2√D (bipartite) or 1 + D (clique); the
total is at least 4. So K_{2,2} is the only non-trivial component (4 edges). (iii) A clique of size l ≥ 4 costs at
least 3. (iv) K_3 with deficit D costs 3 − D, and a further component adds at least 2√D ≥ D or 1 + D; as the budget is
less than 3 when cliques occur, K_3 is the only non-trivial component (3 edges). (v) Otherwise every component is a
star or an edge, and (e) gives at least two components, so e(𝒵_B) ≤ 10 − 2 = 8. Every pair of B outside the graph of
(e) has a common C-neighbour.
(g) If all |N_B(c)| ≤ 3, then Σ_cC(|N_B(c)|, 2) ≤ 3x, so e(𝒵_B) ≥ 45 − 3x = 15, 12, 9. By (f), ν_BC > 1/2, so
K ∈ (1, 3): there are no cliques, every non-trivial component is some K_{p,q}, and there are at least two components.
The cost Σ_i2√(M_iN_i) is concave in the deficits, so it is smallest at a vertex of the deficit simplex, with the whole
deficit on the smaller side of one component, which then costs 2√(pq − max(p, q)). For e ≥ 15 the possible single
components (p + q ≤ 9) are K_{3,5}, K_{3,6}, K_{4,4}, K_{4,5}, with costs 2√10, 2√12, 2√12, 2√15, and two non-trivial
components (K_{3,5} or K_{4,4} together with K_{1,1}) cost at least 2√15; so the minimum cost is B_min = 2√10. For
e ≥ 12 the minimum is B_min = 2√6 (K_{2,6}; next K_{2,7} 2√7, K_{3,4} 2√8, and two components K_{3,3} + K_{1,3} 6,
K_{2,5} + K_{1,2} 6.32, K_{2,6} + K_{1,1} 6.90, K_{2,4} + K_{2,2} 8, K_{2,3} + K_{2,3} 8.36). For e ≥ 9 it is B_min = 4,
the infimum for K_{2,2} + K_{1,5}, attained only if the star centre has u = 1 (next K_{2,5} 2√5, K_{3,3},
K_{2,3} + K_{1,3} and K_{2,3} + K_{1,4} 2√6, K_{2,4} + K_{1,1} 5.66; two stars have at most 8 edges). Equality
9/K = B_min would need equality in AM–GM and the whole deficit on one side of at most five events, hence at least five
rigid events or an event of probability 0; positivity and Corollary 3.2 exclude this. So 3(4ν_BC − 1) = 9/K > B_min,
i.e. ν_BC > (3 + B_min)/12. For x = 10, (T2) also holds for (C, B) with c′ in the role of l and the same ν_BC
(Proposition 3.84(b)), and the argument applies with B and C exchanged.
(h) |B| = 10, so 9f_B(c) = |N_B(c)| − U_c ≥ 3, and Proposition 3.91(b) gives Δ_B(g_c) ≤ 2c_c(1 − 3f_B(c))/(1 − f_B(c))
≤ 0, strictly unless f_B(c) = 1/3, i.e. |N_B(c)| = 4 and U_c = 1. Insert (b). ∎

The referee corrected the citation for ν_BC < 1 in (e), and proved the stronger thresholds
ν_*(10) = 1/4 + 3/(2(1 + √(14/5))) = 0.8111 and ν_*(11) = 1/4 + 3/(2(1 + √(35/8))) = 0.7352 in (g), by a Cauchy–Schwarz
bound on the events outside the component that does not use Σ_bc_br_b = 0. Checks:
`search/minimality_work/round6/seven2/check_s2.py` (part 2: (a)–(d) on the 60 synthetic seven-plane models of
`search/minimality_work/round5/seven/synth_bc.py`, to 1.4·10⁻¹⁴), and the referee's `ref_shape.py` (180 own models),
`ref_zcomb.py` (all component types on ten vertices with exact costs: the maxima 8 in (f) and the minima B_min in (g),
each attained by a unique type) and `ref_events.py` (orthonormal bases of S_B with the zero pattern of K_{3,5}
appear only from ν_BC = 0.812 on), in `search/minimality_work/round6/verify-seven2/`. No realization with seven planes
is known, so (e)–(h) have no event-level test.

In the seven-plane case of (10,10,x) the tail R carries the subspaces A_R = S_A ∩ R and B_R = S_B ∩ R of dimension 2
and C_R = S_C ∩ R of dimension x − 8, with tr(P_{A_R}P_{B_R}P_{C_R}) = −1/8 (triangle-freeness: 1 + 7·(−1/8) + this
trace = 0). For subspaces V, V′ with dim V = 2 put ϑ(V, V′) = tr|P_VP_{V′}P_V − P_V/4|, the sum of |κ² − 1/4| over the two
principal cosines of V against V′ (zeros included), and write ϑ_AB = ϑ(A_R, B_R) = ϑ(B_R, A_R), ϑ_AC = ϑ(A_R, C_R)
and ϑ_BC = ϑ(B_R, C_R).

**Lemma 3.98 (three tails; computer-assisted).** Let A_R and B_R be two-dimensional and C_R a finite-dimensional
subspace of a Hilbert space with Re tr(P_{A_R}P_{B_R}P_{C_R}) = −1/8.
(a) ϑ_AB, ϑ_AC and ϑ_BC are not all at least 0.54 (in particular not all at least 7/12).
(b) If ϑ_AB ≥ 3/4, then ϑ_AC, ϑ_BC ≤ 0.58; if ϑ_AB ≥ 2/3, then ϑ_AC, ϑ_BC ≤ 0.70; if ϑ_AB ≥ 7/12, then
    ϑ_AC, ϑ_BC ≤ 0.745.
(c) ϑ_AB + ϑ_AC + ϑ_BC ≤ 1.86.

*Proof.* Write P_A, P_B for the projectors onto A_R, B_R, Q = P_{C_R} and Λ = P_AP_B + P_BP_A, so tr(ΛQ) = −1/4. Let W_A
be the sign operator of P_AQP_A − P_A/4 on A_R (+1, −1 or a reflection), so ϑ_AC = tr(QW_A) − tr(W_A)/4, and likewise
W_B. W_A = −1 gives ϑ_AC = tr(P_A/4 − P_AQP_A) ≤ 1/2. For every μ ≥ 0, adding μ(tr(ΛQ) + 1/4) = 0 and using 0 ≤ Q ≤ 1,
  (*)  ϑ_AC + ϑ_BC ≤ tr(W_A + W_B − μΛ)_+ − μ/4 − (tr W_A + tr W_B)/4,  ϑ_AC ≤ tr(W_A − μΛ)_+ − μ/4 − tr(W_A)/4.
In an orthonormal basis (p_8, m_8, p_9, m_9) of the principal blocks of (A_R, B_R) with cosines k_j = cos 2b_j,
Λ = diag(k_8(1 + k_8), −k_8(1 − k_8), k_9(1 + k_9), −k_9(1 − k_9)), A_R is spanned by u_j = cos(b_j)p_j + sin(b_j)m_j and
B_R by v_j = cos(b_j)p_j − sin(b_j)m_j. A reflection W_A has the top vector cos(t_A/2)u_9 + e^{iφ}sin(t_A/2)u_8, and W_B
the top vector cos(t_B/2)v_9 + sin(t_B/2)v_8 (the phase of block 8 is a symmetry of Λ, and complex conjugation reduces
φ to [0, π]). The parameters are 0 ≤ k_8 ≤ k_9 ≤ 1 with k_8(1 − k_8) + k_9(1 − k_9) ≥ 1/4 (the negative part of Λ has
trace at most tr(ΛQ) = −1/4) and t_A, t_B, φ ∈ [0, π]. A box of parameters is certified for a target if for some
μ ≥ 0 the following bound is at most the target: the right side of (*) with W_A, W_B at the centre of the box and Λ
replaced by a diagonal lower bound on the box (tr(·)_+ is monotone and subadditive), plus half the trace norms of the
changes of W_A and W_B within the box, h_{tA} + h_{tB} + max|sin t_A|·h_φ + 2√2√(h_{b8}² + h_{b9}²) (h the half-widths).
(a) If all three are at least θ, then ϑ_AB ≥ θ restricts k_8, k_9 (for θ = 7/12, k_9 ≥ 0.6), and W_A, W_B ≠ −1. The
program `search/minimality_work/round6/rank2/bb_tail.py` covers the whole domain for θ = 7/12 and the sign types
(+1, +1), (reflection, +1), (reflection, reflection), with (+1, reflection) by exchanging A_R and B_R: every box is
certified for the target 7/6 − 0.001 (42 + 248 + 487750 boxes, largest certified value 1.165667, largest μ 249.7). So
ϑ_AC + ϑ_BC < 7/6, a contradiction. The referee's interval-arithmetic program `verify-rank2/ref_bb_iv.cpp` accepts a
box only if interval arithmetic proves the positivity statements and the bound (double intervals widened outward
after every operation; the only assumption is that glibc's cos, sin and sqrt err by less than 4·10⁻¹⁶, and the
search for multipliers is in floating point); it proves the case θ = 7/12 (target
1.1656), and also θ = 0.55 (target 1.0999 < 1.1) and θ = 0.54 (target 1.0799 < 1.08; 11191562 boxes in the case
(reflection, reflection)).
(b) The second inequality of (*) with W_A = +1 or a reflection (whose phase the block symmetry removes) is a problem in
k_8, k_9, t; `bb_two.py` certifies the three implications with the box bound (centre value plus
h_t + √2√(h_{b8}² + h_{b9}²)), and ϑ_BC follows by exchanging A_R and B_R. `ref_bb_iv.cpp` proves all three in interval
arithmetic.
(c) Add ϑ_AB ≤ max over the box of |k_8² − 1/4| + |k_9² − 1/4| to (*), now for all sign types including −1, with no
condition on ϑ_AB. `bb_sum.py` certifies five of the six unordered sign types at 1.83 and the type
(reflection, reflection) at 1.86 (10013435 boxes); `ref_bb_iv.cpp` proves the same in interval arithmetic. ∎

The bounds are not sharp: local optimisation over tails (`search/minimality_work/round6/rank2/opt_two.py`,
`opt_sum.py`, the referee's `ref_hunt.py`) finds at most 0.5269 for min(ϑ_AB, ϑ_AC, ϑ_BC) and the supremum 7/4 for the
sum, attained at k_8 = 0, k_9 = 1/2 with (ϑ_AB, ϑ_AC, ϑ_BC) = (1/4, 3/4, 3/4). Checks: `check_tail3.py` ((*) with the
true sign operators on random tails, the parametrisation against direct computation to 3.4·10⁻¹⁴, and the box bound
against the pointwise dual value), `bb_control2.py` (a negative control: boxes around a point with dual value 0.96972
are never certified for the target 0.9647); the referee's `ref_bb.cpp` (independent double-precision code),
`ref_sound.py` (12000 boxes containing an exact tail are never certified below its value), `ref_misc.py` (1558686 random
exact tails, no violation); logs `bb_hard.log`, `bb_sum183.log`, `bb_sum_rr186.log` and
`search/minimality_work/round6/verify-rank2/ref_bb_iv.log`. When this was written up (round 7), `ref_bb_iv.cpp` was
compiled and run again for (a) with θ = 7/12 and θ = 0.54, for the three implications of (b) and for (c); every case was
proved again, with the same numbers of boxes as in the log.

**Theorem 3.99 (seven common trine planes need a degree of at least 4; computer-assisted).** Let A, B be the 10-event
contexts and C the third context of a realization of (10,10,x), x ∈ {10, 11, 12}, with all probabilities positive and
seven pairwise orthogonal common trine planes. Write def(X, Y) with X a 10-event context.
(a) Some event has at least four neighbours in one of the other contexts. This holds in particular if a 10-event
    context has r = 2 and n_t = 7 (for r = 1, Corollary 3.85 gives more). So r = 2 with seven planes is excluded for
    supports with all cross degrees at most 3.
(b) Call a pair of contexts sparse if it satisfies the hypothesis of Proposition 3.90(b) for one of its 10-event
    contexts. If x = 10 and one pair is sparse, each of the other two pairs contains an event with at least four
    neighbours in the other context of that pair. If x ∈ {11, 12}, the same holds if the sparse pair is (A, B); if the
    sparse pair is (A, C) or (B, C), then (A, B) contains such an event.
(c) At least one of the following holds: def(A, B) > 0.28 and def(B, A) > 0.28; def(A, C) > 0.28; def(B, C) > 0.28.
    For such a pair (X, Y), X contains a D_Y-independent set I with |I| ≥ |N_D(I)| + 2 and |N_D(I)| ≤ 4, every
    event of I shares Y-neighbours with at least five other events of X, and if |I| = |N_D(I)| + 2, the events of
    N_D(I) carry a deficit Σ(1/9 − c) > 0.0577, more than half of the total 1/9. Moreover
    def(A, B) + def(A, C) + def(B, C) ≥ 0.52, and if def(A, B) = 0, then def(A, C) and def(B, C) exceed 0.226.

*Proof.* Let R, A_R, B_R and C_R be as before Lemma 3.98 (the planes and ψ reduce the three projectors, and each plane
meets each S_X in a line). On each plane the principal cosine of every pair is 1/2, so the seven trine blocks
contribute 0 to tr|Θ| and tr|Θ_AB| = tr|Θ_BA| = ϑ_AB, tr|Θ_AC| = ϑ_AC, tr|Θ_BC| = ϑ_BC (R reduces the projectors).
(a) If all cross degrees were at most 3, Proposition 3.90(a) for (A, B) and (A, C) with A and for (B, C) with B as
the 10-event context would give ϑ_AB, ϑ_AC, ϑ_BC > 7/12, against Lemma 3.98(a). A 10-event context with r = 2 and
n_t = 7 has seven pairwise orthogonal common trine planes (Lemma 3.74(c)).
(b) A sparse pair has ϑ ≥ 3/4 (Proposition 3.90(b)). If it is (A, B), or if x = 10 (then all three tails are
two-dimensional, so any pair can play the role of (A_R, B_R) in Lemma 3.98), Lemma 3.98(b) gives ϑ ≤ 0.58 < 7/12 for
the other two pairs, and Proposition 3.90(a) excludes degrees all at most 3 there. If x ∈ {11, 12}, the sparse pair is
(A, C) and all A–B degrees were at most 3, then ϑ_AB > 7/12 and Lemma 3.98(b) would give ϑ_AC ≤ 0.745 < 3/4; the same
for (B, C).
(c) By Proposition 3.89(b), (3/4)(1 − def(X, Y)) ≤ tr|Θ_XY| for each pair. By Lemma 3.98(a) some ϑ is below 0.54, so
def > 1 − (4/3)(0.54) = 0.28 for that pair (in both directions if it is (A, B)). For a maximising I with N = N_D(I),
0.28 < m(I) − m(N) ≤ (|I| − |N|)/9 + δ(N) ≤ (|I| − |N| + 1)/9 with δ(N) = Σ_{b∈N}(1/9 − c_b), so |I| ≥ |N| + 2, and
|I| + |N| ≤ 10 gives |N| ≤ 4; an event of I is D-adjacent only to events of N, so it shares Y-neighbours with the at
least 9 − 4 other events outside N. If |I| = |N| + 2, then δ(N) > 0.28 − 2/9 > 0.0577. Lemma 3.98(c) gives
Σ def ≥ 3 − (4/3)(1.86) = 0.52. If def(A, B) = 0, then ϑ_AB ≥ 3/4, Lemma 3.98(b) gives ϑ_AC, ϑ_BC ≤ 0.58, and
def ≥ 1 − (4/3)(0.58) > 0.226. ∎

Without a degree hypothesis, (c) is the form of (a) that remains. The step that fails for r = 2 with n_t = 5 or 6 is
the analogue of Lemma 3.98 for tails of dimension 3 or 4 on the A-side; local optimisation (`opt_nt.py`) finds at most
0.5269 for the smallest of the three numbers there as well, but this is not proved. Checks: the referee re-derived
(a)–(c) from Proposition 3.90 and Lemma 3.98 (`search/minimality_work/round6/verify-rank2/VERDICTS.md`); the stronger
"both other pairs" in (b) for x ∈ {11, 12} fails at the level of tails (`opt_56sum.py`: ϑ_AC = 0.7632 with
ϑ_BC = 0.5833 for dim C_R = 3).

**Proposition 3.100 (dimension 19).** Let the events of a realization with all probabilities positive span C^19, so
that the partition is (10,10,10) (Theorem 1.6 and Corollary 1.5; events of probability 0 can be deleted first).
(a) Every event has probability c > 1/326, and an event with a single neighbour in some other context has
    1/326 < c ≤ 1/25.
(b) For an ordering (X, Y; Z) of the three contexts let V_X be the matrix with the columns g_x and
    Ξ = Y_XY − Y_XZY_ZY = V_X†(1 − Π_Z)V_Y (10 × 10, with Y_XY = (⟨g_x|g_y⟩) as in Proposition 3.82). Then Ξs_Y = 0,
    Ξ†s_X = 0 and rank Ξ = 9; the adjugate of Ξ is αs_Ys_X^T with α ≠ 0, so every 9 × 9 minor of Ξ is ±αs_xs_y ≠ 0;
    and a zero block T × S of Ξ with T, S non-empty has |T| + |S| ≤ 9.
(c) Ξ_xy = ⟨g_x|g_y⟩ on X–Y edges and Ξ_xy = −Σ_{z∈Z}⟨g_x|g_z⟩⟨g_z|g_y⟩ otherwise. So if T ⊆ X and S ⊆ Y are
    non-empty and no event of T is within distance 2 of an event of S, then |T| + |S| ≤ 9 (Frobenius–König applied
    to Y_XY gives only |T| + |S| ≤ 10).
(d) On W = ψ^⊥ (dimension 18) let S = B′ + C′ − 1 and R_A = 2A′ − 1. Then
    σ_BC = 1/4 − tr(E²)/2 + (tr|S| + tr(SR_A))/2 ≥ 1/4 − tr(E²)/2,
    with equality iff sign(S) = −R_A, in which case E commutes with A′. The same holds for the other two pairs. So
    tr E² ≥ 1/2 − 2σ_min and tr E³ ≤ 3σ_min, with σ_min the smallest of σ_AB, σ_AC, σ_BC.

*Proof.* (a) Theorem 3.94 applies to each context, whose other two contexts have 10 events; the upper bound is
Proposition 3.83(b).
(b) S_X ∩ S_Z = Cψ for each pair (Corollary 3.56(3)), so S_X + S_Z = C^19. Since V_Ys_Y = ψ, Y_XYs_Y = V_X†ψ = s_X,
Y_ZYs_Y = s_Z and Y_XZs_Z = s_X, so Ξs_Y = 0, and symmetrically Ξ†s_X = 0. (1 − Π_Z)S_X = (1 − Π_Z)(S_X + S_Z) = S_Z^⊥
has dimension 9, and the same holds for Y; so R_X = (1 − Π_Z)V_X and R_Y = (1 − Π_Z)V_Y map C^10 onto S_Z^⊥, and
Ξ = R_X†R_Y has rank 9 (R_Y is onto, R_X† is injective on S_Z^⊥). For a 10 × 10 matrix of rank 9 the adjugate is a
non-zero rank-one matrix whose columns lie in ker Ξ = Cs_Y and whose rows lie in the left kernel, spanned by s_X^T (s
is real); s_X and s_Y have positive entries. If |T| = 10, then Ξe_y = 0 for y ∈ S, so e_y ∈ Cs_Y, which is
impossible; likewise |S| = 10. Otherwise delete a row x ∉ T and a column y ∉ S: the remaining 9 × 9 matrix is
invertible by the above and has a zero block |T| × |S|, so |T| + |S| ≤ 9 (Frobenius–König).
(c) If x ~ y, no z is adjacent to both (triangle-freeness), so the sum vanishes; if x ≁ y, ⟨g_x|g_y⟩ = 0. At
distance at least 3 both terms vanish, and (b) applies.
(d) Each pair has nine blocks (Corollary 3.62), so S has the eigenvalues ±κ_j (κ_j > 0, the principal cosines of
(B′, C′)), tr|S| = 2Σ_jκ_j, tr S² = 2Σ_jκ_j², and σ_BC = Σ_jκ_j(1 − κ_j) − 2 = tr|S|/2 − tr(S²)/2 − 2 (Corollary 3.62).
On W, F = 3/2 + E, so S = E + 1/2 − A′ = E − R_A/2. With tr E = 0 on W and t_A = tr(A′E): tr(S²)/2 = tr(E²)/2 − t_A + 9/4
and tr(SR_A) = 2t_A − 9; inserting gives the identity. R_A is unitary, so |tr(SR_A)| ≤ tr|S|, with tr(SR_A) = −tr|S|
iff R_A = −sign(S) (S is invertible); then S commutes with R_A, and so does E = S + R_A/2. The last two bounds follow
with (3/2)tr E² + tr E³ = 3/4, the second spectral moment of Section 9 with n = 30. ∎

(b) also follows from the global identity for three overlap matrices in Section 9, whose last term vanishes when
(S_X + S_Z)^⊥ = 0, given S_X ∩ S_Z = S_Y ∩ S_Z = Cψ; the converse fails in dimension 20, and in dimension 19 both hold.
(The referee corrected a remark of the round-6 notes that called the two statements equivalent.) Checks:
`search/minimality_work/round6/d19/check_z9.py` (12 synthetic dimension-19 subspace models in all six orderings: tenth
singular value at most 4.4·10⁻¹⁶, ninth at least 1.3·10⁻³, the adjugate formula to 9·10⁻¹⁴, all 9 × 9 minors
non-zero; a dimension-20 control), `check_z9d.py` ((c) on all 21 test realizations, to 4.1·10⁻¹⁵, and Ξ = 0 on the 106
pairs at distance at least 3) and `check_final.py` ((d) on 200 random triples of 9-dimensional subspaces of C^18, to
6·10⁻¹⁵; the identity needs only the ranks); the referee's `search/minimality_work/round6/verify-d19/v_misc.py` (30
random complex triples in six orderings). No realization of dimension 19 is known, so these have no event-level test.

The last four statements concern eight common trine planes (Theorem 3.76(b)). Throughout, A is the 10-event context
of a realization of (10,11,11) with all probabilities positive and eight common trine planes, Y and Z are its 11-event
contexts, l, ν_Y, ν_Z, ŷ_1, ŷ_2, ẑ_1, ẑ_2, τ_Y, τ_Z are as in Theorem 3.76(b), and h = El, λ_a = ⟨l|g_a⟩ and
φ_x = 2⟨h|g_x⟩ are as in Proposition 3.75. For X ∈ {Y, Z} let X^c be the other 11-event context, χ_X = 2√ν_{X^c}τ_X
(so χ_Y is the χ of Proposition 3.86), ω_X = ν_X + χ_X², r_a = λ_a/s_a, f_x = φ_x/s_x, n_x = |N_A(x)|,
U_x = Σ_{a∈N_A(x)}u_a, and K_X = 3/(4ν_X − 1) if ν_X ≠ 1/4. We use: Σ_{x∈X}|φ_x|² = ω_X (Proposition 3.86(a));
|λ_a|² = u_a, so c_a = 1/(9 + |r_a|²); the edge formula ⟨g_a|g_x⟩ = s_a(3s_x + r̄_aφ_x) (Proposition 3.75(b)); and (T2)
for (A, X) with ν = ν_X (Proposition 3.75(g)): for a ≠ a′ in A,
  (T2)  Σ_{x∈N_X(a)∩N_X(a′)}⟨g_a|g_x⟩⟨g_x|g_a′⟩ = ⟨g_a|Π_X|g_a′⟩ = (3/4)s_as_a′ + (ν_X − 1/4)λ̄_aλ_a′.
Replacing l by e^{iθ}l multiplies all r_a and f_x by e^{−iθ} and changes nothing else used below.

**Proposition 3.101 (eight planes in (10,11,11): single events and pairs).** In this setting let X ∈ {Y, Z}.
(a) Every x ∈ X has |φ_x|² ≤ u_x, i.e. |f_x|² ≤ 1/c_x − 9, and Σ_{a∈N_A(x)}c_a(3 + r_af̄_x) = 1. Hence n_x = 1 implies
    c_x ≤ 1/33, and n_x = 2 implies c_x ≤ 1/12. At least four events x ∈ X have c_x > 1/12, and each of them has
    n_x ≥ 3 and |f_x|² < 3.
(b) For x ∈ X and a ≠ a′ in N_A(x), with c = c_x and f = f_x,
    c·Re[(3 + r̄_af)(3 + r_a′f̄)] ≤ 3/4 + (ν_X − 1/4)Re(r̄_ar_a′) + (ω_X − |φ_x|²)|r_a − r_a′|²/4,
    equivalently c|3 + f̄(r_a + r_a′)/2|² ≤ 3/4 + (ν_X − 1/4)Re(r̄_ar_a′) + ω_X|r_a − r_a′|²/4.
(c) If a ∈ A and x ∈ X are not adjacent and have no common neighbour in X^c, then 3s_as_x + λ̄_aφ_x = 0. In
    particular a rigid event of A has a common X^c-neighbour with every X-event not adjacent to it.
(d) If a ~ x (x ∈ X) and Re(3 + r̄_af_x) ≤ 0, then 9u_au_x ≥ (1 − u_a)(1 − u_x), hence u_a + u_x ≥ 1/2.
(e) With A_x, B_x as in Proposition 3.86 (B_x² = |⟨x̂_2|g_x⟩|², x̂_2 = ŷ_2 or ẑ_2), every x ∈ X satisfies
    4c_x(n_x − 3 − U_x)(1 − U_x) ≤ χ_X²B_x², and the sum of the left side over the x with n_x ≥ 4 is at most χ_X².
(f) If x ≠ x′ in X have disjoint A-neighbourhoods, then ‖P_Rg_x‖‖P_Rg_x′‖ ≥ 3s_xs_x′/max(1, |4ν_X − 1|), with R as
    in Theorem 3.76(b).
(g) τ_X² ≤ (1 − ν_Y − ν_Z)/(1 − ν_X), hence χ_X² ≤ 4ν_{X^c}(1 − ν_Y − ν_Z)/(1 − ν_X) ≤ 1 − ν_X. If d = 20, the first two
    inequalities are equalities for X = Y and for X = Z; conversely, equality for both X = Y and X = Z forces d = 20.

*Proof.* (a) φ_x = 2⟨El|g_x⟩ = 2⟨l|Eg_x⟩, so |φ_x| ≤ 2‖Eg_x‖ = √u_x (Lemma 1.1). As ψ ∈ S_A and ⟨g_x|g_a⟩ = 0 off
edges, s_x = Σ_a⟨g_x|g_a⟩s_a = Σ_{a∈N_A(x)}c_a(3s_x + r_aφ̄_x); divide by s_x. With F = |f_x| and c_a = 1/(9 + |r_a|²),
Re c_a(3 + r_af̄_x) ≤ max_{ρ≥0}(3 + ρF)/(9 + ρ²) = (1 + √(1 + F²))/6 (the maximum is the M for which
M(9 + ρ²) − 3 − ρF has a double root in ρ, i.e. 36M² − 12M − F² = 0). So 6 ≤ n_x(1 + √(1 + F²)): n_x = 2 gives F² ≥ 3
and n_x = 1 gives F² ≥ 24, and c_x ≤ 1/(9 + F²) by the first claim. Next, Σ_{x∈X}(12c_x − 1) = 12 − 11 = 1, and
every term is less than 1/3 because X has no rigid event (Corollary 3.2 of [03](03-dimension-19.md)); so at least four
terms are positive. For these, c_x > 1/12 gives n_x ≥ 3 and |f_x|² ≤ 1/c_x − 9 < 3.
(b) By the edge formula, (T2) divided by s_as_a′ reads Σ_{x′}(3s_x′ + r̄_aφ_x′)(3s_x′ + r_a′φ̄_x′) = 3/4 + (ν_X − 1/4)r̄_ar_a′,
the sum over the common X-neighbours x′ of a and a′, among them x. For x′ ≠ x put P = 3s_x′ > 0, z = r̄_aφ_x′ and
w = r̄_a′φ_x′. Then Re[(P + z)(P + w̄)] = P² + P Re(z + w) + Re(zw̄) ≥ Re(zw̄) − |z + w|²/4 = −|z − w|²/4
= −|r_a − r_a′|²|φ_x′|²/4. Take real parts, keep the term x′ = x, which is c(3 + r̄_af)(3 + r_a′f̄), and use
Σ_{x′≠x}|φ_x′|² ≤ ω_X − |φ_x|². For the second form add |r_a − r_a′|²|φ_x|²/4 to both sides and use
Re[(3 + z)(3 + w̄)] + |z − w|²/4 = |3 + (z + w)/2|² with z = r̄_af, w = r̄_a′f.
(c) ⟨g_a|F|g_x⟩ = ⟨g_a|g_x⟩ + ⟨g_a|g_x⟩ + Σ_{w∈X^c}⟨g_a|g_w⟩⟨g_w|g_x⟩ = 0, and F = 3/2 + (3/2)P + E, so
⟨g_a|E|g_x⟩ = −(3/2)s_as_x. On S_A, Eg_a = λ_ah, so ⟨g_a|E|g_x⟩ = λ̄_aφ_x/2. A rigid a has λ_a = 0, and s_as_x ≠ 0.
(d) The hypothesis gives |r_a||f_x| ≥ 3, with |r_a|² = 9u_a/(1 − u_a) and |f_x|² ≤ 9u_x/(1 − u_x) by (a). So
9u_au_x ≥ (1 − u_a)(1 − u_x) = 1 − S + u_au_x with S = u_a + u_x, i.e. 8u_au_x ≥ 1 − S, and u_au_x ≤ S²/4 gives
(2S − 1)(S + 1) ≥ 0.
(e) By Proposition 3.86(d), c_x(n_x − 3 − U_x) = χ_XB_xΦ_x − (1 − U_x)Φ_x² with Φ_x real. If U_x < 1, the right side is
at most χ_X²B_x²/(4(1 − U_x)); if U_x = 1, the left side of the claim is 0. The terms with n_x ≥ 4 are non-negative
(U_x ≤ 1), and Σ_xB_x² = ‖Π_Xx̂_2‖² = 1.
(f) Proposition 3.86(b) with no common A-neighbour gives (3/4)s_xs_x′ = −(ν_X − 1/4)ā_xa_x′ + (1/4)b̄_xb_x′, and
P_Rg_x = a_xx̂_1 + b_xx̂_2 (proof of Proposition 3.86(a)). By Cauchy–Schwarz the right side is at most
max(|ν_X − 1/4|, 1/4)‖P_Rg_x‖‖P_Rg_x′‖.
(g) Take X = Y. By Theorem 3.76(b)(3), ŷ_2 is a unit vector of R orthogonal to ŷ_1 and l, so τ_Y = ⟨ŷ_2|ẑ_1⟩ ≤ ‖Qẑ_1‖,
with Q the projector onto R ⊖ span(ŷ_1, l). An orthonormal basis of span(ŷ_1, l) is ŷ_1, (l − √ν_Y ŷ_1)/√(1 − ν_Y), and
⟨ŷ_1|ẑ_1⟩ = 0, ⟨l|ẑ_1⟩ = √ν_Z; so ‖Qẑ_1‖² = 1 − ν_Z/(1 − ν_Y). Multiply by 4ν_Z, and use
4ν_Z(1 − ν_Y − ν_Z) ≤ (1 − ν_Y)². Equality in the first step holds iff Qẑ_1 ∈ Cŷ_2, i.e. iff ẑ_1 ∈ span(l, Y_R). If
d = 20, then dim R = 3 and R = span(l, Y_R) (l ∉ Y_R), so equality holds, and likewise for Z. If equality holds for Y and
for Z, then ẑ_1 ∈ span(l, Y_R) and ŷ_1 = αl + βẑ_1 + γẑ_2 with γ = ⟨ẑ_2|ŷ_1⟩ = τ_Z ≠ 0 (l, ẑ_1, ẑ_2 are independent),
so ẑ_2 ∈ span(l, Y_R), Z_R ⊆ span(l, Y_R) and R = Cl + Y_R + Z_R has dimension 3. ∎

Equality for one context alone does not force d = 20: the referee found an exact tail with d = 21, ν_Y = 1/2,
ν_Z = 1/4, χ_Y² = 1/2 = 4ν_Z(1 − ν_Y − ν_Z)/(1 − ν_Y) and χ_Z² = 1/6 < 2/3 (this corrects the round-6 claim). Checks:
`search/minimality_work/round6/connect8/check_robust.py` ((b) on all rank-one eight-plane cases of
`search/minimality_work/round3/verify-d20/rlz.py`, 606 instances, to 2.4·10⁻¹⁵), `check_three.py` and `check_fifty.py`
((a) on 149 events), `check_c8.py` ((e) on 149 events, (f) on 825 + 154 pairs, (g) on 15 synthetic tails, d = 20, 21,
22); the referee's `search/minimality_work/round6/verify-connect8/s2_mix.py` and `s2_tw.py` (genuine realizations:
mixtures of blow-ups of H33 and twisted splits, 261 realizations and 522 pairs (A, X) of rank one with eight common
trine planes, |X| ≥ 12, 389 of them with 0 < ν_X < 1 and χ_X² up to 0.94; (a)–(f) hold to 5·10⁻¹⁵, except the count
in (a), which needs |X| = 11; (c) on 551 uncovered pairs, (d) on 301 negative edges) and `s2_tail.py` ((g) on 180
complex tails and the exact d = 21 tail). The statements use only the pair data, which these realizations share; no
realization of (10,11,11) with eight planes is known.

**Proposition 3.102 (eight planes in (10,11,11): the graphs D_Y and D_Z).** In this setting let X ∈ {Y, Z} and
y_a = (3s_a, λ_a) ∈ C² for a ∈ A.
(a) If aa′ is an edge of D_X, then ν_X ≠ 1/4, λ_a, λ_a′ ≠ 0 and r̄_ar_a′ = −K_X. A rigid event of A is isolated in D_Y
    and in D_Z. All D_X-neighbours of an event a have the same vector y, hence the same u and the same r.
(b) If ν_X ≤ 1/2, D_X is empty or one star plus isolated vertices. It has at most 2 edges if ν_X ≤ 1/7, none if
    1/7 < ν_X < 1/3, and at most 5 if 1/3 ≤ ν_X ≤ 1/2.
(c) If ν_X > 1/2 (so 1 < K_X < 3), every D_X-edge aa′ has u_a + u_a′ ≥ 2K_X/(9 + K_X) > 1/5. So D_X has at most four
    pairwise disjoint edges, and four only if ν_X ≥ 5/6.
(d) If ν_X ≤ 1/2, then Σ_{x∈X, n_x≥4}(C(n_x, 2) − 3) ≥ 12 − e(D_X), which is at least 7, at least 10 if ν_X ≤ 1/7, and at
    least 12 if 1/7 < ν_X < 1/3. So X has an event with n_x ≥ 5 or three events with n_x = 4. As ν_Y + ν_Z ≤ 1, this
    holds for X = Y or for X = Z.
(e) A rigid event a ∈ A has exactly four X-neighbours, for X = Y and for X = Z. Their u-values sum to 1, and at least
    one of them has n_x ≥ 4.

*Proof.* |y_a|² = 9c_a + u_a = 1, and Σ_ay_ay_a† = Δ := diag(9, 1) (Σ_ac_a = Σ_au_a = 1 and Σ_as_aλ_a = ⟨l|ψ⟩ = 0). By
(T2), ⟨g_a|Π_X|g_a′⟩ = y_a†My_a′ for a ≠ a′, with M = diag(1/12, ν_X − 1/4).
(a) On a D_X-edge, y_a†My_a′ = 0, i.e. (3/4)s_as_a′ + (ν_X − 1/4)λ̄_aλ_a′ = 0 (Proposition 3.86(f)); s_as_a′ > 0 gives
the first claims, and a rigid a has λ_a = 0. The neighbours a′ of a have y_a′ on the line (My_a)^⊥ of C², and two
unit vectors on a line with positive first entries are equal.
(b) By (a) a component of D_X with an edge has p vertices with y = e and q vertices with y = e′, with e†Me′ = 0, and
pee† + qe′e′† ≤ Δ. Write t = |r|² and t′ = |r′|² for the values of |r_a|² on the two classes; tt′ = K_X² and c = 1/(9 + t).
Then |Δ^{−1/2}e|² = c + u = (1 + t)/(9 + t) and ⟨Δ^{−1/2}e|Δ^{−1/2}e′⟩ = ss′(1 + r̄r′) = (1 − K_X)/√((9 + t)(9 + t′)), so
for e ≠ e′ the condition (the Gram matrix of √pΔ^{−1/2}e, √qΔ^{−1/2}e′ is at most 1) reads
  (*)  (9 + t − p(1 + t))(9 + t′ − q(1 + t′)) ≥ pq(1 − K_X)², both factors ≥ 0,
and for e = e′ (then t = |K_X|, K_X < 0) it reads (p + q)(1 + t) ≤ 9 + t. Now let ν_X ≤ 1/2, and ν_X ≠ 1/4 (else there is
no edge). As ν_X > 0 (Theorem 3.76(b)(1)), |K_X| ≥ 3, and |K_X| > 3 if ν_X < 1/4. An edge has
81u_au_a′ = K_X²(1 − u_a)(1 − u_a′) ≥ 9(1 − u_a)(1 − u_a′), so u_a + u_a′ ≥ 1/2 as in the proof of Proposition 3.101(d).
Two disjoint edges would carry all of Σ_au_a = 1 and leave six rigid events in A, against Theorem 3.1 of
[01](01-basic-bounds.md) (|Y| = 11). A triangle has all three y equal by (a), so 3(1 + t) ≤ 9 + t with t = |K_X| > 3,
which is false. A graph with no two disjoint edges and no triangle is one star plus isolated vertices. One edge needs
64 ≥ (1 − K_X)² by (*) with p = q = 1, or t = |K_X| ≤ 7 if e = e′; so −7 ≤ K_X ≤ 9, i.e. ν_X ≤ 1/7 or ν_X ≥ 1/3. A star with
q leaves has p = 1, and (*) reads q(8 + (1 − K_X)²) + 8(q − 1)t′ ≤ 72 with t′ > 0: for K_X ≥ 3 this gives q ≤ 5, for
K_X < −3 it gives q ≤ 2; and for e = e′ only one edge occurs, as p + q < 3.
(c) For an edge, 81u_au_a′ = K_X²(1 − S + u_au_a′) with S = u_a + u_a′, so u_au_a′(81 − K_X²) = K_X²(1 − S); with
u_au_a′ ≤ S²/4 this gives S²(81 − K_X²) + 4K_X²S − 4K_X² ≥ 0, whose positive root is S = 2K_X/(9 + K_X). K_X > 1 gives
S > 1/5, and Σ_au_a = 1 excludes five disjoint edges. Four need 8K_X/(9 + K_X) ≤ 1, i.e. K_X ≤ 9/7, i.e. ν_X ≥ 5/6.
(d) Every pair of A that is not a D_X-edge has a common X-neighbour, so Σ_{x∈X}C(n_x, 2) ≥ 45 − e(D_X). Subtract 3 for
each of the 11 events of X; events with n_x ≤ 3 contribute at most 0. Insert (b); C(4, 2) − 3 = 3. Finally
ν_Y + ν_Z ≤ 1 (Theorem 3.76(b)(1)).
(e) λ_a = 0, so the edge formula reads ⟨g_a|g_x⟩ = 3s_as_x, and s_a = Σ_x⟨g_a|g_x⟩s_x gives Σ_{x∈N_X(a)}c_x = 1/3, i.e.
Σ_{x∈N_X(a)}u_x = m − 3 with m = |N_X(a)|. Also 0 ≤ Σ_{x∈N_X(a)}u_x ≤ Σ_{x∈X}u_x = 2, so m ∈ {3, 4, 5}. For m = 3 the three
neighbours are rigid, and for m = 5 the six other X-events are rigid; both contradict Corollary 3.2 of
[03](03-dimension-19.md). So m = 4 and the sum is 1. By (a), a is isolated in D_X, so its four X-neighbours cover the
nine other events of A: Σ(n_x − 1) ≥ 9. ∎

For ν_X ≤ 1/2, (b) shows that the disconnectedness of D_X in Theorem 3.76(c) is forced by the pair structure; so
connectivity of D_X cannot exclude eight planes for such a context, and as ν_Y + ν_Z ≤ 1 this applies to at least one
of Y, Z. The threshold ν_X = 1/3 in (b) is attained: the referee's twisted splits of H33 contain genuine D_X-edges, all
at ν_X = 1/3 with equality 64 = (1 − K_X)² (|X| ≥ 16). Checks: `search/minimality_work/round6/connect8/check_rays.py`
((*) against the eigenvalues of Δ − pee† − qe′e′† on 200000 random (p, q, K, t), and the star bounds), `check_c8.py`
(the root 2K/(9 + K) to 1.2·10⁻¹⁴, and (T2) entries on the rank-one cases of `rlz.py`); the referee's
`verify-connect8/ref_exact.py` (the root and K = 9/7 iff ν = 5/6 exactly), `s2_tw.py` (68 genuine D_X-edges,
|r̄r′ + K| ≤ 1.6·10⁻¹³) and `s2_mix.py` ((e): Σ_{N_X(a)}c_x = 1/3 and the isolation of rigid events on 4176 cases).

**Theorem 3.103 (eight planes in (10,11,11): ω_X > 1/50).** In this setting, ω_X = ν_X + χ_X² = 4‖Π_XEl‖² > 1/50 for
X = Y and for X = Z. Hence ν_X + 4ν_{X^c}(1 − ν_Y − ν_Z)/(1 − ν_X) > 1/50 for X ∈ {Y, Z}, and max(ν_Y, ν_Z) > 1/250. No
reality and no sign of overlaps is assumed.

*Proof.* The second claim follows from Proposition 3.101(g); if ν_Y, ν_Z ≤ 1/250, then ω_Y ≤ ν_Y + 4ν_Z ≤ 1/50. For the
first, suppose ω = ω_X ≤ 1/50. We show c_x < 1/11 for every x ∈ X, against Σ_{x∈X}c_x = 1.
Let x ∈ X with c = c_x ≥ 1/11, N = N_A(x), n = |N|, p = |φ_x|² ≤ ω and F² = |f_x|² = p/c ≤ 11p ≤ 0.22; rephase l so that
f_x = F ≥ 0. Put η = 1/4 − ν_X ≥ 0.23 (ν_X ≤ ω) and
  b(r, r′) = c·Re[(3 + r̄F)(3 + r′F)] − 3/4 + η Re(r̄r′)  (r, r′ ∈ C),
which is real, symmetric and real-affine in each argument. Proposition 3.101(b) reads b(r_a, r_a′) ≤ (ω − p)|r_a − r_a′|²/4
for a ≠ a′ in N.
n ≤ 2: c ≤ 1/12 by Proposition 3.101(a).
n ≥ 4: take four events of N, labelled so that u_1 is the largest u; their u-values sum to at most 1. By Radon's theorem
in C = R² there are disjoint sets I ∋ 1 and J of these labels and convex weights with m = Σ_Iα_ir_i = Σ_Jβ_jr_j (rename
I and J if needed). Then b(m, m) = Σ_{i∈I, j∈J}α_iβ_jb(r_i, r_j) ≤ (ω − p)V/4 with
V = Σα_iβ_j|r_i − r_j|² = Σ_Iα_i|r_i|² + Σ_Jβ_j|r_j|² − 2|m|². *Claim: V ≤ 9√2.* Let z = |r_1|/3, z_I = max_{i∈I∖{1}}|r_i|/3
(0 if I = {1}), z_J = max_{j∈J}|r_j|/3 and μ = |m|/3 ≤ z_J ≤ z (|r|² = 9u/(1 − u) increases with u). From
α_1z ≤ μ + (1 − α_1)z_I, α_1 ≤ (μ + z_I)/(z + z_I), so
V/9 ≤ z_I² + (μ + z_I)(z − z_I) + z_J² − 2μ² = z(z_I + z_J) − (z_J − μ)(z − z_J − μ) − μ(z_I + μ) =: v.
Here z² = u_1/(1 − u_1), z_I² = u_I/(1 − u_I), z_J² = u_J/(1 − u_J) for the u-values u_I, u_J of the maximisers, and
u_1 + u_I + u_J ≤ 1. If z ≥ 2z_J, the last two terms are at most 0, and 1 − u_I, 1 − u_J ≥ u_1 give
v ≤ (√u_I + √u_J)/√(1 − u_1) ≤ √2. If z < 2z_J, then (z ≥ z_J) v ≤ z(z_I + z_J) + μ(z_J − 2μ) ≤ z(z_I + z_J) + z_J²/8, and
z_J² ≤ zz_J ≤ 1. With δ = 1 − u_1 ≥ u_J, z² < 4z_J² gives (1 − δ)² < 4δ², so δ > 1/3. Put u_J = qδ, so u_I ≤ (1 − q)δ, and
w = q(1 − q) ≤ 1/4. Then (zz_I)² ≤ (1 − q)/(1 + qδ/(1 − δ)) ≤ 2(1 − q)/(2 + q) and (zz_J)² ≤ 2q/(3 − q), so
(z(z_I + z_J))² ≤ [6 − 4w + 4√(w(6 + w))]/(6 + w) ≤ (6 + 6w)/(6 + w) + 2/5 ≤ 8/5, using
4√(w(6 + w)) ≤ 10w + (2/5)(6 + w). So v ≤ √1.6 + 1/8 < 1.391 < √2, which proves the claim. On the other hand
b(m, m) = c|3 + mF|² + η|m|² − 3/4 ≥ min_{t≥0}[c(3 − tF)² + ηt²] − 3/4 = 9cη/(p + η) − 3/4 ≥ (9/11)(0.23)/(p + 0.23) − 3/4,
and this exceeds (9√2/4)(1/50 − p) ≥ (ω − p)V/4 for every p ∈ [0, 1/50] (the difference is convex in p, with minimum
0.0021 near p = 0.0132). A contradiction.
n = 3: Proposition 3.101(a) gives Σ_{a∈N}c_a(3 + r_aF) = 1. As c_a(3 + r_aF) − 1/3 = (3r_aF − |r_a|²)/(3(9 + |r_a|²)),
the real part gives Σ_{a∈N}ϰ(r_a) = 0 with ϰ(r) = (3F Re r − |r|²)/(9 + |r|²), and ϰ(r) ≤ (√(1 + F²) − 1)/2 ≤ F²/4 by the
maximum computed in the proof of Proposition 3.101(a). If F = 0, all r_a = 0, and
b = 9c − 3/4 > 0 contradicts Proposition 3.101(b); so F > 0. Expanding Proposition 3.101(b) with
A′ = 1/4 − ν_X + (p + ω)/2 ∈ [0.24 + p/2, 0.27], d = 3cF/A′ ≥ 1.0101F and v_a = r_a + d gives, for a ≠ a′ in N,
  A′ v_a·v_a′ ≤ −[9c(1 − p/A′) − 3/4] + (ω − p)(|r_a|² + |r_a′|²)/4,
with v·v′ = Re(v̄v′) the scalar product of R². (i) The three v_a are not pairwise obtuse. Otherwise some v_a has
Re v_a < 0 (three directions in a closed half-plane contain two at an angle of at most 90°), so Re r_a < −d,
|r_a| ≥ d and −ϰ(r_a) ≥ (d² + 3Fd)/(9 + d²) ≥ 0.439F². The other two values of ϰ then sum to at least 0.439F², and each
is at most F²/4, so both are positive, i.e. both r lie in the disc |r − 3F/2| < 3F/2. There
|arg v| < arcsin(1.5F/(d + 1.5F)) ≤ arcsin 0.598 < 45°, so these two v have a positive scalar product, a contradiction.
(ii) So some pair has v_a·v_a′ ≥ 0, and 9c(1 − p/A′) − 3/4 ≤ (ω − p)(|r_a|² + |r_a′|²)/4. Every ϰ(r_a) ≥ −F²/2 (the
other two are at most F²/4), so (1 − F²/2)|r_a|² − 3F|r_a| − 9F²/2 ≤ 0 and |r_a| ≤ F(3 + √27)/(2(1 − F²/2)) ≤ 4.605F;
hence |r_a|² + |r_a′|² ≤ 42.41F² ≤ 42.41·11p. But (9/11)(1 − p/(0.24 + p/2)) − 3/4 > (1/50 − p)·42.41·11p/4 on
[0, 1/50] (the difference is at least 0.0027). A contradiction. ∎

The method cannot pass ω_X = 1/48: at ω_X = 0.0209 the pair inequalities of Proposition 3.101 admit an abstract event
with c_x = 1/11 and n_x = 4 (the referee's adversary), and the constant 9√2 of the claim is approached for u_1 → 1.
Checks: `search/minimality_work/round6/connect8/check_fifty.py` (both one-variable inequalities in interval arithmetic
on 4000 subintervals, minima 0.00212 and 0.00271; the constants 1.0101, 0.4391 and 0.5976; V on 120000 random and
near-extremal four-tuples, maximum 12.632 < 9√2 = 12.728; step (i) on 158169 random pairwise obtuse triples) and
`omega_probe.py`; the referee's `search/minimality_work/round6/verify-connect8/ref_exact.py` (both inequalities by
Sturm sequences over Q), `s2_extra.py` (exact fractions: the case n ≥ 4 is a quadratic with negative discriminant, the
case n = 3 a cubic with positive Bernstein coefficients on [0, 1/50]) and `ref_adversary.py` (at ω_X = 1/50 the largest
admissible c_x is 0.09058 < 1/11, at n = 4). When this was written up (round 7), both inequalities and the
constants were evaluated again at 4001 points with mpmath (minima 0.00214 and 0.00273).

**Proposition 3.104 (eight planes in (10,11,11): two conditional bounds).** In this setting let X ∈ {Y, Z}.
(a) Suppose ν_X < 1/4 and, for every x ∈ X and all a ≠ a′ in N_A(x), Re Σ_{x′}⟨g_a|g_x′⟩⟨g_x′|g_a′⟩ ≥ 0, the sum over
    the common X-neighbours x′ ≠ x of a and a′ (this holds if all A–X overlaps are positive; the r_a may be complex).
    Then (12c_x − 1)(1/4 − ν_X) ≤ |φ_x|² for every x ∈ X, and hence 2ν_X + χ_X² ≥ 1/4.
(b) Suppose ν_X ≤ 5/12, all r_a and f_x are real and all A–X overlaps ⟨g_a|g_x⟩ on edges are positive. Then every
    x ∈ X with n_x = 3 has c_x ≤ 1/12.

*Proof.* (a) Let x ∈ X, rephase l so that f_x = F ≥ 0, and let b, η = 1/4 − ν_X ∈ (0, 1/4] and ϰ be as in the proof
of Theorem 3.103, p = |φ_x|² = c_xF². The hypothesis and (T2) give b(r_a, r_a′) ≤ 0 for a ≠ a′ in N_A(x). Suppose
(12c − 1)η > p with c = c_x. Then c > 1/12, so n_x ≥ 3 and F² < 3 (Proposition 3.101(a)). If n_x ≥ 4, the Radon point m
of four neighbours has b(m, m) ≤ 0, while b(m, m) ≥ 9cη/(p + η) − 3/4 > 0. If n_x = 3, put d = 3cF/(η + p) and
v_a = r_a + d; then (η + p)v_a·v_a′ = b(r_a, r_a′) − (9cη/(η + p) − 3/4) < 0, so the v_a are pairwise obtuse, and F > 0
(F = 0 forces r_a = 0, hence v_a = 0, by Σϰ(r_a) = 0). 12cη > η + p gives d > F/(4η) ≥ F. Some v_a has Re v_a < 0, so
Re r_a < −F, |r_a| > F and −ϰ(r_a) ≥ (|r_a|² + 3F²)/(9 + |r_a|²) ≥ 4F²/(9 + F²) > F²/3 (increasing in |r_a| as 3F² < 9). The
other two values of ϰ sum to more than F²/3 and each is at most F²/4, so both are positive and both r lie in the disc
|r − 3F/2| < 3F/2, where |arg v| < arcsin(1.5/2.5) < 45° (d > F); so their v have a positive scalar product, a
contradiction. Summing (12c_x − 1)η ≤ |φ_x|² over the 11 events of X gives η ≤ ω_X = ν_X + χ_X².
(b) Replacing l by −l if needed, f = f_x ≥ 0. All terms of (T2) are positive, so for a ≠ a′ in N_A(x) the term x′ = x is
at most the total: c(3 + r_af)(3 + r_a′f) ≤ 3/4 + (ν_X − 1/4)r_ar_a′, with 3 + r_af > 0 (the overlap is s_as_x(3 + r_af)).
Suppose c = c_x > 1/12. Then f² < 3 (Proposition 3.101(a)), and replacing c by 1/12 on the left gives, for the three
values r_i of r on N_A(x),
  (***)  3f(r_i + r_j) + τr_ir_j < 0 (i ≠ j), τ = f² + 3 − 12ν_X,
while Proposition 3.101(a) gives Σ_iϰ(r_i) = 0 with ϰ(r) = (3fr − r²)/(9 + r²). If f = 0, (***) reads τr_ir_j < 0 for
three pairs: impossible if τ ≥ 0, and if τ < 0 all r_i ≠ 0 and Σϰ(r_i) < 0. So f > 0. Put m(t) = −ϰ(−t)
= (3ft + t²)/(9 + t²), increasing on 0 < t < 3(1 + √(1 + f²))/f, in particular on 0 < t < 3/f, the range allowed for
t = −r by 3 + rf > 0. *Case τ ≥ 0.* Two r_i ≥ 0 violate (***), and if all r_i < 0, or the only non-negative one is 0,
then Σϰ < 0. So the values are ρ_1, −ρ_2, −ρ_3 with ρ_1, ρ_2, ρ_3 > 0, and (***) gives ρ_2, ρ_3 > 3fρ_1/(3f + τρ_1) ≥ β_1
= 3fρ_1/D with D = 3f + Tρ_1, T = f² + 3. So ϰ(ρ_1) = m(ρ_2) + m(ρ_3) > 2m(β_1) = 2f²ρ_1(D + ρ_1)/(D² + f²ρ_1²) (note
β_1 < 3f/T < 3/f). But ϰ(ρ_1) ≤ 2m(β_1): this is clear if ρ_1 ≥ 3f; otherwise it reads
(3f − ρ_1)(D² + f²ρ_1²) ≤ 2f²(D + ρ_1)(9 + ρ_1²), and with ρ_1 = fs and F = f² the right side minus the left side is 3f³G,
G = 9 + 9s − (F² + 3F + 3)s² + (F² + 5F + 3)s³. For s ≥ 1, G ≥ 9; for 0 ≤ s ≤ 1,
G ≥ 9 − (F² + 3F + 3)s²(1 − s) ≥ 9 − 21·4/27 > 0, as F < 3. *Case τ < 0.* Put t_0 = −τ = 12ν_X − 3 − f² < 2. Two
non-negative values r_i, r_j satisfy 3f(r_i + r_j) < t_0r_ir_j by (***), so both are positive and X_i + X_j < t_0 < 2
with X = 3f/r, and ϰ = f²(X − 1)/(X² + f²). If X_i > 1, then X_j < 2 − X_i, so 1 − X_j > X_i − 1 > 0 and X_j < X_i, whence
ϰ(r_i) + ϰ(r_j) < 0; if X_i, X_j ≤ 1, both values are at most 0 and not both 0. A third positive value has X < 1 if some
X_i > 1, and ϰ ≤ 0 in any case; a third value at most 0 has ϰ ≤ 0. So Σϰ < 0. If exactly one value ρ_1 is
non-negative: ρ_1 = 0 gives Σϰ < 0; for ρ_1 > 0, (***) with −ρ_2 gives 3f(ρ_2 − ρ_1) > t_0ρ_1ρ_2 > 0, so ρ_2 > ρ_1,
likewise ρ_3 > ρ_1, and ϰ(ρ_1) < m(ρ_1) < m(ρ_2), so Σϰ < 0. If no value is non-negative, Σϰ < 0. In all cases
Σϰ ≠ 0, a contradiction. ∎

The hypotheses are not automatic. In the referee's genuine realizations of (10,12,13) obtained by a twisted split of
H33 at an event u of the 10-event context and one line through u, with ν_X = t² for t = 0.5, 0.3, 0.1, 0.03, 0.01, some
A–X overlap is negative and the hypothesis of (a) fails for two or three pairs (`verify-connect8/s2_pm.py`; the
round-6 claim that it holds automatically is refuted); the four ν_X = 1 cases of `rlz.py` behave in the same way.
These realizations are not of (10,11,11), so the hypotheses remain open there. The inequality of (a) is sharp at
n_x = 4, and 5/12 is the best constant for the argument of (b) (three equal r with f = r/3 give c_x > 1/12 for
ν_X > 5/12). Checks: `search/minimality_work/round6/connect8/check_pmc.py` (the step n = 3 of (a) on 268277 random
pairwise obtuse triples), `check_three.py` (the identity for 3f³G and the formulas for m(β_1) and ϰ by sympy, 12·10⁶
random triples: largest admissible c 0.0833325) and `neg_detail.py`; the referee's `ref_adversary.py` (485 optima of
(12c − 1)(1/4 − ν) − |φ|², all at most 2·10⁻¹⁴) and `s2_pm.py`. The identity for 3f³G was checked again with sympy
when this was written up.

The remaining statements of this section come from the folders `search/minimality_work/round7/seven3/`, `rank56/`,
`d19b/` and `eight3/`. The next three are general tools. Θ_XY, D_Y and N_D are as before Proposition 3.89, Y_XY =
(⟨g_x|g_y⟩) is the overlap matrix of Proposition 3.82, s_X = (s_x)_{x∈X} (real, s_x = √c_x), and matrices indexed by a
context X are matrices in the orthonormal basis (g_x) of S_X. For a ∈ X let N_D(a) be the set of D_Y-neighbours of a and
Cov_Y(a) = X ∖ (N_D(a) ∪ {a}), the set of events b ≠ a with N_Y(a) ∩ N_Y(b) ≠ ∅.

**Proposition 3.105 (a compressed duality bound, and a zero-block identity).** Let X ≠ Y be contexts of a
realization and Z the third, with all probabilities in X positive. Put s = s_X and P_s = I − ss^T.
(a) For every real symmetric matrix V supported on the edges of D_Y with P_sVP_s ≠ 0,
    tr|Θ_XY| ≥ (3/4)s^TVs/‖P_sVP_s‖.
(b) If D_Y has an edge, then tr|Θ_XY| ≥ (3/4)Σ_{a∈X}c_am(N_D(a))/max_{a∈X}(c_a + m(Cov_Y(a))).
(c) Let all probabilities be positive, z ∈ Z with N_Y(z) ≠ ∅, P = N_X(z), Q = N_Y(z), M = 2Y_XY − 2s_Xs_Y^T and
    y = s_Q/‖s_Q‖, where s_Q ∈ C^Y agrees with s_Y on Q and vanishes elsewhere. Then M†M = I − s_Ys_Y^T + 4Θ_YX and
    4m(P)m(Q) + m(Q) = 1 + 4y†Θ_YXy − ‖(My)_{X∖P}‖²,
    where (My)_{X∖P} is the restriction of My to X ∖ P. In particular 4m(P)m(Q) + m(Q) ≤ 1 + 4y†Θ_YXy, and the same
    holds with X and Y exchanged.

*Proof.* (a) On an edge ab of D_Y, ⟨g_a|Π_Y|g_b⟩ is a sum over the common Y-neighbours, so it is 0 and
⟨g_a|Θ_XY|g_b⟩ = −(3/4)s_as_b (proof of Proposition 3.89(b)). Hence tr(VΘ_XY) = −(3/4)s^TVs. As ψ = Σ_as_ag_a lies in
S_X and S_Y, Θ_XYψ = ψ − ψ/4 − (3/4)ψ = 0, i.e. Θ_XYs = 0. Since ‖s‖ = 1, P_s is a projector and Θ_XY = P_sΘ_XYP_s, so
tr(VΘ_XY) = tr((P_sVP_s)Θ_XY), and the trace duality |tr(GΘ)| ≤ ‖G‖ tr|Θ| (Θ Hermitian) gives
(3/4)|s^TVs| ≤ ‖P_sVP_s‖ tr|Θ_XY|.
(b) Take V = (ss^T)∘A_D, i.e. V_ab = s_as_b on the edges of D_Y and 0 elsewhere. Every pair a ≠ b is an edge of D_Y or
has b ∈ Cov_Y(a), so ss^T = diag(c) + V + C with C_ab = s_as_b for b ∈ Cov_Y(a) and 0 otherwise. P_s(ss^T)P_s = 0 gives
P_sVP_s = −P_sKP_s with K = diag(c) + C, a symmetric matrix with non-negative entries and (Ks)_a = s_a(c_a + m(Cov_Y(a))).
The Schur test with the positive vector s gives ‖P_sVP_s‖ ≤ ‖K‖ ≤ max_a(c_a + m(Cov_Y(a))), and
s^TVs = Σ_ac_am(N_D(a)) > 0. By the identity tr(VΘ_XY) = −(3/4)s^TVs of (a), P_sVP_s ≠ 0; insert into (a).
(c) ψ ∈ S_X ∩ S_Y gives Y_XYs_Y = s_X and Y_XY†s_X = s_Y ((Y_XYs_Y)_x = ⟨g_x|ψ⟩). Y_XY†Y_XY is the matrix of Π_YΠ_XΠ_Y,
i.e. I/4 + (3/4)s_Ys_Y^T + Θ_YX. Expanding, M†M = 4Y_XY†Y_XY − 4s_Ys_Y^T − 4s_Ys_Y^T + 4s_Ys_Y^T = I − s_Ys_Y^T + 4Θ_YX.
By triangle-freeness Y_XY[P, Q] = 0 (the events of P and of Q have the common neighbour z), so
(My)_P = −2s_P(s_Y^Ty) = −2‖s_Q‖s_P, of squared norm 4m(P)m(Q). Finally ‖My‖² = y†M†My = 1 − m(Q) + 4y†Θ_YXy, as
s_Y^Ty = ‖s_Q‖. The last claim is the same argument with X and Y exchanged. ∎

Proposition 3.89(b) never gives more than 3/4 (‖V‖ ≤ 1 and ‖s‖ = 1), while (a) is an equality with value 9/4 for H33,
with X a 12-event context and Y the other 12-event context, V = (ss^T)∘A_D (both bounds give 3/4 = tr|Θ_XY| when Y
is the 9-event context). Checks: `search/minimality_work/round7/seven3/check_cd.py` (log
`check_cd.log`; all test realizations of `round3/verify-d20/rlz.py`, including splits and degenerate splits, 120 ordered
pairs, 86 of them with D-edges: Θ_XYs = 0 to 1.9·10⁻¹⁵, the D-edge entries to 1.6·10⁻¹⁵, (a) for V = (ss^T)∘A_D and 30
random V per pair with smallest slack 8.5·10⁻¹⁵, (b) with smallest slack 1.3·10⁻¹⁴) and `check_zb.py` (log `check_zb.log`;
1592 triples (X, Y, z): Y_XYs_Y = s_X to 1.7·10⁻¹⁵, M†M to 4.3·10⁻¹⁵, the zero block to 4.1·10⁻¹⁵, the identity of (c)
to 6.9·10⁻¹⁵, smallest slack 0.1006, at the certified (11,11,16) example); the referee's
`search/minimality_work/round7/verify-seven3/ref_checks.py` (40 real symmetric and complex Hermitian V per pair,
smallest slack 6.6·10⁻¹⁵ in (a) and 9.3·10⁻¹⁵ in (b), equality in 26 ordered pairs; (c) on 1523 triples with all
probabilities of X positive, to 6.9·10⁻¹⁵), and re-runs of both agent scripts, which reproduce their logs.

**Lemma 3.106 (a block trace-norm bound).** Let H be a Hermitian operator on a finite-dimensional space 𝒦, K: 𝒦 → 𝒦′
a linear map, and 1 = P_s + P_b a decomposition of the identity of 𝒦 into two spectral projections of H (sums of
eigenprojections) such that H is invertible on ran P_b, and let |H|⁻¹ denote the inverse of |H| on ran P_b. Then the
Hermitian operator T = [[0, K], [K†, H]] on 𝒦′ ⊕ 𝒦 satisfies
  tr|T| ≤ tr|H| + 2‖KP_s‖₁ + 2 tr(KP_b|H|⁻¹P_bK†).
In particular tr|T| ≤ tr|H| + 2‖K‖₁, and tr|T| ≤ tr|H| + 2‖K‖_HS²/η if |H| ≥ η > 0.

*Proof.* P_s and P_b commute with H. Write H_s = HP_s and HP_b = H_+ − H_− with H_± ≥ 0 supported on orthogonal
subspaces with projectors P_± (P_+ + P_− = P_b), and put K_± = KP_± and Δ_± = K_±H_±⁻¹K_±† ≥ 0 (inverses on the
supports). Then
  T = [[0, KP_s], [P_sK†, 0]] + [[0, KP_b], [P_bK†, HP_b]] + (0 ⊕ H_s).
The first summand has the eigenvalues ±σ_i(KP_s), so its trace norm is 2‖KP_s‖₁, and the third has trace norm tr|H_s|.
The operators Z_+ = [[Δ_+, K_+], [K_+†, H_+]] and Z_− = [[Δ_−, −K_−], [−K_−†, H_−]] are positive semidefinite (Gram form:
their Schur complements vanish), and entrywise
  [[0, KP_b], [P_bK†, HP_b]] = (Z_+ + (Δ_− ⊕ 0)) − (Z_− + (Δ_+ ⊕ 0)).
A difference of two positive semidefinite operators has trace norm at most the sum of their traces, here
tr H_+ + tr H_− + 2 tr(Δ_+ + Δ_−) = tr|HP_b| + 2 tr(KP_b|H|⁻¹P_bK†). Add the three bounds; tr|H| = tr|H_s| + tr|HP_b|. The
two special cases are P_s = 1, and P_b = 1 with tr(K|H|⁻¹K†) ≤ ‖K‖_HS²/η. ∎

So the coupling K changes the trace norm to first order in ‖K‖ only along the eigenvectors of H with eigenvalues near
0. Checks: `search/minimality_work/round7/rank56/check_str.py` (20000 random complex cases, no violation) and the
referee's `search/minimality_work/round7/verify-rank56/ref_str.py` (20000 random complex cases with random η-splits;
smallest value of the right side minus the left side 1.6·10⁻⁷).

**Lemma 3.107 (the number of common trine planes).** The number n_t of a 10-event context X (Lemma 3.74(c)) is the
largest number of pairwise orthogonal common trine planes, which does not depend on X. So in a realization of (10,10,x)
the two 10-event contexts A and B have the same n_t, and 9 − 2r_X ≤ n_t ≤ 9 − r_X for X ∈ {A, B} (r_X the rank of E on
S_X). Hence n_t = 7 forces r_A, r_B ∈ {1, 2}; n_t = 6 forces r_A, r_B ∈ {2, 3}; n_t = 5 forces r_A, r_B ∈ {2, 3, 4};
and n_t ≤ 4 forces r_A, r_B ≥ 3.

*Proof.* The definition of a common trine plane is symmetric in the three contexts, and Lemma 3.74(c), which holds
for every 10-event context, identifies n_t with the largest number of pairwise orthogonal common trine planes and gives
the two inequalities. The ranges follow from them. ∎

Proposition 3.95(g) is the case n_t = 7. Checks: the referee's `search/minimality_work/round7/verify-rank56/ref_nt.py`
(16 synthetic models rotated by random unitaries: n_t computed from the side of A and from the side of B, with
p_w = (Π_A − Π_C)w for w ∈ ker E ∩ B′, agree, and the bounds hold for B with r_B = 3 or 4).

The next three statements concern seven common trine planes. In Proposition 3.108, R, A_R, B_R, C_R and ϑ are as before
Lemma 3.98, and for a pair (X, Y) of contexts with |X| = 10 we write ϑ_XY for its tail number (ϑ_BA = ϑ_AB), so that
tr|Θ_XY| = ϑ_XY (proof of Theorem 3.99).

**Proposition 3.108 (seven common trine planes: covering).** Let the realization be of (10,10,x), x ∈ {10, 11, 12},
with all probabilities positive and seven pairwise orthogonal common trine planes, and let (X, Y) be a pair of contexts
with |X| = 10 (so X ∈ {A, B}). Put γ_Y(X) = max_{a∈X}m(Cov_Y(a)).
(a) If γ_Y(X) < 8/9, then ϑ_XY > (3/4)(8/9 − γ_Y(X))/(1/9 + γ_Y(X)).
(b) Some a ∈ X has |Cov_Y(a)| ≥ 3.
(c) If |Cov_Y(a)| ≤ 3 for every a ∈ X, then ϑ_XY > 15/16; if moreover {X, Y} = {A, B}, then ϑ_AC, ϑ_BC ≤ 0.58.
(d) Call (X, Y) thinly covered if |Cov_Y(a)| ≤ 3 for every a ∈ X. At most one of the following holds: (A, B) or (B, A)
    is thinly covered; (A, C) is thinly covered; (B, C) is thinly covered.
(e) If ϑ_XY < 0.54, which holds for at least one of the pairs (A, B), (A, C), (B, C) by Lemma 3.98(a), then
    γ_Y(X) > 0.4702; so some event of X shares Y-neighbours with at least five other events of X.
(f) If also |Y| = 10 and z is an event of the third context, then
    4m(N_X(z))m(N_Y(z)) + m(N_Y(z)) ≤ 1 + 4 max(h_8, h_9, 0),
    where h_8 and h_9 are the eigenvalues of Θ_YX on Y_R = S_Y ∩ R.

*Proof.* ψ and the seven planes reduce Π_X and Π_Y, and tr|Θ_XY| = ϑ_XY is the sum of |κ² − 1/4| over the two tail
cosines of the pair, each less than 1 (S_X ∩ S_Y = Cψ, Corollary 3.62); so ϑ_XY < 3/2. No event is rigid (Corollary 3.2
of [03](03-dimension-19.md)), so c_a < 1/9 for every a and Σ_{a∈X}c_a² < 1/9. Let γ = γ_Y(X).
(a) Every pair of events of X is an edge of D_Y or covered, so m(N_D(a)) = 1 − c_a − m(Cov_Y(a)) and
Σ_ac_am(N_D(a)) = 1 − Σ_ac_a² − Σ_ac_am(Cov_Y(a)) > 8/9 − γ > 0. So D_Y has an edge, and
max_a(c_a + m(Cov_Y(a))) < 1/9 + γ; Proposition 3.105(b) gives (a).
(b) If |Cov_Y(a)| ≤ 2 for every a, then γ < 2/9, and (a) gives ϑ_XY > (3/4)(6/9)/(3/9) = 3/2, a contradiction.
(c) Here γ < 3/9, and the bound of (a) decreases in γ, so ϑ_XY > (3/4)(5/9)/(4/9) = 15/16. For {X, Y} = {A, B},
Lemma 3.98(b) (with ϑ_AB ≥ 3/4) gives the rest.
(d) Two of them would give two of the numbers ϑ_AB, ϑ_AC, ϑ_BC above 15/16 by (c), so their sum would exceed
15/8 = 1.875 > 1.86, against Lemma 3.98(c).
(e) If γ ≤ 0.4702, (a) gives ϑ_XY > (3/4)(8/9 − 0.4702)/(1/9 + 0.4702) = 0.5402 > 0.54 (the exact threshold is
γ = 0.470284). As c_b < 1/9 for all b and 0.4702 > 4/9, a maximising a has |Cov_Y(a)| ≥ 5.
(f) Θ_YX vanishes on ψ and on the seven Y-lines (cosine 1/2) and has the eigenvalues h_8, h_9 on Y_R, so
y†Θ_YXy ≤ max(h_8, h_9, 0) for every unit vector y; apply Proposition 3.105(c) (the claim is trivial if N_Y(z) = ∅). ∎

For a pair with ϑ_XY < 0.54, Theorem 3.99(c) already gives events of X that share Y-neighbours with at least five
others; (e) adds the bound on the covered mass. (a) is also true for γ_Y(X) ≥ 8/9 (trivial for γ_Y(X) > 8/9; for
γ_Y(X) = 8/9 it reads ϑ_XY > 0, and ϑ_XY = 0 would make every pair covered, so γ_Y(X) = 1 − min c > 8/9), as the
referee noted; it is not used. Checks: the chain rests on Proposition 3.105(b); the referee's
`search/minimality_work/round7/verify-seven3/ref_checks.py` checks the general form
tr|Θ_XY| ≥ (3/4)(1 − c_max − γ)/(c_max + γ) on all test pairs (smallest slack 3.7·10⁻¹⁵) and tr|Θ_XY| = ϑ(X_R, Y_R) on
60 synthetic seven-plane models (to 1.9·10⁻¹⁵); the arithmetic of (e) was checked in python (0.540187), and again when
this was written up (round 8). No realization with seven planes is known, so (b)–(f) have no event-level test.

**Proposition 3.109 (seven common trine planes: a Gram identity for each pair).** Let X be a 10-event context of a
realization with all probabilities positive and seven pairwise orthogonal common trine planes T_1, …, T_7, Y another
context, R = (Cψ ⊕ T_1 ⊕ … ⊕ T_7)^⊥ and X_R = S_X ∩ R (dimension 2). Put ζ_a = P_{X_R}g_a and
H = P_{X_R}Π_YP_{X_R} − P_{X_R}/4 (the restriction of Θ_XY to X_R), and in C ⊕ X_R ≅ C³ put ρ̂_a = (1, ζ_a/s_a) for a ∈ X,
φ̂_y = (3s_y, 2P_{X_R}Eg_y) for y ∈ Y and H′ = (3/4) ⊕ H. Then for all a, b ∈ X
  ρ̂_a†(Σ_{y∈N_Y(a)∩N_Y(b)}φ̂_yφ̂_y† − H′)ρ̂_b = δ_ab/(4c_a).
Consequently, with Q_S = Σ_{y∈S}φ̂_yφ̂_y† − H′ for S ⊆ Y:
(a) ρ̂_a†H′ρ̂_b = 0 on every edge ab of D_Y (compare Proposition 3.96(a));
(b) if a ≠ b and N_Y(a) ∩ N_Y(b) = S, then ρ̂_a†Q_Sρ̂_b = 0;
(c) for y ∈ N_Y(a), ρ̂_a†Q_{{y}}ρ̂_a = (1/c_a)(1/4 − Σ_{y′∈N_Y(a)∖{y}}|⟨g_a|g_y′⟩|²); call ρ̂_a Q_y-isotropic if this vanishes.
    If y ∈ Y is the only common Y-neighbour of every pair of events of N_X(y), then at most three of the points ρ̂_a,
    a ∈ N_X(y), are not Q_y-isotropic.

*Proof.* On an edge a ~ y, ⟨g_a|g_y⟩ = 3s_as_y + 2⟨Eg_a|g_y⟩ (step 1 of the proof of Lemma 3.54, which uses only
triangle-freeness). E vanishes on ψ and on the T_k (Lemma 3.74(a)), and Cψ ⊕ ΣT_k and R reduce E, so Eg_a = Eζ_a and
⟨Eg_a|g_y⟩ = ⟨ζ_a|P_{X_R}Eg_y⟩. Hence ⟨g_a|g_y⟩ = s_aρ̂_a†φ̂_y on edges, and
⟨g_a|Π_Y|g_b⟩ = Σ_{y∈N_Y(a)∩N_Y(b)}⟨g_a|g_y⟩⟨g_y|g_b⟩ = s_as_bρ̂_a†(Σφ̂_yφ̂_y†)ρ̂_b. On the other hand
Π_XΠ_YΠ_X = P + P_V/4 + P_{X_R}Π_YP_{X_R}, with P_V the projector onto the span of the seven X-lines of the planes, and
P_V = Π_X − P − P_{X_R} gives ⟨g_a|P_V|g_b⟩ = δ_ab − s_as_b − ⟨ζ_a|ζ_b⟩. So
⟨g_a|Π_Y|g_b⟩ = δ_ab/4 + (3/4)s_as_b + ⟨ζ_a|H|ζ_b⟩ = δ_ab/4 + s_as_bρ̂_a†H′ρ̂_b. Subtract and divide by s_as_b. In (a) the
sum is empty, and in (b) it is the sum over S. (c) is the case a = b, S = {y}, with |⟨g_a|g_y′⟩|² = c_a|ρ̂_a†φ̂_y′|².
Under the last hypothesis, (b) makes the points ρ̂_a, a ∈ N_X(y), pairwise Q_{{y}}-orthogonal, so their Gram matrix with
respect to Q_{{y}} is diagonal, of rank at most rank Q_{{y}} ≤ 3, and at most three diagonal entries are non-zero. ∎

The direct argument needs only the seven common planes, so it applies to X = B and to a 10-event C as well (the
referee's remark). Checks: `search/minimality_work/round7/seven3/check_korth.py` (log `check_korth.log`; the general
form ⟨g_a|Π_Y|g_b⟩ = Σ_y(3s_as_y + 2⟨Eg_a|g_y⟩)(3s_bs_y + 2⟨g_y|Eg_b⟩) over common neighbours, on all 126 ordered pairs of
contexts of the test realizations: the edge formula to 3.9·10⁻¹⁵, the Gram identity to 6.1·10⁻¹⁵); the referee re-ran it
and checked the seven-plane steps (R reduces E, Eg_a = Eζ_a to 3·10⁻¹⁶, the formula for ⟨g_a|g_y⟩ to 10⁻¹⁵, the Gram
form to 8·10⁻¹⁶) on 60 own synthetic seven-plane models, real and complex, dim C_R = 2, …, 4 (`ref_checks.py`).

**Proposition 3.110 (exact-trine pairs).** Let X and Y be 10-event contexts of a realization with all probabilities
positive, Z the third context, S_X ∩ S_Y = Cψ, and all nine principal cosines of (X′, Y′) equal to 1/2. (With seven
common trine planes in (10,10,x) this is the case ϑ_XY = 0.) Then:
(a) Y_XYY_XY† = I/4 + (3/4)s_Xs_X^T and Y_XY†Y_XY = I/4 + (3/4)s_Ys_Y^T, and 2Y_XY − s_Xs_Y^T is unitary;
(b) every two events of X have a common Y-neighbour and every two events of Y have a common X-neighbour, i.e. D_Y and
    D_X are empty;
(c) no y ∈ Y with |N_X(y)| ≥ 3 is the only common Y-neighbour of every pair of events of N_X(y);
(d) some two events of X have at least two common Y-neighbours, and likewise for Y;
(e) for y ∈ Y with N = N_X(y) ≠ X, Σ_{y′∈Y∖{y}}w_y′w_y′† is positive definite on C^N, where w_y′ = (⟨g_a|g_y′⟩)_{a∈N};
    so at least |N_X(y)| events y′ ≠ y of Y have a neighbour in N_X(y);
(f) every z ∈ Z satisfies 4m(N_X(z))m(N_Y(z)) + max(m(N_X(z)), m(N_Y(z))) ≤ 1.

*Proof.* (a) Θ_XY and Θ_YX vanish on ψ, and on X′ and Y′ (dimension 9 each) their eigenvalues are κ_j² − 1/4 = 0 for the
nine principal cosines; so Θ_XY = Θ_YX = 0, which gives the two Gram forms. With Y_XYs_Y = s_X and s_Y^TY_XY† = s_X^T,
(2Y_XY − s_Xs_Y^T)(2Y_XY − s_Xs_Y^T)† = I + 3s_Xs_X^T − 2s_Xs_X^T − 2s_Xs_X^T + s_Xs_X^T = I.
(b) The off-diagonal entries (3/4)s_as_b > 0 of Y_XYY_XY† are sums over common Y-neighbours; likewise for Y.
(c) Let y be as stated, N = N_X(y) and v_a = ⟨g_a|g_y⟩/s_a for a ∈ N. For a ≠ b in N the only common Y-neighbour is
y, so ⟨g_a|g_y⟩⟨g_y|g_b⟩ = (3/4)s_as_b by (a), i.e. v_av̄_b = 3/4. For three distinct a, b, e ∈ N,
(v_av̄_b)(v_bv̄_e) = |v_b|²v_av̄_e gives |v_b|² = 3/4, and then v_av̄_b = |v_a||v_b| forces equal phases, so
v_a = (√3/2)e^{it} for all a ∈ N. Now Σ_{a∈X}s_a⟨g_a|g_y⟩ = ⟨ψ|g_y⟩ = s_y > 0 and only a ∈ N contribute, so
(√3/2)e^{it}m(N) = s_y, hence e^{it} = 1 and m(N) = 2s_y/√3. The column norm Σ_{a∈N}|⟨g_a|g_y⟩|² = (3/4)m(N) = (√3/2)s_y
equals ⟨g_y|Π_X|g_y⟩ = 1/4 + (3/4)c_y by (a). So 3c_y − 2√3s_y + 1 = 0, i.e. (√3s_y − 1)² = 0 and c_y = 1/3 > 1/9,
against Lemma 1.1.
(d) If every two events of X had exactly one common Y-neighbour, (c) would give |N_X(y)| ≤ 2 for every y, and the ten
Y-events would cover at most 10 < 45 pairs of X, against (b). Likewise for Y.
(e) Let G_N = I/4 + (3/4)s_Ns_N^T > 0 (s_N the restriction of s_X to N) and w = w_y. By (a), G_N = Σ_{y′∈Y}w_y′w_y′†,
‖w‖² = 1/4 + (3/4)c_y and s_N^Tw = s_y. With G_N⁻¹ = 4(I − 3s_Ns_N^T/(1 + 3m(N))),
w†G_N⁻¹w = 1 + 3c_y − 12c_y/(1 + 3m(N)) = 1 − 9c_y(1 − m(N))/(1 + 3m(N)) < 1, as m(N) < 1. Hence
G_N − ww† = Σ_{y′≠y}w_y′w_y′† is positive definite, and its rank |N| is at most the number of y′ ≠ y with w_y′ ≠ 0.
(f) Proposition 3.105(c) with Θ_YX = 0 gives 4m(P)m(Q) + m(Q) ≤ 1 for P = N_X(z), Q = N_Y(z) ≠ ∅, and with X and Y
exchanged 4m(P)m(Q) + m(P) ≤ 1 for P ≠ ∅; if P or Q is empty, the claim is trivial. ∎

No realization or synthetic model with an exact-trine pair of 10-event contexts is known, so (b)–(f) have no
event-level test. Checks: the general inputs (the Gram forms Y_XYY_XY† = I/4 + (3/4)s_Xs_X^T + Θ_XY and Y_XYs_Y = s_X) by
`search/minimality_work/round7/seven3/check_zb.py` and `check_korth.py`; the referee checked the Gram forms, Y_XYs_Y = s_X
and the unitarity of 2Y_XY − s_Xs_Y^T on exact-trine subspace models (to 1.8·10⁻¹⁵) and the formula for w†G_N⁻¹w in (e)
on 200 random instances (5.6·10⁻¹⁶) (`verify-seven3/ref_checks.py`).

Numerically, the data used so far cannot close the seven-plane case. Local optimisation
(`search/minimality_work/round7/seven3/opt_h0.py`, re-checked by `h0_point.py`) finds complex tails with
dim A_R = dim B_R = dim C_R = 2 and tr(P_{A_R}P_{B_R}P_{C_R}) = −1/8 (residual 1.5·10⁻¹¹) in which both tail cosines of
(A, B) equal 1/2, so ϑ_AB = 0 and (A, B) can be exact-trine, while the squared tail cosines of (A, C) and of (B, C) are
0.598911 and 0.026089, so ϑ_AC = ϑ_BC = 0.5728 > 0.54; the referee re-found this optimum with own code
(`verify-seven3/ref_h0.py`: 0.572822, residual 5.7·10⁻¹⁷ after Newton polishing). These tails satisfy Lemma 3.98, and
for (A, B) every bound that uses only D-edges is empty (Proposition 3.110(b)); so event-level identities such as
Propositions 3.109 and 3.110 are needed. Over seven-plane tails with ϑ_AB ≤ 0.02 the pair defect Δ_AB of
Proposition 3.91 (which depends only on the tail, as E = P_REP_R) takes values at least in [−0.13, 0.557] (in
[−0.19, 1.21] for ϑ_AB ≤ 0.54; `opt_p.py`, dim C_R = 2 and 3). At Δ_AB = 0.557 the budget of Proposition 3.91(d) seems to
admit column degrees 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, which cover 48 ≥ 45 pairs (a plausibility count without a
certificate), so the budget with the covering count is not expected to exclude a pair with empty D-graphs. The largest
value M(t) of min(ϑ_AC, ϑ_BC) under
ϑ_AB ≤ t satisfies M(0.1) ≥ 0.616 and M(t) ≥ 0.75 for t ≥ 0.25 when dim C_R = 3 (M(0.25) ≥ 0.661 and M(0.4) ≥ 0.6666 when
dim C_R = 2; `opt_mt.py`, reproduced by the referee's `ref_mt.py` and `ref_mt2.py`), so a nearly exact-trine pair does not
force the other two tail numbers below 7/12. The referee re-ran `opt_p.py` and `opt_mt.py` with identical output.

The next three statements concern rank two with five or six common trine planes. For a two-dimensional subspace V and
an operator 0 ≤ Q ≤ 1 put ϑ(V, Q) = tr|P_VQP_V − P_V/4|, so that ϑ(V, V′) = ϑ(V, P_{V′}) in the notation before
Lemma 3.98.

**Lemma 3.111 (three tails with an inequality constraint; computer-assisted).** Let A_R and B_R be two-dimensional
subspaces of a Hilbert space and Q an operator with 0 ≤ Q ≤ 1 and Re tr(P_{A_R}P_{B_R}Q) ≤ −1/8. Then ϑ(A_R, B_R),
ϑ(A_R, Q) and ϑ(B_R, Q) are not all at least 0.535. Lemma 3.98(a) is the case of a projector Q = P_{C_R} with equality
in the constraint.

*Proof.* Follow the proof of Lemma 3.98(a) with Q in place of P_{C_R}, and write ϑ_AB = ϑ(A_R, B_R), ϑ_AQ = ϑ(A_R, Q),
ϑ_BQ = ϑ(B_R, Q). With W_A, W_B the sign operators of P_{A_R}QP_{A_R} − P_{A_R}/4 on A_R and of P_{B_R}QP_{B_R} − P_{B_R}/4
on B_R, ϑ_AQ + ϑ_BQ = tr((W_A + W_B)Q) − (tr W_A + tr W_B)/4. For μ ≥ 0, tr(ΛQ) = 2Re tr(P_{A_R}P_{B_R}Q) ≤ −1/4 gives
μ(tr(ΛQ) + 1/4) ≤ 0, and tr(MQ) ≤ tr M_+ for every Hermitian M as 0 ≤ Q ≤ 1; so (*) of that proof holds with ϑ_AQ, ϑ_BQ
in place of ϑ_AC, ϑ_BC, and so does the box bound. The parameter domain is the same: the negative eigenvalues of Λ are
−k_8(1 − k_8) and −k_9(1 − k_9), so tr(ΛQ) ≥ −k_8(1 − k_8) − k_9(1 − k_9) for 0 ≤ Q ≤ 1, and the constraint forces
k_8(1 − k_8) + k_9(1 − k_9) ≥ 1/4. The other boxes that are left out (those on which interval arithmetic proves
ϑ_AB < θ, and those with k_8 > k_9, by relabelling) do not involve Q, and W_A = −1 or W_B = −1 gives ϑ_AQ ≤ 1/2 or
ϑ_BQ ≤ 1/2. The certificate needs μ ≥ 0, which holds for every multiplier of the program: the search starts at μ = 1,
only multiplies or divides by 1.6 or its square roots, and falls back to 10⁻³. The interval-arithmetic program
`ref_bb_iv.cpp` of Lemma 3.98, run with θ = 0.535 and the target 10699/10000 < 2·0.535, certifies every box of the four
sign types (+1, +1), (reflection, +1), (+1, reflection) and (reflection, reflection). So ϑ_AB ≥ 0.535 and W_A, W_B ≠ −1
give ϑ_AQ + ϑ_BQ ≤ 1.0699 < 1.07. ∎

The statement is monotone in the threshold, so it also gives 0.54, 0.55 and 7/12 for contractions. Local optimisation
finds at most 0.5269 for min(ϑ_AB, ϑ_AQ, ϑ_BQ). Checks: `search/minimality_work/round7/rank56/bb_0535_rr.log` and
`bb_0535_other.log` (the program `search/minimality_work/round6/verify-rank2/ref_bb_iv.cpp`, compiled with its own
line g++ -O2 -ffp-contract=off; type (reflection, reflection): 34702592 boxes, of which 16641084 certified and 713412
left out, none failed, largest μ 679.5, 914 s; the other three types 132, 870 and 870 boxes; control runs at θ = 0.54
proved again) and `check_tail3le.py` (18 local maximisations over contractions Q with the inequality constraint:
at most 0.5269). The referee read the program in full, checked that its soundness uses only the facts listed in the
proof, and re-ran it from an identical copy (`search/minimality_work/round7/verify-rank56/ref_bb_iv_copy.cpp`, same md5):
`v_0535_rr.log` and `v_0535_other.log`, with the same box counts (730.6 s); `ref_hunt_le.py` (24 local searches: at most
0.526857). The assumptions are those of Lemma 3.98: glibc's cos, sin and sqrt err by less than 4·10⁻¹⁶, and the
intervals are widened outward after every operation (the search for multipliers is in floating point, which does not
affect soundness).

**Proposition 3.112 (rank two with five or six common trine planes: the tail).** Let A be a 10-event context of a
realization with r = 2 and n_t = 7 − m, m ∈ {1, 2}, and B, C the other contexts. Let U = ker E ∩ A′ (dimension 7),
U_0 ⊆ U as in Lemma 3.74(c), U_1 = U ⊖ U_0 (dimension m) and L = A′ ⊖ U (dimension 2). Take an orthonormal basis
u_1, …, u_7 of U with u_k ∈ U_0 for k ≤ n_t and u_k ∈ U_1 for k > n_t, and put p_k = (Π_B − Π_C)u_k, p̂_k = (2/√3)p_k,
N_k = span(u_k, p̂_k), b_k = u_k/2 + (√3/2)p̂_k and c_k = u_k/2 − (√3/2)p̂_k. The N_k with k ≤ n_t are common trine planes
(Lemma 3.74(c)); let R = (Cψ ⊕ N_1 ⊕ … ⊕ N_{n_t})^⊥, N_+ = ⊕_{k>n_t}N_k and R_1 = R ⊖ N_+.
(a) R reduces Π_A, Π_B and Π_C, and N_+ and R_1 reduce Π_B and Π_C. S_A ∩ R = U_1 ⊕ L and L ⊆ span(p̂_k : k > n_t) ⊕ R_1.
    On R, Π_B = Σ_{k>n_t}b_kb_k† + P_{B_1} and Π_C = Σ_{k>n_t}c_kc_k† + P_{C_1}, where B_1 = S_B ∩ R_1 and C_1 = S_C ∩ R_1
    have dimensions |B| − 8 and |C| − 8.
(b) The maps Γ: L → C^m, (Γl)_k = ⟨p̂_k|l⟩ (k > n_t), and J = P_{R_1}|_L: L → R_1 satisfy Γ†Γ + J†J = 1_L, rank Γ = m,
    and the **tilt** ε = tr Γ†Γ equals Σ_u‖Π_Ap̂_u‖² = (16/3)‖Υ‖_HS² of Proposition 3.96(e), (f).
(c) tr(P_LP_{B_1}P_{C_1}) = −1/8 − (3/8)ε, and P_{B_1}Π_C = P_{B_1}P_{C_1}.
(d) Read Γ as a map L → U_1 through the basis (u_k)_{k>n_t}. In the decomposition U_1 ⊕ L,
      Θ_AB = [[0, (√3/4)Γ], [(√3/4)Γ†, (3/4)Γ†Γ + H_{B_1}]],  Θ_AC = [[0, −(√3/4)Γ], [−(√3/4)Γ†, H_C]],
    where H_{B_1} = P_LP_{B_1}P_L − P_L/4 and H_C = P_LΠ_CP_L − P_L/4 = (3/4)Γ†Γ + P_LP_{C_1}P_L − P_L/4 (operators on L);
    both vanish on Cψ ⊕ U_0.
(e) Θ_BC = P_{B_1}P_{C_1}P_{B_1} − P_{B_1}/4.
(f) If |B| = 10, the triple (L, B_1, Π_C) satisfies the hypotheses of Lemma 3.111: dim L = dim B_1 = 2 and
    Re tr(P_LP_{B_1}Π_C) = −1/8 − (3/8)ε ≤ −1/8. Its three numbers are ϑ(L, B_1) = tr|H_{B_1}|, ϑ(L, Π_C) = tr|H_C| and
    ϑ(B_1, Π_C) = tr|Θ_BC|.
(g) tr|H_C| ≤ tr|Θ_AC| ≤ tr|H_C| + (√3/2)‖Γ‖₁ and tr|Θ_AB| ≤ tr|H_{B_1}| + (√3/2)‖Γ‖₁ + (3/4)ε, where ‖Γ‖₁ ≤ √(mε).
(h) Let |B| = 10, W_C = sign(Θ_AC) on U_1 ⊕ L, W_LL = P_LW_CP_L (on L), W_{B_1} = sign(Θ_BC) on B_1 and
    Λ_1 = JJ†P_{B_1} + P_{B_1}JJ† on R_1. Then for every μ ≥ 0
      tr|Θ_AC| + tr|Θ_BC| ≤ tr(JW_LLJ† + W_{B_1} − μΛ_1)_+ − μ(1 + 3ε)/4 + tr(W_LL((3/4)Γ†Γ − P_L/4))
                            + (√3/2)‖Γ(P_L − W_LL²)^{1/2}‖₁ − tr(W_{B_1})/4.

*Proof.* (a) ψ and the common trine planes reduce all three projectors, hence so does R. By Lemma 3.74(b) (with
‖p_k‖² = 3/4), Π_Bu_k = u_k/4 + (√3/4)p̂_k and Π_Bp̂_k = (√3/4)u_k + (3/4)p̂_k, and the same holds for Π_C with −√3/4; so
N_k reduces Π_B and Π_C, which act on it as b_kb_k† and c_kc_k†. The N_k are pairwise orthogonal and orthogonal to ψ
(p_j ⊥ U, ψ and ⟨p_j|p_k⟩ = (3/4)δ_jk), so N_+ ⊆ R, and N_+ and R_1 reduce Π_B and Π_C. In the decomposition of the
whole space into Cψ, N_1, …, N_7 and R_1, all reducing Π_B, the projector Π_B has rank one on each of the first eight
pieces, so dim B_1 = |B| − 8; likewise for C. For l ∈ L and k ≤ n_t, ⟨p̂_k|l⟩ = ⟨Π_Ap̂_k|l⟩ = 0 (Lemma 3.74(c)), and
L ⊥ ψ, U; so L ⊆ R, and the N_+-component of l is Σ_{k>n_t}⟨p̂_k|l⟩p̂_k. Also U_1 ⊆ R, so S_A ∩ R ⊇ U_1 ⊕ L, and
S_A ∩ R^⊥ ⊇ Cψ ⊕ U_0; as R reduces Π_A, both are equalities.
(b) For l ∈ L, ‖l‖² = ‖P_{N_+}l‖² + ‖P_{R_1}l‖² = ‖Γl‖² + ‖Jl‖². Π_Ap_k ∈ S_A is orthogonal to ψ and to U, so
Π_Ap̂_k = P_Lp̂_k, which is Γ†e_k for k > n_t and 0 for k ≤ n_t. Hence tr Γ†Γ is the squared Hilbert–Schmidt norm of
u ↦ Π_Ap̂_u on U, i.e. Σ_u‖Π_Ap̂_u‖² over any orthonormal basis, which is (16/3)‖Υ‖_HS² by Proposition 3.96(e). As
u ↦ Π_Ap_u has kernel U_0, the m vectors Γ†e_k are independent.
(c) For l ∈ L, ⟨b_k|l⟩ = (√3/2)⟨p̂_k|l⟩, ⟨c_k|l⟩ = −(√3/2)⟨p̂_k|l⟩, ⟨b_j|c_k⟩ = −δ_jk/2, and b_k ⊥ C_1, c_k ⊥ B_1. By (a),
⟨Π_Bl|Π_Cl⟩ = (3/8)‖Γl‖² + ⟨l|P_{B_1}P_{C_1}|l⟩. Sum over an orthonormal basis of L and use tr(P_LΠ_BΠ_C) = (1 − r)/8 = −1/8
(Lemma 3.74(d)). Π_C = P_{C_1} on R_1 ⊇ B_1 gives Π_CP_{B_1} = P_{C_1}P_{B_1}; take adjoints.
(d) Θ_AB and Θ_AC vanish on ψ, and on U_0 because Π_AΠ_Bu = u/4 + (√3/4)Π_Ap̂_u = u/4 there (likewise for C). For
j, k > n_t and l, l′ ∈ L: ⟨u_j|Π_B|u_k⟩ = δ_jk/4 (Lemma 3.74(b)), ⟨u_j|Π_B|l⟩ = (√3/4)⟨p̂_j|l⟩, and
⟨l|Π_B|l′⟩ = (3/4)⟨Γl|Γl′⟩ + ⟨l|P_{B_1}|l′⟩ by (a); the same holds for C with −√3/4 and P_{C_1}. Subtract the quarter of
the identity.
(e) Cψ, the N_k and R_1 reduce Π_B and Π_C. Π_BΠ_CΠ_B is 1 on ψ, 1/4 on the B-line of each common trine plane, 1/4 on
each b_k with k > n_t (Π_BΠ_Cb_k = ⟨c_k|b_k⟩⟨b_k|c_k⟩b_k = b_k/4), and P_{B_1}P_{C_1}P_{B_1} on B_1. Subtract
Π_B/4 + (3/4)P.
(f) dim L = 9 − 7 = 2 and dim B_1 = |B| − 8 = 2. By (c), tr(P_LP_{B_1}Π_C) = tr(P_LP_{B_1}P_{C_1}) = −1/8 − (3/8)ε and
P_{B_1}Π_CP_{B_1} = P_{B_1}P_{C_1}P_{B_1}; use (d) and (e).
(g) Θ_AC = (0 ⊕ H_C) + [[0, −(√3/4)Γ], [−(√3/4)Γ†, 0]], and the second summand has the eigenvalues ±(√3/4)σ_i(Γ), so
the triangle inequality gives the upper bound; the lower bound is pinching (the trace norm of a block matrix is at
least that of its diagonal part). Likewise Θ_AB = (0 ⊕ H_{B_1}) + (0 ⊕ (3/4)Γ†Γ) + [[0, (√3/4)Γ], [(√3/4)Γ†, 0]] with
tr((3/4)Γ†Γ) = (3/4)ε. Finally ‖Γ‖₁ ≤ √(rank Γ)‖Γ‖_HS = √(mε) (Cauchy–Schwarz on the singular values).
(h) With W_UL = P_{U_1}W_CP_L, tr|Θ_AC| = tr(W_CΘ_AC) = tr(W_LLH_C) − (√3/2)Re tr(W_ULΓ†). The L-column of the
contraction W_C gives W_UL†W_UL ≤ P_L − W_LL², so by Douglas' lemma W_UL = K(P_L − W_LL²)^{1/2} with ‖K‖ ≤ 1, and
|tr(W_ULΓ†)| ≤ ‖Γ(P_L − W_LL²)^{1/2}‖₁. As C_1 ⊆ R_1, P_LP_{C_1}P_L = J†P_{C_1}J, so by (d)
tr(W_LLH_C) = tr(W_LL((3/4)Γ†Γ − P_L/4)) + tr(JW_LLJ†P_{C_1}). By (e), tr|Θ_BC| = tr(W_{B_1}P_{C_1}) − tr(W_{B_1})/4. By (c),
tr(Λ_1P_{C_1}) = 2Re tr(P_LP_{B_1}P_{C_1}) = −(1 + 3ε)/4; add μ(tr(Λ_1P_{C_1}) + (1 + 3ε)/4) = 0 and use tr(MP_{C_1}) ≤ tr M_+
for M = JW_LLJ† + W_{B_1} − μΛ_1. ∎

By Lemma 3.106 with |H_C| ≥ η > 0 on L, tr|Θ_AC| ≤ tr|H_C| + (3/8)ε/η: the loss of order √ε in (g) comes only from
eigenvalues of H_C near 0, i.e. tail cosines near 1/2. (h) is the exact Lagrangian bound for the tilted tail, the bound
a branch-and-bound over the window of Theorem 3.113 would use. Checks: `search/minimality_work/round7/rank56/check_str.py`
(30 complex synthetic models with m = 1, 2, dim C_1 = 2, 3, 4, ε ∈ [0.014, 0.242], each of rank 2 with exactly 7 − m
common trine planes: (a)–(e) to 1.5·10⁻¹⁵, comparing full trace norms with the blocks; the constraint of (f) to
1.3·10⁻¹⁵ and tr|Θ_BC| to 8.0·10⁻¹⁶; (g) on all models, smallest slack 0.023, the bound on ‖Γ‖₁ to 2.8·10⁻¹⁷) and
`check_dual56.py` ((h) on 18 models with 7 multipliers each, smallest value of the bound minus the left side 0.077; the
coupling inequality to 1.1·10⁻¹⁶); the referee's `search/minimality_work/round7/verify-rank56/ref_str.py` (log
`ref_str_3.log`; an independent builder with random unitaries, all subspaces recomputed from Π_A, Π_B, Π_C and ψ alone;
23 models with ε from 10⁻⁵ to 0.68: rank 2 and n_t = 7 − m recovered every time, (a)–(e) to 10⁻¹⁴, (f) to 5·10⁻¹⁵, (g)
never violated, (h) with the true sign operators and μ ∈ {0, 0.3, 1, 3, 10}: the left side minus the bound at most
−0.278). No test realization of `round3/verify-d20/rlz.py` has a 10-event context of rank 2 (all have (r, n_t) = (1, 8)
or (9, 0)), so only synthetic models test these identities.

**Theorem 3.113 (rank two with five or six common trine planes and small tilt; computer-assisted).** Let A be a
10-event context of a realization of (10,10,x), x ∈ {10, 11, 12}, with all probabilities positive, r = 2 and
n_t = 7 − m ∈ {5, 6}, and let ε = Σ_u‖Π_Ap̂_u‖² be its tilt (Proposition 3.112(b)). If
(√3/2)√(mε) + (3/4)ε ≤ 29/600, then some event has at least four neighbours in another context. The condition holds for
ε ≤ 0.0028457 when n_t = 6 and for ε ≤ 0.0014863 when n_t = 5 (in particular for ε ≤ 1/360 and ε ≤ 1/680). So if every
event has at most three neighbours in each other context, then 0.0028457 < ε < 0.18484 when n_t = 6 and
0.0014863 < ε < 0.18484 when n_t = 5.

*Proof.* Let B be the other 10-event context and suppose that every event has at most three neighbours in each other
context. Proposition 3.90(a), applied to (A, B) and (A, C) with A as the 10-event context and to (B, C) with B, gives
tr|Θ_AB|, tr|Θ_AC| and tr|Θ_BC| > 7/12. With s = (√3/2)√(mε), Proposition 3.112(g) gives
tr|H_C| > 7/12 − s ≥ 7/12 − 29/600 = 0.535 and tr|H_{B_1}| > 7/12 − s − (3/4)ε ≥ 0.535, and tr|Θ_BC| > 0.535. By
Proposition 3.112(f) these are the three numbers of a triple satisfying the hypotheses of Lemma 3.111, a contradiction.
The thresholds solve (3/4)t² + (√3/2)√m t = 29/600 for t = √ε: ε = 0.00284579… (m = 1) and 0.00148639… (m = 2). For the
upper bound, the proof of Proposition 3.96(g) gives σ_BC < 1/4 − (19/12 − 2√(13/24)) = 0.138627 when all B–C degrees
are at most 3, and Proposition 3.96(f) gives ε ≤ (4/3)σ_BC < 0.18484. ∎

The statement of Proposition 3.96(g) rounds the last bound up to 0.186. Lemma 3.111 with the threshold 0.54 in place of
0.535 is already certified by the round-6 run of `ref_bb_iv.cpp` at θ = 0.54 for Lemma 3.98(a), since the proof of
Lemma 3.111 applies to that run unchanged; with it the same proof works with 13/300 in place of 29/600, i.e. for
ε ≤ 0.002307 (n_t = 6) and ε ≤ 0.001200 (n_t = 5). Checks: the thresholds were computed in python (0.0028457952 and
0.0014863936; 1/360 and 1/680 give 0.047727 and 0.048070, both at most 29/600 = 0.048333), by the referee, and again
when this was written up (round 8); the referee re-derived the chain and re-ran the certificate of Lemma 3.111. As guidance, the referee's `search/minimality_work/round7/verify-rank56/ref_hunt_tilt.py` maximised the
minimum of the three numbers tr|Θ_AB|, tr|Θ_AC|, tr|Θ_BC| at fixed tilt and found 0.5229 at ε = 0.0028 (m = 1) and 0.5232
at ε = 0.0015 (m = 2), far from 7/12.

Numerically, the window of Theorem 3.113 looks harmless, while rank three is out of reach of the tail method. For r = 2
and n_t ∈ {5, 6}, local optimisation of min(tr|Θ_AB|, tr|Θ_AC|, tr|Θ_BC|) over tails with the structure of
Proposition 3.112 at fixed tilt (`search/minimality_work/round7/rank56/opt_eps.py`, `opt_eig.py`, `opt_nt_r6copy.py`)
gives 0.5236 (|C| = 10) and 0.5269 (|C| = 11, 12) at ε = 0, the seven-plane values, and values that decrease in ε: for
n_t = 6, 0.5224, 0.5109 and 0.4946 at ε = 0.01, 0.05 and 0.15 (the larger values, those for |C| = 11, 12; logs
`opt_eps_m1.log`, `opt_eps_k34_m1.log`), and similarly for n_t = 5, e.g. 0.5091 at ε = 0.15 (the referee's
`ref_hunt_tilt.py` reproduces 0.5224, 0.5109 and, for n_t = 5, 0.5091). At the optimum the three compressions have the
spectrum {−0.2035, 0.3201}, so no eigenvalue is near 0 and the loss of order √ε of Proposition 3.112(g) is not active
there. For r = 3 with n_t = 6 (L of dimension 3, B_R of dimension 3, C_R of dimension 3, 4 or 5, and the constraint
tr(P_LP_{B_R}P_{C_R}) = −1/4 of Lemma 3.74(d)), the same optimisation (`opt_r3.py`) gives 0.6607 > 7/12 for all three
dimensions of C_R, with the three numbers equal (reproduced by the referee, constraint to 10⁻⁷). So Proposition 3.90(a)
together with tail bounds cannot exclude r = 3 there; that would need a bound tr|Θ_AX| > 0.661 under degrees at most 3.

The next three statements concern dimension 19 and 10-event contexts.

**Proposition 3.114 (dimension 19: a Ky Fan bound for every event).** Let the events of a realization with all
probabilities positive span C^19, so that the contexts X, Y, Z have ten events each (Proposition 3.100). Let
k_1, …, k_9 be the principal cosines of (Y′, Z′) and β_r(Y, Z) the sum of the r smallest of the numbers (k_j − 1/2)².
The two-subspace decomposition splits W = ψ^⊥ into nine two-dimensional blocks with orthonormal bases (p_j, m_j): the
blocks of Theorem 3.53 for 0 < k_j < 1, a vector of Y′ ∩ Z′ with one of Y′^⊥ ∩ Z′^⊥ for k_j = 1 (equally many, as
dim Y′ + dim Z′ = dim W), and a vector of Y′ ∩ Z′^⊥ with one of Y′^⊥ ∩ Z′ for k_j = 0 (equally many, as dim Y′ = dim Z′).
(a) For every T ⊆ X with t = |T| and m(T) < 1, with ψ_T = Σ_{x∈T}s_xg_x,
      β_{9−t}(Y, Z) ≤ (1/4)Σ_{x∈X∖T}u_x − ‖Eψ_T‖²/(1 − m(T)).
(b) For every x ∈ X, with U′ = X′ ∩ w_x^⊥ as in Proposition 3.83(e), β_8(Y, Z) ≤ tr(P_U′E²) = 2c_x/(1 − c_x), and
      tr(P_U′E²) = Σ_j((1/2 + k_j)²⟨p_j|P_U′|p_j⟩ + (1/2 − k_j)²⟨m_j|P_U′|m_j⟩).
(c) β_9(Y, Z) ≤ 1/4.

*Proof.* Eψ = 0, so Eψ_{X∖T} = −Eψ_T. For v ∈ X′, Π_Xv = v, Π_Yv = Y′v, Π_Zv = Z′v and Pv = 0, so Ev = (S + 1/2)v with
S = Y′ + Z′ − 1 on W as in Proposition 3.100(d); hence tr(P_UE²) = tr(P_U(S + 1/2)²) for every subspace U ⊆ X′. The
vectors g_y are orthonormal, so the projection of ψ onto span{g_y : y ∉ T} is ψ_{X∖T}, of squared norm 1 − m(T) > 0, and
U′_T = span{g_y : y ∉ T} ⊖ Cψ_{X∖T} is a subspace of X′ of dimension 9 − t with
tr(P_{U′_T}E²) = Σ_{y∉T}‖Eg_y‖² − ‖Eψ_{X∖T}‖²/(1 − m(T)) = (1/4)Σ_{y∉T}u_y − ‖Eψ_T‖²/(1 − m(T)) (Lemma 1.1). For T = {x}
this is U′, and Σ_Xu = 1 gives 9c_x/4 − c_x(1 − 9c_x)/(4(1 − c_x)) = 2c_x/(1 − c_x) (the computation of
Proposition 3.83(e), which uses no degree hypothesis); for T = ∅ it is 1/4. On the block of k_j, S + 1/2 has the
eigenvectors p_j and m_j with the eigenvalues 1/2 + k_j and 1/2 − k_j. As (1/2 − k_j)² ≤ 1/4 ≤ (1/2 + k_i)² for all i, j,
the nine smallest eigenvalues of (S + 1/2)² are the (1/2 − k_j)², and the Ky Fan minimum principle gives
tr(P_U(S + 1/2)²) ≥ β_r(Y, Z) for every r-dimensional U ⊆ W, r ≤ 9. Take U = U′_T; the block identity is the trace in
this eigenbasis. ∎

(c) is the inequality σ_YZ ≥ 0 of Corollary 3.62, and (b) says that eight of the nine numbers (k_j − 1/2)² have sum at
most 2c_x/(1 − c_x) for every event x of the third context. Checks: `search/minimality_work/round7/d19b/check_deg1.py`
(log `check_deg1.log`; 40 synthetic subspace models of dimension 19, 20 real and 20 complex, with three random
10-dimensional subspaces containing ψ: the block identity to 7·10⁻¹³ and the Ky Fan inequality in every model; Lemma 1.1
fails in such models, so only the algebraic parts are tested) and `check_kf19.py` (log `check_kf19.log`; the projection
model of shape (ii) in [03](03-dimension-19.md) (nine blocks of three real lines, E = ±1/6, all probabilities 1/10),
all 30 events, five random flat event bases: tr(P_U′E²) = 2c/(1 − c) to 4·10⁻¹⁶; equality β_8 = 2/9 for the context
whose partner pair has all cosines 1/3, gap 0.174 for the other two; the case |T| = 3 of (a), with equality to 3·10⁻¹⁶
in the extremal context); the referee's `search/minimality_work/round7/verify-d19b/ref_kf19.py` (60 synthetic models
including blocks with k_j = 0 and k_j = 1: the spectrum of S + 1/2 on W to 2·10⁻¹⁵, the trace and block identities to
10⁻¹⁴, Ky Fan for random subspaces of X′ of every dimension; (a) in the projection model for all |T| = 0, …, 9, with
equality attained; the trace identity for U′_T on 8486 (context, T) cases of the realizations of
`round3/verify-d20/rlz.py` to 2·10⁻¹⁴, and 2c/(1 − c) for all 90 events of their 10-event contexts) and `ref_alg.py`
(the scalar algebra in sympy).

**Proposition 3.115 (two events of a 10-event context).** Let A be a 10-event context of a realization with all
probabilities positive, B and C the other contexts, a ∈ A, U′ = A′ ∩ w_a^⊥ (Proposition 3.83(e)), v_x = P_U′g_x for
x ∈ A ∖ a, and T_ax = ⟨g_a|Π_BΠ_C + Π_CΠ_B|g_x⟩ as in Proposition 3.72(a).
(a) Eg_x = −(s_as_x/(1 − c_a))Eg_a + Ev_x for x ≠ a, and Σ_{x≠a}‖Ev_x‖² = tr(P_U′E²) = 2c_a/(1 − c_a).
(b) T_ax = 2s_as_x/(1 − c_a) + ⟨Eg_a|Ev_x⟩.
(c) The set Z_a = {x ∈ A ∖ a : Re T_ax ≤ 0} has m(Z_a) ≤ (1 − c_a)u_a/8 < 1/8.
(d) If the events span C^19 and u_a ≤ 4/163, then Z_a = ∅: Re T_ax > 0 for all nine x ∈ A ∖ a, so a is joined to each
    of them by a 3-path.

*Proof.* (a) ŵ_a = w_a/√(1 − c_a) is a unit vector and S_A = Cψ ⊕ Cŵ_a ⊕ U′ orthogonally. As ⟨ψ|g_x⟩ = s_x and
⟨ŵ_a|g_x⟩ = (⟨g_a|g_x⟩ − s_as_x)/√(1 − c_a) = −s_as_x/√(1 − c_a), g_x = s_xψ − (s_as_x/√(1 − c_a))ŵ_a + v_x; apply E,
with Eψ = 0 and Eŵ_a = Eg_a/√(1 − c_a). As U′ ⊆ S_A and U′ ⊥ g_a, Σ_{x≠a}|v_x⟩⟨v_x| = P_U′(Π_A − |g_a⟩⟨g_a|)P_U′ = P_U′,
so Σ_{x≠a}‖Ev_x‖² = tr(P_U′E²), which is 2c_a/(1 − c_a) by Proposition 3.83(e) (the equality there uses no degree
hypothesis).
(b) Proposition 3.72(a) gives T_ax = ⟨Eg_a|Eg_x⟩ + (9/4)s_as_x. Insert (a) and ‖Eg_a‖² = (1 − 9c_a)/4 (Lemma 1.1); the
terms in s_as_x add up to (s_as_x/4)(9 − (1 − 9c_a)/(1 − c_a)) = 2s_as_x/(1 − c_a).
(c) If u_a = 0, then Z_a = ∅. Otherwise, for x ∈ Z_a, (b) and Cauchy–Schwarz give
2s_as_x/(1 − c_a) ≤ ‖Eg_a‖‖Ev_x‖ = (√u_a/2)‖Ev_x‖, i.e. ‖Ev_x‖² ≥ 16c_ac_x/((1 − c_a)²u_a). Sum over Z_a and use (a).
(d) An event x ∈ Z_a would have c_x ≤ m(Z_a) ≤ u_a/8 ≤ 1/326, against Proposition 3.100(a). A non-zero T_ax is a sum of
products of overlaps along 3-paths. ∎

The general form of (c), m(Z_a) ≤ (1 − c_a)²u_a tr(P_U′E²)/(16c_a), holds in contexts of any size, and so do (a) and
(b) with tr(P_U′E²) in place of 2c_a/(1 − c_a). Checks: `search/minimality_work/round7/d19b/check_deg1.py` (synthetic
models: (a) to 4·10⁻¹⁵, the sum identity to 3·10⁻¹⁵, T_ax = ⟨Eg_a|Eg_x⟩ + (9/4)s_as_x to 10⁻¹⁵) and `check_line.py` (log
`check_line.log`; on the realizations of `round3/verify-d20/rlz.py`, where Lemma 1.1 holds: (b) on 10332 ordered pairs
to 3·10⁻¹⁵, and the general form of (c) for every event, largest excess 7·10⁻¹⁶, with 104 pairs having Re T_ax ≤ 0); the
referee's `search/minimality_work/round7/verify-d19b/ref_deg1.py` ((a) to 3·10⁻¹⁴, the sum identity to 7·10⁻¹⁵, (b) on
10332 pairs to 2.5·10⁻¹⁵, the general form of (c) never violated) and `ref_alg.py` (the coefficient in (b), in sympy).
No realization of dimension 19 is known, so (d) rests on the proof alone.

**Proposition 3.116 (dimension 19: an event with a single neighbour in a context).** Let the events of a realization
with all probabilities positive span C^19, let a ∈ A and b ∈ B with N_B(a) = {b}, U′ = A′ ∩ w_a^⊥, and k_j, p_j, m_j the
cosines and blocks of (B′, C′) as in Proposition 3.114. Then 2c_a/(1 − c_a) ≤ 1/12, and:
(a) β_8(B, C) ≤ 2c_a/(1 − c_a);
(b) Σ_j⟨p_j|P_U′|p_j⟩ ≤ 8c_a/(1 − c_a) ≤ 1/3, and (1/2 − k_j)²⟨m_j|P_U′|m_j⟩ ≤ 2c_a/(1 − c_a) for every j;
(c) every x ∈ A ∖ a has c_x ≥ 1/9 − c_a ≥ 16/225, i.e. u_x ≤ 9c_a ≤ 9/25;
(d) at most one x ∈ A ∖ a has Re T_ax ≤ 0; so a is joined by 3-paths, with Re T_ax > 0, to at least eight of the other
    nine events of A;
(e) a ∈ N_A(b); with M = N_A(b) ∖ {a}, ψ_M = Σ_{x∈M}s_xg_x and K_ab = 3c_b − c_a(1 − 3c_b)/(1 − c_a) = (3c_b − c_a)/(1 − c_a),
    we have 0 < K_ab ≤ 3c_b,
      c_b − c_a − m(M)K_ab = 2s_b⟨EP_U′ψ_M|g_b⟩ (so the right side is real), and
      |c_b − c_a − m(M)K_ab| ≤ 2s_b√(m(M) − m(M)²/(1 − c_a))·√(2c_a(1 − c_b)/(1 − c_a));
(f) let n = |N_A(b)| (n ≥ 2 by Proposition 3.83(f)) and q = c_a/c_b < 1. Then n = 2 implies q > (86 − 8√70)/81 = 0.23540
    and c_b < 0.0978; n = 3 implies q > (711 − 36√357)/529 = 0.05822; n = 5 implies q > (101 − 4√610)/49 = 0.04505; and
    n ≥ 6 implies q > (19 − 3√29)/25 = 0.11378. So c_a ≤ 0.045c_b forces |N_A(b)| = 4.

*Proof.* Proposition 3.83(b) gives c_a ≤ 1/25, so 2c_a/(1 − c_a) ≤ 1/12. (a) is Proposition 3.114(b) for x = a. (b) Every
term of the block identity of Proposition 3.114(b) is non-negative, and (1/2 + k_j)² ≥ 1/4. (c) The other nine
probabilities of A sum to 1 − c_a and each is at most 1/9 (Lemma 1.1); this is Σ_{a′≠a}u_a′ = 9c_a of
Proposition 3.83(f).
(d) By (c), two events of Z_a would have total probability at least 2(1/9 − c_a), and
8·2(1/9 − c_a) − (1 − c_a)(1 − 9c_a) = 7/9 − 6c_a − 9c_a² > 0 for c_a ≤ 1/25, against Proposition 3.115(c).
(e) ⟨g_b|g_a⟩ = s_a/s_b ≠ 0 (Proposition 3.83(a)), so a ∈ N_A(b). 0 < K_ab ≤ 3c_b holds as c_a < c_b ≤ 1/9. Summing
Proposition 3.115(a) with the weights s_x over M gives Eψ_M = −(s_am(M)/(1 − c_a))Eg_a + EP_U′ψ_M. The edge formula
(step 1 of the proof of Lemma 3.54) on the edge ab gives ⟨g_b|E|g_a⟩ = (s_a/s_b − 3s_as_b)/2 = s_a(1 − 3c_b)/(2s_b), which is
real. The column identity s_b(1 − 3f_A(b)) = 2Σ_{x∈N_A(b)}s_x⟨g_x|Eg_b⟩ (proof of Proposition 3.91(b), with the
contexts exchanged), with f_A(b) = c_a + m(M), becomes after multiplication by s_b
  c_b(1 − 3c_a − 3m(M)) = c_a(1 − m(M)/(1 − c_a))(1 − 3c_b) + 2s_b⟨EP_U′ψ_M|g_b⟩,
which rearranges to the identity. For the bound: EP_U′ψ_M ∈ W, so ⟨EP_U′ψ_M|g_b⟩ = ⟨EP_U′ψ_M|w_b⟩ with
‖w_b‖² = 1 − c_b; ‖EP_U′‖² ≤ tr(P_U′E²) = 2c_a/(1 − c_a); and the components of ψ_M along ψ and ŵ_a are m(M) and
−s_am(M)/√(1 − c_a), so ‖P_U′ψ_M‖² = m(M) − m(M)² − c_am(M)²/(1 − c_a) = m(M) − m(M)²/(1 − c_a).
(f) Write λ = c_b − c_a − m(M)K_ab and ϱ for the bound in (e). By (c), with k = n − 1 = |M|,
k(1/9 − c_a) ≤ m(M) ≤ k/9, and m(M) ≤ 1 − c_a. As (1 − c_b)/(1 − c_a) < 1, ϱ < 2√2 s_as_b√(m(M)(1 − m(M))).
k = 1: λ ≥ c_b − c_a − (1/9)3c_b = c_b(2/3 − q), and m(M)(1 − m(M)) ≤ 8/81 gives ϱ < (8/9)s_as_b.
k = 2: λ decreases in m(M) (K_ab > 0), and K_ab ≤ 3c_b − (2/3)c_a as 1 − 3c_b ≥ 2/3, so λ ≥ c_b/3 − (23/27)c_a; and
m(M)(1 − m(M)) ≤ 14/81 gives ϱ < (4√7/9)s_as_b.
k = 4: K_ab ≥ 3c_b − c_a/(1 − c_a) > 0 and m(M) ≥ 4/9 − 4c_a > 0, so
m(M)K_ab ≥ (4/3)c_b − 12c_ac_b − (4/9)c_a ≥ (4/3)c_b − (4/3)c_a − (4/9)c_a (c_b ≤ 1/9), hence −λ ≥ c_b/3 − (7/9)c_a; and
m(M)(1 − m(M)) ≤ 20/81 gives ϱ < (4√10/9)s_as_b.
k ≥ 5: m(M)K_ab ≥ 3m(M)c_b − c_am(M)/(1 − c_a) ≥ 3m(M)c_b − c_a, so −λ ≥ c_b(3m(M) − 1) ≥ c_b(2/3 − 15c_a) ≥ c_b(2/3 − (5/3)q),
and ϱ < √2 s_as_b.
As s_as_b = c_b√q, in each case |λ| ≤ ϱ forces αq + β√q > γ, with (α, β, γ) = (1, 8/9, 2/3), (23/27, 4√7/9, 1/3),
(7/9, 4√10/9, 1/3), (5/3, √2, 2/3) (trivially if the lower bound for |λ| is negative); the thresholds are the squares of
the positive roots. For n = 2, q > q_2 = (86 − 8√70)/81 and Proposition 3.83(b) give
q_2c_b/(1 − q_2c_b) < c_a/(1 − c_a) ≤ c_b(1 − 9c_b)/(1 − 3c_b)². The function (1 − 9c)/(1 − 3c)² decreases on [0, 1/9] (its
derivative is −(3 + 27c)/(1 − 3c)³) and q_2/(1 − q_2c) increases, and their difference is −1.0·10⁻³ at c = 0.0978 (exact
rational evaluation), so c_b < 0.0978. ∎

The thresholds in (f) are valid but not sharp, and n = 4 with small q gives no constraint, since then
c_b − c_a − m(M)K_ab = O(c_a) while the bound is of order s_as_b. Checks: (a)–(c) as for Proposition 3.114;
`search/minimality_work/round7/d19b/check_deg1.py` (the decomposition of Eψ_M and the formula for ‖P_U′ψ_M‖² to
4·10⁻¹⁶; the column identity on all 1598 (event, other context) pairs of the realizations of
`round3/verify-d20/rlz.py`, to 3.3·10⁻¹⁵), `check_colb.py` (log `check_colb.log`; the identity of (e) in its general form
s_b(1 − 3c_a − 3m(M)) = 2s_a(1 − m(M)/(1 − c_a))⟨Eg_a|g_b⟩ + 2⟨EP_U′ψ_M|g_b⟩, without degree hypothesis, on all 5566
edges ab of those realizations, to 3·10⁻¹⁵) and `consts.py` (log `consts.log`; the closed forms in sympy, and the exact
evaluations f(0.0977) = +6.0·10⁻⁴, f(0.0978) = −1.0·10⁻³ of the difference); the referee's
`search/minimality_work/round7/verify-d19b/ref_deg1.py` (the general bound of (e) never violated, ratio up to 1.000),
`ref_alg.py` (the identity of (e) and all coefficients of (f) in sympy, the four closed forms 0.23539750, 0.05822312,
0.04504669, 0.11378022) and `ref_nb.py` (a scan of the exact inequality of (e) over 500 × 700 × 300 points in
(c_b, q, m(M)): the smallest feasible q is 0.2555, 0.0602, 0.0525 and 0.154 for n = 2, 3, 5, 6, 0.250, 0.334, 0.571 for
n = 7, 8, 9, nothing is feasible for n = 10, small q is feasible for n = 4, and with Proposition 3.83(b) the largest
feasible c_b for n = 2 is 0.0960; exact evaluations f(0.09773) = +1.2·10⁻⁴ and f(0.09774) = −3.8·10⁻⁵ place the root at
0.0977376). The four roots and the sign change were recomputed in python when this was written up (round 8). No test
realization has an event with a single neighbour in a context, so (d)–(f) rest on the proofs alone.

The last three statements return to eight common trine planes in (10,11,11), in the setting before
Proposition 3.101. For X ∈ {Y, Z} write ν = ν_X, χ = χ_X, ω = ω_X, a_x = ⟨x̂_1|g_x⟩ and b_x = ⟨x̂_2|g_x⟩ (x̂ = ŷ or ẑ,
so φ_x = √ν a_x + χb_x by Proposition 3.86(a)), and put y_a = (3s_a, λ_a) ∈ C² for a ∈ A and x̃_x = (s_x, φ_x) ∈ C² for
x ∈ X, so that the edge formula reads ⟨g_a|g_x⟩ = M_ax := y_a†x̃_x = 3s_as_x + λ̄_aφ_x.

**Proposition 3.117 (eight planes in (10,11,11): the signed overlap matrix).** In this setting let X ∈ {Y, Z},
G′ = (⟨g_a|Π_{X^c}|g_x⟩)_{a∈A, x∈X} and 𝒮 = Y_AX − 2G′. Then 𝒮_ax = M_ax if a ~ x and 𝒮_ax = −M_ax otherwise, and:
(a) 𝒮𝒮† = I − (1 − ω)λ̄λ^T and 𝒮†𝒮 = I − āa^T − b̄b^T + φ̄′φ′^T with φ′_x = √ν a_x − χb_x; their spectra are
    (1⁹, ω) and (1⁹, ω, 0).
(b) For a ≠ a′ in A, the sum of M_axM̄_a′x over x ∈ N_X(a) ∖ N_X(a′) is y_a†y_a′/4 (3P); over the symmetric difference of
    N_X(a) and N_X(a′) it is y_a†y_a′/2 (SA); over N_X(a) ∩ N_X(a′) it is y_a†diag(1/12, ν − 1/4)y_a′, which is (T2); and
    over X ∖ (N_X(a) ∪ N_X(a′)) it is y_a†diag(5/12, χ² − 1/4)y_a′ (O).
(c) (R) Σ_{x∈N_X(a)}x̃_xx̃_x†y_a = diag(1/3, ν)y_a for a ∈ A, and (C) Σ_{a∈N_A(x)}y_ay_a†x̃_x = (3s_x, √ν a_x) for x ∈ X.
    Moreover Σ_{a∈A}y_ay_a† = diag(9, 1) and Σ_{x∈X}x̃_xx̃_x† = diag(1, ω).

*Proof.* Let u_j and w_j be the A- and X-lines of T_j, with phases such that the A-, X- and X^c-lines of each T_j have
pairwise overlaps −1/2. S_A has the orthonormal basis (ψ, u_1, …, u_8, l) and S_X the orthonormal basis
(ψ, w_1, …, w_8, x̂_1, x̂_2); let U_A (10 × 10) and U_X (11 × 11) be the unitary matrices of coefficients of the events in
these bases, so the rows of U_A for ψ and l are (s_a) and (λ_a), and those of U_X for ψ, x̂_1, x̂_2 are (s_x), (a_x),
(b_x). As Cψ, the T_j and R reduce all three projectors, Π_{X^c}l = √ν_{X^c} x̂^c_1 (x̂^c = ẑ for X = Y and ŷ for X = Z),
⟨x̂^c_1|x̂_1⟩ = 0 and ⟨x̂^c_1|x̂_2⟩ = τ_X (Theorem 3.76(b)), the overlaps of the basis vectors give Y_AX = U_A†DU_X and
2G′ = U_A†D′U_X with
  D = diag(1, −I_8/2, (√ν, 0)),  D′ = diag(2, I_8/2, (0, χ)),
where the last blocks are 1 × 2 (row l, columns x̂_1, x̂_2). D + D′ = diag(3, 0, (√ν, χ)) gives Y_AX + 2G′ = (M_ax). By
triangle-freeness an edge a ~ x has no common X^c-neighbour, so Y_AX and G′ have disjoint supports; hence Y_AX = M and
G′ = 0 on edges, Y_AX = 0 and 2G′ = M off edges, and 𝒮 = U_A†(D − D′)U_X with D − D′ = diag(−1, −I_8, (√ν, −χ)).
(a) (D − D′)(D − D′)† = diag(1, I_8, ω), and (D − D′)†(D − D′) is the identity minus the projector onto the x̂-coordinates
plus (√ν, −χ)^T(√ν, −χ) there. The non-zero spectrum of 𝒮†𝒮 is that of 𝒮𝒮†.
(b) Y_AX(2G′)† = U_A†DD′†U_A with DD′† = diag(2, −I_8/4, 0). The orthonormality of the columns of U_A gives
Σ_jᾱ_{aj}α_{a′j} = δ_aa′ − s_as_a′ − λ̄_aλ_a′ for the coefficients α_{aj} = ⟨u_j|g_a⟩, so for a ≠ a′ the (a, a′) entry is
2s_as_a′ + (s_as_a′ + λ̄_aλ_a′)/4 = y_a†y_a′/4. It is Σ_x⟨g_a|g_x⟩·2⟨g_x|Π_{X^c}|g_a′⟩, whose terms vanish unless
x ∈ N_X(a) ∖ N_X(a′), where they are M_axM̄_a′x. The adjoint matrix 2G′Y_AX† = U_A†D′D†U_A has the same entries, which
gives (SA). Likewise Y_AXY_AX† = U_A†diag(1, I_8/4, ν)U_A gives (T2) and (2G′)(2G′)† = U_A†diag(4, I_8/4, χ²)U_A gives (O).
(c) For x ∈ N_X(a), x̃_x†y_a = ⟨g_x|g_a⟩, so the left side of (R) is Σ_{x∈X}x̃_x⟨g_x|g_a⟩ = (⟨ψ|g_a⟩, ⟨v_2|Π_Xg_a⟩) with
v_2 = 2Π_Xh as in Proposition 3.75 (φ_x = ⟨v_2|g_x⟩); and ⟨v_2|g_a⟩ = ⟨Π_Av_2|g_a⟩ = νλ_a, as Π_Av_2 = ν_Xl + κ_X with
κ_X = 0 (Proposition 3.75(a), (g)). For a ∈ N_A(x), y_a†x̃_x = ⟨g_a|g_x⟩, so the left side of (C) is
Σ_ay_a⟨g_a|g_x⟩ = (3s_x, ⟨l|g_x⟩), and ⟨l|g_x⟩ = √ν a_x (Proposition 3.86(a)). The frames follow from Σ_as_aλ_a = ⟨l|ψ⟩ = 0,
Σ_a|λ_a|² = 1, Σ_xs_xφ_x = ⟨v_2|ψ⟩ = 2⟨l|Eψ⟩ = 0 and Σ_x|φ_x|² = ω (Proposition 3.86(a)). ∎

In components, (R) is the expansion of s_a and ⟨v_2|g_a⟩ in the basis of X, whose combination is the row identity of
Proposition 3.86(d), and (C) is the expansion of s_x and ⟨l|g_x⟩ in the basis of A, whose combination is the column
identity of Proposition 3.86(d); (C) and the frame Σ_ay_ay_a† = diag(9, 1) already appear in the proofs of
Propositions 3.86(e) and 3.102, and are repeated here next to (R). With 𝒢_S = Σ_{x∈S}x̃_xx̃_x† for S ⊆ X, the sums in
(b) are y_a†𝒢_Sy_a′, so (3P), (SA), (O) and the form of 𝒮𝒮† follow from (R), (T2) and the frames: (3P) is
y_a†(diag(1/3, ν) − diag(1/12, ν − 1/4))y_a′, (O) is y_a†(diag(1, ω) − 2diag(1/3, ν) + diag(1/12, ν − 1/4))y_a′, and
(𝒮𝒮†)_aa′ = (T2) + (O) − (SA). Their use is in zero-sum consequences such as Proposition 3.118(b). Checks:
`search/minimality_work/round7/eight3/check_sign.py` (rank-one eight-plane pairs (A, X) of genuine realizations, the
twisted splits of `round6/verify-connect8/s2_tw.py` with |X| = 12, …, 18, complex, ν ∈ [0, 1] and χ² up to 0.98, seeds
3, 5, 8, 13 and 17 with about 80 pairs each: Y_AX = M on edges to 2.4·10⁻¹⁵, 𝒮𝒮† to 8.7·10⁻¹⁵, the spectrum to
9.6·10⁻¹⁵, (R) to 5.9·10⁻¹⁵ (800 instances), (3P) to 8.9·10⁻¹⁶ and (SA) to 1.5·10⁻¹⁵ (7200 ordered pairs), (O) to
1.5·10⁻¹⁵, (T2) to 2.6·10⁻¹⁵, (C) to 3.7·10⁻¹⁵ (1210 instances)) and `check_synth.py` (operator forms on 18 synthetic
models of round 5 in d = 20, 21, 22, e.g. Π_A(1 − 2Π_{X^c})Π_X(1 − 2Π_{X^c})Π_A = Π_A − (1 − ω)ll† to 2.8·10⁻¹⁵); the
referee's `search/minimality_work/round7/verify-eight3/ref_synth8.py` (60 synthetic eight-plane models built from
Theorem 3.76(b)(3), dim R = 3, 4, 5, real and complex: the factorizations to 8.9·10⁻¹⁶, 𝒮𝒮† and 𝒮†𝒮 to 2.1·10⁻¹⁵,
the spectra to 4.3·10⁻¹⁵, the Gram forms to 2·10⁻¹⁵, and (R), (C) and the frames) and `ref_genuine8.py` (the localized
identities on 68 genuine eight-plane pairs,
among them the realizations of `round3/verify-d20/rlz.py` with χ = 0 and the twisted splits with χ ≠ 0, to 1.1·10⁻¹⁴);
the agent's scripts re-run with the same seeds reproduce their logs.

**Proposition 3.118 (eight planes: A-neighbourhoods and degrees).** In this setting let X ∈ {Y, Z}.
(a) In any realization with all probabilities positive: if events a, x of different contexts A, X satisfy
    N_X(a) = {x} and N_A(x) = {a}, then g_x = e^{iθ}g_a for some θ, so dim(S_A ∩ S_X) ≥ 2.
(b) N_X(a) ⊄ N_X(a′) for a ≠ a′ in A, so the ten sets N_X(a) form an antichain; and |N_X(a)| ≥ 2 for every a ∈ A.
(c) For a ∈ A, N = N_X(a) and Q_N = Σ_{x∈N}|φ_x|², the row identity of Proposition 3.86(d) reads
    m(N) − 1/3 = (Q_N − ν_X)u_a/(9c_a). Consequently (rigid events have |N_X(a)| = 4 by Proposition 3.102(e)): (i) if
    |N_X(a)| = 3, then Q_N < ν_X; (ii) if |N_X(a)| = 2, then Q_N < ν_X and c_a ≤ 1/12, i.e. u_a ≥ 1/4. Hence at most
    three events a ∈ A have |N_Y(a)| = 2 or |N_Z(a)| = 2, and Σ_{a∈A}(|N_Y(a)| + |N_Z(a)|) ≥ 54.
(d) Let x ∈ X with n_x ≥ 4 and U_x < 1 (automatic if n_x ≤ 7). Then |φ_x|(1 − U_x) < χ_X|b_x| and
    4c_x(1 − U_x)² ≤ 4c_x(n_x − 3 − U_x)(1 − U_x) (≤ χ_X²|b_x|² by Proposition 3.101(e), where B_x² = |b_x|²). So for
    0 < t ≤ 1 the events x ∈ X with n_x ≥ 4 and U_x ≤ 1 − t have total probability at most χ_X²/(4t²), and the sum of
    their |φ_x|² is at most χ_X²/t².
(e) ν_X < (1 + √0.98)/2 = 0.9949747.

*Proof.* (a) Π_Xg_a = ⟨g_x|g_a⟩g_x and Π_Ag_x = ⟨g_a|g_x⟩g_a; pairing with ψ ∈ S_A ∩ S_X gives s_a = ⟨g_x|g_a⟩s_x and
s_x = ⟨g_a|g_x⟩s_a, so |⟨g_a|g_x⟩| = 1 as s_as_x > 0. Then g_a ∈ S_A ∩ S_X is not parallel to ψ (c_a ≤ 1/9).
(b) If N_X(a) ⊆ N_X(a′), the sum (3P) of Proposition 3.117(b) is empty, so 9s_as_a′ + λ̄_aλ_a′ = 0 and
81c_ac_a′ = |λ_a|²|λ_a′|² = u_au_a′. With 9c = 1 − u this gives u_a + u_a′ = 1 = Σ_Au, so the other eight events of A are
rigid, against Theorem 3.1 (three rigid events in A would force 12 events in Y and Z). N_X(a) = ∅ would give
s_a = Σ_x⟨g_a|g_x⟩s_x = 0. If N_X(a) = {x}, the antichain property gives N_A(x) = {a}, and (a) contradicts
Corollary 3.56(4).
(c) In the row identity c_a(n_a − 3 − U_a) = u_a(Σ_{x∈N}Φ_x² − ν_X), U_a = Σ_{x∈N}(1 − 9c_x) = |N| − 9m(N) and Φ_x² = |φ_x|².
Y and Z have no rigid events (Corollary 3.2 of [03](03-dimension-19.md)), so |N| ≤ 3 gives m(N) < 1/3, which forces
u_a ≠ 0 and Q_N < ν_X (and u_a = 0 gives m(N) = 1/3, as in Proposition 3.102(e)). For the bound on c_a in (ii),
⟨g_a|ψ⟩ = s_a and the edge formula give
Σ_{x∈N}c_x(3 + r̄_af_x) = 1. By Proposition 3.101(a), c_x|f_x|² = |φ_x|² ≤ 1 − 9c_x, so
Re c_x(3 + r̄_af_x) ≤ 3c_x + |r_a|√(c_x(1 − 9c_x)); with 9c_x = (1 − cos ξ)/2, 0 ≤ ξ ≤ π, this is
(1 − cos ξ + |r_a| sin ξ)/6 ≤ (1 + √(1 + |r_a|²))/6. Two terms give √(1 + |r_a|²) ≥ 2, i.e. u_a/c_a = |r_a|² ≥ 3, i.e.
c_a ≤ 1/12. Four events with u ≥ 1/4 would leave six rigid events in A, against Theorem 3.1; with (b), at most six of
the twenty numbers |N_X(a)| equal 2 and the others are at least 3.
(d) The column identity c_x(n_x − 3 − U_x) + (1 − U_x)|φ_x|² = χ_Xφ_xb̄_x (Proposition 3.86(d), as B_xΦ_x = φ_xb̄_x) has
n_x − 3 − U_x ≥ 1 − U_x > 0, so its left side is positive, its right side equals χ_X|φ_x||b_x|, and
(1 − U_x)|φ_x|² < χ_X|φ_x||b_x|. The middle inequality is n_x − 3 − U_x ≥ 1 − U_x. For the last claim sum
4c_xt² ≤ χ_X²|b_x|² and |φ_x|²t² < χ_X²|b_x|² over these events, with Σ_{x∈X}|b_x|² = ‖Π_Xx̂_2‖² = 1. If n_x ≤ 7,
at least three events of A are not in N_A(x), and A has at most two rigid events (Theorem 3.1), so
U_x = 1 − Σ_{a∉N_A(x)}u_a < 1.
(e) Proposition 3.101(g) for X^c gives ω_{X^c} ≤ g(t′) := t′ + 4ν_X(1 − ν_X − t′)/(1 − t′) with t′ = ν_{X^c} ∈ [0, 1 − ν_X].
As g′(t′) = 1 − 4ν_X²/(1 − t′)² ≤ 0 for ν_X ≥ 1/2, then ω_{X^c} ≤ g(0) = 4ν_X(1 − ν_X), and Theorem 3.103 gives
ω_{X^c} > 1/50. So ν_X(1 − ν_X) > 1/200 if ν_X ≥ 1/2, which gives the bound. ∎

(a) also follows from Proposition 3.82(a); (b) and (c) are the A-side analogues of Proposition 3.101(a), and the bound
on c_a in (ii) is sharp for the single-term inequality (c_x = 1/12 with φ_x on the boundary |φ_x|² = u_x). Checks:
`search/minimality_work/round7/eight3/check_sign.py` (on the genuine pairs of Proposition 3.117: 132 (seed 3) and 134
(seed 8) nested pairs N_X(a) ⊆ N_X(a′), all with |9s_as_a′ + λ̄_aλ_a′| ≤ 1.4·10⁻¹⁵ and u_a + u_a′ = 1 to 2.2·10⁻¹⁵ in
contexts A with eight rigid events, where the hypotheses of (b) fail; the identity of (c) to 1.4·10⁻¹⁴ (800 instances);
all 640 rigid instances with |N_X(a)| ≥ 4 and m(N_X(a)) = 1/3; the per-term bound of (ii) with largest excess −8.3·10⁻²;
the column identity on 1210 events to 2.8·10⁻¹⁵); the referee's
`search/minimality_work/round7/verify-eight3/ref_genuine8.py` (124 nested pairs, all with y_a†y_a′ = 0, u_a + u_a′ = 1
and eight rigid A-events; the identity of (c) to 2.2·10⁻¹⁴; 544 rigid instances with m(N) = 1/3 and |N| ≥ 4; the
column identity on 995 events to 7.3·10⁻¹⁵) and `ref_ineq8.py` (the inequality of (ii) on 2·10⁶ admissible samples,
smallest |r_a|² = 3.00002; the inequalities of (d) on 2.5·10⁵ random data satisfying the column identity; g(t′) ≤ g(0)
and the root of 4ν(1 − ν) = 1/50 on a grid). The cases |N_X(a)| ≤ 3 and n_x ≥ 4 with U_x < 1 do not occur in the test
realizations, so only their algebra is tested.

**Proposition 3.119 (eight planes: the overlap matrix of Y and Z, and a matching).** In this setting:
(a) Y_YZ = (⟨g_y|g_z⟩) (11 × 11) is invertible. Hence for every non-empty T ⊆ A,
    |∩_{a∈T}N_Y(a)| + |∪_{a∈T}N_Z(a)| ≤ 11, and likewise with Y and Z exchanged; in particular |N_Y(a)| + |N_Z(a)| ≤ 11.
(b) For X ∈ {Y, Z} and x ∈ X, |N_A(x)| + |N_{X^c}(x)| ≤ 11; and for every non-empty T ⊆ A, the set
    N_X(T) = ∪_{a∈T}N_X(a) has at least |T| + 1 elements unless b_x = 0 for all x ∈ N_X(T).
(c) There is a bijection π: Y → Z with ⟨g_y|g_{π(y)}⟩ ≠ 0 and N_A(y) ∩ N_A(π(y)) = ∅ for every y ∈ Y; so
    n_y + n_{π(y)} ≤ 10 and ⟨g_y|Π_A|g_{π(y)}⟩ = 0.
(d) Y_YZ + 2(⟨g_y|Π_A|g_z⟩) = 3(s_ys_z) + (⟨P_{Y_R}g_y|(1 + 2ll†)|P_{Z_R}g_z⟩), a matrix of rank at most 3.

*Proof.* (a) Cψ, the T_j and R reduce Π_Y and Π_Z, and S_Z = Cψ ⊕ (Z-lines of the T_j) ⊕ Z_R. Π_Y fixes ψ, maps the
Z-line of T_j onto the Y-line of T_j (overlap of modulus 1/2), and maps Z_R to Y_R by the matrix (⟨ŷ_i|ẑ_j⟩) =
[[0, τ_Z], [τ_Y, ⟨ŷ_2|ẑ_2⟩]] (Theorem 3.76(b)(3)), of determinant −τ_Yτ_Z ≠ 0. So Π_Y maps S_Z bijectively onto S_Y, and
Y_YZ, its matrix in the bases (g_z) and (g_y), is invertible. If y ∈ N_Y(a) for all a ∈ T and z ∈ N_Z(a) for some
a ∈ T, then y and z have the common neighbour a, so ⟨g_y|g_z⟩ = 0 by triangle-freeness. This is a zero block, and by
Frobenius–König an invertible n × n matrix has no zero p × q block with p + q > n.
(b) Y_{AX^c} has rank 10 (Proposition 3.86(c) for X^c), so its rows are independent; the rows a ∈ N_A(x) vanish on the
columns N_{X^c}(x) (triangle-freeness), so |N_A(x)| ≤ 11 − |N_{X^c}(x)|. The columns of Y_AX outside N_X(T) vanish on
the rows T, so they lie in C^{A∖T}; if there are more than 10 − |T| of them, a non-zero combination of them vanishes,
and as the kernel of Y_AX is C(b̄_x) (Proposition 3.86(c)), b vanishes on N_X(T).
(c) As det Y_YZ ≠ 0, some term of its Leibniz expansion is non-zero, i.e. there is a bijection π with
⟨g_y|g_{π(y)}⟩ ≠ 0 for all y. An edge y ~ z has no common A-neighbour (triangle-freeness), so
⟨g_y|Π_A|g_z⟩ = Σ_a⟨g_y|g_a⟩⟨g_a|g_z⟩ = 0 and n_y + n_z ≤ |A|.
(d) Decompose along Cψ, the T_j and R. ψ contributes s_ys_z(1 + 2) = 3s_ys_z. On T_j the Y- and Z-lines y_j, z_j and the
A-line u_j have pairwise overlaps −1/2, so ⟨y_j|(1 + 2Π_A)|z_j⟩ = −1/2 + 2/4 = 0. On R, Π_A = ll† (S_A ∩ R = Cl), and
P_Rg_y = P_{Y_R}g_y, P_Rg_z = P_{Z_R}g_z. The R-part is a bilinear form between the two-dimensional spaces Y_R and Z_R, of
rank at most 2. ∎

These are the first constraints on the pair (Y, Z) of the eight-plane case; they do not clash with the degree sum
of Proposition 3.118(c). Checks: `search/minimality_work/round7/eight3/check_synth.py` (Y_YZ invertible in all 18
synthetic eight-plane models, smallest singular value 4.1·10⁻³) and `check_yz.py` (12 synthetic models with random event
bases: the formula of (d) to 9.5·10⁻¹⁶; the fourth and fifth singular values of its left side about 2·10⁻¹⁵, the third
0.59); the referee's `search/minimality_work/round7/verify-eight3/ref_synth8.py` (60 models: smallest singular value of
Y_YZ at least 5.2·10⁻³, the tail block [[0, τ_Z], [τ_Y, ⟨ŷ_2|ẑ_2⟩]] and its determinant, the formula of (d) to 8.9·10⁻¹⁶
and its fourth singular value at most 9·10⁻¹⁶) and `ref_genuine8.py` (the first claim of (b) in the general form
|N_A(x)| + |N_{X^c}(x)| ≤ |X^c| on 749 events of genuine pairs, and the formula of (d) on genuine realizations of other
sizes to 2.2·10⁻¹⁵). Frobenius–König and the Leibniz expansion are combinatorial.

Numerically, the best point of the round-6 pair-level search for the matrices Y_AX = U_A†DU_X and 2G′ = U_A†D′U_X of
the proof of Proposition 3.117 with disjoint supports (real, |X| = 11, residual Σ_{a,x}|(Y_AX)_axG′_ax|² = 1.29·10⁻⁴) lies
at ν = 1, outside the range of Proposition 3.118(e), and its A–X support has two components, which
Proposition 3.82(a) allows only if dim(S_A ∩ S_X) = 2. It is not close to a solution of the derived identities: the
first component of (R) is 1.064 or 1.011 instead of 1, the bound |φ_x|² ≤ u_x of Proposition 3.101(a) fails by
2.4·10⁻², and its three events with |N_X(a)| = 2 have c_a = 0.0867 > 1/12, against Proposition 3.118(c)(ii)
(`search/minimality_work/round7/eight3/nearmiss.py`, `nm_inspect.py`, `nm_twoa.py`). With its support of 30 edges
frozen, a Levenberg–Marquardt refinement does not go below 2.58·10⁻³, still at ν = 1 (`fixsup.py`). At fixed ν < 1 the
best residuals are between 1.5·10⁻⁴ and 9.9·10⁻⁴, smallest at χ = 0 and as ν → 1 (`resid_map.py`, log
`resid_map.log`). The referee reproduced these numbers (re-running two of the seven points of the last scan).

**Open questions.** Rank one on a 10-event context of an open partition is not excluded, and the conjecture that it
never occurs is open. What remains is seven planes in all four partitions (smallest instance: dimension 19), where
(10,10,x) needs an event with at least four neighbours in another context (Corollary 3.85 for r = 1 and, with
computer assistance, Theorem 3.99 for r = 2), and the eight-plane case of (10,11,11) (Theorem 3.76(b),
Propositions 3.86, 3.101–3.104 and 3.117–3.119), which is excluded as soon as D_Y or D_Z is shown to be connected; by
Proposition 3.102(b) this can work only for a context X with ν_X > 1/2, and Theorem 3.103 gives ω_Y, ω_Z > 1/50 (so
ν_Y, ν_Z < 0.995 by Proposition 3.118(e)). It is conjectured that (10,10,x) has no seven common trine planes at all. A
counterexample has a pair (X, Y) with |X| = 10, ϑ_XY < 0.54 and γ_Y(X) > 0.4702 (Lemma 3.98(a), Proposition 3.108(e));
by the numerical remark after Proposition 3.110, bounds from D-edges and tail numbers alone cannot exclude it, as the
tails allow ϑ_XY = 0 with empty D-graphs, so event-level identities such as Propositions 3.109 and 3.110 are needed,
starting with an exact-trine pair. A numerical search (`search/minimality_work/round6/connect8/pair_probe.py`,
`pair_probe_cx.py`: 1475 real and 518 complex random starts) found no pair (A, X) with |A| = 10, |X| = 11 and positive
probabilities that carries the pair data of Proposition 3.101 (edge formula, (T2), orthonormal bases), while such pairs
with |X| = 12 are found; that no such pair exists is conjectured, and would exclude eight planes. The best point of
that search lies at ν = 1 and violates Proposition 3.118(c)(ii) (numerical remark after Proposition 3.119); for the
pair (Y, Z) only Proposition 3.119 is known. Rank two with n_t ∈ {5, 6} (Propositions 3.96(d)–(g) and 3.112) needs an
event with at least four neighbours in another context when the tilt is small (Theorem 3.113); it is conjectured that
it always does. The open window is 0.0028457 < ε < 0.18484 for n_t = 6 and 0.0014863 < ε < 0.18484 for n_t = 5, and
it is conjectured that the largest value of min(tr|Θ_AB|, tr|Θ_AC|, tr|Θ_BC|) over tails with the structure of
Proposition 3.112 does not increase with the tilt (numerically it is 0.5236 or 0.5269 at ε = 0 and decreases, e.g. to
0.5224 at ε = 0.01), which would close the window; a branch-and-bound on the bound of Proposition 3.112(h) is the
natural next step. For r ≥ 3 the tail numbers can all exceed 7/12 (numerically 0.6607), so the method needs
Proposition 3.90(a) with a constant above 0.661. The aligned case is open outside the boxes of
Theorem 3.81, except for the mixed profiles excluded in Theorem 3.88; mixed profiles are open in the case (11, 11) for
m = 3, …, 6 and in the case (10, 12) for m = 1, …, 6. The sector case q_A ∥ q_B of Theorem 3.77 contains every split of a
dimension-19 realization. It is also open whether every cross degree is at least 2 in dimension 19; Propositions 3.83,
3.92, 3.93, 3.100 and 3.114–3.116 give quantitative constraints, and an event a with N_B(a) = {b} remains possible only
with 1/132 < c_a ≤ 14/351, c_a/c_b > 7/100, 2 ≤ |N_A(b)| ≤ 6 and |N_C(b)| ≥ 2 by [Theorem 3.94a](19-small-probabilities.md)
and [Propositions 3.116a–b](20-single-neighbour.md). Theorem 3.94a also gives c > 1/400 in the ten-event contexts of (10,10,12).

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
