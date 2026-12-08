# The scalar-defect case (E² scalar)

Full proofs for [RESULTS.md](../RESULTS.md) §3.5.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Lemma 3.29, Theorem 3.30, Lemma 3.31, Lemma 3.32, Lemma 3.33.

**Computation files used** (paths cited in the proofs below):

* `search/e2scalar_endpoint.py`
* `search/e2scalar_lifted_sdp.py`
* `search/e2scalar_projectors.py`
* `search/e2scalar_support.py`
* `search/e2scalar_support_pilot.py`
* `search/e2scalar_support_pilot_results/`

---
**What this means for d_min = 20.**
* Every construction in the remaining class that we could build fails, and its support already fails rank-free.
  Theorem 1.6 puts every dimension-19 realization at exactly 30 events. So the strongest form of the question is
  whether any (10,10,10) support has ϑ(H̄) = 3; a negative answer would give both n_min ≥ 31 and d_min = 20. By
  SDP duality (a theorem of alternatives against the clique-cover dual 3I + J − 3·blockJ), ϑ(H̄) < 3 holds exactly
  when some real symmetric X, supported on same-context pairs and cross non-edges, is negative definite on
  {v : equal context sums}.
* Within dimension 19, Proposition 3.12 settles the structure of the aligned family. The remaining gap is:
  * aligned triples with non-uniform probabilities;
  * aligned triples with uniform probabilities, as soon as some event has a four-element neighbourhood;
  * all non-aligned triples, where E² does not commute with the projections.

  The E²-scalar sub-case is the natural next target. It has the exact weighted identity of Proposition 3.12(2), but the
  integrality that closed Proposition 3.23 is gone once the edge weights vary.

  A first handle on that sub-case is the diagonal of Y⁴ = (7/9)Y² + (2/9)(2J − Y), i.e. (Y⁴)_xx = (7/9)r_x + 4/9,
  where r_x is the squared norm of row x. Split the off-diagonal entries of row x of Y² into three groups:
  * the 9 other events of x's context, with sum 2 − r_x;
  * the 10 − d_l non-neighbours in context l, with sum 1 (the entries vanish on N_l(x));
  * the 10 − d_m non-neighbours in context m, with sum 1.

  Cauchy–Schwarz on each group gives, for every event,

      (7/9) r_x + 4/9 − r_x² ≥ 1/(10 − d_l) + 1/(10 − d_m) + (2 − r_x)²/9,

  with d_l, d_m the two neighbourhood sizes. Consequences:
  * a (3,3) event has r_x ≤ 0.763 and a (3,4) event r_x ≤ 0.705;
  * the saturated types (4,4) and (2,4) of Proposition 3.23 (r_x = 1/2 and 3/4) attain equality.

  Their two-step rows are therefore flat. For a (4,4) event, every non-neighbour in another context receives 2-path
  weight exactly 1/6, and every other event of its context exactly 1/6. Those counts alone are consistent;
  Theorem 3.30 below couples the three context pairs and excludes the (4,4) case by a tree-parity argument.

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
  21, 20, 19 and 18. These are only formal trace possibilities: Corollary 1.5 excludes 18, and Lemma 3.29 below
  excludes 20 and 21 by the projection algebra. Thus only dimension 19 can occur. Proposition 3.23's excluded
  unweighted case is Y = A/3. The weighted problem remains open, now subject also to Theorem 3.27 and Lemma 3.29.

**Lemma 3.29 (scalar-defect rigidity and a support obstruction, 13 Nov).** Suppose a GHZ realization in
contexts (10,10,10) has E² scalar on the reduced event span W=span{g_i}∩ψ⊥. Then its probabilities are 1/10,
its event span has dimension exactly 19, and every cross-context degree is **three or four**. In particular
neither saturated degree type (2,4) nor (4,2) can occur. No reality or support-symmetry assumption is needed.

*Proof.*
1. **Scalar defect forces nine two-dimensional blocks.** If E²=sI on W, Lemma 1.1 gives
   `s(1−c_i)=(1−9c_i)/4`. Summing over ten events yields s=1/36, and then c_i=1/10.
   Put A_k=Π_k−|ψ⟩⟨ψ|, J_k=2A_k−I on W and X=ΣJ_k=2E, so X²=I/9.
   The central-anticommutator argument of Proposition 3.12(1) uses no dimension assumption: each
   `{J_k,J_l}` commutes with all three generators. On each irreducible block these anticommutators are
   scalars, so the three generators form a representation of a Clifford algebra on at most three generators;
   its irreducible blocks have dimension one or two. A one-dimensional block would give X=±1 or ±3,
   contradicting X²=1/9. In a two-dimensional irreducible block no J_k can be scalar: its anticommutators
   would then force both other generators to be scalar too. Each J_k is therefore traceless and each A_k
   has rank one in that block. Since rank A_k=9, there are exactly nine blocks: dim W=18.
2. **Pair singular values are bounded.** In one block write a,b,c for the three squared pair cosines and
   τ for the triple product. Proposition 3.12 gives Re τ=−1/9. The three-line Gram determinant gives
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
   But each of a's two B-neighbours has at most four A-neighbours by Proposition 3.23, so together they can
   reach at most `2(4−1)=6` other A-events. This contradicts nine. Interchange the contexts to exclude
   every degree-two neighbourhood. ∎

The proof couples a matrix equality case to the actual zero pattern. Its final contradiction cannot be read
from singular values alone. It also closes the earlier degree-two/special-block possibility in the discussion
above. It does **not** say that uniform probabilities imply E² scalar, or exclude general uniform dimension 19.

**A smaller analytic target.** In the existing 8,854-class necessary degree-profile catalog, removing both
degree-two types leaves 476 classes. Theorem 3.27 excludes 66 of these because they contain a cubic pair,
leaving **410 necessary classes at this stage**. Theorem 3.30 below further reduces this to 55.
These counts describe profiles, not support graphs or realizable configurations. Every remaining event has type (3,3), (3,4), (4,3), or (4,4).

The next proof target is to couple these remaining zero patterns to Lemma 3.11's neighbourhood null vectors
and Proposition 3.12's simultaneous weighted identities. All neighbourhood submatrices must be singular in
transfer matrices arising from the **same three overlap matrices**. Treating their spectra or their singular
submatrices independently loses that compatibility. An exclusion of this subcase would still leave aligned
non-scalar and non-aligned dimension-19 configurations open.

`python search/e2scalar_endpoint.py` checks the exact polynomial factorisation, rational endpoint constants,
counting contradiction and the 476−66=410 profile reduction. The proof itself is analytic, not a numerical
search or an enumeration of those 410 families.

**Theorem 3.30 (no saturated event in the scalar-defect case, 13 Nov).** Under Lemma 3.29's hypothesis,
no event has degree type (4,4). Together with Lemma 3.29 this leaves only **(3,3), (3,4), and (4,3)**.
This is an analytic exclusion for arbitrary complex weights; its proof does not use Theorem 3.27's enumeration.

*Proof.* Work in positive-state phases, so every pair overlap matrix has row and column sums one.

1. **A degree-three pair row cannot attain squared norm 1/2.** Lemma 3.29 gives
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
   context are already excluded by Theorem 3.24's saturation consequences.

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
   and **every b∈S has degree four toward A**. By step 2 and Lemma 3.29, every b∈S has degree three toward C.
   The same partial-sum argument gives `Σ_{c∈T}Y_AC(a,c)=1/3` for every a≠x.

4. **The third context turns that tree into a parity contradiction.** Saturation of x gives
   `Σ_{b∈S}Y_BC(b,c)=2/3` for each c∈U (Lemma 3.26's outside-overlap identity). If c had only one S-neighbour,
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

**Lemma 3.31 (oriented transfer paths and neighbourhood antichains, 13 Nov).** In the scalar-defect case,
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

**Lemma 3.32 (global covering and reflected events, 13 Nov).** In the scalar-defect case, every two distinct
events in the same context share a neighbour. Pairs having neither an edge nor a common neighbour form a
matching between different contexts. Both endpoints of any such pair have degree type (3,3), and every
incident overlap at either endpoint equals 1/3 in positive-state phases.

*Proof.* Call a distinct pair u,v uncovered if it has neither an edge nor a common neighbour.

1. **Uncovered pairs form a matching.** Lemma 3.3 gives `⟨g_v,E g_u⟩=−3/20` for an uncovered pair.
   Since F has largest eigenvalue 5/3 on W and `‖E g_u‖²=1/40`,

       Σ_v |⟨g_v,E g_u⟩|² = ⟨E g_u,F E g_u⟩ ≤ (5/3)(1/40) = 1/24.

   Two uncovered partners would contribute `2(3/20)²=9/200>1/24`, so each vertex has at most one.
2. **An uncovered pair is an exact reflection, forcing flat edges.** Put R=6E on W; this is a Hermitian
   involution. With `w_u=g_u−ψ/√10`, we have `‖w_u‖²=‖w_v‖²=9/10` and
   `⟨w_v,Rw_u⟩=−9/10`. Cauchy equality therefore gives `Rw_u=−w_v`.
   If z is a neighbour of u, it is not a neighbour of v. Triangle-freeness and Lemma 3.3 give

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
matching. A degree-seven event has no uncovered partner. This is stronger than applying Corollary 3.4
separately to the three contexts: it uses the common frame operator and the scalar defect to couple them.
As a regression check, the same-context obstruction rejects all 275 saved theta-certified supports in the
cubic-pair archive under the scalar hypothesis. Those supports were already excluded; this is a check of
the new analytic screen, not an additional claim about the unrestricted uniform problem.

**The remaining scalar target now has 55 profiles.** Theorem 3.30 removes all saturated degree types. Write
`t_AB,t_AC,t_BC` for the numbers of degree-four vertices on either side of each pair; equality of edge totals
makes the two sides agree. The pair edge counts are `30+t_AB`, `30+t_AC`, `30+t_BC`. At each context the two
sets of degree-four vertices are disjoint, so every pairwise sum of the t's is at most ten. Theorem 3.27 makes
each t positive. Up to context permutation this is exactly

    1 ≤ t₁ ≤ t₂ ≤ t₃,     t₂+t₃ ≤ 10,

which has **55** solutions. All three pair supports are now irregular, with between 31 and 39 edges.
This sharpens the earlier 410-profile reduction; it is not an enumeration of support graphs. The full
scalar-defect problem remains open. The new target is to impose Lemmas 3.31–3.32 and the simultaneous weighted
transfer identities on these 55 profiles, rather than searching the already excluded saturated cases.

`python search/e2scalar_support.py` checks the endpoint arithmetic, local component balance, all sixteen
labelled contracted trees as a parity sanity check, the exact transfer norm bound, and the 55 profiles by two
independent descriptions. It also checks Lemma 3.32’s frame budget and component balance;
`--check-archive` replays its support screen on the 275 archived supports. These analytic proofs do not rely
on a bounded numerical search.

**Bounded feasibility probes.** `search/e2scalar_support_pilot.py` encodes a selected one of the 55 profiles
with triangle-freeness, the earlier necessary support constraints, and Lemma 3.31's directed paths. Three
30-second probes, at edge-excess triples (1,1,1), (3,3,3) and (5,5,5), all returned **UNKNOWN**: neither a
support model nor a refutation was found within the budget. The summaries and reconstructed CNF hashes
are in `search/e2scalar_support_pilot_results/`. These runs add no exclusions and do not test the full complex
weighted identities. Reproduce one with
`python search/e2scalar_support_pilot.py 1,1,1 /tmp/scalar-111 --seconds 30`.

A second round added Lemma 3.32's stronger covering constraints with `--scalar-cover` and used
60 seconds per profile; all three runs again returned UNKNOWN. Both rounds are archived explicitly as
inconclusive. These time limits are checked between bounded solver calls, so a call can slightly overrun
its nominal wall-time budget.

**Lemma 3.33 (scalar case: projectors linear in Y and Y², 15 Nov).** In the scalar-defect case put Z = Y². The
orthogonal projections onto the eigenspaces of Y for the eigenvalues −1, 1/3 and 2/3 (ranks 11, 9, 9) are

    P₋₁  = (9/20)(Z − Y) + I/10 − J/30,
    P₁/₃ = (3/2)I + (3/10)J − (3/4)Y − (9/4)Z,
    P₂/₃ = (6/5)Y + (9/5)Z − (3/5)I − (3/10)J.

P₋₁ projects onto the 11-dimensional space of linear relations among the event vectors. Write ρ_x = Σ_y |Y_xy|²
for the row norm of event x. Then:
* (a) **ρ_x ∈ [1/2, 4/5]** for every event, because the projector diagonals lie in [0, 1].
* (b) **Σ_y |Z_xy|² = (7/9)ρ_x + 4/9** for every event x (already derived in the discussion before Lemma 3.29). This is the diagonal of Y⁴ = (7/9)Y² + (2/9)(2J − Y).
  * The row of Z vanishes on the neighbours of x. Its sums are 1 over the non-neighbours in each other context and
    2 − ρ_x over the rest of x's own context.
  * Cauchy–Schwarz then gives ρ_x ≤ 0.763 for a (3,3) event and ρ_x ≤ 0.705 for a (3,4) event. The lower bounds
    are 2/3 and 7/12.
* (c) With flat weights (every overlap 1/3 on three neighbours), (b) is exactly Proposition 3.23's gap: the 2-path
  counts force Σ|Z_xy|² ≥ 44/81 against the required 42/81.
  * Weighted rows can close this gap, but only by deviating from flat. The total squared deviation is exactly
    Σ_{x,k} Σ_{y ∈ N_k(x)} |Y_xy − 1/d_k(x)|² = T/6, where T = t_AB + t_AC + t_BC ≤ 15.
  * So every scalar realization is close to flat, and the obstruction is quantitative rather than integral.
* (d) **Real realizations:** Y_AB⁻¹ = J − 9·Y_BC·Y_CA. Hence (Y_AB⁻¹)_ba = 1 on every A–B edge and on every pair
  with no path b–C–a. In the complex case the correction is controlled by the imaginary parts of the triple products,
  as in Lemma 3.31.

*Proof.* Y1 = 2·1, and Y has the eigenvalues 2/3, 1/3, −1 on 1^⊥ (Lemma 3.29). The displayed matrices take the
value 1 on their own eigenvalue and 0 on the other three, including y = 2 on 1, where J contributes 30. For (d),
every aligned block has triple product −1/9, so 1/s_j = −9 t_j r_j. ∎

`python search/e2scalar_projectors.py` checks the projector values exactly, the windows in (a)–(b) and the identity
in (d) on random aligned data.

**Computational status (15 Nov, bounded; no exclusions).**
* *Whole-graph SAT.* The branch's encoding with Lemmas 3.31–3.32 found neither a model nor a refutation in 30 minutes
  per profile on (1,1,1), (3,3,3) and (1,4,5) (CaDiCaL).
* *Pair catalogue.* The rectangle method of Theorem 3.27 would fix the A–B support. But genbg counts 122,443,
  3,319,312, 33,805,296 and 156,556,459 bipartite 10+10 graphs with degrees 3–4 and 30 + t edges for t = 1, 2, 3, 4,
  before twin and antichain filtering. That is out of reach as stated.
* *Lifted SDP.* A per-support test using Z ⪰ Y², the projectors of Lemma 3.33 as linear matrix inequalities and (b)
  in convex form is implemented (`search/e2scalar_lifted_sdp.py`). It cannot be evaluated meaningfully until
  candidate supports exist, because every 30-event support found so far already fails the plain theta test.

Closing the scalar case therefore needs one of two things. Either a quantitative version of (c), showing that a
deviation of total T/6 cannot close the 2-path gap at every vertex at once, or a much smaller support catalogue.
