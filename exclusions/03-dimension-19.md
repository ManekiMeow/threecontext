# Geometry of dimension 19: shapes, the tail, isoclinic pairs

> **Historical scope.** The status statements below predate [Theorem 1.16 and Corollary 1.17](14-ten-ten-ten.md). The current bounds are $31\le n_{\min}\le33$ and $d_{\min}=20$.

Full proofs for [RESULTS.md](../RESULTS.md) §3.1 and §3.2.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Corollary 3.2, Lemma 3.5, Proposition 3.6, Theorem 3.7, Theorem 3.8, Theorem 3.9, Theorem 3.10.

**Computation files used** (paths cited in the proofs below):

* `search/event30_isoclinic_probability.py`
* `search/event30_isoclinic_uniform.py`
* `search/projection_d19.py`

---
## Towards d_min = 20: the dimension-19 case (former §2.2)

By Theorem 1.6, a realization in dimension 19 has n = 30 positive events in contexts (10,10,10), and Lemma 1.4 holds
with slack exactly 1. This subsection classifies the remaining projection shapes. Section 2.3 now excludes the
rotated-tail shape and all pairwise-isoclinic triples in the generic shape; **H33's dimension minimality remains
open**. Notation:
* rigid: c_x = 1/9, as in Theorem 3.1;
* the deficit is 1/9 − c_x, and it sums to 1/9 over a 10-event context;
* f_Y(x) = Σ_{y ∈ N_Y(x)} c_y is the neighbourhood weight of x in context Y.

**Corollary 3.2 (no rigid events below 32, and in (10,10,12)).** In contexts (10,10,10), (10,10,11) or (10,10,12), no
event is rigid. In (10,11,11) only the 10-event context can contain one.

*Proof.*
1. Let x be rigid and let Y be a 10-event context other than its own. Step 1 of Theorem 3.1 gives f_Y(x) = 1/3.
2. The deficits of Y are ≥ 0 and sum to 1/9. A subset of k events of weight 1/3 has deficit (k − 3)/9. So N_Y(x)
   consists either of three rigid events, or of four events that contain every non-rigid event of Y. In the second
   case six rigid events remain outside it.
3. Either way Y contains ≥ 3 rigid events. Theorem 3.1 then gives ≥ 12 events in each other context.
4. Choose Y so that this fails:
   * in (10,10,10), (10,10,11) and (10,10,12), let Y be a 10-event context that does not contain x; the remaining
     10-event context has fewer than 12 events;
   * in (10,11,11) with x in an 11-event context, let Y be the 10-event context; the 11-event contexts have fewer
     than 12. ∎

So the "concentrated" alternative left by Theorem 3.1 (see [01](01-basic-bounds.md)) is gone except in the 10-event context of (10,11,11).

**Lemma 3.5 (two shapes in dimension 19).** Let W = ψ^⊥ (dimension 18) and A_k = Π_k − |ψ⟩⟨ψ| (rank 9). Exactly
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

**Proposition 3.6 (dimension 19).**
1. No event is rigid (Corollary 3.2).
2. No neighbourhood weight equals 1/3: f_Y(x) ≠ 1/3 for every event x and every other context Y. Indeed f_Y(x) = 1/3
   with every event of Y non-rigid would need |N_Y(x)| = 4 and N_Y(x) ⊇ Y, by step 2 above.
3. In shape (i), every event has a nonzero component along its context's tail line, since ||E g_x||² = (9/4)(1/9 −
   c_x) > 0 and E = 0 on T. Moreover, after relabelling ℓ_2 ⊥ ℓ_3 and ℓ_1 = cos φ ℓ_2 + e^{iχ} sin φ ℓ_3 with
   **0 < φ < π/2**:
   * If φ ∈ {0, π/2}, or the tail is (1,1) ⊕ (0,0), then E has no matrix element between the tails of some pair of
     contexts. That pair then has the exact edge formula ⟨g_x|g_y⟩ = 3√(c_x c_y) of Theorem 1.6, so f = 1/3, which
     contradicts part 2. (This is the d = 19 analogue of Theorem 1.6's pair sectors.)
   * For 0 < φ < π/2, with tail amplitudes β_b = ⟨ℓ_2|g_b⟩, γ_c = ⟨ℓ_3|g_c⟩, a_a = ⟨ℓ_1|g_a⟩ (|·|² = 9(1/9 − c)) and
     Γ = Σ over the neighbourhood of |tail amplitude|², one gets exactly:
     * f_C(b) = 1/3 + sin²2φ |β_b|² Γ_C(b)/(9c_b) > 1/3;
     * f_B(a) = 1/3 − cos²φ |a_a|² (1 − Γ_B(a))/(9c_a) < 1/3, and similarly for A–C.
     
     The proof uses the vectors ℓ_2 = Σ_b β̄_b g_b ⊥ S_3, ℓ_3 = Σ_c γ̄_c g_c ⊥ S_2, Π_1ℓ_2 = cos φ ℓ_1, and the edge
     formula ⟨g_x|g_y⟩ = 3√(c_xc_y) + 2⟨g_x|E|g_y⟩ with E|_L = |ℓ_1⟩⟨ℓ_1| − 1/2.

**What is left for d_min = 20.**
* Shape (i), including every rotated tail line, is now excluded by Theorem 3.7 below.
* Shape (ii) remains, but its three pairs cannot all be isoclinic (Theorem 3.8). At least one pair of reduced
  context spaces must have unequal principal angles.
* If all thirty probabilities are 1/10, every pair must have unequal principal angles: Theorem 3.9 excludes even
  one isoclinic reduced pair. Nonuniform realizations with one or two isoclinic pairs remain open.

Every remaining event has probability strictly below 1/9. Shape (ii) is not empty at the level of projections.
For example, in each of nine blocks take three real lines:
* β at angle 0 and γ at arccos(1/3), so ⟨β|γ⟩ = 1/3;
* α ∥ β − γ, so ⟨α|β⟩ = −⟨α|γ⟩ = 1/√3.

This gives ranks (9, 9, 9), tr(A_1A_2A_3) = −1, slack exactly 1, E = ±1/6, and every event probability 1/10. It is
consistent with Lemmas 1.1 and 1.4 and with the per-event identity ⟨w_x|A_lA_m|w_x⟩ = −c_x. It is nevertheless
**not** a GHZ realization: Theorem 3.8 uses the pointwise triangle-free condition to show that two of its support
degrees would have to equal 5/2. Thus this convenient projection model cannot supply the missing construction.

Checks: `search/projection_d19.py` (H33's equality structure; both shapes at the projection level; adversarial test of
Lemma 1.4).

**Event minimality is further away.** n = 30, 31, 32 must be excluded in every dimension with 2d − 7 ≥ n. The slack
of Lemma 1.4 is 2d − 7 − n, so it grows with d (up to 19 at n = 30, d = 28). The projection method controls only
small slack. n_min = 33 needs a combinatorial argument or an exhaustive search over the partitions (10,10,10) to
(10,11,11), with Corollary 3.2 and Proposition 3.6 as pruning rules.

**A direct numerical search does not help yet.** L-BFGS minimised Σ|⟨a|b⟩⟨b|c⟩⟨c|a⟩|² over three orthonormal contexts
containing ψ. Even in dimension 20 with sizes (9, 12, 12) it did not find H33 (14 starts, best 1.1·10⁻⁴), so its
silence in dimension 19 carries no information.

## Pointwise support obstructions for (10,10,10) (former §2.3)

These results use the zeros of individual overlaps, beyond the trace constraints of Sections 2.1–2.2.
Theorems 3.7–3.8 apply to complex realizations and allow arbitrary orthonormal event bases inside the context spans.
They do not assume those bases respect the two-dimensional projection blocks.

**Theorem 3.7 (the rotated-tail shape is impossible).** No dimension-19 realization has shape (i) of Lemma 3.5.

*Proof.* Proposition 3.6 already excludes the tail endpoints. In the remaining case choose tail phases so that
`ℓ_A = u ℓ_B + v ℓ_C`, with u,v > 0, u²+v² = 1 and ℓ_B ⊥ ℓ_C. Exchange B,C if necessary so u² ≥ 1/2.
Let `p_X,i = √c_i` and `q_X,i = ⟨g_i|ℓ_X⟩` for each context X. They are orthogonal unit vectors. Moreover
`|q_X,i|² = 1 − 9c_i > 0`, by Lemma 1.1 and Corollary 3.2. For the overlap matrix `Y_ab = ⟨g_a|g_b⟩`:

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

**Theorem 3.8 (pairwise-isoclinic context spans are impossible).** In dimension 19, the three reduced spaces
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
   Lemma 1.1 now gives `(1−c_i)/36 = (1−9c_i)/4`, forcing every c_i = 1/10.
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


**Theorem 3.9 (no isoclinic pair with uniform probabilities in dimension 19).** If every event has probability
1/10 in a dimension-19 three-context GHZ realization, none of its three pairs of reduced context spaces is
isoclinic. This strengthens Theorem 3.8 under the additional uniform-probability assumption. It does not exclude
nonuniform realizations with one or two isoclinic pairs.

*Proof:* use the actual nonzero-overlap support throughout, deleting allowed zero-overlap edges if necessary.
Suppose A–B is isoclinic with principal cosine u. The nine negative eigenvalues of `Re(P_A P_B)` are
`(u²−u)/2`; the triple trace −1 therefore gives `1/3 ≤ u ≤ 2/3`. At either endpoint the third reduced space
must be exactly the negative eigenspace, making all three pairs isoclinic, contrary to Theorem 3.8. Thus the
inequalities are strict. This angle restriction itself does not require uniform probabilities.

1. Under uniform probabilities the overlap matrix X has every row and column sum one, and
   `XX†=X†X=u²I+(1−u²)J/10`. Proposition 3.23 allows only cross-degree types (2,4), (3,3), (3,4), (4,2), (4,3),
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


**Theorem 3.10 (probabilities and concentration for one isoclinic pair).** Suppose a thirty-event GHZ
realization has an isoclinic reduced A–B pair with principal cosine u. In any ambient dimension, put
`t=u(1−u)` and `q=t/(2+t)`. Then

    1/3 < u < 2/3,       1−9q < c ≤ q

for every probability c in the opposite context C. The upper bound is strict when u=1/2 by Corollary 3.2.
No uniformity or real-overlap assumption is made. For example, u=3/5 requires `1/28<c≤3/28`.

*Proof:* for the full context projections, `T=(E_AE_B+E_BE_A)/2` has eigenvalue 1 on ψ, eigenvalues
`λ₋=−t/2` and `λ₊=u(1+u)/2`, each ninefold, and zero on the complement of the A–B span. The cases u=0,1
are immediately impossible by triangle-free neighborhood orthogonality. For 0<u<1 that same orthogonality
gives `⟨g_c,Tg_c⟩=0`, hence `0≥c−t(1−c)/2`, proving c≤q. Equality confines the reduced event vector to
the negative eigenspace Q₋. Summing the ten bounds gives 1/3≤u≤2/3. At either endpoint C is uniform and
its entire reduced space equals Q₋, whose cosines with both other spaces are `√((1−u)/2)`. The whole
realization then lies in dimension 19 with three isoclinic pairs, contrary to Theorem 3.8.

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

**Edges of an isoclinic pair.** The overlap matrix X of the pair satisfies XX† = u²I + (1 − u²)pp†, with p = (√c_a).
So for a ≠ a′, Σ_b X_ab X̄_a′b = (1 − u²)√(c_a c_a′) > 0: every two A-events share a B-neighbour, and likewise with A
and B exchanged (the disjoint-support graph of Theorem 3.7 is empty). Counting pairs gives Σ_b C(k_b, 2) ≥ 45, so the
pair has at least 35 edges (average degree ≥ 3.5; 35 needs five degrees 4 and five degrees 3). About half of its
neighbourhoods are therefore heavy (weight > 1/3). Theorem 3.8 needs all three pairs isoclinic; this holds pair by pair.
