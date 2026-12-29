# A quantitative exclusion of nearly exact pairs

All statements concern positive (10,10,10) realizations over ℝ or ℂ in
**any dimension**. Work on the span of the events. Let P_X be the
reduced projection of a context X, Π_X its full projection, and
E=∑P_X−(3/2)I on the state complement, extended by zero on the state.
Put L_XY=‖P_X E P_Y‖²_F for two different contexts.

**Theorem 3.48o.** Every pair satisfies

    L_XY > 1/1000.                                                         (1)

This improves the exclusion of exact pairs in
[Lemma 3.65](13-pair-reduction.md) for this partition. It does not
use the frame spectral bounds. It also gives an explicit separation
from the ordered angle budget 11/8 as shown in §4.

## 1. Two costs charged to the same pair

Fix X,Y and put L=L_XY=L_YX. Write g_i for unit event vectors with
⟨ψ,g_i⟩=√p_i and δ_i=1−9p_i. By Lemma 1.1 and
[Theorem 3.94a](19-small-probabilities.md), the deficits are nonnegative,
sum to one per context and p_i>1/132. For x in X put

    m_x = ∑_{y∈N_Y(x)} p_y,    Δ_x = ∑_{y∈N_Y(x)} δ_y,
    r_x = |3−d_Y(x)+Δ_x| = 3 |1−3m_x|.

Use analogous definitions for y in Y. Then

    9L ≥ ∑_{x∈X} p_x r_x²,       9L ≥ ∑_{y∈Y} p_y r_y².                 (2)

Indeed on an edge xy the [entry formula](06-near-rigidity.md) gives
2⟨g_x,E g_y⟩=⟨g_x,g_y⟩−3√(p_x p_y). Sum with weights √p_y over
N_Y(x) to obtain √p_x(1−3m_x). The sum over its complement is
the negative of this since Eψ=0. Thus the squared norm of the
x-row of P_X E P_Y is at least p_x(1−3m_x)²/(4m_x(1−m_x)) by
Cauchy–Schwarz. This implies (2). Both neighbourhood and complement
have positive mass since the first weighted overlap sum is √p_x
and x has a nonempty neighbourhood in the third context, whose
vectors are orthogonal to its Y-neighbours by triangle-freeness.

Now let F be any family of **unordered** pairs i,j in X without a
common Y-neighbour. A second bound is

    √(32L) ≥ (1/3) √(∑_F (1−δ_i)(1−δ_j)) − √(∑_F δ_i δ_j).             (3)

To prove this, put B=Π_X(Π_Y E+EΠ_Y)Π_X, so ‖B‖_F≤2√L.
The compressed identity at the end of [note 13](13-pair-reduction.md) gives

    B = Π_X E² Π_X + Π_X Π_Y Π_X − Π_X/4 − (3/4)ψψ†.

It also follows by expanding E, using Π_X²=Π_X and Π_Xψ=ψ.
On F we have 4B_ij=4⟨Eg_i,Eg_j⟩−3√(p_i p_j).
The first term has magnitude at most √(δ_iδ_j) by Lemma 1.1.
Apply the triangle inequality to the entries indexed by F. Each
off-diagonal contribution occurs twice in the full squared norm,
giving (3).

## 2. A large individual deficit

Suppose L≤1/1000. First assume that one side, say X, contains x₀
with δ_{x₀}≥0.62. Call the nine others ordinary and let β≤0.38 be
their total deficit. If y in Y sees k ordinary events then

    r_y = |3−k + Δ_y^ord − β 1_{x₀∼y}|,

where Δ_y^ord≤β counts only ordinary contacts. Thus k≥5 would cost
r_y≥1.62, impossible by (2) and p_y>1/132. Two rows with k=4
would both cost r_y≥0.62 and have combined probability at least
1/9, also impossible. The ten Y events therefore cover at most
9·3+6=33 of the 36 ordinary pairs.

Use three missing pairs for F in (3). Every product (1−δ_i)(1−δ_j)
is at least 1−β and ∑_F δ_iδ_j≤β²/2. Hence

    √(32/1000) ≥ √(0.62/3) − 0.38/√2,

which is false.

## 3. Spread deficits force a common pattern

Now all deficits on the two sides are below 0.62. Since their sum
is one, on either side convexity gives

    ∑ 1/p_i ≤ 9(8+1/0.38+1/0.62) < 111.

Indeed the extremal capped distribution of deficits is 0.62,0.38,
then eight zeros. From (2) and Cauchy–Schwarz,

    ∑_{x∈X} r_x < 1,           ∑_{y∈Y} r_y < 1.

Consequently all degrees on both sides are three or four. Let H_Y
be the set of y with degree four towards X. Counting disagreements
between two subsets of Y gives

    ∑_{y∈Y} r_y = ∑_{x∈X} δ_x |N_Y(x) △ H_Y| < 1.

Some x₀ therefore sees exactly H_Y, and symmetrically some y₀ sees
exactly H_X. Each choice is unique by
[Proposition 3.14](04-support-structure.md), since equal neighbourhoods
in either direction forbid a three-edge path between same-context
events. Removing the distinguished event from each side leaves
nine ordinary events on each side. Every event, including x₀,y₀,
has exactly three ordinary neighbours.

Put β=1−δ_{x₀}. For all ordinary x the disagreement count is
at least two, with at most one exception where it equals one. Indeed
the ordinary parts of the two neighbourhoods have equal size three.
If they coincide only the bit at y₀ can differ, and two such
exceptions would have identical full neighbourhoods. Hence β<0.81
by 2β−0.62<1. Moreover if β>0.75 the exceptional event must have
deficit greater than 2β−1>0.5.

Take all missing ordinary pairs in X for F and put Z=∑_F δ_iδ_j.
We have

    ∑_F (1−δ_i)(1−δ_j) ≥ 6−2β+Z.

In fact the weights 1−δ_i−δ_j are nonnegative and total 36−8β
over all ordinary pairs. Counting covered pairs with multiplicity
through the ten Y events costs 30−2∑_{i ordinary} d_Y(i) δ_i
since each sees a triple, hence at most 30−6β. This proves the claim.

The right side of (3) is now at least √(6−2β+Z)/3−√Z, decreasing
in β and Z. For β≤0.75 use Z≤0.75²/2. For β>0.75 use β<0.81
and Z≤(0.81²−0.5²)/2 by omitting the square of the exceptional
deficit. In both cases this lower bound exceeds 0.19, whereas
√(32/1000)<0.18. This proves (1). ∎

## 4. A quantitative angle gap in every dimension

Use the notation of the [all-dimensions proof](101-angle-all.md) of the angle bound.

**Corollary 3.48p.** Every positive (10,10,10) realization satisfies

    D < 11/8 − 1/50000.                                                   (4)

Here the sum is still over the six ordered pairs. The small explicit
improvement comes from the graph condition (1). In contrast, the
trace constraints alone admit equality at 11/8.

*Proof.* Suppose 0≤ε=11/8−D≤1/50000 and write b=16ε≤0.00032.
Put S=2E on W. Use the same marking of the q smallest eigenvalues
in dimension 19+q, and let e=∑_{marked}(3+s). If q=0 the marked
quantities are zero. Define

    φ(s) = (1/8+11s/216)s²(1−s²)²,
    M = ∑_{i,s,t unmarked} |[S,A_i]_{st}|²,     A_i=2P_i−I,

with eigenbasis positions counted separately.

We record the slack in (10) and (11) of the all-dimensions proof,
or (4) and the two scalar checks of the [dimension-19 proof](100-angle-sharp.md) when q=0.
There is no nondeep marked position, since each would cost at least
ten. A deep marked position s=−x costs at least 2(3−x). Indeed the
three minimum coefficients in the check of (11) all exceed six,
so the surplus is at least 6r/(3+x)=2(3−x), in that proof's notation.
All terms on pairs of unmarked positions remain uncharged. Consequently

    b ≥ 2e + ∑_{unmarked} φ(s) + ∑_{s,t unmarked} μ_{st} B(z,d),          (5)

where μ_{st}=∑_i |[S,A_i]_{st}|², z=(s+t)/2, d=(s−t)/2 and B is the
scalar remainder **before** its constant lower bound is subtracted,

    8640 B(z,d) = 3848z³+6552z²+5344z+3141+(2200z+1080)d².

All three terms of (5) are nonnegative.

For unmarked positions s≥−3/2, so ∑ s²(1−s²)² ≤ (144/7)b < 0.0066.
Thus each such s is within 0.09 of −1, 0 or 1. Its squared distance to
the nearest of the three is at most 2s²(1−s²)², so the sum of those
distances over the eighteen positions is below √(36·0.0066)<0.49.
Their eigenvalues sum to −e with e≤0.00016. It follows that the
numbers near −1 and 1 are equal. There is one of each. Indeed two
pairs already exceed the total budget ∑s²(3+s)=6, whereas with none
the total would be at most 18·0.09²·3.09+9e<6.

Let u,v be the respective unit eigenvectors near 1,−1 and let F₀
denote the part of S on the other sixteen unmarked positions. At
nonzero weights on unmarked pairs z≥−0.59. Both endpoint cubics
for 8640 B in the original scalar check are increasing and exceed
0.15·8640 at −0.59. Also φ(s)≥(7/60)s² on |s|≤0.09. Hence

    b ≥ 2e + (7/60) ‖F₀‖²_F + 0.15 M.                                    (6)

Choose a context X with p=‖P_X u‖²≤0.69. Among the two others
choose Y with r=‖P_Y v‖²≤0.69. This is possible since the sums of
these squared norms over all contexts are at most 2.045 and 1.045,
respectively. The spectral gaps from either selected eigenvalue to
the remaining unmarked ones are at least 0.82. Projection idempotence
therefore gives

    p(1−p)+r(1−r) ≤ M/(8·0.82²)+e/2 < 0.0004.

Indeed p(1−p) is the sum of squared off-diagonal entries in the u
row of P_X. Each unmarked summand appears in M in both orientations,
multiplied by four times a squared spectral gap. The v row is taken
in a different projection. The total squared column norm on all
marked positions over all three projections is e/2. For the last
inequality use (6), noting 1/(8·0.82²·0.15)>1/4.

Thus both p and r are below 0.005, and
p+r ≤ 1.01(M/(8·0.82²)+e/2). On the marked subspace the operator
norm of S is at most three. The two compressed marked factors of
P_X and P_Y have squared Frobenius norms summing to at most e/2.
Splitting S into the two selected directions, F₀ and the marked
part gives

    2√L_XY = ‖P_X S P_Y‖_F
      ≤ 1.09√(2(p+r)) + ‖F₀‖_F + 3e/4
      ≤ √(12b) + 3b/8
      < 2√(1/1000).

The second line uses Cauchy–Schwarz and (6), since
60/7 + 2·1.09²·1.01/(8·0.82²·0.15) < 12. This contradicts (1). ∎

The short rational checks in
[`audit_pair_gap.py`](../search/degree30/audit_pair_gap.py)
verify the numerical comparisons in the proof. In particular (4)
gives the slightly smaller target C+L ≥ 1+Q/2−1/50000 in
[note 102](102-coupled-angles.md).
