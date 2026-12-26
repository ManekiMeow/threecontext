# An analytic proof of Theorem 3.48s

**Claim.** Every positive (10,10,10) realization over ℝ or ℂ in
any dimension satisfies Q<81/4. At equality the event of largest
probability would have at least three partners missing on one side
or the other, whose combined weight exceeds the available budget.

Use [note 111, §§1–2](111-upper-endpoint.md) only through its
matrix identities (3). No low-event theorem, maximality or
optimization certificate is needed. Suppose Q=81/4. For a row i in
context A use the local matrices H,J,L,M there. In particular

    δ=1−9p=H_ii,    j=J_ii,    l=L_ii,    0≤j≤δ,    l²=5j(δ−j).

The sign of l changes on exchanging the other two contexts B,C.
The identities we need are

    q = M_ii = 1/3−δ/12+(j+l)/2,
    K = (M²)_ii = 5q/8+(−8+5δ+30j)/192,
    z = ‖Π_B Π_C g_i‖² = 3p/2+(2δ−5j−l)/32.                         (1)

Here z corresponds to the *opposite order* from u in (3) of note 111.

## A floor on the weighted deficit

Write e=min δ over all thirty events. By [Corollary 3.2](03-dimension-19.md)
and ∑δ=1 per context we have 0<e≤1/10. For an event in A let d,m be
its number and total probability of B-neighbours. By Cauchy,

    mq≥p,        (1−m)z≥p.

Indeed Π_B g_i and Π_B Π_C g_i have inner product √p with ψ, and by
triangle freedom are supported respectively on neighbours and non-neighbours.
We have 2δ−5j−l≤9δ/4 since

    (δ/4+5j)²−l²=(δ−20j)²/16+5j²≥0.

Thus (1) gives

    ξ=9m−3 ≤ 6−9p/z ≤ F(δ)=162δ/(64−37δ).                       (2)

If d≥4 then ξ≥6e, since at most six non-neighbours each have
9p≤1−e. Similarly d≥5 gives ξ≥1+5e. In particular

    d≥4   ⇒   δ≥64e/(27+37e)>2e.                                (3)

Define w=δ+4j/5. Its sum per context is 6/5. We claim

    w≥5e/3   on every row.                                       (4)

Otherwise δ<5e/3≤1/6 and j<5δ/6. On the side with l≤0, the
exact l² identity gives j+l≤0, hence q≤1/3−δ/12. By (3) and mq≥p
we have d=3, since d≤2 would require q≥(1−δ)/(2(1−e))>1/3.
Then q≥(1−δ)/(3(1−e)), so δ≥4e/(3+e)>5e/4. The three
neighbours' deficits sum to

    3−9m ≤ 9δ/(4−δ) < 4e.

By (3) each therefore has reverse degree at most three. At most six
other A events share a B-neighbour with this row. Since M fixes
the state, Cauchy on the off-diagonal row yields

    (1−δ)/(1−e) · (1−q)² ≤ 6(K−q²).

The left side is at least (25/27)·(4/9)>6·(13/192). But
5δ+30j=(75w−65δ)/2 < (175/8)e < 9/4, so (1) gives

    K−q² ≤ 5q/8−q²−23/768 ≤ 13/192.

This proves (4). In particular summation gives e≤9/125.

## Partners of a minimum-deficit event

Choose i in A with deficit e. It has exactly three neighbours on each
side by (3), since d≤2 requires q≥1/2, but (1) gives q≤1/3+e
using j≤e and |l|≤√5 e/2.
Write λ=|l_i|. Call the side with l_i=−λ first and the other second.
On either side put β equal to the sum of its three neighbours'
deficits. Then β≤3−(1−e)/q. In particular

    β₁ ≤ b=27e/(4+5e),     q₂ ≤ 1/3+5e/12+λ/2.                 (5)

Call an A partner k≠i missing on a side if it shares no neighbour
with i on that side. Then M_ik=0. Use the same weight as in (4),
W=H+4J/5. Put D₀=(J+L)/2 and write W⁺ for diag(4/3,20/9)
on the residual plane extended by zero. By direct multiplication,

    144 D₀ W⁺ D₀ = 25H+40J+20L.

By Cauchy and M_ik=0,

    (1−e)(1−δ_k)=144|(D₀)_ik|² ≤ (25e+40j_i+20l_i)w_k
                                ≤ (65e+20l_i)w_k.

As w_k≥δ_k this gives

    w_k ≥ (1−e)/(1+64e+20l_i).                                 (6)

No partner can be missing on both sides. Otherwise adding the
two zero entries gives j_i j_k=(1−e)(1−δ_k)/36. Yet j_i≤e and
the squared norm of the residual part gives

    4j_k+4(δ_k−j_k)/3 ≤ 1−p_k,    hence j_k≤(1−δ_k)/3,

contradicting e≤9/125<1/13.

### At least two partners are missing on the first side

Write k_v, ξ_v for the reverse degree and corresponding ξ for each
of the three neighbours v. Each δ_v≤b−2e<31/100, so F(δ_v)<1
and k_v≤4. Not all three k_v are four by (3), since
3·64e/(27+37e)>b.

If at least eight distinct partners occur, ∑(k_v−1)≥8 forces
4,4,3 and eight distinct partners. Thus ∑ξ_v≥1−e, since the
three neighbour lists contain i three times and all its partners
but one once, and the omitted event has 9p≤1−e. For the two
degree-four neighbours we have δ_v≤b−3e<1/4 by (3), hence
ξ_v≤F(δ_v)<3δ_v. The third has ξ_v≤−3e. This gives

    1−e ≤ ∑ ξ_v < 3(b−2e) < 1−e,

where b−2e and b−3e increase up to e=9/125.

### At least one partner is missing on the second side

Two missing partners on the first side give by (4) and (6)

    (6/5−40e/3)(1+64e−20λ) ≥ 2(1−e).

If β₂≥1/2 then q₂≥2(1−e)/5, so λ≥(4−49e)/30 by (5).
Substitution gives 11600e²−1262e+36≤0, impossible by negative
discriminant. Hence β₂<1/2.

If all nine partners occur then ∑ξ_v≥2−2e, counting i three times
and every partner at least once. Yet F is increasing, convex and
F(0)=0, so

    ∑ ξ_v ≤ ∑ F(δ_v) ≤ F(β₂) < F(1/2)=162/91 < 2−2e.

## Contradiction

Choose two missing partners on the first side and one on the second.
They are distinct. By convexity of the reciprocal in (6), and (4)
on the remaining seven rows,

    6/5 ≥ 3(1−e)/(1+64e) + 35e/3.

Equivalently 11200e²−1022e+27≤0, again impossible by negative
discriminant. Thus Q=81/4 is excluded. ∎

The optional [checker](../search/degree30/check_weighted.py) verifies
the scalar comparisons and the two-dimensional matrix product by
rational arithmetic. Run it from the root with
`python -S search/degree30/check_weighted.py`.
