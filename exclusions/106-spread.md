# The spread of each pair of principal cosines

**Theorem 3.48l.** Write T=Q−39/2 for the corrected second moment
of E on the state complement. For each of the three pairs, list its
nine reduced principal cosines κ₁≤…≤κ₉ and put

    q = ∑(κ_j−1/2)²,        r = κ₉−κ₁.

For a positive (10,10,10) realization in any dimension, real or complex,

    q ≤ 1/4,        T−1/2 ≤ r(T−2q).

In dimension 19 the stronger statements below hold.

    |T−1/2| ≤ r (T−2q) ≤ √(2q) (T−2q).                                 (1)

In particular, one isoclinic pair forces T=1/2. Every pair satisfies

    ∑_{j=2}^8 (κ_j−1/2)² + (κ₁+κ₉−1)²/2
        ≤ T/2 − (3/2^(5/3)) |T−1/2|^(2/3).                             (2)

The common range of T sharpens to

    3−3√3/2 ≤ T ≤ 3/4.                                                   (3)

At either endpoint of (3) **each** pair has seven cosines equal to
1/2 and the other two equal to 1/2 ± √(T/12). The seven trine planes
are shared by all three contexts.

*Proof.* Write L=P_B+P_C−I on W and P=P_A for the third context.
In principal bases L=diag(K,−K) where K=diag(κ_j). All κ_j are in (0,1)
by [Lemma 3.5 and Theorem 3.7](03-dimension-19.md). Write a_j for
the diagonal of P on the positive half of L, b_j for the diagonal of
I−P on the negative half. The two sums are equal since rank P=9.
Expanding E=L+P−I/2 gives

    T−2q = 2∑ κ_j(a_j+b_j),
    tr E³ = 3∑ κ_j²(a_j−b_j).

The trace identity gives tr E³=(3/2)(1/2−T). Couple a and b by any
nonnegative matrix c_{ij} with these row and column sums. Thus

    T−2q = 2∑ c_{ij}(κ_i+κ_j),
    T−1/2 = 2∑ c_{ij}(κ_i+κ_j)(κ_j−κ_i).

This proves (1), including r²≤2q. The left side of (2) is q−r²/2.
If T≠1/2 put h=T−2q>0. Then q−r²/2 is bounded above by
T/2−(h+|T−1/2|²/h²)/2. Minimize the parenthesis at
h³=2|T−1/2|². If T=1/2 the claim is immediate.

The left side of (2) is nonnegative, so 4T³≥27(T−1/2)².
The difference factors as (T−3/4)(4T²−24T+9). With T≤3/4 from
[Corollary 3.48b](94-dimension-spectral.md) this proves (3). At either endpoint all steps in (2) are
equalities, q=T/6 and r=√(T/3). For the seven middle cosines both
a and b must vanish, since in (1) only the extreme pair can attain
the signed difference ±r. Their negative principal vectors therefore
belong to P, and their positive ones are orthogonal to P. This gives
seven common trine planes. ∎

## Additional dimensions

For completeness the same calculation proves the bound on q in all
dimensions. The oriented trace tr(P E²) is 1/4 by
[Lemma 1.1](01-basic-bounds.md). The expansion with L and P gives

    1/4 = q + ∑ (κ_i+κ_i²) a_i + ∑ (κ_j−κ_j²) b_j.

When dim W=18+n with n>0, L has n additional positions at −1, with
zero coefficient in this identity. Put a₀ equal to the trace of P
on those positions. Then ∑ b_j=∑ a_i+a₀, and include the extra row
with sum a₀ in the coupling c. Correct the traces by subtracting
n copies of the eigenvalue −3/2 of E, as in
[Theorem 3.48g](101-angle-all.md). In the formulas for the two
coupled sums in the proof of (1), add respectively

    −2∑ c_{0j}(1−κ_j),         −2∑ c_{0j}(1−κ_j²).

This follows directly from (P−I/2)²=I/4 and cyclicity. Since
1+κ_j≥r, the second extra term is at most r times the first.
This proves the one-sided bound. The two-sided estimate need
not follow by this argument in larger dimensions. ∎

In particular each pair must obey (2) also in higher dimension
when T>1/2. When T=3/4 the span already has dimension 19 by
[Corollary 3.48h](101-angle-all.md). The two endpoints describe
equality conditions on projections. Their compatibility with
the event supports is ruled out at the upper endpoint in all dimensions by
[Theorem 3.48s](111-upper-endpoint.md) and at the lower endpoint in
dimension 19 by [Theorem 3.48y](115-lower-endpoint.md).

## A commutator estimate in dimension 19

**Proposition 3.48m.** In dimension 19, for each reduced projection P let O_P=‖P E(I−P)‖²_F. Then

    O_P ≥ −tr(E³)/3.                                                      (4)

Consequently ∑O_P≥−tr(E³) and [the ordered angle budget](99-angle-budget.md)
satisfies D ≤ 3/2 − tr(E⁴), even when tr E⁵ is negative.

Indeed in the bases of §1 write

    P = [ A     B  ],    tr A = tr C = t .
        [ B†  I−C  ]

If t=0 then (4) is an equality. Otherwise let μ=tr(KA)/t, ν=tr(KC)/t,
m=min κ, M=max κ. We claim t(m+ν)<2m. The identity
tr(P E²)=1/4 from Lemma 1.1 gives

    σ = 1/4−q = tr((K+K²)A)+tr((K−K²)C)
      ≥ t [m(1+m)+(1−M)ν].

Also σ ≤ m(1−m)−(M−1/2)² by retaining two distinct positions, still
valid if all cosines coincide. Subtract the last bound times m+ν
from 2m[m(1+m)+(1−M)ν]. The difference is affine in ν. At ν=0 it
is m²+3m³+m(M−1/2)². At ν=M there is the additional term
M(M−1/2−m)². This proves the claim and in particular t<1.

Expansion of O_P=tr(P L²)−tr(P L P L) gives

    O_P + tr E³/3 = 2 tr(K²A) − tr(KAKA) − tr(KCKC) + 2 tr(B K B† K).

Here B†B=C−C² ≥ (1−t)C. Each trace of a square is at most the square
of the corresponding trace by positivity after conjugating by √K.
Cauchy–Schwarz gives tr(K²A) ≥ tμ². Consequently

    O_P + tr E³/3 ≥ t[(2−t)μ²−tν²+2m(1−t)ν]
                  ≥ t(m+ν)[2m−t(m+ν)] > 0.

In particular (4) is strict unless P is the negative principal space.
Summing and using (2) of [Theorem 3.48e](99-angle-budget.md) gives
D≤3T−tr E⁴+2 tr E³=3/2−tr E⁴. ∎

## A linear bound on the fourth moment

**Proposition 3.48n.** With the corrected moments of [Theorem 3.48g](101-angle-all.md),
write t=m₂=4Q−78. In **every dimension** one has

    16 m₄ ≤ 43 t−45,      or equivalently      256(D+2C) ≤ 11769−340Q.

This strengthens the dimension-19 line in [note 102](102-coupled-angles.md)
and extends it to all dimensions. It complements the other universal
bound obtained by inserting the largest eigenvalue in the cubic identity.

First, the upper endpoint s<11/10 in [Corollary 3.48b](94-dimension-spectral.md)
extends to all dimensions. In the rank-nine enlargement on the eighteen
unmarked positions from the proof of Theorem 3.48g, the largest positive
eigenvalue cannot decrease. By Theorem 3.48a the largest three negative
magnitudes after enlargement sum to at least the largest positive value b
before enlargement. Each corresponding unmarked negative magnitude before
enlargement is at least as large. The tangent at −b/3 for p(s)=s²(3+s)
is supporting on the unmarked interval since b<6/5 and s≥−3/2.
This yields 6≥p(b)+3p(−b/3), hence b<11/10 as in Corollary 3.48b.

For the eighteen unmarked eigenvalues y put

    u=∑ y²,     U=u+3e,     a=max |y|,      Δ=∑_{marked}(9−s²).

Thus t=u−Δ, 3e≤Δ, and U≤3+Δ by Corollary 3.48h.
In dimension 19 we have e=Δ=0. We claim

    ∑ y⁴ ≤ (7/12) U².

If a²≤U/2 use ∑ y⁴≤a²u. Otherwise choose the three largest
magnitudes x₁,x₂,x₃ on the opposite sign, padding by zeros.
Their sum is at least max(0,a−e) by the two comparisons above
and in §1 of Theorem 3.48g. Thus its square is at least a²−3e,
since a≤3/2. Their squared norm is at most u−a². By Cauchy,

    a²−3e ≤ 3(u−a²),      2 ∑_{i<j} x_i x_j ≥ 2a²−U.

Consequently 0<2a²−U≤U/2. Subtract the three pairwise products
of squared magnitudes when estimating the fourth powers of all
positions other than the chosen largest. This gives

    ∑ y⁴ ≤ a⁴+(U−a²)²−(2a²−U)²/6
         = U²/2 + (2a²−U)²/3 ≤ (7/12) U²,

as claimed. In dimension 19 this constant is attained by the
spectrum −3/2,1/2,1/2,1/2 with zeros appended.

Finally m₄≤∑ y⁴−9Δ. If Δ≥1/2 then 16 m₄≤36u−144Δ≤43t−45.
Assume Δ<1/2. For the enlarged eighteen eigenvalues y′, the increases
from y are nonnegative and total e<1/6. Thus max y′≤11/10+e<3/2,
and ∑ y′²≤U. By (2) in Theorem 3.48a the positive cubic sum
exceeds the negative cubic sum of magnitudes by at most 8/9 of
the positive cubic sum, and the positive squared sum is at most
3U/4. The marked contribution to the cubic identity is at most
(3/2)Δ, since x²/(3+x)≤3/2 for 0≤x≤3. Hence

    6 ≤ 3u+∑ y′³+(3/2)Δ
      ≤ (56/15) U + (2/3)e U + (3/2)Δ
      ≤ (56/15)(U+Δ),

using U≤3+Δ and 3e≤Δ. Therefore 45/28−Δ≤U≤3+Δ, so

    (7/12)U² − (43U−45)/16
      = (7/12)(U−45/28)(U−3) ≤ 2Δ.

Since U−t=Δ+3e≤2Δ, the correction −9Δ covers both this excess
and (43/16)(U−t). This proves the claimed line. ∎

For the companion line mentioned above, ∑ s p(s) ≤ (11/10)∑ p(s)
gives m₄+3m₃ ≤ 33/5, or 80(D+2C) ≤ 1173+20Q. Both conversions
use the trace identities in [note 104](104-angle-overlap.md).
