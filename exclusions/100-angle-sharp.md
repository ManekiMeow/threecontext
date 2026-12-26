# A fourth-moment bound for three reduced projections

**Theorem 3.48f.** For the three rank-nine projections P₁,P₂,P₃ on the
18-dimensional reduced space of a dimension-19 GHZ realization,

    D = ∑_{i≠j} tr (P_i P_j P_i − P_i/4)² < 11/8.

The sum is ordered. The bound is valid for real and complex spaces.
This strengthens
[Theorem 3.48e](99-angle-budget.md). In particular one unordered pair
has squared deviation sum below 11/48. The weak inequality is sharp
for the trace constraints used here if we allow pair intersections.
The example attaining equality does not give a GHZ realization.

## Reflections and the fifth moment

Put A_i=2P_i−I and S=∑A_i=2E on the state complement. These are three traceless Hermitian
involutions and their sum. Write m_k=tr S^k. The [trace identity and spectral bounds](94-dimension-spectral.md)
give

    3m₂ + m₃ = 6,         −3/2 ≤ S ≤ 11/10.

The sum of any two eigenvalues at distinct positions exceeds −2.
Indeed, otherwise two negative magnitudes x,y sum to at least 2.
For p(s)=s²(3+s), monotonicity on the magnitudes gives
p(−x)+p(−y)≥4, since equality holds whenever x+y=2. [Theorem 3.48a](94-dimension-spectral.md)
gives six positive magnitudes (padding with zeros) of
sum at least 2. They contribute at least 6p(1/3)=20/9, exceeding
the total budget 6 together with the two negatives.

Take cyclic (i,j,k) and put

    Y_i = S−A_i = A_j+A_k,       C_i = [S,A_i],
    B_i = A_i C_i = A_i S A_i−S,   L = ∑B_i,    T = ∑ B_i².

Here [X,Y]=XY−YX, and {X,Y}=XY+YX. The B_i are Hermitian,
A_i B_i A_i=−B_i, and B_i²=C_i C_i†. In particular tr B_i³=0.
Use an orthonormal eigenbasis of S. For each ordered pair of basis
positions with eigenvalues s,t put

    z=(s+t)/2,      d=(s−t)/2,      μ=∑_i |(C_i)_{st}|².

A sum with weight μ runs over those ordered positions, with repetitions
of eigenvalues retained. In particular ∑μ=tr T and ∑μz=tr ST.

All odd traces of Y_i vanish. Indeed A_j−A_k anticommutes with Y_i
and has square 4I−Y_i², pairing the interior eigenvalues with their
negatives. At ±2 the multiplicities coincide by tracelessness.
As Y_i² commutes with A_j and P_j Y_i² P_j=4P_j P_k P_j, the two
orders of the pair together contribute tr(Y_i²−I)² to 16D. Here
P_j+P_k=I+Y_i/2 and the odd trace vanishes. Expanding gives

    16D = ∑ tr(Y_i²−I)² = 12m₂−m₄−∑μ.                           (1)

For example, ∑tr(Y_i²−I)² = 6m₂−m₄+2∑tr A_i S A_i S,
while ∑μ = 6m₂−2∑tr A_i S A_i S. The fifth moment gives

    0 = ∑tr(S−A_i)^5 = −2m₅+5m₃+5∑tr S² A_i S A_i,
    ∑μz = 3m₃−∑tr S² A_i S A_i = 4m₃−(2/5)m₅.                 (2)

The aim is to prove, with a=1/8, b=11/216, α(s)=a+bs,

    tr α(S) S²(I−S²)(9I−S²) ≤ ∑μ (1+55z/54−221/8640).            (3)

Indeed (2) and the polynomial identity

    α(s)s²(1−s²)(9−s²)
      = s²−s⁴+(11/27)(s³−s⁵)+α(s)s²(1−s²)²

then give

    16D ≤ 11m₂+(11/3)m₃ − tr α(S)S²(I−S²)² − (221/8640)∑μ
        = 22 − tr α(S)S²(I−S²)² − (221/8640)∑μ.                  (4)

## A weighted commutator estimate

Write K_i=[A_j,A_k]. Since K_i†K_i=Y_i²(4I−Y_i²), the diagonal of
∑ K_i K_i† at position s is

    (1−s²)(9−s²) + ∑_{i,t} (s−t)(3s+t) |(A_i)_{st}|².

This follows by expanding Y_i²=I+S²−{S,A_i}. Multiply by α(s)s²,
then average the correction in (s,t) and (t,s). With

    H(z,d) = a(5z²+d²)+b(7z³+5zd²),

this gives the exact identity

    J = ∑ tr α(S) S² K_i K_i†
      = tr α(S) S²(I−S²)(9I−S²) + ∑ μ H(z,d).                   (5)

For the upper bound define

    c=4/45,   η=7/144,   w(s)=2/15+cs,   W=w(S),    V=2W+ηI.

Both weights are positive semidefinite. Write ||X||_W²=tr WXX†,
and likewise for V. The first scalar check below yields

    J ≤ (1/4)∑ ( ||[S,K_i]||_W² + ||{S,K_i}||_V² ).              (6)

Indeed K_i is skew-Hermitian, so the two coefficients of |(K_i)_{st}|²
after averaging the two orientations are

    (a+3bz)d²+(a+bz)z²     and     w(z)d²+(2w(z)+η)z².

We next show that the right side of (6) is bounded by

    ∑ μ ((9/2−z²)w(z)+3η/4).                                    (7)

This uses a cancellation between two weighted squares. First put
R_i=[S,A_j A_k]. Then A_j R_i A_k = B_j−B_k,
[S,K_i]=R_i+R_i† and R_i−R_i†=[S,{A_j,A_k}]=−{S,C_i}.
Consequently

    (1/4)∑ ||[S,K_i]||_W²
       = (1/2)∑ tr (A_j W A_j + A_k W A_k)(B_j−B_k)² − ∑ μ z² w(z)
       = ∑ μ(3−z²)w(z) − tr W L² − (c/2)tr LT.                 (8)

To see the last line, use A_j W A_j=W+cB_j,
∑(B_j−B_k)²=3T−L² and
∑tr (B_j+B_k)(B_j−B_k)²=−tr LT by cyclicity and tr B_i³=0.

For the other square let G_i=C_k−C_j=[A_j−A_k,S]. As A_j−A_k
commutes with Y_i², expansion of [A_j−A_k,Y_i²]=0 gives
2{S,K_i}={G_i,A_i}. By the squared-norm inequality for a mean,

    (1/4)∑ ||{S,K_i}||_V²
       ≤ (1/8)∑ tr (V+A_i V A_i) G_i G_i†
       = (3/4)∑ μ (2w(z)+η) + (c/2)tr LT.                       (9)

Here ∑C_i=0 implies G_i G_i†=2T−3B_i², and
A_i V A_i=V+2cB_i. Adding (8) and (9) cancels tr LT and proves
(7) since tr W L²≥0. In fact (4) retains an additional subtraction
of tr W L² if desired.

## Two scalar checks

For (6), the right coefficient minus the left, times 2160, is

    (18−138z)d² + 137z²(2z+3).

For z≤3/23 both terms are nonnegative. For larger z use
|d|≤11/10−z. Substitution and multiplication by 50 give

    6800z³+36630z²−10329z+1089 > 0,

as the quadratic part has negative discriminant.

To deduce (3) from (5)–(7), the quantity

    8640 (1+55z/54+H(z,d)−(9/2−z²)w(z)−3η/4)

must be at least 221 wherever μ is nonzero. It equals

    3848z³+6552z²+5344z+3141 + (2200z+1080)d².

Here z≥−1 by the two-eigenvalue bound, as μ vanishes when s=t.
Since |d|≤z+3/2, it suffices to check the endpoints of the interval
for d². At d²=0 the cubic is strictly increasing with value 501
at −1. At d²=(z+3/2)² it becomes

    6048z³+14232z²+13534z+5571,

also strictly increasing, with value 221 at −1. Both derivatives
have negative discriminant. This proves (3).

Finally α(s)>0 on the spectral interval. Equality in (4) at 16D=22
would force all C_i=0 and spec S contained in {−1,0,1}. Since S is
traceless and 3m₂+m₃=6, the two nonzero eigenvalues are simple,
one of each sign. Every A_i preserves the +1 eigenspace, and two
act by +1 there. This contradicts pairwise complementarity of the
reduced subspaces. Thus D<11/8. Without complementarity one can
take a two-dimensional block with A₁=A₂=−A₃=diag(1,−1), together
with eight two-dimensional trines of sum zero, attaining equality. ∎

## Exact algebra check

Run `python search/degree30/audit_commute.py` from the repository root.
It reduces the noncommuting trace identities using just involution,
cyclicity and tracelessness, then checks the two scalar estimates with
rational polynomial arithmetic. The spectral hypotheses and the
strictness argument are proved above.
