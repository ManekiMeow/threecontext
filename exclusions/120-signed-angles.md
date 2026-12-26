# Two-sided control of the angles by the frame spectrum

Work on the state complement, with A, B, C the reduced projections of
rank nine and S=2(A+B+C)−3I. Keep the 18 largest eigenvalues of S.
Their positive values v and negative magnitudes u are listed separately,
in decreasing order with zeros appended. Let e be the sum of 3+s on
the remaining eigenvalues. Thus U₁=V₁+e, where U_j=∑u_i^j and
V_j=∑v_i^j. For dimension 19, e=0. As in [note 101](101-angle-all.md) and [note 118](118-spectral-measures.md) one may
pad the space with unused directions. All statements apply over both
fields.

For the nine principal cosines κ of B,C let d⁺ list the positive
values of 2κ−1 and d⁻ the positive values of 1−2κ, each decreasing
with zeros appended. Let a be their pooled list |2κ−1| in decreasing
order. We compare this pair with the signs of the *whole* frame.

## Individual and joint bounds

**Theorem 3.48ad.** For all t≥0, writing H(z,t)=∑(z_i−t)₊, we have

    H(a,t) ≤ min(H(v,t)+e, H(u,t)).                                  (1)

In particular in dimension 19 each pair satisfies

    4∑(κ−1/2)² ≤ min(U₂,V₂),      T−2q ≥ |U₂−V₂|/4.

This replaces the mean of the two second moments by their minimum.
More generally, delete k entries on each of d⁺, d⁻ and k on each
of v,u, starting with the largest. With the new pooled list (1)
continues to hold, with the original e. In particular for each i,

    d⁺_i ≤ min(v_i,u_i),       d⁻_i ≤ u_i.                           (2)

The d⁺ bound by v_i without an error term also follows directly
from 2(B+C)−3I≤S.

There is a stronger estimate on the low cosines after averaging the
three pairs, denoted by a bar:

    6 mean H(d⁻,t) ≤ ∑(3+u_i)(u_i−t)₊,
    6 mean H(d⁻,t) ≤ ∑(3+v_i)(v_i−t)₊ + (6+(11/10−t)₊) e.           (3)

Every comparison above holds at all thresholds simultaneously.

### One corrected pair on the eighteen positions

Write V for the space of the 18 selected eigenvectors, R for its
projection. Enlarge RAR on V to a rank-nine projection A₀, and put
C_A=A₀−RAR≥0, α_A=tr C_A=tr((I−R)A). Thus 2∑α_A=e. Let Y be the
matrix whose columns are orthonormal bases first of B, then C.
The 18 eigenvalues of Y†Y are 1±κ. By polar decomposition RY
identifies Y†RY unitarily with R(B+C)R on V, including any zero
eigenvalues. Under this identification Y†(I−R)Y becomes a positive
matrix Z of trace α_B+α_C. Consequently

    M=2R(B+C)R+2Z−2I = I−2A₀ + S|_V + H,   H=2(C_A+Z)≥0,  tr H=e.

The ordered spectrum of M is the list ±2κ, even in larger dimension.
The ordered spectrum of D=I−2A₀ is nine +1 and nine −1. In their
ordered difference the positive parts are precisely a, and the negative
magnitudes are another copy of a. Removing H can only lower the ordered
spectrum of M, by amounts totalling e.

### Eigenvalue comparisons

For Hermitian D,X the differences λ_i(D+X)−λ_i(D) in descending
eigenvalue order are majorized by λ(X). This is the additive Lidskii
inequality. Equivalently, at each t the sum of (difference−t)₊ is
bounded above by ∑(λ_i(X)−t)₊, and likewise after negation. One direct
proof integrates the derivatives of the ordered eigenvalues of D+rX
from r=0 to 1. For a simple spectrum these derivatives are diagonal
entries of X, so sums over k fixed indices are bounded by the largest
k eigenvalues of X by Ky Fan. A simple initial spectrum has at most
finitely many ties along the segment by the discriminant polynomial.
Approximation of D removes initial ties.

Apply this to M−H=D+S|_V. For positive shifts, first put back H
at a total cost at most e, and for negative shifts this costs nothing.
This proves (1). To trim the lists on the positive side, additionally
subtract the top k positive eigenvalues of S|_V in their eigendirections,
using all if fewer. By rank-k interlacing the new i-th eigenvalue
is at least λ_{i+k}(M−H). Within either constant block of D this
covers all the positive shifts remaining after dropping its first
k positions, with cost at most e when passing from M−H to M.
Apply the same argument to −(M−H) to trim the negative side. This
also gives (2) by setting k=i−1 and t=u_i for the bounds by u.
The other bound follows by comparing 2(B+C)−3I directly with S
in the original space.

### Compression on the low cosines

Compress 2R(B+C)R+2Z−I=M+I to A₀. By interlacing its nine eigenvalues
dominate the bottom nine of M+I, namely 1−2κ. This compression equals
A₀(S|_V+H)A₀. Thus H(d⁻,t) is at most

    tr A₀(S|_V−tI)₊ + e ≤ tr RA R(S|_V−tI)₊ + α_A(11/10−t)₊ + e.

Here compression before taking positive parts cannot increase the
trace compared with taking positive parts first, by the variational
principle. Likewise compress I−M to I−A₀, obtaining an upper bound

    tr (I−A₀)(−S|_V−tI)₊ ≤ tr (I−RAR)(−S|_V−tI)₊

because the H correction has negative sign. Sum over the three choices
of A, using ∑RAR=(3I+S|_V)/2. This gives (3). ∎

## A rank refinement in dimension 19

**Theorem 3.48ae.** In this paragraph no enlargement or padding is used. If k is the
smaller of the numbers of strictly positive and strictly negative
eigenvalues of S, then there are at least 9−2k common trine planes.
The common reducing space left after removing them has dimension
at most 4k. In particular either sign occurring just once forces
*exactly seven* common trines by [Theorem 3.76](13-pair-reduction.md), and the other sign
then occurs at most three times. This includes rank three and both
unbalanced rank-four signatures. The conclusion improves the bound
9−rank S from [note 114](114-rank-trines.md) for unequal sign counts.

For k≤4 take the smaller sign to be negative by complementing all
three projections if necessary. By [note 94](94-dimension-spectral.md) there is a 4k-space W
containing these k eigenvectors and meeting each range in dimension
2k. Thus tr P_W S≥0. On W^⊥ the quadratic form is nonnegative, so
by tr S=0 equality holds. As W^⊥ is orthogonal to the entire negative
eigenspace, this implies W^⊥⊆ker S. For each of A,B,C the trace on W
is exactly 2k, accounted for by its intersection. Hence each projection
preserves W and W^⊥. As in note 114, the three projections on W^⊥
split into trines. If k=0 the same argument takes W=0, and k≥5 is
vacuous.

The same proof quantifies near saturation for any k≤4. Take W through
the top k negative eigendirections (when present) and set r=∑_{i>k}u_i.
Then

    2 ∑_X ‖(I−P_W)X P_W‖²_F ≤ tr P_W S ≤ ∑_{i≤3k}v_i−∑_{i≤k}u_i ≤ r,
    ‖(I−P_W)S(I−P_W)‖₁ ≤ 2r.

Indeed a compressed projection has 2k eigenvalues one and the
others in [0,1], where x(1−x)≤x. The upper trace bound is note 94.
Outside W the negative part has trace at most r, and the positive
part has no larger trace. These estimates also apply with signs
reversed by taking complements.
