# Universal bounds via collision probability for arbitrary four bases

Let P_xy=|⟨x,y⟩|² for a cross pair and A_xy be its 0/1 contact indicator. Define k and m by

    1/k = (1/(6d)) ∑_{X<Y,x,y} P_xy²,      m = (1/(6d)) ∑_{X<Y,x,y} A_xy.

Thus m is the mean number of contacts into one other basis, and k is the reciprocal of the mean collision probability. Both equal the usual degree for transitions flat on a common support size. Always k≤m by Cauchy. Set ρ_j = ∑ P_xy^(j+1/2) / ∑ P_xy^j.

**Theorem.** For arbitrary four orthonormal bases with K₄-free nonorthogonality graph,

    d ≥ 8k/(5−3ρ₂) ≥ 8k/(5−3/√k),
    d ≥ m + 9k(1−L)²/(4−(3L−1)² k/m),       L = (1−ρ₁)/2,
    d > (29/18)k.

The last estimate comes from third moments, improving the leading coefficient 8/5 unconditionally. These bounds are analytic and need no search of three-context configurations.

## Second moments

Write B=kP and p=k/d. Take expectation over all 12d² flags (xy,Z), where x,y range over distinct bases and Z is a third basis. Include pairs xy with A_xy=0. Define

    h = ∑_{z∈Z} B_xz B_yz / k,
    t = E B_xy h / p,     ℓ = E A_xy h / p,     r=m/k.

Here E B=E B²=E h=p, E A=pr, and pr<1 since K₄-freeness excludes full support.

For every edge xy put g_Z = ∑_{z∈Z} (A_xz P_yz+A_yz P_xz)/2. The common-neighbour projection estimate gives g_Z+g_W≤1−√P_xy. Consequently ℓ=E B g_Z/p ≤ (1−ρ₁)/2 = L, by permuting triangle factors. Also

    t ≤ E B² g_Z/p ≤ (1−ρ₂)/2.

Indeed on each triangle with edge probabilities u,v,w the inequality ∑cyc u²(v+w)/2 ≥ 3uvw holds by AM–GM. Jensen under weights proportional to P gives ρ₂ ≥ 1/√k.

We have E h²/p ≤ (1+2t)/3 by the bottom-right entry of [the covariance bound](projection_general.md). For completeness let F_z=∑_{x outside Z} B_zx |x⟩⟨x|. Then the mean tr F_z² is 3k(1+2t). At coordinate z′ in Z, the diagonal of F_z is ∑_i R_i where R_i=∑_{x in part i} B_zx B_z′x/k. Its square is at least 3∑_{i<j} R_i R_j. Sum over z′ and average over z. Reordering the quadruple sums gives the lower bound 9d E h².

Project h on 1,B in the real space of flags. Then

    p+(t−p)²/(1−p) ≤ (1+2t)/3,

or (1−t)(1+3t−4p) ≥ 0. This proves the first assertion. In particular p≤5/8.

For the second assertion, project instead on 1−A,B,A−B, which are pairwise orthogonal. When r>1,

    t² + (1−ℓ)² p/(1−pr) + (t−ℓ)²/(r−1) ≤ (1+2t)/3.

Completing the square in t gives (1−ℓ)² p/(1−pr) ≤ 4/9 − (ℓ−1/3)²/r. For r=1 use t=ℓ directly. The resulting lower bound for d decreases with ℓ in [0,1/2], so ℓ can be replaced by L. In particular

    d/k ≥ r+9r/(16r−1) ≥ 8/5 + (24/25)(r−1),                  (1)

using the tangent at r=1.

## Third moments with clipped weights

Let C_xy=min(B_xy,2), ε=E(B−C)/p and w=E C³/p. The scalar inequality

    C³ − 2B² + B + 11(B−C) ≤ 2(B−A)²

gives w≤1+2(r−1)−11ε. At 0<B≤2 the left side is B(B−1)², and at B≥2 the difference of the two sides is 4(B−2)².

For z∈Z put F_z=∑_{x outside Z} C_zx |x⟩⟨x|. Let overline denote average over the four choices of Z. Define

    W = overline ∑_{z∈Z} tr F_z³ / (3dk).

Terms involving three distinct other parts vanish by K₄-freeness. The remaining terms give

    W = w + 6·(1/(12dk²)) ∑_{flags}∑_{z∈Z} C_zx² C_zy B_xy,

where the displayed sum is averaged with x and y exchanged. For each triangle use

    C_zx² C_zy + C_zy² C_zx ≤ C_zx³ + C_zy³.

Grouping by the edge carrying the cubic then bounds the second term by 6 E C³ g_Z/p ≤ 3w. Hence

    W ≤ 4+8(r−1)−44ε.                                        (2)

To bound W below, fix Z and write C_i for its d×d clipped transition to part i among the other three. Write m_i(z)=∑_x C_zx/k, with x in i. These numbers lie in [0,1], with mean 1−ε over Z,i,z. Define

    D_i = C_i(I−J/d),    S = ∑_i D_i D_iᵀ/k,   U = p ∑_i m_i m_iᵀ.

Here J is the all-ones matrix. The z′-diagonal entry of F_z is at least (U+S)_zz′, since B≥C and U+S=∑ C_i C_iᵀ/k. Diagonal Jensen gives tr F_z³ ≥ ∑_{z′}(U+S)_zz′³. The sums of entries of U∘U∘S and S∘S∘S are nonnegative by the Schur product theorem. Thus

    W ≥ overline ∑_{z,z′} (U_zz′³ + 3 U_zz′ S_zz′²)/(3dk).

The first term is at least 9p²(1−ε)⁶, by Jensen twice.

For the second, fix j and put M_j=diag(m_j). Then

    ∑_{z,z′} m_j(z)m_j(z′) S_zz′²
     = ∥M_j^(1/2) S M_j^(1/2)∥_F²
     ≥ 3 ∑_{i<l} ∥D_iᵀ M_j D_l/k∥_F².                        (3)

This is the identity ∥X+Y+Z∥² ≥ 3(⟨X,Y⟩+⟨Y,Z⟩+⟨Z,X⟩) for the three Gram matrices.

Test D_iᵀ M_j D_l/k against the transition B_il−pJ between i and l. Its row and column sums are zero, so D_i,D_l may be replaced by C_i,C_l. Averaging the inner product over Z,j and i<l, and dividing by dk, gives an upper bound

    t − p(1−3ε).

Indeed the term with B_il is at most t since m_j≤1 and C≤B. The subtracted term is p times the mean of m_i m_l m_j, at least p(1−3ε), also when j=i or j=l. The mean test norm squared divided by dk is 1−p. Cauchy in (3) therefore gives

    W ≥ 9p²(1−ε)⁶ + 27p [p(1−3ε)−1/2]₊²/(1−p).              (4)

Assume d/k≤29/18. Then 18/29≤p≤5/8 and r−1≤5/432 by (1). The right side of (4) is convex in ε. Its derivative at ε=0 is

    −54p²−162p²(p−1/2)/(1−p) ≥ −675/16 > −44.

Thus (2) and (4) imply

    4+8·5/432 ≥ 9p²+27p(p−1/2)²/(1−p).

The right side is increasing over this interval, and even at p=18/29 it exceeds the left side. This proves the claimed contradiction. ∎
