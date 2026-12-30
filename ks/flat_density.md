# A global density obstruction via simultaneous third moments

**Theorem.** Suppose four orthonormal bases have K₄-free nonorthogonality graph and all cross overlaps have modulus zero or 1/√k. Then **d > 7k/4**.

This improves the asymptotic coefficient 3/2 from the triangle count. The other lower bounds, particularly [the covariance bound](projection_general.md), can still be stronger for small k. The proof uses all four neighbourhoods jointly through a centered order-three tensor.

## Notation and squares

Write p=k/d. Let h_Z(x,y) count common neighbours in Z for x,y from two other bases X,Y. A flag is an edge xy with one choice of Z. Define t and σ² as the mean and variance of h_Z/k over the 12dk flags. We have t<1/2 by the common-neighbour projection bound h_Z+h_W ≤ k−√k. We may assume 4/7 ≤ p < 1, since p=1 plainly creates a K₄.

For z∈Z, define F_z as the sum of the three orthogonal projections onto the spans of z's neighbours in the three other bases. Average over choices of z and Z with notation E. The traces are

    E tr F = 3k,    E tr F² = 3k(1+2t),    E tr F³ = 3k(1+6t).

Indeed each projection pair contributes its number of contacts divided by k, and triple products have trace zero. Put c=3p and define

    V = E tr (F−cI)²/(3k) = 1+2t−3p,
    W = E tr (F−cI)³/(3k) = 1+6t−9p(1+2t)+18p².

For z,z′ in Z denote by R_i their number of common neighbours in part i divided by k, for i=1,2,3 indexing the other bases. Put

    H = ∑ R_i = ⟨z′, F_z z′⟩,
    s = ⟨z′, F_z² z′⟩ − H²,      v = H² − 3∑_{i<j} R_i R_j.

Both s and v are nonnegative. For any expression indexed by z,z′ let [·] denote E ∑_{z′∈Z} (·)/(3k), so [(H−c)²+s]=V.

    [s+v] ≤ S − 3σ²,         S = (1−t)(1+3t−4p)/(1−p).               (1)

Indeed for Z and i,j fixed, ∑_{z,z′} R_i R_j = ∑_{x,y} h_Z(x,y)²/k² with x,y from i,j. Averaged over the twelve choices and divided by dk, the right side is at least t²+σ² + p(1−t)²/(1−p), since the mean of h_Z/k over nonedges is p(1−t)/(1−p) by regularity. Thus [s+v] ≤ 1+2t−3(t²+σ² + p(1−t)²/(1−p)). In particular p≤(1+3t)/4<5/8.

## Cubic lower bound from pinching

In the range 4/7 ≤ p ≤ 5/8 put a=1/5, b=5/2. Then

    W + a V + b(S−3σ²) ≥ 27 [∏(R_i−p)].                          (2)

Here are details. Every R_i ≥ m/3 for m=6−3/p by inclusion-exclusion. Write u_i=R_i−m/3 and x=∑u_i=H−m. Since x∑_{i<j} u_i u_j ≥ 9∏u_i by AM–GM,

    (H−c)³ − 27∏(R_i−p) = x³−27∏u_i − 3(c−m)v ≥ (x−3(c−m))v.

Also 0≤v≤x². Cauchy applied to F_z at z′ gives ⟨F_z³⟩ ≥ (H²+s)²/H, so

    ⟨(F_z−cI)³⟩ ≥ (H−c)³ + (2H−3c)s + s²/H.

Together these imply the claimed (2) by (1), provided

    (H/4)(3c−2H−a−b)₊² + (3(c−m)−x−b)₊ x² ≤ a(H−c)².               (3)

Indeed the first term bounds (3c−2H−a−b)s−s²/H and the second bounds (3(c−m)−x−b)v.

For (3) set L=c−m, r=x/L, U=(3c−2m−a−b)/(2L), J=(3L−b)/L. On this p interval 0<L≤1, U,J≤1/2 and mU²≤1/5. These three elementary rational inequalities are checked below. Divide the left side by L². It vanishes when r≥1/2. For 0≤r≤1/2 it is

    (m+Lr)(U−r)₊² + L(J−r)₊ r²
       ≤ (1/5)(1−2r)² + r(1/2−r)² + (1/2−r)r²
       ≤ (1/5)(1−r)²,

as needed.

## Cubic lower bound from forbidden triangles

Write A for 0/1 contact indicators. For fixed Z and x,y,w in the other three bases form the real tensor

    T(x,y,w) = ∑_{z∈Z} (A_xz−p)(A_yz−p)(A_wz−p).

Expanding the square shows that ∥T∥² = k³∑_{z,z′} ∏(R_i−p). For a triangle xyw the entry equals 2kp²−p(h_Z(x,y)+h_Z(y,w)+h_Z(w,x)), since there is no common neighbour. Let B(x,y,w) be the triangle indicator. In this section overline denotes the average over the four choices of Z. Then

    overline ⟨−T,B⟩ ≥ dk³ p (3(t²−σ²)−2pt).                        (4)

Indeed the mean triangle count is dk²t. In summing h_Z(x,y) over triangles, the edge xy occurs h_W(x,y) times. Over the flags the mean of h_Z h_W/k² is at least t²−σ² by Cauchy.

Let B₀ be B centered separately in all three indices by applying I−J_d/d along each, with J_d the all-ones matrix. T already has this centering. If N denotes the number of triangles and n_x the number through vertex x, then

    ∥B₀∥² = N − (1/d)∑_{edges} h² + (1/d²)∑_{vertices} n_x² − N²/d³

inside these three parts, h being the common count in the third part. For each vertex, n_x is a sum of k such h over its neighbours in either other part. Squaring by Cauchy and averaging the two choices gives ∑ n_x² ≤ k∑ h². Using Jensen for N² gives

    overline ∥B₀∥² ≤ dk²(t − 3p(1−p)(t²+σ²) − p³t²)
                    ≤ dk²(t − (1−(1−p)³)t²).

Consequently for η=b/(18p²), expansion of ∥T+ηkp B₀∥² ≥ 0 and (4) yield

    27 [∏(R_i−p)] ≥ 9p²(2η(3(t²−σ²)−2pt) − η²(t−(1−(1−p)³)t²)).

Combine with (2). The σ² terms cancel and we obtain

    0 ≤ f(t) = W + aV + bS − 9p²(2η(3t²−2pt) − η²(t−(1−(1−p)³)t²)).

This quadratic has negative leading coefficient and negative discriminant for 4/7≤p≤5/8, a contradiction.

## Elementary polynomial checks

For each of 1/2−U, 1/2−J, 1/5−mU², minus the leading coefficient of f and minus the discriminant of f, substitute p=(4/7 + (5/8)z)/(1+z). All numerator and denominator coefficients of each reduced rational function are strictly positive. The endpoint 5/8 follows by taking leading coefficients. See [flat_density_check.py](flat_density_check.py) for direct rational arithmetic. ∎
