# Coupling the angle error and the total overlap

**Theorem 3.48j.** Use D and Q as in
[Theorem 3.48g and Corollary 3.48h](101-angle-all.md). Both sums include
both orientations. Put t=4Q−78. For a (10,10,10) GHZ realization,

| applicability | angle bound | equivalent line |
|---|---|---|
| any dimension | 8D ≤ 4Q−69 | 16D ≤ 22+2(t−2) |
| any dimension | 32D ≤ 64−Q | 16D ≤ 22−(t−2)/8 |
| dimension 19 | 8D ≤ 44Q−869 | 16D ≤ 22+22(t−2) |

The two universal lines meet at Q=20, D=11/8. The first is sharp for
the underlying trace constraints at two different values of Q. In
dimension 19 we also have t=4 tr E². These bounds are linear in quantities
that can be estimated from the event pairs and their common neighbours.

## Common calculation

Use the notation of [Theorem 3.48f](100-angle-sharp.md)
and [Theorem 3.48g](101-angle-all.md), including the correction τ when q>0.
Thus t=m₂ and 3m₂+m₃=6. Write M=∑μ. In this note s and u denote the
two eigenvalues indexing an ordered pair, z=(s+u)/2 and d=(s−u)/2.

In the proof of 3.48f change the weight α(s)=a+bs to

    a=1/8,    b=(11−k)/216,   φ(s)=α(s)s²(1−s²)².

Allow any affine weight w with W=w(S), V=2W+ηI. Write

    R₁ = (w(z)−a−3bz)d² + (2w(z)+η−α(z))z²,
    R₂ = 1+20bz + a(5z²+d²) + b(7z³+5zd²) − (9/2−z²)w(z) − 3η/4.

Then if W,V are positive semidefinite and R₁≥0 we have

    22+k(t−2)−16D ≥ τ(φ(S)) + ∑ μ R₂ + tr W L².               (1)

Indeed R₁ is the coefficient difference in (6) of Theorem 3.48f.
Equations (5), (8) and (9) there work for all these coefficients,
using the slope of w in place of c. The final simplification uses
∑μz=4m₃−(2/5)m₅ and

    α(s)s²(1−s²)(9−s²) = φ(s)+s²−s⁴+8b(s³−s⁵).

Thus the coefficient of m₃ in the upper bound for 16D is 72b.
One has τ(φ(S))=tr φ(S)+(16−8k)q. When W has negative eigenvalues,
the corrected calculation in §2 of Theorem 3.48g still applies if

    R₁ + (ω(s)+ω(u)) z² ≥ 0,      ω(s)=max(0,−w(s)).

In that case replace tr W L² in (1) by −tr Ω(L²+U/2).

## 1. Slope two in all dimensions

Take k=2, w(s)=7(3+s)/144 and η=0. Then α(s)=(3+s)/24, and
the correction term for q vanishes. We prove the stronger bound

    16D + M/8 + tr W L² ≤ 22+2(t−2).                            (2)

The coefficients are

    144 R₁ = (3−11z)d² + 8(3+z)z²,
    288 R₂ = 98z³+222z²+177z+99 + (60z+36)d².

The first is nonnegative. For z>3/11 use |d|≤3/2−z, giving
192 R₁≥−4z³+80z²−45z+9≥74z²−45z+9>0.

If s,u≥−1, then R₂≥1/8. In fact the cubic part in 288 R₂
increases from 46 at z=−1. When the remaining coefficient is negative,
|d|≤1+z≤2/5, so the loss is at most 24(2/5)²<10.

For every other pair charge both orientations to the smaller
eigenvalue s=−x with 1<x<3, so −x≤u≤6/5. It suffices to show

    x²(1−x²)² + 16(3+x)(x+u)² (R₂−1/8) ≥ 0.                    (3)

Indeed divide by 8(3+x). The first term becomes φ(−x)/r where
r=(9−x²)/3. For each distinct second position multiply by
∑_i |(A_i)_{su}|². These weights sum to at most r by the diagonal
Cauchy inequality used in §3 of Theorem 3.48g. This proves that
φ(−x) covers any losses from the assigned pairs, proving (2).

To check (3), substitute u=−x+(x+6/5)v. On 1≤x≤3, the least
Bernstein coefficients in bidegree (6,5) are 0 on 0≤v≤1/2 and
11447293/2400000 on 1/2≤v≤1, at indices (0,0) and (1,0) respectively.

For sharpness of the trace bound, the equality example of Theorem
3.48f has t=2. Replace its two-dimensional block by three orthogonal
one-dimensional projections in three dimensions, retaining the eight
two-dimensional trines. This gives q=1, t=−6 and D=3/8, again equality.
These examples concern projections satisfying the stated trace conditions.

## 2. Slope twenty-two in dimension nineteen

Set k=22, w(s)=2/15−4s/45 and η=7/144. This amounts to using the
weights of Theorem 3.48f with −S. All weights are positive semidefinite.
Write y=−z, so −11/10≤y≤3/2. Then

    2160 R₁ = (18−138y)d² + 137y²(2y+3),
    8640 R₂ = 3848y³+6552y²+5344y+3141 + (2200y+1080)d².

For y>3/23 use |d|≤3/2−y. This gives
4320 R₁≥272y³+1686y²−729y+81>0.
For R₂ check the two endpoints d²=0 and d²=(11/10+y)². Both cubics
are increasing, with value 239/30000 at y=−11/10. For the latter
endpoint 43200 R₂=30240y³+62360y²+51910y+22239.
Thus (1) gives

    16D+(239/30000)M+tr φ(S)+tr W L² ≤ 22+22(t−2).              (4)

## 3. Negative slope in all dimensions

Take k=−1/8, w(s)=2/15+4s/45 and η=7/144, so b=89/1728.
We give the changed coefficients in the proof of Theorem 3.48g.
The calculations are otherwise identical. Now

    8640 R₁ = (72−567z)d² + (1644+1091z)z²,
    8640 R₂ = 3883z³+6552z²+5444z+3141 + (2225z+1080)d².

For z<−3/2 the ω correction works since η≥α(−3/2).
For −3/2≤z≤72/567 both terms of R₁ are nonnegative. For larger z
use |d|≤6/5−z. Then 54000 R₁≥3275z³+19230z²−6183z+648>0.

Use ρ=1/128. As in §3 of Theorem 3.48g, when both eigenvalues are
at least −3/2 use d²=0 and d²=(z+3/2)². The latter gives

    34560 R₂ = 24432z³+57228z²+54761z+22284.

Both endpoint cubics increase. At z=−1 their values for R₂ are
61/1440 and 319/34560, both larger than ρ. At z=−3/2 their common
value exceeds ρ−1, as required for pairs without a deep position.

The amount available at each marked position is now 17+φ(s).
For (11) of Theorem 3.48g use R=R₂−ρ and replace 16 by 17. On
multiplying the difference by 3+x the left side becomes

    (89x⁶+51x⁵−25x⁴+357x³+1160x²+3264x+9792)/576.

On the same three rectangles, the respective least Bernstein coefficients
are 140639/4096, 329063/40960 and 112269/10000, at the same indices.
This proves

    16D+M/128 ≤ 22−(t−2)/8.                                    (5)

The scalar identities and Bernstein coefficients are checked by
`audit_slopes.py` using rational arithmetic. ∎

## Optional Gram constraints using the same trace variables

For each of (2) and (4), the scalar loss tr W L² can be charged jointly
against its products with I and S. Indeed tr L=0 and

    tr SL=−M/2,       tr S²L=−4m₃+(2/5)m₅.

Consequently for k=2, with a₀=18+2t−16D−M/8, we have

    [ 54        t               −M/2             ]
    [ t         6               −3M/2−4m₃+2m₅/5 ]  ⪰ 0.
    [ −M/2     −3M/2−4m₃+2m₅/5   144a₀/7        ]

This uses the weighted real Hilbert–Schmidt Gram of I,S,L with
weight 3I+S, increasing its last diagonal using (2).

In dimension 19 the same construction applies to k=0,22,−1/8.
Here (1) retains tr φ(S) in full. Use two orthogonal copies of
the matrix space with weights W and α(S), respectively. Take I and S
in each copy, then the joint vector (L,S−S³). The first four
probes have known products through the fifth moment. Replace the
last diagonal by

    22+k(t−2)−16D−ρ M,

with ρ=221/8640, 239/30000, 1/128 respectively.

For the variables used by the fifth-moment calculation, put

    C = ∑_{i,j,k distinct} tr Π_i Π_j Π_k Π_j,
    X = (1/2) ∑_{i,j,k distinct} tr Π_i Π_j Π_k Π_j Π_k,

using full projections. The sum defining X is real by reversal.
Expanding inside the trace gives

    M  = 16Q+12−32(D+C),
    m₄ = 16(D+2C)−4Q−228−3m₃,
    m₅ = 2(160X−16(D+2C)+8Q−207)−3m₄.

Thus no additional variables are required when the trace variables
are present. The linear upper bounds alone can use a lower estimate
of D. The weighted Gram blocks require the true trace variables.

## Reproduction

Run the standard-library checks from the repository root.

    python search/degree30/audit_slopes.py
    python search/degree30/audit_slope_cuts.py

The second check reduces cyclic words and verifies the four weighted
Gram matrices in [`slope_cuts.py`](../search/degree30/slope_cuts.py).
To add the cuts to the [whole model](103-whole.md) after the angle
layer, pass the actual unscaled D,Q,C,X of [note 102](102-coupled-angles.md)
to `slope_cuts.apply(s, D, Q, dim, C, X)`. The flag dim is true only
for dimension 19. These constraints do not require any graph symmetry.
