# A linear improvement using the cost of the same pair

**Theorem 3.48r.** In every dimension, with the notation of
[Theorem 3.48q](108-commutator-spread.md),

    D + C + Q + (2/5) max(0,Q−20) ≤ 243/8.

This is strict for Q>20. The commutator of one projection has a cost
determined by the angles of the **other two**. Summing these costs
gives a bound in terms of D, and the fourth moment forces D to be
large when the commutator cost is small.

Suppose x=Q−20>0, so 0<x≤1/4. Put

    F=243/8−D−C−Q = O+τ(E³),      k=2/5.

Here F denotes a scalar slack. In particular (2) of Theorem 3.48q gives
F≥∑ f over the three choices of projection P, where f=h(2m−h).

## The fourth moment

We claim that

    D−3/8 ≥ 47/48 − (35/48)x − 2F.                                (1)

Write t=4Q−78=2+4x. In the proof of [Proposition 3.48n](106-spread.md)
we have U≤t+2Δ, and m₄=16τ(E⁴) satisfies

    m₄ ≤ min((7/12) U², (9/4)(t+Δ)) − 9Δ.

When Δ≤1/2, use the first term. Since (7/3)(t+Δ)≤49/6<9 this
gives m₄≤(7/12)t². When Δ≥1/2, the second term gives the same
conclusion since (9/4)t−27/8 < (7/12)t² by completing the square.
Thus m₄≤(7/12)(5t−6) on [2,3]. The trace identities in notes
[102](102-coupled-angles.md) and [104](104-angle-overlap.md) give
D=3/2−m₄/16−2F. Substituting proves (1).

## The angle cost in a single pair

Let D_P be the contribution to D of the two ordered directions of
the pair opposite P. We show

    (47/48 − (35/48+2k)x) f > k x (D_P−1/8).                    (2)

Indeed summing (2) and applying (1) gives

    (47/48 − (35/48+2k)x) F > k x (47/48 − (35/48)x − 2F),

which reduces to F>kx.

For the opposite pair write m=κ₁, M=κ₉ and put

    w²=∑_{j=2}^9 (κ_j−1/2)²,    s=m−m²−w²,    r=1/2+w−m.

Here w≥0 and r is an upper bound on the spread. We have 0<m≤2/3,
0≤w≤1/2 by q≤1/4, using all nine terms if m>1/2. By Theorem 3.48q,
h=s+x/2 and x≤2(M−m)h≤2rh. Hence 0<r<1, s>0 and

    x ≤ 2rs/(1−r),          2m−h ≥ (2m²+(m−w)²)/(1−r).

Using h/x≥1/(2r) gives the lower bound for f/x below. The second
bound follows by taking out the smallest cosine, then using
κ_j+1/2≤1+w on the remaining eight.

    f/x ≥ a/(2r(1−r)),      a = 2m²+(m−w)²,
    D_P−1/8 ≤ b,            b = 2w²(1+w)²−m²+2m⁴.

Since the coefficient of f in (2) is positive, it suffices to prove

    a [(47/48)(1−r)−(35/48+2k)2rs] − 2k r(1−r)² b > 0.          (3)

## Short rational certificate for (3)

Cover [0,2/3] × [0,1/2] by the two triangular parameterizations

    (m,w)=z(2/3,v/2),         (m,w)=z(2v/3,1/2),       0≤z,v≤1.

Divide (3) by z², which is positive since m>0. The polynomial after
cancellation has bidegree at most (5,7). Express it in the Bernstein
basis on the unit square. Whenever a coefficient is nonpositive,
bisect both variables and repeat on the four subsquares. Here are the
exact counts and minima over the final rectangles.

| Parameterization | Rectangles | Greatest depth | Least coefficient |
|---|---:|---:|---:|
| First | 1 | 0 | 26521/115200 |
| Second | 19 | 4 | 13733/209715200 |

The Bernstein polynomials are nonnegative and sum to one, proving
(3). The standard-library [checker](../search/degree30/audit_joint_line.py)
obtains the coefficients by exact interpolation at the tensor grid
(i/5,j/7), then takes midpoint averages. Run it from the repository root
with `python -S search/degree30/audit_joint_line.py`. ∎
