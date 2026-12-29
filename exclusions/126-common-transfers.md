# Forty-seven pairs with nonzero transfers through both other contexts

**Theorem 3.48ap.** In any positive (10,10,10) realization over ℝ or ℂ in any
dimension there are at least **47 unordered pairs** of distinct events
lying in the same context A with

    ⟨g_i, Π_B g_j⟩ ≠ 0,     ⟨g_i, Π_C g_j⟩ ≠ 0.

This counts all three choices of A, among 135 pairs. Each pair shares
neighbours on both sides, even on the actual support. Consequently
at least one context contains sixteen such pairs. We will also prove
that **every** ten-event context, regardless of the other context
sizes, contains at least **twelve**. The argument allows
arbitrary cancellations in the overlaps.

## 1. Compressing to any subset of events

Use the ordered angle cost D and overlap Q of
[note 104](104-angle-overlap.md), in particular 32D+Q≤64. Use
state-positive phases and write Ψ=ψψ†. For i in A put

    R_B=Π_A Π_B Π_A−Π_A/4−3Ψ/4,      K=R_B+R_C,     k_i=⟨g_i,K g_i⟩,
    X_i=16(‖R_B g_i‖²+‖R_C g_i‖²),   δ_i=1−9p_i.

Thus R_B,R_C vanish on the state, ∑ X_i=16D and ∑ k_i=Q−39/2.
Write E=Π_A+Π_B+Π_C−(3/2)(I+Ψ), Δ=Π_B−Π_C. By triangle freedom
Π_B g_i and Π_C g_i are orthogonal. Therefore 2E g_i has squared
norm δ_i, and the ten deficits sum to one per context.

We first show that for **any** choices 0≤λ_i≤1,

    ∑ λ_i(X_i−5δ_i) ≤ 8D.                                            (1)

Take a subset of A with projection P onto its event vectors. By
expansion, using ΔΨ=0,

    P(R_B+R_C)P=P E P,      P(R_B−R_C)P=P(EΔ+ΔE)P.

Since ‖Δ‖≤1 these two matrices have Frobenius norms at most
‖EP‖_F and 2‖EP‖_F. Thus

    8(‖P R_B P‖²_F+‖P R_C P‖²_F) ≤ 20‖EP‖²_F = 5∑_{i in P}δ_i.

The entries between the subset and its complement occur twice in
each full squared norm. Hence ∑_{i in P}(X_i−5δ_i) is at most
8(‖R_B‖²_F+‖R_C‖²_F). Sum over the three contexts and use linearity
to obtain (1). We will also use 16‖K g_i‖²≤4δ_i.

## 2. Cost of a missing transfer

For each i let c_i count partners j with both transfers nonzero.
Let M_i consist of the remaining 9−c_i partners. Fix i, suppress the
index, and put

    d=δ_i,    p=p_i,    n=∑_{j∈M_i} p_j,    z=9n.

For any b>0, a≥0, α real, write v=b+2a. Then

    bX_i + α k_i + 4ad ≥ (1−d) U(z) − α²(8+d)/(288v),                (2)
    U(z)=2bz(v+α/24)² / (v(9(b+v)−bz)).

Here is a direct square completion. Set x_j=4⟨g_j,R_B g_i⟩/(3√(pp_j))
for all j in A, and y_j analogously. Write r=x+y, w=x−y. These
columns have zero probability-weighted means. The left side of (2)
is at least bX_i+α k_i+16a‖K g_i‖². Dividing this by 1−d gives

    (1/2)∑ p_j (b|w_j|²+v|r_j|²) + α r_i/12.

Complete the square using r′_j=r_j+α(1{j=i}/p−1)/(12v). This
replaces r by r′ in the sum and the last term by
−α²(1/p−1)/(288v). On M_i at least one of x_j,y_j equals −1,
so |w_j|=|r′_j+2+α/(12v)|. Let t be the weighted mean of r′
on M_i for n>0. Its mean on the complement is −nt/(1−n).
Consequently the new sum is at least

    (n/2)(b|t+2+α/(12v)|² + v|t|²/(1−n)) ≥ U(z),

where the second step minimizes over t. The bound also holds at
n=0. Multiplying back by 1−d proves (2).

## 3. Both ends of the same pair

Let H_i be the set of c_i counted partners. Since the deficits in A
sum to one,

    z_i=8−c_i+δ_i+∑_{j∈H_i}δ_j,     8−c_i ≤ z_i ≤ 9−c_i.

Using both ends gives

    ∑ (1−δ_i)z_i ≥ ∑ (1−δ_i)(8−c_i+(1+c_i)δ_i).                     (3)

Indeed the difference is exactly ∑(δ_i−δ_j)² over the counted
unordered pairs.

The following elementary inequality finishes the count. All decimals
are exact. Set

    θ=4.325,    γ=.75,    α=2.35,    β=7.36,    η=1.13,    L=7.3.

Choose a and λ by the table, and set b=θ+γλ, v=b+2a.

    c                0     1     2     3     4     5     6     7     8    9
    d≤.15     a      0    .25   .42   .76   1.25  1.75   2    1.25   0    0
              λ     .10   .60    1     1     1     1     1     1     0    0
    d≥.15     a      0     0     0     0     0     0     0     0     0    0
              λ      0    .25   .50    0     0     0     0     0     0    0

For each row with d in the specified part of [0,1], throughout 8−c≤z≤9−c,

    c+(β−4a−5γλ)d−α²(8+d)/(288v)
       +(1−d)[U(z)+η(8−c+(1+c)d−z)] > L.                              (4)

The left side is concave in d on each interval, so take endpoints.
After clearing the positive denominator 9(b+v)−bz this requires
only a quadratic in z. The [rational check](../search/degree30/check_many_cross.py)
verifies all forty by the endpoints and any interior minimum.

Sum (4) and apply (2) and (3), then (1). Since θ+γ/2=2α we obtain

    30L < ∑ c_i + 3β + 16(θ+γ/2)D + α(Q−39/2)
        ≤ ∑ c_i + 3β + (89/2)α.

It follows that ∑ c_i>92+69/200. This is twice the number of counted
pairs, proving the claim. ∎

### Dependence on the overlap

Keep the slack in the last line. If N counts the unordered pairs, then

    N > 46 + 69/400 + (47/40)(64−32D−Q).

This tests a proposed combination of transfer zero patterns and
principal angles. Replacing N by the number of partners sharing
neighbours on both sides gives the same necessary inequality on any
triangle-free extension. By [Theorem 3.48j](104-angle-overlap.md),
the term 64−32D−Q is at least 17(20−Q) in any dimension, and at least
177(20−Q) in dimension 19. Thus in dimension 19 even Q≤19.95 would
force **57** such unordered pairs.

## 4. A single ten-event context

Now fix A of size ten, with unrestricted B,C. Put

    H=R_B−R_C,    s=tr K²+tr H²,    u=tr KH,
    a_B=‖R_B‖²_F=(s+2u)/4,         a_C=‖R_C‖²_F=(s−2u)/4.

Here the local bounds are ∑ X_i=8s and ∑ λ_i(X_i−5δ_i)≤4s.
The same proof of (4) works with

    θ=4.34,    γ=.545,    α=0,    β=7.13,    η=1.143,    L=7.11,

    c                0     1     2     3     4     5     6     7     8    9
    d≤.15     a     .15   .37   .55   1.04  1.53  1.94  1.56   .73   0    0
              λ     .38    1     1     1     1     1     1     .40   0    0
    d≥.15     a      0     0     0     0     0     0     0     0     0    0
              λ      0    .35   .44    0     0     0     0     0     0    0

The checker above includes these forty quadratics. If s≤1.132 this gives

    ∑ c_i > 10L−β−8(θ+γ/2)s ≥ 22+249/1250,

proving the twelve-pair bound. We treat s>1.132 using the following
constraint on the two angles.

    If s>1.132, then s−.7 |u| ≤ .901.                                 (5)

To see why it suffices, let d_i be the total probability in A of
events j≠i with ⟨g_j,Π_B g_i⟩=0. The cost of these zeros in column
i of R_B is at least 9p_i d_i/(16(1−d_i)). Indeed the entries there
are −3√(p_i p_j)/4, and the column is orthogonal to the state. Apply
Cauchy on the remaining coordinates to get the bound. Summing and
using Jensen gives ∑ p_i d_i ≤ 16a_B/(9+16a_B), and likewise for C.
If there are at most eleven pairs with both transfers nonzero,
then summing the two missing masses gives

    16a_B/(9+16a_B)+16a_C/(9+16a_C) ≥ 1−∑ p_i²−22/81 ≥ 50/81.

Clearing denominators gives 4u²≤(s−225/224)(s+9/4). But by (5)

    4(s−.901)² ≤ .49(s−225/224)(s+9/4),

false at s=1.132 with the difference increasing thereafter.

## 5. Proof of the two-angle constraint

Work on the state complement and now write A,B,C for the reduced
projections. Put Δ=B−C as before. We have

    K=AEA,       H=AΔA=A(EΔ+ΔE)A,        Δ²=I−(B+C−I)².

In an orthonormal eigenbasis of H on the range of A, for each
eigenvector v put

    h=⟨v,Hv⟩,       k=⟨v,Kv⟩,      l=‖(I−A)Ev‖²,
    e=k²+l,          o=‖Kv‖²−k².

Thus ∑(e+o)=‖EA‖²_F=1/4, s=∑(k²+h²+o) and u=∑kh. The
anticommutator gives h(1/2−k)=Re ⟨(I−A)Ev,(I−A)Δv⟩. The second
factor has squared norm 3/4+k−e−o−h² by the formula for Δ². Thus

    h²(1/4−k+e) ≤ (e−k²)(3/4+k−e).                                   (6)

We use the following scalar inequalities, proved below. Whenever
0≤k²≤e≤1/4 and 0≤h≤1 satisfy (6), each row gives

    k²+h²+λkh ≤ a e + b e² + c(e−.23)².

          λ       a       b       c
    I     0      3.46    6.22     0
    II    0      3.11    9.80     0
    III   .7     3.67   14.90     0
    IV   −.7     2.70    3.61    .5

I and II allow either sign of h, and III also bounds k²+h²+.7|kh|
since k,h can both be replaced by their absolute values in (6).

If every e≤1/8 then I gives s≤(3.46+6.22/8)/4. Otherwise put E₁
equal to the largest e and t=1/4−E₁. The remaining e's plus **all**
the o's sum to t. If E₁≤.205 apply I to the largest term and II
to the others to obtain

    s ≤ 3.46 E₁ + 6.22 E₁² + 3.11 t + 9.8 t² ≤ 1.132.

The last step uses convexity and the endpoints 1/8 and .205. Otherwise
swap B and C if necessary so the first h is nonnegative. Apply IV
to that term and III to the others, obtaining

    s−.7|u| ≤ s−.7u ≤ 2.70 E₁ + 3.61 E₁² + .5(E₁−.23)²
                               + 3.67 t + 14.9 t² ≤ .901,

again by convexity using .205 and .25. This proves (5).

## 6. The four scalar inequalities

It suffices to treat the largest permitted h, since the left side
is convex in h and the bound holds at zero. Put z=1/2−k and
L=1/4−k+e. We have z²≤L≤z. If z=0 check h=1 directly. Otherwise set
v=L/z and u=z²/L. These lie in [0,1] and give

    k=1/2−uv,     e=1/4−uv(1−v),     h²=(1−u)(1−uv²).

For v<1 put x²=(1−u)/(1−uv²). Then x∈[0,1], and setting

    D=1−x²v²,     T=D−4(1−x²)v(1−v),     J=D−2(1−x²)v,    P=x(1−v²),

we have e=T/(4D), k=J/(2D), h=P/D. The case v=1 follows by
continuity in u,v. Each inequality after multiplying by 16D² becomes

    4aTD+bT²+c(T−.92D)²−4J²−16P²−8λJP ≥ 0.

The [rational check](../search/degree30/check_context_angles.py)
verifies these by nonnegative Bernstein coefficients on the unit
square. Split at v=1/2 and on each half use the two triangular
substitutions

    (x,v)=(r,(1±rw)/2),      (rw,(1±r)/2),         r,w∈[0,1].

Use bidegree (8,4) and subdivide both variables at their midpoints
where a coefficient is negative. The four rows respectively use
10,13,16,13 final boxes with at most three subdivisions in depth. ∎

    python -S search/degree30/check_many_cross.py
    python -S search/degree30/check_context_angles.py
