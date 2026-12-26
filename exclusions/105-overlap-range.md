# A lower bound on the directed overlap sum in any dimension

**Theorem 3.48k.** In every positive (10,10,10) realization,

    Q = ∑_{X≠Y} tr Π_X Π_Y > 18 + 1/12.

The argument uses the existence of an event of side degree at most two
([Theorem 3.93j](31-minimum-side-degree.md)), with no lower bound on its probability. It works over
ℝ and ℂ and allows edges to be added while preserving triangle freedom.

## A trace inequality and a bound on each off-diagonal compression

Use Π_X for the full context projection, P_X for its reduction to the
orthogonal complement of the state, and E = ∑P_X−(3/2)I there, extended
by zero on the state. Let P,Q',R be the three reduced projections in any
order. We have Re tr(PQ'R) = −1 since the unreduced trace vanishes by
triangle freedom. Put r=(Q−18)/2 and write ‖·‖ for
the Frobenius norm unless specified. The useful identity is

    r = 4‖P E R‖² + ‖P Q' + (I−2Q')R Q'‖².                       (1)

Indeed the first term expands to tr PR−4+4 tr(P Q' R Q'), while the
second is tr(P Q'+Q' R)−2−4 tr(P Q' R Q'). Their sum is r since Q/2 includes three contributions from the state. The
second term also equals

    ‖Q'(P−R)Q'‖² + ‖(I−Q')EQ'‖²

by projecting onto Q' and its orthogonal complement. Consequently

    ‖P E R‖² ≤ r/4,          ‖P R‖op ≤ (1+√r)/2.                 (2)

The second inequality uses PER=PR+P(Q'−I/2)R. In particular Q≥18
and the weak bound is sharp for the trace and rank conditions alone,
as seen on eight trine planes plus three mutually orthogonal tails,
one per projection.

## A low event forces nine nearly maximal probabilities

Suppose r≤1/24. Thus ‖P_A E P_B‖² ≤ 1/96 < t = 4/375 for all pairs.

For an event i of A with unit vector g_i, probability
p_i and neighbour mass m in B, put N=∑_{b~i in B} √p_b g_b, using
phases such that ⟨ψ,g_i⟩=√p_i. Then

    ‖P_B E g_i‖² ≥ p_i φ(m),    φ(m)=(1−3m)²/(4m(1−m)).        (3)

Indeed ⟨N−mψ,E g_i⟩=√p_i (1−3m)/2 by the edge formula
2⟨g_b,E g_i⟩=⟨g_b,g_i⟩−3√(p_i p_b). The centred vector has squared
norm m(1−m). The same identity excludes m=0 or 1.

Choose a low event x in A towards B. Then m≤2/9 and φ(m)≥9/56.
Using ‖P_A g_x‖²=1−p_x in (2) gives

    (9/56) p_x ≤ t(1−p_x),   hence   p_x≤1/16.

Put δ_i=1−9p_i. The nine other events of A have total deficit
ε=9p_x≤9/16.


**One energy budget for both ends.** Let H be a subset of B in which
each b has neighbour mass m_b≥1/3 in A. Then

    t ≥ ε/56 + ∑_{b∈H} p_b φ(m_b).                                 (4)

To see this, test P_A E P_B with Hilbert–Schmidt witnesses
g_x ⊗ (N_x−m_xψ)† and (N_b−m_bψ) ⊗ g_b† for b∈H. Their real
inner products with the tested matrix are √p_i (1−3m_i)/2 as in (3).
The b-witnesses are mutually orthogonal. Their real inner products
with the first witness are

    √(p_x p_b) (h−m_x)(h−m_b) ≥ 0,

where h is 1 on an incidence between x and b and 0 otherwise.
In the test vector use each witness with coefficient given by its
inner product with the matrix divided by its squared norm. These
coefficients have opposite signs at the two ends, so the squared
norm of the test vector is at most its inner product with the matrix.
Cauchy gives (4), using p_x φ(m_x)≥ε/56.

A column b in B meeting at least four of the nine has
m_b≥(4−ε)/9, hence φ(m_b)≥9(1−ε)²/80. Here φ increases above 1/3.
Two such columns have combined probability at least 1/9, giving

    t ≥ ε/56 + (1−ε)²/80 ≥ 9/784 > t,

a contradiction. Thus there is at most one such column.

## Missing pairs

Use the defect R_AB = P_A P_B P_A−P_A/4. We have

    K = R_AB + P_A E² P_A = P_A E P_B P_A + P_A P_B E P_A.

This follows by expanding E. Equations (1)–(2) give

    ‖K‖_F ≤ 2 ‖P_B P_A‖op ‖P_A E P_B‖_F ≤ (1+√(1/24)) / √96 < 1/8.

A pair i,j of the nine without a common B neighbour satisfies

    K_ij = −(3/4)√(p_i p_j) + ⟨Eg_i,Eg_j⟩,
    4 |K_ij| ≥ √((1−δ_i)(1−δ_j))/3 − √(δ_i δ_j),                (5)

since ‖Eg_i‖² = δ_i/4.

At x itself, K_xx = ‖Π_B g_x‖²−3p_x ≥ p_x/m_x−3p_x ≥ ε/6.
As Kψ=0, the off-diagonal entries in row x have squared sum at least
p_x K_xx²/(1−p_x). Write K₉ for the principal submatrix on the nine
other events. Thus

    ‖K‖_F² ≥ (1+2ε/9) ε²/36 + ‖K₉‖_F².                         (6)

### A weighted count of missing pairs

Select l=4 or 9 missing unordered pairs of the nine. Let H be their
adjacency matrix and D the diagonal degree matrix. Sum the right
sides of (5) over the l pairs. Writing v_i=√δ_i, the result is at least

    l/3 − vᵀ(H+(5/12)D)v/2 ≥ l/3 − λ ε/2,

where λ=16/5 for l=4, and λ=11/2 for l=9. Here we used
√(1−s)≥1−5s/8 for 0≤s≤16/25, with s=δ_i+δ_j≤9/16. For the eigenvalue
bound, test the positive vector d_i+c with d_i the degree, c=3/4
for l=4 and c=1 for l=9. At a vertex of degree d the sum of neighbour
degrees is at most l + min(l−d,binom(d,2)) by counting edges within
the neighbourhood a second time. Thus the row ratio is at most

    5d/12 + (l+min(l−d,binom(d,2))+cd)/(d+c) ≤ λ.

Substitute the integers 1≤d≤min(l,8). The respective maxima of this
bound are 211/66 and 65/12. Cauchy, counting both orientations, gives

    ‖K₉‖_F ≥ (l/3−λ ε/2)/√(8l).                                 (7)

### Every column meets at most four of the nine

At most one column meets four. At least four pairs are missing.
Otherwise there must be exactly one column meeting four and nine
meeting three. All 6+9·3=33 witnessed pairs must occur once.
Each event in the four-set sees three partners through that column
and two through each additional column, hence an odd number in total,
at most seven. Each of the four events therefore misses a partner,
necessarily outside the four-set. This gives four distinct missing
pairs, a contradiction.

Apply (6) and (7) for l=4. They give

    ‖K‖_F² ≥ (1+2ε/9) ε²/36 + (4/3−8ε/5)²/32 > 1/64.

For the last inequality replace ε³ by its tangent at 3/5. The resulting
quadratic has minimum 6841/436500. This is impossible.

### One column b meets at least five of the nine

Write q_b=‖Π_A g_b‖² and m=m_b≥(5−ε)/9. The squared norm of P_A E g_b
on its neighbour coordinates is (q_b−6p_b+9m p_b)/4 by the edge
formula. On the other coordinates it is at least p_b(1−3m)²/(4(1−m))
by Cauchy, since the total inner product with ψ is zero. Consequently

    q_b ≤ 4t + p_b (5−9m)/(1−m)
        ≤ 4t + 4ε(5−ε)(t−ε/56)/(2−ε)² < 3/50.

For the second inequality, if 5−9m is negative
we are already done. Otherwise use p_b ≤ (t−ε/56)/φ(m) from
(4), then bound 5−9m by ε and m/(3m−1)² by its value at
(5−ε)/9. The last uses
ε(t−ε/56)≤14t² and ε≤9/16.

Subtract the single column contribution Π_A g_b g_b† Π_A from K.
Its Frobenius norm is q_b. The remaining columns witness at most 27
pairs, so nine are missing. Apply (7) to the modified matrix and
then use the triangle inequality. Since √72<9,

    ‖K₉‖_F ≥ (3−11ε/4)/9 − 3/50 > 0.

Equation (6) gives ‖K‖_F² ≥ ε²/36 + (1/3−3/50−11ε/36)² > 1/64,
again by completing the square. This excludes the last case. ∎

## Exact checks

Run `python search/degree30/audit_overlap.py` from the repository root.
It checks the scalar estimates by rational arithmetic. The argument
does not require recognition of any particular graph.
