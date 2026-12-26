# The angle bound in all dimensions

**Theorem 3.48g.** For a (10,10,10) GHZ realization in any dimension, use the
six ordered pairs of reduced projections from
[Theorem 3.48f](100-angle-sharp.md). Then

    D = ∑_{i≠j} tr (P_i P_j P_i − P_i/4)² < 11/8.

In particular the sum over the two ordered directions of some pair is
less than 11/24. This uses all three contexts and no graph or probability
pattern. Work on the span of the events to avoid redundant zero eigenspaces.
The dimension-19 result has already been proved, so suppose the dimension
is 19+q with q≥1. The proof controls the cost of the q extra dimensions in
the reflection argument. It works over the real or complex numbers.

## 1. Compression and the lower end of the spectrum

Work on the state complement W of dimension 18+q. Use the notation of
[Theorem 3.48f](100-angle-sharp.md), in particular A_i=2P_i−I and
S=∑ A_i. The rank-nine projections span W. Thus the eigenvalues s of S
are strictly above −3. The trace identity gives

    tr S=−3q,     ∑ p(s)=6,     p(s)=s²(3+s).

In particular s<6/5. Mark the q smallest eigenvalues, counting multiplicity.
We first prove

* every unmarked eigenvalue is at least −3/2,
* every two distinct unmarked positions have eigenvalue sum at least −2.

Let e=∑_{marked}(3+s). If the k lowest unmarked eigenvalues are
negative with sum −a, k=1 or 2, the largest 3k positive eigenvalues
(padded with zeros) have sum at least a−e.

Indeed compress the P_i to the top eighteen eigenvectors. Each compression
is a positive contraction of rank at most nine, so enlarge it to a rank-nine
projection there. Their new reflection sum S' dominates the compression
of S and has trace zero. Thus in increasing order the eighteen eigenvalues
increase by nonnegative increments totalling e. Apply
[Theorem 3.48a](94-dimension-spectral.md) to S'. This majorization holds
without a complementarity assumption by continuity, since triples of
pairwise complementary nine-planes are dense in dimension eighteen.
The total increment over the bottom k and top 3k positions is at most e,
proving the comparison.

For the first assertion suppose the lowest unmarked eigenvalue is −a
with a≥3/2. All marked negative magnitudes are at least max(a,3−e).
Their contribution to the trace identity is at least e max(a,3−e)².
By the comparison for k=1 and convexity on the positive axis,

    6 ≥ (3−a)a² + e max(a,3−e)² + u² + u³/9,    u=max(0,a−e).

If e≥a the first two terms are at least 3a²>6. For fixed e and
a≥max(3/2,e) the right side increases with a. On a≥3−e its derivative is

    (8/3)a(3−a) + (4a/3−2)e + e²/3 ≥ 0.

On a≤3−e the derivative is 6a−3a²+2u+u²/3. It is concave in a
and nonnegative at both endpoints 3/2 and 3−e. If e≥3/2 use a=e.
Otherwise substitute a=3/2. The excess over 6 there is

    e (21/4−9e/2+8e²/9) > 0             (0<e≤3/2).

This proves the first assertion. For the second, two such negative
magnitudes with sum at least 2 contribute at least 4 as in Theorem 3.48f.
The larger is at least one, so the marked contribution is at least e.
If e>2 we are done. Otherwise the k=2 comparison gives

    6 ≥ 4 + e(3−e)² + (2−e)²/2 = 6 + e(2−e)(7/2−e).

For e=2 the two negatives must contribute exactly four, so cannot
have sum greater than two. This proves both assertions.

## 2. Corrected traces and signed weights

Retain the notation, constants and equation numbers of
[Theorem 3.48f](100-angle-sharp.md). In formulas involving traces
of polynomials in the A_i use the linear functional

    τ(f)=tr f(A₁,A₂,A₃) − q f(−1,−1,−1).

It is cyclic and τ(A_i)=0. It is used only for identities.
In particular the operators defining D, C_i, K_i, B_i vanish under
the scalar substitution. With m_j=τ(S^j), equations (1)–(2) hold
unchanged. Explicitly in (1), 16D = ∑ τ((Y_i²−I)²), subtracting
9q per summand from the uncorrected second expression in (1).
To see the odd trace identity for Y_i, the interior
eigenvalues are paired and the excess multiplicity of −2 over 2 is q.
Also 3m₂+m₃=6. In (5) the extra scalar evaluation vanishes because
9−(−3)²=0.

We make one change to the square estimates. Write

    ω(s)=max(0,−w(s)),     Ω=ω(S),     V'=V+2Ω=2(W+Ω)+ηI.

Then V' is positive. Use the right side of (6) with V' and the original
W, interpreting the W term as a signed trace, without any positivity
assumption on W. This is still an upper bound on J. Indeed the
coefficient difference in the two orientations is now

    (w(z)−a−3bz)d² + (2w(z)+η−α(z)+ω(s)+ω(t)) z².

For z<−3/2 the first term is nonnegative, w is affine, and
η=α(−3/2)≥α(z). For z≥−3/2 drop the ω terms. The original scalar
check works with |d|≤6/5−z. For z>3/23 the cubic to check becomes

    3400z³+19005z²−6048z+648 > 0,

again by the negative discriminant of the quadratic part.

Equation (8) is an identity. For (9) use V' in the inequality for a
mean. Its right side increases by exactly (1/2)tr Ω U where

    U = ∑ A_i T A_i,      T=∑ B_i².

Indeed ∑(G_i G_i†+A_i G_i G_i† A_i)=2U follows from
G_i G_i†=2T−3B_i². The other signed term satisfies
−tr W L² ≤ tr Ω L². Thus the upper bound (7) gains at most

    tr Ω(L²+U/2).

Put ρ=221/8640, φ(s)=α(s)s²(1−s²)², and define the scalar remainder

    R(z,d)=(3848z³+6552z²+5344z+3141+(2200z+1080)d²)/8640−ρ.

Use (1), (2), (5) and the polynomial identity after (3), exactly as
in Theorem 3.48f. Since φ(−3)=−16, this gives

    22−16D−ρ∑μ ≥ 16q + ∑ φ(s) + ∑ μ R(z,d) − tr Ω(L²+U/2).      (10)

The first sum on the right is over individual eigenvalues. The second
is over ordered positions, with z=(s+t)/2, d=(s−t)/2 and
μ=∑_i |(C_i)_{st}|². It remains to show that the right side is positive.

## 3. Contributions from marked positions

When neither position is marked, R≥0 wherever μ is nonzero, by §1
and the second scalar check of Theorem 3.48f. Call a position deep
if s<−3/2. All deep positions are marked. For a pair with both
eigenvalues at least −3/2 and z<−1, one has |s−t|≤1 and R≥−1.
For the latter bound use |d|≤z+3/2 and the same two increasing
endpoint cubics on [−3/2,−1]. Thus among pairs without a deep
position, all negative terms together cost at most six per marked
position. Indeed each such pair uses a marked position, each
∑_{i,t}|(A_i)_{st}|²=3, and both orientations are counted.
Each marked position has 16 available in (10), and φ(s)≥0
everywhere outside the deep positions.

Fix a deep position s=−x with 3/2<x<3, put r=(9−x²)/3, and write
μ_s=∑_t μ=T_{ss}. We have

    (L²)_{ss} ≤ 3 μ_s,       U_{ss} ≤ (x²/3) μ_s + 48r.

The first estimate is Cauchy–Schwarz. For the second, write
A_i e_s=(s/3)e_s+v_i for a unit eigenvector e_s. Then ∑v_i=0
and ∑‖v_i‖²=r. Also T≤48I since ‖C_i‖=‖[A_j+A_k,A_i]‖≤4.
Consequently the diagonal loss for s from the final trace of (10)
is at most

    h ((3+x²/6) μ_s + 24r),      h=ω(−x)=(4/45)(x−3/2).

For each t at a different position write ν_t=∑_i |(A_i)_{st}|².
Then ∑ν_t≤r by the diagonal inequality ∑_i |(A_i)_{ss}|²≥s²/3.
Also μ=(x+t)²ν_t. Charge to this deep position just its own
orientation if t is deep (j=1), and both orientations otherwise
(j=2). It suffices to check

    (16+φ(−x))/r > 24h + ((3+x²/6)h − j R(z,d))(x+t)²            (11)

for these j, and also for j=0 to allow omission of positive
contributions from R. Indeed (11), weighted by ν_t/r and summed,
bounds the two losses together. The unused weight can be assigned
to t=−x, which has zero second term.

## 4. Scalar check of (11)

Multiply the difference in (11) by 3+x. The left side becomes

    M(x)=(11x⁶+6x⁵−4x⁴+42x³+137x²+384x+1152)/72.

The resulting polynomial in x and t has bidegree at most (6,5).
For x in [3/2,3], the following are its least Bernstein coefficients
on each indicated rectangle, at the index shown (starting at zero).

| j | t interval | least coefficient | index |
|---|---|---:|---|
| 0 | [−3,6/5] | 16559/512 | (0,0) |
| 1 | [−3,−3/2] | 6787/1024 | (0,0) |
| 2 | [−3/2,6/5] | 38561/6250 | (6,4) |

These are rational polynomial identities. To reproduce them, map
each interval affinely from [0,1] and apply to each monomial u^a v^b
the linear functional

    binom(i,a) binom(k,b) / (binom(6,a) binom(5,b))

for 0≤i≤6 and 0≤k≤5. The Bernstein basis functions are nonnegative
and sum to one. The positive coefficients therefore prove (11).
Run `python search/degree30/audit_angle_all.py` from the repository root
for an exact check using rational arithmetic.

This accounts for all losses in (10), strictly at every marked
position. Hence 16D+ρ∑μ<22. ∎

## 5. The overlap bound also holds in all dimensions

**Corollary 3.48h.** Let Q be the sum of the squared absolute overlaps
of the unit event vectors over all directed cross-context pairs,
including both orientations. Then

    Q ≤ 81/4 − 3e/4 ≤ 81/4,

where e is twice the sum of the q smallest eigenvalues of the frame
operator on W. For q=0 use e=0. In particular the first upper bound
is strictly below 81/4 when the span has dimension above 19.

Indeed Q = tr F² − 30 = 39/2 + m₂/4 where F is the sum of the
three full context projections. For q=0 this follows from
[Corollary 3.48b](94-dimension-spectral.md), which also proves the
upper bound in that case. For q>0 let h(s)=s²(s+1). We have

    τ(h(S)) = m₂ + m₃ = 6 − 2m₂.

All marked eigenvalues are negative, since the unmarked eigenvalues
sum to −e < 0 and are at least as large. Hence each marked s gives

    h(s) + 18 = (s+3)(s²−2s+6) ≥ 6(s+3).

If the unmarked values have h ≥ 0 this gives τ(h(S)) ≥ 6e. Otherwise
by §1 exactly one unmarked value −a has 1 < a ≤ 3/2. Then each
marked s is at most −a and the coefficient 6 above can be replaced
by 9. On the other hand, the three largest positive unmarked values,
padded by zeros, sum to at least u=max(0,a−e). By convexity their
h contributions total at least

    f(u) = 3h(u/3) = u²/3 + u³/9 ≥ f(a) − 7e/4 ≥ a²(a−1) − 7e/4.

Here f′ ≤ 7/4 on [0,3/2] and f(a) − a²(a−1) = 4a²(3−2a)/9.
Thus τ(h(S)) ≥ 6e also in this case. This gives m₂ ≤ 3−3e,
as required. ∎

Both bounds are necessary for any positive (10,10,10) realization.
They do not yet contradict the support constraints.
