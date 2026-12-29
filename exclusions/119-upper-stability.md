# A uniform neighbourhood of the upper overlap endpoint

**Theorem 3.48ac.** For any positive (10,10,10) realization over ℝ or ℂ, in
any dimension,

    Q < 81/4 − 10⁻⁶.

This quantifies the weighted obstruction in
[note 111](111-weighted-proof.md). The argument allows arbitrary
triangle-free extensions of the support. All decimals below are exact.

The decomposition (1) below holds throughout the overlap range.
It separates the costs of the spread, the other cosine deviations
and the third projection. Here we use it near the upper endpoint.

Assume to the contrary that Δ=81/4−Q≤σ², where σ=.001. By
[Corollary 3.48h](101-angle-all.md), Δ≥0. Write P_A,P_B,P_C for
the three reduced projections on the state complement and Π_A,Π_B,Π_C
for the full projections.

## 1. Quantitative stability of the three projections

Fix A. We construct a comparison triple for this A, with the exact
endpoint geometry of [note 111](111-upper-endpoint.md), possibly
extended by zero on extra dimensions. Stars below mark comparison
operators, and † denotes the adjoint. The comparison may change when
we change A. We never assume its event vectors have triangle-free
support.

Use the notation of [Theorem 3.48l](106-spread.md) for B,C. In the
principal basis p_i,m_i of L=P_B+P_C−I its eigenvalues are κ_i,−κ_i
for i=1,…,9 and −1 on the remaining space. Put r=κ₉−κ₁, s=κ₉+κ₁,

    U=∑_{i=2}^8 (κ_i−1/2)²+(s−1)²/2,       q₀=U+r²/2.

Write c_ij for the nonnegative coupling in that proof, including
the extra row indexed 0. With T=3/4−Δ its two identities give

    (1−r)Δ=(1+r)(r−1/2)²+2rU+R,                                  (1)

    R=∑_{i,j≥1}2c_ij(κ_i+κ_j)(r−κ_j+κ_i)
         +∑_j 2c_0j(1−κ_j)(1+κ_j−r).

Indeed R=r(T−2q₀)−(T−1/2). The principal basis is available also
for cosines zero or one by completing the two-projection planes.
Equation (1) gives |r−1/2|≤σ. Choose α,β≥0 with α²+β²=1 such that
R≤.501σ²α² and the first two terms on the right total at most
.501σ²β². By Cauchy, with stars denoting endpoint cosines
(1/4,1/2,…,1/2,3/4),

    |r−1/2|≤.58σβ,   |s−1|≤1.01σβ,
    |κ_i−κ_i*|≤.72σβ,   sharpened to .59σβ for i=1,9.

For the last sharpening bound (|r−1/2|+|s−1|)/2 by Cauchy using
the two squared terms in (1). Replace the cosines by their starred
values to obtain P_B*,P_C*, leaving the principal axes fixed.

Let F=span(m₁,…,m₈), K=span(p₁,m₉) and G=(F⊕K)⊥. Put

    a=tr_G P_A,       b=tr_F(I−P_A).

By the coupling, a counts units outside the first row and b counts
units outside column 9. Thus R≥.37(a+b). Indeed for row 1 and
column j≠9 the coefficient is at least .37, for column 9 and row
i≠1 at least .6, and for i≠1,j≠9 at least .74. To check the last
bound for i≥2 use κ_i≥.499, κ_j≤.501 and κ_j≥.249. The extra row
has coefficient at least .74 off column 9 as well. Hence
a+b≤1.355σ²α².

On K the compression of P_A has eigenvalues λ₁≥1−a and λ₂≤b.
Indeed take a unit vector of ran P_A perpendicular to F, and a unit
vector in ker P_A perpendicular to G, respectively. Their squared
projections to K are at least 1−a and 1−b by the trace bounds. If γ is the
squared p₁ coordinate of the top eigenvector, then
|γ−⟨p₁,P_A p₁⟩|≤a+b. Also

    |T−2q₀−2s⟨p₁,P_A p₁⟩| ≤ 3.01(a+b)

by the first coupling identity since the term (1,9) cancels.
Together these give

    |γ−1/4| ≤ a+b + (|T−2q₀−1/2|+|s−1|/2+3.01(a+b))/(2s)
            ≤ .55σβ+5σ².

For example, use |T−2q₀−1/2|≤.59σβ+2.1σ² and 2s≥1.997.

Choose phases on the principal planes making the top eigenvector's
two coordinates nonnegative. Let P_A* project onto F and the unit
vector (1/2,√3/2) of K. This completes the endpoint triple. Since
the derivative of arccos√x has magnitude below 1.16 on [.249,.251],

    tr P_A(I−P_A*) ≤ a+λ₂+1.16²(γ−1/4)².

Match the two A spaces by the isometry of their principal vectors,
fixing ψ. For any unit vector g in the full A space and its image ĝ,

    ‖g−ĝ‖≤ρ=σ√(1.36α²+.42β²)≤1.17σ,
    ‖Π_A*(g−ĝ)‖≤.7σ².                                               (2)

Indeed the maximum squared sine is bounded by the trace above. Each
squared displacement is at most 1.00001 times that bound, and the
projected displacement is bounded by the largest 1−cosine. For (2)
one can use (.55β+.005)²≤.31β²+.002.

## 2. Transfer to individual rows

Put D=L+I/2 on the state complement, with all reduced operators
extended by zero on ψ. Let E=∑P_X−3I/2 off ψ as usual, so Eg=Dg
for g in the full A space. For events take phases with state
coefficients √p. Use the actual quantities

    δ=1−9p=4‖Dg‖²,     q=‖Π_B g‖²,     z=‖Π_B Π_C g‖².

On the matched event ĝ write h,j,l for the diagonal values of H,J,L
in [note 111](111-upper-endpoint.md) for the starred triple. Here
the letter L in that note denotes the compression of Π_B*−Π_C*.
Thus h=4‖D*ĝ‖² and j=⟨ĝ,D*ĝ⟩. By the same matrix calculations in that note, with q*=M*_ii,

    q*=1/3−δ/12+(j+l)/2,      64((M*)²)_ii=4+60p+30j+20l+5h.

The state and residual terms here are kept separate, since
h need not equal δ. On the two residual A coordinates these three
matrices are

    H=diag(3/4,1/4),    J=diag(0,1/4),    L₀=−(√15/8)[0 1;1 0].

Write M and M* for the compressions to A of Π_B and Π_B*, compared
in the matched bases. Exchanging B and C flips l. We claim

    ‖M−M*‖≤.00135,       0≤5j(h−j)−l²≤.006²,                        (3)
    h ≤ 1.0048δ+.0024√(h−j)+.000002,
    δ ≤ 1.0048h+.0024√(h−j)+.000013.                               (4)

Here are details. In the principal planes P_B,P_C have diagonal
(1+κ,1−κ)/2 and opposite off-diagonals ±√(1−κ²)/2. Each projection
has derivative norm below .76 on [.249,.751]. A projection's
expectation changes by at most ρ under (2), by the sine of the
angle between the two vectors. Thus the first bound of (3) follows
from ρ+.55σβ≤1.35σ. For the second, triangle freedom gives
Im⟨g,Π_B Π_C g⟩=0. The imaginary part operator of P_B P_C has
norm at most 1/4, with derivative norm ≤1/2 on this interval.
Hence the corresponding starred imaginary part has magnitude at
most ρ/2+.36σβ. On the residual plane the commutator in note 111
gives exactly

    5j(h−j)−l²=64(Im⟨ĝ,Π_B* Π_C* ĝ⟩)²,

and 8(ρ/2+.36σβ)≤6σ. Thus the argument retains complex rays.

For (4), first compare 4‖D* g‖² with h. The off-diagonal block
of (D*)² from A* to its complement has norm √3/8 on the first
residual A axis and vanishes on the other axes. Thus the linear
change has magnitude at most 2ρ√(h−j)+8·.7σ²·3/16 by (2). The
quadratic term lies between 0 and 4·(5/4)²ρ². To change D* to D,
all nonzero diagonal entries of D* change relatively by at most
.00236. The zero entries contribute at most 4·(.72σ)² in total.
More explicitly, with H₀=4‖D* g‖²,

    (1−.00236)²H₀ ≤ δ ≤ (1+.00236)²H₀+4·(.72σ)²,

which gives (4).

Useful consequences, by completing squares, are

    |δ−h|≤.0058,    δ<.76,     j≤1.0048δ+.000004,
    25h+40j≤65(1.0048δ+.000005).                                  (5)

Indeed h≤3/4. Also h≤.0063 at δ≤.006, h≤δ+.00058 at δ≤.028 and
h≤δ+.0012 at δ≤.075.

## 3. A stable bound on the complementary projection

We need the uniform inequality

    z ≤ 3p/2+9δ/128+.45σ,                                          (6)

with .30σ replacing .45σ if δ≤.006. We give the matrix details
so the size of the neighbourhood is explicit. On the state
complement define

    Y=P_C P_B P_C−I/16−D²/32.

Then ⟨g,Yg⟩=z−3p/2−9δ/128 by δ=1−9p. The compression of Y* to
A* is nonpositive, as in the endpoint proof. Indeed by (3) of
note 111 its expectation in ĝ is (−h/4−5j−l)/32, using the
residual matrices alone and l²≤5j(h−j).

In each principal plane Y is the matrix

    Y(κ)=κ² P_C(κ)−I/16−diag((1/2+κ)²,(1/2−κ)²)/32.

Take the sign of the off-diagonal of P_C positive. The first and
second derivatives have norms at most 2.1 and 6 on [.249,.751].
For the two residual columns U of A* displayed in note 111,

    ‖Y*U‖≤.164,     ‖U† diag(Y′(1/4), ±Y′(3/4)) U‖≤.282.

These are two-dimensional products checked in the accompanying
script. The derivative bounds follow from ‖P_C′‖≤.76 and
‖P_C″‖≤1.8 on that interval. On a shared trine axis m the
corresponding bounds are
‖Y*m‖≤.1083 and |⟨m,Y′(1/2)m⟩|=1/8. Thus the expectation of the
first-order change on ĝ is bounded above by .17σβ by the extreme
cosine bound and convexity on the rectangle of changes. When
δ≤.006 the squared residual component is at most 4h≤.0252.
Then replace .164 and .17 by .112 and .095 respectively.

Finally apply (2) and Taylor's formula. Beyond 2·.164ρ+.17σβ
(or the improved version), the error is bounded by

    .7ρ²+2ρ·2.1·.72σ+3(.72σ)² < 6.2σ²

using ‖Y*‖≤.7. This proves (6). In these estimates a convenient
bound is aρ+bσβ≤σ√(1.36(a²+b²/.94)) for a,b≥0.

## 4. Robust deficit and partner estimates

For a row with d neighbours of total probability m in B, put ξ=9m−3.
As in [the weighted proof](111-weighted-proof.md), mq≥p and
(1−m)z≥p. Thus

    ξ≤6−9p/z ≤ F(δ)+.017,      F(x)=162x/(64−37x),                 (7)

with .0111 in place of .017 at δ≤.006. For the error use the
derivative 36(1−δ)/(1−37δ/64)²<37 at the unperturbed upper
bound in (6). Let e=min δ, so 0≤e≤.1. As before d≥4 implies
ξ≥6e, and d≥5 implies ξ≥1+5e.

Use w=h+4j/5. Its sum per context is 6/5 exactly. Suppose event i
in A has deficit δ_i≤.075 and misses partner k on the B side, i.e.
they share no B-neighbour. Then

    w_k ≥ (.9618−δ_i)/(1.025+64δ_i+20l_i).                        (8)

To see this, M_ik=0. On the starred plane use D₀=(J+L₀)/2 and
W=H+4J/5. By (3), the off-diagonal formula of note 111 gives

    (1−δ_i)(1−δ_k)−24·.00135 ≤ 144|(D₀)_ik|²
             ≤ (25h_i+40j_i+20l_i) w_k,

using 144D₀W⁺D₀=25H+40J+20L₀. Now use (5) and δ_k≤w_k+.0058.
If l_i≤0 we also have

    δ_k ≥ (.9618−δ_i)/(1+80δ_i+81·.0012)−.0058 > .118,           (9)

by using H in place of W, since 144 D₀H⁺D₀=45H+36J+36L₀.

Whenever δ_i≤.068, no partner can be missing on both sides.
Indeed adding the two off-diagonals would give

    √((1−δ_i)(1−δ_k))/6 ≤ √(j_i j_k)+2·.00135.

But j_i≤δ_i+.00037 and the residual norm gives
4j_k+4(h_k−j_k)/3≤1−p_k, hence j_k≤(1−δ_k)/3+.0058/2.
Substitution using 1−δ_k>.24 contradicts the preceding inequality.

## 5. The minimum cannot be small

First consider any row with δ≤.028. Then

    q ≤ 1/3−δ/12+(1+√6)h/4+.00135 ≤ 1/3+.78δ+.0019

by the starred formula and (3)–(5). Thus d≥3, while (7)
gives d≤4. If d=3 then the three neighbours' deficits sum to
β=3−9m≤3−(1−δ)/q<.278. For each of these neighbours let ξ_v be
its corresponding quantity back towards A. By convexity and F(0)=0,

    ∑ ξ_v ≤ F(β)+3·.017 < .9.

If eight or more distinct partners occur then ∑ξ_v≥1−2δ, counting
the original row three times and at most one omitted partner of
9p≤1. Thus there are at least two missing partners on this side.

For δ≤.006 these two alone exceed 6/5 by (8), using
|l|≤√5 h/2≤.0071. Hence every such row has degree four on both
sides. If e≤.006 choose a row of deficit e. On either side its
six non-neighbours have total deficit ξ≤F(e)+.0111<.012+4e.
At least five of them therefore have deficit at most .006. Each
of those five sees every row in the original context of deficit
at least .1, since it has reverse degree four and its own omitted
sum is below .1 by (7). Such a row of deficit at least .1 exists.
Its neighbours in the other two contexts are jointly orthonormal
by triangle freedom, yet have total mass at least 10·.994/9>1.

If .006≤e≤.028 then F(e)+.017<6e, so the minimum row has degree
three on both sides. Choose two missing partners on each side.
These four are distinct. Their weights sum to at least
4(.9618−e)/(1.025+64e)>6/5 by (8), with opposite signs of l and
convexity of the reciprocal. This proves e>.028.

## 6. The weighted floor for the remaining rows

Now d≥4 implies δ>2e since F(2e)+.017<6e on [.028,.1].
We claim w≥1.6e for every event. Suppose otherwise. By (4),

    .98δ<h<1.6e,    δ<1.63e,    j<.775e.

There is a side with q≤1/3−δ/12+.00078. For j≥.00035, (3)
gives |l|≥j+.0012, since

    j(4.9e−6j−.0024) ≥ .006²+.0012²

by checking the two endpoints in j. Use the side with l≤0 and
(3). For j≤.00035, instead use the smaller actual diagonal q.
The mean of the two is 1/3−δ/12+⟨g,Dg⟩/2, with

    ⟨g,Dg⟩ ≤ j+.72σ+ρ√h+1.25ρ² < .00156,

by (2) and h<.16.

On the chosen side d=3 since d≤2 would require
q≥(1−δ)/(2(1−e))>1/3+.00078. Now mq≥p gives

    δ≥(4e−12·.00078(1−e))/(3+e)>1.21e,
    3−9m≤3−(1−δ)/q<4e.

Consequently all three reverse degrees are at most three. There
are at most six partners, giving by off-diagonal Cauchy

    (1−δ)(1−q)²/(1−e) ≤ 6((M²)_ii−q²).

Yet for the starred compression write q*=M*_ii. Its off-diagonal
squared norm in this row is

    ((M*)²)_ii−(q*)²
       = 5q*/8−(q*)²+(−8+5h+30j+10(h−δ))/192 ≤ 13/192.

Indeed 5h+30j=(75w−65h)/2 and h>.98·1.21e ensure that
5h+30j+10(h−δ)<9/4. Thus by (3) we would have

    .93(2/3−.00078)² ≤ 6(√(13/192)+.00135)²,

which is false. This proves w≥1.6e, so e≤.075 by summation.

## 7. The three missing partners

Fix a minimum row i. It has degree three on each side by δ=e and
the upper bound q≤1/3−e/12+(1+√6)h/4+.00135<1/2.
Put λ=|l_i| and call the side with l_i=−λ first. On the two sides

    q₁≤1/3+5e/12+.00155,    q₂≤1/3+5e/12+λ/2+.00155,

by (3), (5). For the first side put
b=3−(1−e)/(1/3+5e/12+.00155), an upper bound on the sum
of the three neighbours' deficits. Each is at most b−2e≤.324,
hence has reverse degree at most four by (7).

Suppose at least eight distinct partners occur. The reverse degrees
must be 4,4,3 or 4,4,4. In the first case there are eight distinct
partners and one missing deficit δ₀>.118 by (9). Thus
∑ξ_v=1−2e+δ₀. The two degree-four neighbours have deficits ≥2e
with sum at most b−e, and the degree-three neighbour has ξ_v≤−3e.
Convexity in (7) gives

    ∑ ξ_v+2e ≤ F(2e)+F(b−3e)+.034−e < 1.11,

a contradiction. The last expression increases up to e=.075.
For 4,4,4, (7) gives ∑ξ_v≤3.2b+.051<1.12+6e.
Nine distinct partners give ∑ξ_v=2−2e. For eight distinct partners
one repeats, of deficit u≤1−δ₀−8e. Thus
∑ξ_v=2−2e+δ₀−u≥1+6e+2δ₀. Both cases are impossible.

Two missing partners on the first side now give by (8)

    (1.2−12.8e)(1.025+64e−20λ) ≥ 2(.9618−e).                     (10)

In particular e<.068, by dropping λ and checking the decreasing
quadratic from .068 onwards. If the second neighbour deficit sum
is at least .53 then q₂≥(1−e)/2.47, hence

    λ ≥ 2((1−e)/2.47−1/3−5e/12−.00155).

Substitution contradicts (10) by a quadratic of negative discriminant.
If all nine partners occur on the second side we therefore get

    2−2e ≤ ∑ ξ_v ≤ 2F(e)+F(.53−2e)+.051 < 2−2e,

using convexity with each deficit at least e. Check the last
inequality at .028 and .068 by convexity.

Thus there are two missing partners on the first side and one on
the second. These three are distinct since e<.068. By (8) and
convexity, and the weighted floor on the remaining seven,

    1.2 ≥ 3(.9618−e)/(1.025+64e)+11.2e.

Again the quadratic after clearing denominators has negative
discriminant and the opposite sign. This proves the claim. ∎

Run `python -S search/degree30/check_stable_upper.py` from the repository
root to verify the matrix products and scalar comparisons with rational
arithmetic. No solver or search over supports is used.
