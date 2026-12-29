# The total weight of the marked spectrum and the fifth moment

Use the reduced frame sum F of a positive (10,10,10) realization over
either field, S=2F−3I and E=S/2. Keep the top eighteen eigenvalues of S.
On all remaining positions put m_j=3+s_j, sorted decreasingly, and set

    e=∑ m_j,     P=∑ m_j(3−m_j)².

As in [note 101](101-angle-all.md), the corrected trace τ subtracts
one value at s=−3 per marked position. Padding to nine marked positions
by zeros of F changes none of these quantities. In dimension 19, e=P=0.
The energy budget and corrected second moment are

    ∑ s²(3+s)=6,     t=τ(S²)=4Q−78.

## A cap on the whole marked list

**Theorem 3.48bn.** In every dimension

    Q > 18 + 17/200,      e < 7/4,      Q + 60e/49 ≤ 81/4.          (1)

Using only Q≥18 in place of the first bound gives e≤2. This weaker
conclusion needs no low event.

First, the proof of [Theorem 3.48k](105-overlap-range.md) works with
r=(Q−18)/2≤17/400 in the contradiction assumption. The only two
numerical bounds using r there become

    r/4 ≤ 17/1600 < 4/375,      (1+√r)√r/2 < 1/8.

They preserve the strict bounds by 4/375 and 1/8 respectively used
in the rest of that proof. This proves the first assertion.

Let m=m₁, taken to be zero for an empty list. By ordering, 3+s≥m
on every unmarked position. Hence

    6 ≥ mt + ∑ m_j [9+(m−m_j)(6−m_j)] ≥ mt + 9e.                    (2)

Indeed the unmarked square sum is t+∑ m_j(6−m_j). Since m≤e,
the weaker inequality t≥−6 already yields e≤2. Here Q≥18
follows directly from the trace identity (1) of note 105.

Now t>−5.66, so (2) gives e<1.8. If e≥1.75, (2) forces m>1.7.
Put δ=e−m<.1. On the first nineteen positions, including m, the
squared sum is

    t+9+∑_{j>1}m_j(6−m_j) ≥ t+9+5.9δ > 3.34+5.9δ.

Every magnitude there is at most 1.3, using s≥m−3 and the upper
bound s≤1.1 from [note 106](106-spread.md). Truncate the magnitudes
to 1.25. At most two positions change, since each changed position
costs at least 1.25²(3−1.25)>2. Each decreases by at most
1.75−m≤δ if it changes. The squared sum drops by at most
2(1.3+1.25)δ=5.1δ, so it remains above 3.34.

Write a_i for the truncated squares. Their contribution to the original
budget is at least ∑ f(a_i), where f(a)=a(3−√a). This function increases
and is concave up to 1.3². The minimum for sum 3.34 and cap 25/16
is obtained by filling two entries to the cap and putting the remainder
in a third, by transferring weight from smaller to larger entries.
Consequently

    6 ≥ ∑ f(a_i) ≥ 2f(25/16)+f(.215) > 2f(25/16)+.215(3−.47) > 6.

This contradiction proves the marked cap. For the last bound in (1)
we show t≤3−240e/49. When e≤.7, [note 124](124-angle-line.md)
bounds −tr S₀³/12 by 1/4 on the unmarked part S₀. Hence

    Q−20 = −τ(S³)/12 ≤ 1/4−e(27−9e+e²)/12 ≤ 1/4−60e/49.

For .7≤e≤1.5 the unmarked eigenvalues satisfy 3+s≥1.5 by note 101.
Use this lower bound instead of m in the unmarked contribution to (2).
It gives

    6 ≥ 1.5t + ∑ m_j(18−7.5m_j+m_j²) ≥ 1.5t + e(18−7.5e+e²).

For 1.5≤e≤1.75, (2) forces t<0 and gives t≤6/e−9. The resulting two
upper bounds on t, namely 4−12e+5e²−2e³/3 and 6/e−9, are convex on
their respective intervals. Both lie below 3−240e/49 by the endpoints.
This proves (1). ∎

## Retaining the whole marked correction

**Theorem 3.48bo.** For any pair let κ be its nine reduced principal
cosines, h=1/4−∑(κ−1/2)² and x=Q−20. Then

    τ(E⁵) − τ(E⁴)/2 + 5x/4 + 5h/12 + 8/125 ≥ ∑ L(m_j) + P/250
                                            ≥ 21e/5,                 (3)

where

    L(m)=423m/32−147m²/16+37m³/12−m⁴/2+m⁵/32.

This improves the 9e/4 term of [note 134](134-fifth-pair.md).
The inequality holds for each pair and survives averaging over pairs
and realizations.

Use the notation of that note. On the unmarked part of **E**, let U_j
sum the j-th powers of the negative magnitudes, and V_j those of the
positive values. Put y=2(U₃−V₃)/3, z=U₃^(1/3), T=1/2+y. Then

    U₂+V₂=T−P/12,     V₃=z³−3y/2.

We prove the unmarked form

    B=V₅−U₅−(U₄+V₄)/2+5y/4+5h/12+8/125 ≥ P/250.                  (4)

### Small marked weight

Suppose e≤.27. Then P≥2.73²e. The bounds (2) of note 134 hold, and
its four bounds (3) hold with H=h. Indeed by the signed comparisons
in [note 120](120-signed-angles.md), q=1/4−h≤V₂+e/2≤T−z².
For the other three bounds the corrected matrix of
[note 124](124-angle-line.md) has second moment

    t′ ≤ 2+4y−P/3+(2.2+e)e ≤ 2+4y.

Thus the same spread argument, with cosine spread w, gives
−y≤2wh/(1+w) directly, removing the error in H.

Recall the scalar bound of note 134. For b≥1/4, M≥V₂ and J≤h,

    B ≥ (3b²−b)(z³−3y/2) − b²(2b−1/2)M − z⁵−z⁴/2
        + 5y/4 + 5J/12 + 8/125.                                   (5)

Apply the five intervals of that note. In the first row decrease M
by P/16 since V₂≤3(T−P/12)/4. In all later rows decrease M by P/12
since U₂≥z². The gain is at least P/250 for every term in the
convex combinations, using b≥.45 in the first row and b≥.40 in
the others. The original polynomials were positive, proving (4).

### Larger marked weight

Suppose .27≤e<1.75. Then P≥e(3−e)²≥2 by the endpoints. Hence

    U₂+V₂ ≤ 1/3+y,      z³ ≤ (3/4)U₂,      y≤2z³/3.

We have z≤.75. For e≤.7 this is (2) of note 134. For e≥.7 use
P≥e(3−e)²≥21/8 and z³≤(3/4)(1/2+2z³/3−P/12).

For z≤.36 the negative comparison of note 120 gives q≤U₂, so
h≥V₂−1/12−y. Also V₅−V₄/2≥−V₂/54 by minimizing a³−a²/2,
and V₂≥(20/11)V₃ by the positive spectral cap. Thus

    B ≥ (5/12−1/54)(20/11)(z³−3y/2)−z⁵−z⁴/2+5y/6−5/144+8/125.

The coefficient of y is negative. Substitution of y≤2z³/3 leaves

    z³(5/9−z²−z/2)+8/125−5/144 > 6/250 ≥ P/250.

For .36≤z≤.75 combine (5) at b=3/5 and 13/20 with first weight
57/1169. Use J=0 and M=1/3+y−z²−(P−2)/12. The y term cancels, giving

    B ≥ R(z) + 19511(P−2)/(58450·12),
    R(z) = [35701 z³ + 19511(z²−1/3)]/58450 − z⁵−z⁴/2 + 8/125.

The derivative R′(z)/z has positive constant and linear terms and
negative quadratic and cubic terms. Its unique positive root gives a
maximum. By the endpoints R>.01 on [.36,.72] and R>.00266 on
[.72,.75]. The slope in P exceeds 1/250, so it suffices to check
at P=2 and P=9/4 respectively. Indeed z≥.72 requires e>.32, since
otherwise the sign bound of note 124 and y≤1/4 give

    z² ≤ U₂ ≤ 3(T−P/12+e/4)/4 ≤ 3(.75−2/12+.32/4)/4 = .4975.

On [.32,1.75] both endpoint values of e(3−e)² exceed 9/4.
This proves (4).

### Restoring the corrected traces

For b=3/2 and a=b−m/2, each marked position adds to (4) exactly

    L(m)=b⁵−a⁵+(b⁴−a⁴)/2−5(b³−a³)/6,

using τ(E³)=−3x/2. Moreover

    2L(m)/m = 39/8 + (13/4)a + (13/6)a² + 2a³ + a⁴

for m>0. Substituting a≥5/8 and (3−m)²≥25/16 gives
L(m)+m(3−m)²/250 ≥ (516463/122880)m ≥ 21m/5. This proves (3). ∎

## Implementation

[marked_cap.py](../search/degree30/marked_cap.py) uses the existing
signed spectral and angle moments. The fifth-moment row is 9000 times (4)
after averaging over pairs. The graph bounds use the closed relaxation
of (1). In particular m_j≤7/4 allows the extra matrix with entries
∑ (7−4m_j)m_j^(a+b), for 0≤a,b≤3. The next tests only require the
weaker e≤2 and the following comparisons.

* A negative unmarked magnitude u of S satisfies u+m_j≤3 by ordering.
  For two distinct marked positions, m_i+m_j≤2. Multiply this last
  difference from 2 by (m_i−m_j)² so diagonal terms vanish. Integrate
  the two tests against the nonnegative kernel of `sign_kernel.py`,
  with squares of polynomials through degree two and one respectively.
* In the joint model, sort κ increasingly and put a_j=2(1−κ_j). By
  [note 135](135-joint-fourth.md), m_j≤a_j. Thus the six moments
  60∑(a_j^k−m_j^k)/k, k=1,…,6, are those of the nonnegative density
  60∑ 1_[m_j,a_j] on [0,2]. The two usual interval matrices apply.

Dimension 19 already has the e=P=0 row from note 134 and a stronger
lower bound on Q. The new implementation adds no rows in that case.

Run `python -S search/degree30/check_marked_cap.py` for the rational
checks. The projection controls for the support tests do not assume
the stronger graph bound (1).
