# Four eigenvalues bound the entire even moment sequence

**Theorem 3.48au.** Let y be the eigenvalues of the sum of three
rank-nine projections minus 3I/2 in dimension eighteen, or any
common positive rescaling of this list. Put

    u=∑ y²>0,     r=∑ y³.

There is a unique c∈[0,√(u/12)] such that 3c(u−4c²)=|r|. Define

    d=√(u/2−2c²),       a=d+c,       b=d−c.

For every integer j≥2,

    ∑ y^(2j) ≤ a^(2j)+b^(2j)+2c^(2j).                              (1)

The comparison list a,−b,−c,−c has zero sum and the prescribed
second and absolute third moments. In particular

    ∑ y⁴ ≤ u²/2 + 2c²u − 12c⁴ ≤ u²/2 + r²/(4u),
    ∑ y⁶ ≤ u³/4 + 25 r²/48.                                        (2)

The fourth-moment correction in [Proposition 3.48v](113-fifth-line.md)
was r²/(2u). The improvement comes from using the three projections
together. It requires no assumption that the frame defect has low rank.

## Concentrating the remaining eigenvalues

By [Theorem 3.48a](94-dimension-spectral.md) and its converse-sign
version in [note 117](117-center.md), the largest magnitude is at
most the sum of the three largest magnitudes on the opposite sign.
More generally, the sum of the largest k on either side is at most
the sum of the largest 3k on the other. The comparisons extend by
continuity from pairwise complementary triples. Grouping by threes
as in [note 124](124-angle-line.md) gives, for p=2,3, that the sum of
p-th powers on either side is at most 3^(p−1) times that on the
other. Consequently

    |r| ≤ (8/9)(3u/4)^(3/2) = u^(3/2)/√3.

On the specified interval 3c(u−4c²) increases from zero to this
upper bound, proving existence and uniqueness.

Write A=max |y|. If A≤√(u/2), the left side of (1) is at most
2(u/2)^j. Otherwise reverse signs if necessary to put A on the
positive side. Then the signed cubic sum is positive, since the
remaining square sum u−A² is smaller than A². Also A²≤3u/4.
There is a unique z∈[0,√(u/12)] with

    A=D+z,     D=√(u/2−2z²),     B=D−z≥z.

Indeed D+z increases from √(u/2) to √(3u/4). Let x₁,x₂,… be the
remaining magnitudes, in decreasing order, padded with zeros.
They satisfy

    x₁+x₂+x₃ ≥ A = B+2z,      ∑ x_i² = B²+2z².

Thus x₁≤B. If x₁>B, the sum of squares is at least
x₁²+(A−x₁)²/2, strictly larger than B²+2z² since B≥A/3.

For every integer p≥3 we now have

    ∑ x_i^p ≤ B^p+2z^p.                                            (3)

Indeed on [0,B] majorize t^p by the quadratic αt²+βt+γ tangent
at z and interpolating at B, using the limit if B=z. The interpolation
error has the sign of (t−z)²(t−B) by the nonnegative third derivative.
The leading coefficient is

    α = ∑_{k=0}^{p−2} (k+1) B^(p−2−k) z^k ≥ B^(p−2),

and β=p z^(p−1)−2αz≤0. Apply the quadratic to the first three
magnitudes and the simpler bound αt² to the rest. The two displayed
conditions on the x_i give (3).

For p=3 this gives |r|≥A³−B³−2z³=3z(u−4z²), so z≤c.
For p=2j use (3) and monotonicity of

    (D+z)^p+(D−z)^p+2z^p

in z on the stated interval. To see the monotonicity, its derivative
times D/p is

    (D−2z) A^(p−1) + 2D z^(p−1) − (D+2z) B^(p−1).

After division by B^(p−1) this is convex in p, zero at p=2 and
nonnegative at p=4 by differentiation of u²/2+2z²u−12z⁴. This also
covers the case A≤√(u/2) by starting at z=0. Thus (1) follows.

For the comparison list, subtracting its fourth moment from the last
bound in the first line of (2) gives c²(u−12c²)²/(4u). Its sixth
moment equals 3u/4 times its fourth moment minus u³/8 plus r²/3.
These identities prove (2). ∎

## Corrected fourth moment in arbitrary dimension

**Corollary 3.48av.** For a positive (10,10,10) realization in any
dimension put T=Q−39/2>0 and R=3(1/2−T)/2. Use the corrected trace τ
of [note 101](101-angle-all.md). Write −v for the marked eigenvalues
of E on the event span and Δ=∑(9/4−v²) over them. Then

    τ(E⁴) ≤ T²/2 + R²/(4T) − Δ/10.                                (4)

Let y be the unmarked eigenvalues of E. By [note 113](113-fifth-line.md)
they lie in [−3/4,11/20] with ∑ y²=T+Δ≤1. Thus v²≥5/4 and
e=∑(3/2−v)≤2Δ/5. Increase the compressed projections on the top
eighteen positions to rank-nine projections there, as in note 101.
The resulting ordered eigenvalues y′ increase by a total of e.
Their magnitudes are below one. Write u=∑(y′)² and r=∑(y′)³.
We have

    T ≤ u ≤ T+8Δ/5,      0 ≤ R−r ≤ 9Δ/4.

Indeed the change in the second moment is between −3e/2 and
(11/10+e)e. The cubic increases by at most 3e. The omitted cubic
correction ∑((3/2)³−v³) is at least 3e since v>1 and is at most
9Δ/4 by factoring. In particular u+T≤2 and

    (u²−T²)/2 ≤ 8Δ/5,     r²/(4u)−R²/(4T) ≤ 9Δ/8.

For the second comparison only |r|>|R| matters, and then
(|r|+|R|)/u≤2. The increase to y′ can reduce the fourth moment
by at most 4(3/4)³e≤27Δ/40, whereas the marked correction subtracts
at least (7/2)Δ. Apply (2) to y′. The remaining saving is
7/2−8/5−9/8−27/40=1/10. ∎

## Three linear tests for every opposite pair

**Corollary 3.48aw.** In dimension 19, write S=2E, x=Q−20 and
h=1/4−∑(κ−1/2)² for any one pair of reduced context projections.
Then

    tr S⁴      ≤ 2 +  4h + (45/4)x,
    tr S⁶      ≤ 2 + 18h + 30x,
    tr (−S)₊⁷ ≤ 1 + 32h + 50x.                                   (5)

These improve the corresponding three lines of [note 124](124-angle-line.md).
At its formal upper endpoint the left sides are 21/4, 183/16
and (3/2)⁷. The tests keep x and h coupled and can be averaged
directly over degrees and context orders.

Here u=tr S²=2+4x, r=tr S³=−12x. If x=0, (1) with c=0 gives the
first two lines. Also the largest magnitude is at most one by the
cubic equation and the second moment. Each sign contributes at
most one to the absolute cubic sum, proving the third line.
Otherwise put σ=sign x, y=|x| and let w be the spread of the pair
cosines. By [note 106](106-spread.md),

    0<w≤1/√2,      y≤w(σy+2h),     w²≤1/2−2h.

In particular h/y≥(1/w−σ)/2 and y≤Y=w(1/2−w²)/(1−σw).
The first two lines of (2) in S units give upper bounds

    2+8x+(8+18/(1+2x))x²,      2+12x+(99+16x)x².

Divide the comparisons by y and use y≤Y. Both functions
y(8+18/(1+2σy)), y(99+16σy) increase over this range.
The two sufficient scalar comparisons are

    wY(26+16σY) ≤ (1+2σY)[2(1−σw)+(13/4)σw],
    wY(99+16σY) ≤ 9(1−σw)+18σw.                                  (6)

For the seventh power, if x<0 then the negative magnitudes contribute
at most 1+6x to the cubic sum by (4) of note 124. Thus their seventh
sum is at most (1+6x)^(7/3)≤(1+6x)². It suffices that

    w(38+36Y) ≤ 16(1+w)                 (σ=−1).                     (7)

If x>0 we first show that the negative seventh sum is at most a⁷
in the notation of (1). Write U₃ for the negative absolute cubic sum.
If A>√(u/2) the sign of the largest magnitude is negative. By (3),

    U₃ ≤ A³ + (12x−3z(u−4z²))/2.

Multiply by A⁴ to bound the negative seventh sum. As z increases
to c this expression increases to a⁷. Indeed the derivative of
3z(u−4z²) with respect to A is 6D(D+2z)≤6A², so even the derivative
of the bracket is nonnegative. If A≤√(u/2), begin instead at z=0
using 2U₃≤u√(u/2)+12x.

Now x=c(1/2−c²)/(1−c), with 0<c≤1/2 since u≤3. The bound x≤Y
means w³−(1/2+x)w+x≤0. One root is c. Its derivative in this cubic is
(3c²−1/2−2c³)/(1−c)≤0, so c is the smaller nonnegative root.
The larger nonnegative
root and the square-root tangent at 9/4 give

    w ≤ (√(2+4x−3c²)−c)/2 ≤ W=(17/12+4x/3−c²−c)/2.

Also a≤A₀=1+c+x−c² by the tangent at one. Thus it suffices to check

    W(1+34x−A₀⁷)+16x ≥ 0.                                          (8)

Indeed the desired upper bound is at least 1+34x+16x/w.

For reproducibility, [check_four_values.py](../search/degree30/check_four_values.py)
verifies (6) and (7) on 0≤w≤71/100 after clearing (1−σw)²
or 1−σw, respectively. It verifies (8) on 0≤c≤1/2 after multiplying
by (1−c)⁸. The resulting polynomials have degree at most 7, 4 and
17 respectively. Interpolation and subdivision at midpoints give
nonnegative Bernstein coefficients on every piece. This takes at
most four pieces per comparison and uses only rational arithmetic.
The same script checks the integer coefficients after averaging
(5) in [four_values.py](../search/degree30/four_values.py). ∎

Run `python -S search/degree30/check_four_values.py` from the root.
The three extra rows are applied in dimension 19 with `--spectra`
or `--joint`. A moment table can still satisfy them without coming
from any one realization.
