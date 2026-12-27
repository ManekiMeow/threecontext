# The four-value comparison after marking extra dimensions

**Theorem 3.48bc.** Use the notation of [note 124](124-angle-line.md)
for a positive (10,10,10) realization in any dimension. Let S=2E,
S₀ its restriction to the eighteen largest eigenvalues, and

    e=∑(3+s) on the other positions,    z=−tr S₀³/12,    x=Q−20.
    M_j=tr S₀^j,     U₇=tr (−S₀)₊⁷,     h=1/4−∑(κ−1/2)².

For **each** pair of reduced projections, with κ the nine principal
cosines of that pair, we have

    M₄ ≤ 2 +  4h + (45/4)z +  32e,
    M₆ ≤ 2 + 18h +     30z + 125e,
    U₇ ≤ 1 + 32h +     50z + 300e.                                 (1)

For corrected traces, subtracting one value at −3 per extra dimension,

    τ(S⁴) ≤ 2 +  4h + (45/4)x −  16e,
    τ(S⁶) ≤ 2 + 18h +     30x − 295e.                               (2)

Together these extend [Corollary 3.48aw](131-four-values.md). They
retain the dimension-19 coefficients even when some of the weight
moves to the marked eigenvalues. The unmarked and corrected versions
give different linear tests on a mixture of spectra.

## Spreads after compression

We have −.1≤z≤.5, M₂≤min(4,2+4z) and −1.5≤s≤1.1 on the
unmarked part by note 124. First suppose e≤1/4, so z≤1/4 as well.
Set d=2+4z. Use the enlargement in notes [120](120-signed-angles.md)
and [124](124-angle-line.md) for the chosen pair,

    S′=S₀+J,   J≥0,   tr J=e,   t′=tr S′²,   z′=−tr S′³/12.

Here S′ is a sum of three reflections in dimension eighteen.
The corrected pair of reflections has sum with eigenvalues ±2κ
and the third reflection has equal multiplicities of its two signs.
In particular the hypotheses for [Theorem 3.48au](131-four-values.md)
hold. With w the spread of κ we have

    t′ ≤ d,     0≤z−z′≤9e/16,     |z′| ≤ w(z+2h),     w²≤1/2−2h.

Indeed t′≤M₂+(2.2+e)e, while d−M₂≥(3−e)²e/3 by the marked cost.
The slope of s³/12 is at most 9/16 on the enlarged range. The
spread calculation of note 124 gives |z′|≤w(t′/4−2∑(κ−1/2)²).
Consequently the adjusted number

    y = z if z≤0,     y=max(0,z−2e) if z>0

satisfies |y|≤w(y+2h). For z>0 this follows from
(1−w)z≤2wh+9e/16 and 9/16≤2(1−w). For z≤0 use z′≤z.

## Moving the bounds from y to z

For any u in [−.1,.25] let d_u=2+4u and write

    B₄(u)=d_u²/2 + 36u²/d_u,     B₆(u)=d_u³/4 + 75u².

For u≥0 also set B₇(u)=a(d_u,12u)⁷, where a(t,r) is the
largest entry in the quartet of note 131 with second power sum t
and absolute cubic sum r. This is defined since 3(12u)²≤d_u³.
The scalar comparisons (6)–(8) of that note give the three lines
of (1) with **B_j(y)** on the left and y in place of z, without
the terms in e. For the third line when y<0 use (1+6y)² on the
left. These comparisons only require the two spread inequalities
just established at y, with h≥0.

For j=4,6 passing from S₀ to S′ can decrease the moment by at
most j(3/2)^(j−1)e. By the quartet comparison the moments of S′
are bounded by t′²/2+36z′²/t′ and t′³/4+75z′² respectively.
The first expression is increasing in t′ for fixed z′ on the
allowed interval since 3(12z′)²≤t′³. The zero case follows by
continuity. Hence we may replace t′ by d in both bounds. As

    z′²−z² ≤ (9/16)(.2+9/64)e < .192e,

the cost of replacing z′² by z² is at most 4.32e and 14.4e
respectively. When z≥0 the latter cost is at most 6e, since
z′²−z²≤(9/16)²e². On [0,1/4] the derivatives of B₄ and B₆ are
at most 18 and 64.5 respectively, using z/d≤1/12. Thus the
costs beyond the desired linear terms in z are at most

    (13.5+4.32+2(18−45/4)) e,     (6(3/2)⁵+6+2(64.5−30)) e

for z≥0. For z≤0 there is no derivative cost. This proves the
first two lines of (1).

For z≤0, (4) of note 124 already gives U₇≤(1+6z)². Take z>0.
The negative seventh moment of S′ is at most B₇(z). Indeed if
z′≤0, the largest negative magnitude is at most √(t′/2) by
the sign of the cubic sum. The negative cubic sum of magnitudes
is then at most (t′/2)^(3/2). If the negative square sum exceeds
t′/2, use the smaller positive square sum to bound the positive
cubic sum. Otherwise use the negative square sum itself. This
gives the seventh bound already with a=√(d/2). If z′>0 apply
the signed seventh-power argument of note 131 to get a(t′,12z′)⁷.
That comparison only uses the sign, the power sums and the
three-to-one comparison.

To see monotonicity of a in both inputs use
a=D+c, D=√(t/2−2c²), 3c(t−4c²)=r. Differentiating gives

    ∂a/∂t=1/[4(D+2c)],     ∂a/∂r=1/[6D(D+2c)]

in the interior, and the function is continuous at the boundary.
Increase t′ first and then r. Along the curve t=2+4z, r=12z
we have c≤1/2 and z−c²=c(1/2−c)/(1−c)≥0, so D≥1. Thus

    B₇′(z)=7a⁶(1+2/D)/(D+2c) ≤ 21a⁵ ≤ 21(3/2)⁵ < 160.

Now use 7(3/2)⁶+2(160−50)<300 as above. This proves (1) for
small e.

## The remaining weight and corrected traces

For e≥1/4 use M₄≤(3/2)²d, M₆≤(3/2)⁴d and U₇≤4(3/2)⁵.
Since z≥−.1, the three error coefficients in (1) can then be
taken to be 10.9, 36.4, 300. For example the excesses in the first
two lines before allowing for e are at most 2.725 and 9.1.

Each marked magnitude b=−s belongs to [1,3] by
[note 135](135-joint-fourth.md) and contributes (27−b³)/12 to z−x.
To convert (1) to (2) we thus gain (3−b) times

    (81−b⁴)/(3−b) − (15/16)(27−b³)/(3−b),
    (729−b⁶)/(3−b) − (5/2)(27−b³)/(3−b),

respectively. Both are polynomials with positive coefficients.
When e≤1/4 we have b≥11/4, and these gains per unit exceed 48 and
420 respectively. Otherwise at b=1 they are 27.8125 and 331.5,
more than enough with the smaller errors just proved. This gives
(2) and completes the proof. ∎

[The checker](../search/degree30/check_four_all.py) verifies the
arithmetic and the five averaged rows in the unrestricted spectral
and joint models. Run `python -S search/degree30/check_four_all.py`.
