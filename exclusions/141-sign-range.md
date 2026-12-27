# Exact signed support estimate

**Theorem 3.48bm.** For any positive (10,10,10) realization in any
dimension and over either field, take S twice the frame defect on the
state complement. Keep its top eighteen eigenvalues. Write u,v for the
largest negative magnitude and positive value on these positions as in
[notes 120](120-signed-angles.md) and [124](124-angle-line.md).
Both are present by [note 121](121-large-angle.md) and the nonpositive
sum on these positions. **For every**
0≤a≤u and 0≤b≤v, write d=a−b. Then

    3b+a+(5/8+3d/32)d² < 4,                                     (1)
    3b+a+(7/12)d² < 4.                                           (2)

The cubic is sharper near d=0. Both use the rank-two exclusion only
to make the inequality strict at u=v=1. The weak versions follow
independently of that certificate.

## An exact inequality at the corner

The spectral budget is ∑ s²(3+s)=6. On the marked positions outside
the top eighteen write e=∑ (3+s) and P=∑ s²(3+s).

First take a=u and b=v. By the signed comparison after enlargement,
u≤v+v₂+v₃+e and v≤u+u₂+u₃ with both sign lists padded by zeros.
In particular d≥−2v/3>−1 since v<11/10, and d≤u≤3/2. For d≤1
the spectral cost other than those two extremal positions is at least

    f(d)=3d²/2+d³/4.

Indeed, if d≤0, the next two negative magnitudes sum to at least −d.
Decrease them to have sum exactly −d. This only decreases the cost since
t²(3−t) increases up to 3/2. Both decreased values are now at most one,
where the cost is convex, giving f(d). If 0≤d≤1 and e≤.7, apply convexity
to the next two positive positions to get at least f((d−e)₊).
The marked cost P≥5.29e covers the difference since f′≤15/4 on [0,1].
If e≥.7, P≥2 suffices. For e≤2 use the minimum of e(3−e)² on [.7,2],
and for e≥2 use m=3+s≤2 on each marked position by note 135.

Thus, for d≤1 and w=u+v,

    6 ≥ v²(3+v)+u²(3−u)+f(d) = (3/4)(2−d)w²+3d².                (3)

If (1) fails, w≥w₀=2+d/2−5d²/16−3d³/64>0. But

    (2−d)w₀²+4d²−8 = d⁴(2464+32d−102d²−9d³)/4096,

positive for 0<|d|≤1. For (2) substitute w₀=2+d/2−7d²/24 and use
the same argument. The resulting difference is

    d²(96+192d+266d²−49d³)/576.

For negative d the quadratic term and lower terms are positive by
the discriminant, and for d≥0 positivity follows directly. At d=0
a failure of either inequality forces u=v=1 and no other positive-cost
positions, excluded by note 127 on the actual span.

For 1≤d≤3/2, use 3v+u=4u−3d≤6−3d. Both left sides are bounded above
by the convex polynomial 6−3d+(5/8+3d/32)d², which is below four at
both endpoints.

## Extension to the full rectangle

The two left sides are convex functions on the rectangle since
d≥−11/10. Check its other corners. For b=0 both inequalities follow by
a≤3/2. For a=0, (1) follows from b≤11/10 by monotonicity on this interval.
For (2) use the slightly sharper bound v≤3(√3−1)/2 from the estimate
6≥4v²+8v³/9 in [note 106](106-spread.md). This gives 3v+7v²/12<4. ∎

The two polynomial tests use moments through degree five after
multiplication by squares of all linear polynomials in a,b against the
cross-sign kernel of [note 118](118-spectral-measures.md). A third
polynomial is 6−a²(3−a)−b²(3+b), the cost remaining after these two
positions. Also test the weaker 3b+a+d²/2≤4 at its supporting lines
d=k/4 for −2≤k≤4 against squares of quadratics. All these conditions
apply without any interval restriction.

## Sharper linear cuts and windows from (3)

For d≤1 rewrite (3) as

    w² ≤ 4d+8−8/(2−d).

Tangent majorization of the concave right hand side at any D<2 and
tangent minorization of w² at W>0 give

    (2W−B)u + (2W+B)v ≤ W²+A,
    B=4−8/(2−D)²,     A=8−8/(2−D)+8D/(2−D)².

Choose |B|≤2W, so both coefficients are nonnegative. The inequality
also holds if d>1 since then (u,v) is dominated by (3/2,1/2), which
satisfies (3) at d=1. It therefore holds on the full rectangle, so the
same rows work in the degree-five tests against squares of quadratics.
The parameter choice W=2,D=0 recovers 3v+u≤4. These tangent cuts can
also be used for a window with u≥a, giving v≤(W²+A−(2W−B)a)/(2W+B)
when 2W+B>0.

An even closer rational upper bound for v in each window with a≥1/2
can be obtained by bisection. For 1/2≤x≤3/2 and 1/2≤y≤11/10,

    F(x,y)=(2−x+y)(x+y)²+4(x−y)²

is increasing in each coordinate. Indeed F_xx=12−6x−2y>0,
F_yy=12+6y+2x>0 and F_xy=−4−2x+2y<0. Both first derivatives
are nonnegative at their respective worst corners. Thus if v≥1/2 we
have d≤1 and F(a,v)≤F(u,v)≤8. If F(a,11/10)>8, bisect the interval
[1/2,11/10] keeping the upper endpoint on the F≥8 side. This needs
only rational operations and enforces the exact bound v≤1/2 at a=3/2
in the limit. No assumption on dimension or on the number of signs.

## Using one interval for the entire realization

The optional `--negative-window L H` in
[run_whole.py](../search/degree30/run_whole.py) restricts u to [L,H].
The implementation uses rational tangents to d²/2 in the weaker
inequality at a=L, and for L≥1/2 rounds the bound from F upwards
to the nearest .001. Call the resulting cap on v by the name c.
It separates one largest negative magnitude as a probability measure
on [L,H], keeping moments through degree seven divided by 2^j. Each
new variable has modulus at most one. After removing that position
the remaining negative list is supported on [0,min(H,2−L)] by
[note 101](101-angle-all.md), also when the maximum is repeated.

The alternative `--dimension19 --q-window Qmin Qmax` uses
[note 117](117-center.md) with x=Q−20 in [l,h]. Start with L=0 and
H=min(3/2,1+3h), valid by the bound in that proof for a negative
magnitude of E in terms of tr E³. For l≥0 take also c≤1−2l/3.
With t=2+4x, [note 131](131-four-values.md) gives

    tr S⁴ ≤ t²/2+36x²/t,       tr S⁶ ≤ t³/4+75x².

Both right sides are convex here since t>0 and x²/t is a
quadratic-over-linear function. Use their secants, or exact values
on singleton intervals. The allowed [19.9,20.25] covers the entire
remaining dimension-19 range. Q=20 forces u,v≤1, which permits
higher ranks. In fact each sign must occur at least twice there.
Otherwise zero trace and zero cubic trace imply equality between
the cube of the sum and the sum of cubes on the other sign, hence
one nonzero position there too, contrary to [note 127](127-rank-two.md).

In either mode impose both caps on the unweighted, degree-weighted
and bivariate sign measures. Leave the integrated majorization
intervals unchanged, particularly the e term in note 118. At each
degree use the Gram of **all** projection words of length at most two
on the root with its state component removed. Insert cI−S in the
middle. In dimension 19 also insert S+HI and their product, which
is positive by spectral calculus. The lower bound on S would not
apply on the marked subspace, so these last two tests are omitted
in higher dimension. The word degrees needed are at most six.

Examples from the repository root, without a numerical solve,

    python -S search/degree30/run_whole.py --negative-window 6/5 3/2
    python -S search/degree30/run_whole.py --dimension19 --q-window 20 20
    python -S search/degree30/audit_sign_kernel.py
    python -S search/degree30/check_extremes.py

These are necessary tests. A certificate on one interval only covers
that interval. A proof by a partition would require verified integer
certificates on a cover, including all boundary points.

## Tightening Q windows in dimension 19

For x=Q−20, t=2+4x let U,V be the two S-magnitude power sums. If x≥0,
notes 120 and 124 give

    12x=U₃−V₃≤(8/9)U₃≤(8/9)u U₂≤(2/3)u t.

Hence u≥18x/(2+4x), increasing in x. Use max(0,18lo/(2+4lo)) for
the left endpoint of the negative window. At x=1/4 this forces u=3/2.
The symmetric statement gives v≥−18hi/(2+4hi) if hi<0.

For either sign the absolute third moment of all the remaining
coordinates is bounded by the 3/2 power of their second moment. Hence

    v³ + 12x ≤ (2+4x−v²)^(3/2),
    u³ − 12x ≤ (2+4x−u²)^(3/2).

The second inequality weakens on replacing x by hi. The first weakens
on replacing x by lo, since 12−6√(2+4x−v²)>0 and v²≤1.21<1.6.
For each endpoint solve for a rational upper bound by bisection.
These tests can be assembled by integer arithmetic.

The implementation takes the tighter of these upper bounds rounded
up to a multiple of .001 and those of note 117. For example, at
Q=20.10 the resulting bounds are .75≤u≤1.252 and v≤.913.

## A two-interval test of the diagnostics

Even without a dimension assumption, (2) implies the disjunction

    U₇ ≤ U₆    or    V₇ ≤ V₆.

Indeed u≤1 gives the first term by term. Otherwise v<1 gives the
second. The same choice applies simultaneously to every degree
and every nonnegative spectral weight. The following are rounded
entries from four historical relaxed iterates in the notation above.

| Run | V₆ | V₇ | U₆ | U₇ |
|---|---:|---:|---:|---:|
| s19 | .78420430 | .83560591 | 5.53242482 | 8.28413856 |
| sl | .77443813 | .82411991 | 5.79538650 | 8.68268166 |
| j19 | .77564614 | .83103357 | 6.05827146 | 9.08365017 |
| aln | .60849528 | .61977455 | .60849528 | .61977455 |

All violate both alternatives, even varying each displayed number
independently by .005. This statement concerns the displayed boxes,
with no assertion that a solver error is bounded by .005. It also
illustrates why a **single** global solve can be misleading. A convex
combination can mix points from two sides of a disjunction. Run the
two closed intervals `--negative-window 0 1` and
`--negative-window 1 3/2` separately to retain the common choice.
Other iterates could pass, so the disjunction does not close either
interval.

## A quantitative two-sign consequence in dimension 19

**Corollary 3.48br.** Let b≤B be the smaller and larger of the
second magnitudes on the two signs, padding either side by zeros.
Write L for the common sum of magnitudes on each sign, x=Q−20 and
η=10⁻⁶. In dimension 19,

    16 b ≥ B(1−B/L) − 4|x|/L² > η(1−η/L) − 4|x|/L².

In particular throughout |Q−20|≤10⁻⁷ **each sign** has two magnitudes
above 1/30000000. At Q=20 the second magnitudes differ by a factor
of at most 32.

Indeed L²≥tr S²/2=1+2x since the squares on each sign sum to
at most L². By the quantitative rank bound of
[note 133](133-stability.md), B>η. On the side with second value B
the largest is at most L−B. Hence (L−B,B) majorizes this side,
and the cubic sum is at most (L−B)³+B³. On the other side the tail
after the first value has at most sixteen terms, so its cubic sum
including the first value is at least (L−16b)₊³≥L³−48L²b.
The two cubic sums differ by 12|x|. Subtract and use monotonicity of
B(1−B/L) up to L/2. For the stated interval use L>.999 and
4|x|/L²<.401η. For x=0 use 1−B/L≥1/2. ∎
