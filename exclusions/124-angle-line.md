# Charging a high frame moment to every pair of projections

**Theorem 3.48am.** Let S be twice the frame defect off the state
in a positive (10,10,10) realization. In dimension 19 put
x=Q−20=−tr S³/12. For **each** pair let q=∑(κ−1/2)² sum over
its nine principal cosines and h=1/4−q. Then simultaneously

    h ≥ max(x/5,−6x/5),
    tr S⁴ ≤ 2 +  9h + 12x,
    tr S⁶ ≤ 2 + 27h + 31x,
    tr (−S)₊⁷ ≤ 1 + 38h + 54x.                                   (1)

These are linear inequalities on the moments in
[note 118](118-spectral-measures.md). Thus even after averaging,
large negative eigenvalues and large angle deviations cannot be
charged to incompatible values of Q. In particular tr (−S)₊⁷
means the sum of the seventh powers of negative magnitudes, without
cancellation against the positive spectrum.

**All dimensions.** Mark the smallest eigenvalues beyond the top
eighteen as in [note 101](101-angle-all.md), put e=∑_{marked}(3+s)
and let S₀ be the restriction to the eighteen unmarked positions.
Replace S in (1) by S₀, x by z=−tr S₀³/12, and h by H=h+6e/5.
The resulting bounds still hold. In particular z is determined
by the two unmarked third moments even in higher dimensions.

## The common scalar variable

Write U_j,V_j for the j-th power sums of the negative magnitudes
and positive values of S₀ respectively, t=U₂+V₂ and P for the
sum of s²(3+s) over the marked eigenvalues. By the spectral budget,

    U₃−V₃=12z,       t=2+4z−P/3,       t≤4.

The last inequality uses s≥−3/2 on S₀. We also use s≤11/10
from [note 106](106-spread.md). For j=2,3,

    V_j ≤ 3^(j−1) U_j,
    U_j ≤ 3^(j−1) V_j + j(3/2)^(j−1) e.                           (2)

Indeed enlarge the three compressed projections on the eighteen
positions to rank-nine projections as in [note 120](120-signed-angles.md).
The ordered eigenvalues of S₀ can only increase, by amounts summing
to e. Thus the sum of the k largest negative magnitudes is bounded
by the sum of the largest 3k positive values plus e, by the sign
majorization of [note 94](94-dimension-spectral.md) on the enlarged
space. In the reverse direction there is no error. To pass to the
powers, group the positive values by consecutive threes and call
their sums b_i. The partial sums of u_i−b_i are at most e, where
u_i are the ordered negative magnitudes. Use

    u_i^j−b_i^j ≤ j u_i^(j−1)(u_i−b_i)

and sum by parts. The largest weight is at most j(3/2)^(j−1),
and ∑b_i^j≤3^(j−1)V_j. Interchanging the signs gives the other bound.

In particular −12z≤(8/9)V₃≤(11/15)t≤(11/15)(2+4z), giving
z≥−11/112>−1/10. For e≤7/10, we have P≥(3−e)²e≥5.29e, and

    U₂≤3(t+e)/4≤3(2+4z)/4,
    12z ≤ (8/9) U₃+3e/4 ≤ (4/3)U₂+3e/4 ≤ 2+4z.

Thus z≤1/4 in this range. In general z≤1/2 since U₃≤3t/2.

## The spread constraint after compression

First take e≤7/10. By [note 120](120-signed-angles.md) there
is a positive semidefinite correction J of trace e for which
S′=S₀+J has the form

    S′ = 2L + 2A₀−I,

where L has eigenvalues ±κ_j of the chosen pair and A₀ is a
rank-nine projection. Explicitly, on the top eighteen positions
enlarge the opposite projection to A₀. Add to the compressed sum
of the other two projections their missing positive Gram term
under polar decomposition. Subtract the identity from this corrected
pair sum to get L. Twice the two positive corrections together give J.

Put t′=tr S′² and z′=−tr S′³/12. We have

    t′≤t+(2.2+e)e,       0≤z−z′≤.81e,
    t′/8 ≤ 1/4+z/2+.15e.

Indeed the spectra before and after lie in [−1.5,1.8], with a
total upward shift e. The derivative of s³/12 is at most .81 on
this interval. For the last bound use P≥5.29e.

The calculation of [note 106](106-spread.md) uses only this form of
S′. With r the spread of the pair cosines it gives

    |z′| ≤ r(t′/4−2q),       r²≤2q.

In detail, if a_i,b_j are the diagonal entries of A₀ and I−A₀ on
the positive and negative halves of L, couple them by c_ij≥0 as
their sums agree. Then t′/4−2q=2∑ c_ij(κ_i+κ_j) and z′ is the
same sum with the extra factor κ_j−κ_i.
In particular (2) of [note 106](106-spread.md) bounds **q−r²/2**.
It cannot be applied to q alone. At the formal upper endpoint
z=1/4, q=1/8, r=1/2, so the stronger claim h≥z in the first
version of this note was incorrect. We keep r in the argument.
Since q≤1/4 we have r≤1/√2. In particular

    z ≤ 2rh/(1−r) + (.81+.3r)e/(1−r) ≤ 5(h+6e/5),
   −z ≤ 2rh/(1+r) + .3re/(1+r) ≤ (5/6)(h+6e/5).

This proves H≥max(z/5,−6z/5). For e>7/10, the same bound follows
from H≥.84 and −1/10≤z≤1/2.

Here is a useful sharpening for z≥.165, still assuming e≤7/10:

    H ≥ (9/32)z.

Otherwise write a=9/32, w=h/z∈[0,a]. Then (6/5)e < (a−w)z.
A tangent to the square root gives

    r ≤ √(.5−2h) ≤ .64+(.0452−.165w)/.64 =: R(w).

Consequently the preceding upper bound on z would require

    1 ≤ R(w)(1+2w)+(.81+.3R(w))(5/6)(a−w).

The right side is a concave quadratic with positive derivative at
a, and its value there is below one. This proves the sharpening.

## Fourth, sixth and seventh moments

In this section first take e≤7/10. Write d=2+4z, M_j=tr S₀^j.
We have

    M₄≤f(d)=(d²+144z²/d)/2,
    M₆≤g(d)=d³/4+108z².                                            (3)

For the first line apply the list argument of
[Proposition 3.48v](113-fifth-line.md) with the second moment
increased to d. Namely increase U₃,V₃ by equal amounts until
U₃^(2/3)+V₃^(2/3)=d and use the same fourth-power estimate.
For the second use M₆≤U₃²+V₃² and
(U₃+V₃)²≤t M₄≤d f(d).

Both right sides in (3) are convex in z. On [−1/10,0] their
endpoint values give M₄≤2+1.2z, M₆≤2−1.4z. For positive z put
a=1/5 up to .165 and a=9/32 thereafter. It suffices to show
M₄≤2+(12+9a)z, M₆≤2+(31+27a)z. For M₄ use f up to .192.
From .192 to 1/4 use the convex bound

    M₄ ≤ U₂²+V₂² ≤ 5d²/8

since U₂,V₂≤3d/4 and U₂+V₂≤d. For M₆ use g up to .195, then

    M₆ ≤ (3d/4)³ + ((3d/4)^(3/2)−12z)²,

since U₃≤U₂^(3/2)≤(3d/4)^(3/2). The squared bracket has
nonnegative convex base, so the right side is convex. In each
comparison it suffices to check the endpoints of the pieces
including .165. These checks give the required bounds.

Finally U₇≤U₃^(7/3). By (3),

    U₃ ≤ (√(d³/2+72z²)+12z)/2.                                    (4)

For −1/10≤z≤0 the radicand is at most four, giving
U₇≤(1+6z)^(7/3)≤1+8.4z by convexity. For 0≤z≤1/5 the right
side of (4) is convex, being half the Euclidean norm of
(d^(3/2)/√2,√72 z) plus a linear function. Its 7/3 power
is at most 1+(54+38a)z by the endpoints including .165.
For 1/5≤z≤1/4 use the same chord test on U₇≤(3d/4)^(7/2).
Thus U₇≤1+38H+54z in both signs.

For e>7/10, use M₄≤(3/2)²d, M₆≤(3/2)⁴d and U₇≤(3/2)⁵d.
The target lines with H≥.84 dominate these on [−1/10,1/2],
as is seen at the endpoints. ∎

### Corrected trace form

With the corrected trace τ subtracting one value at −3 per marked
position in the S convention, and x=Q−20, the fourth and sixth
inequalities imply in any dimension

    τ(S⁴) ≤ 2 + 9h + 12x − (36/5)e,
    τ(S⁶) ≤ 2 + 27h + 31x − (3747/20)e.

Indeed a marked magnitude a contributes (27−a³)/12 to z−x.
Now (81−a⁴)−(27−a³)≥18(3−a), and
(729−a⁶)−(31/12)(27−a³)≥(879/4)(3−a) by factoring out 3−a.

The five inequalities in (1), with the indicated substitutions in
all dimensions, are used by both `--spectra` and `--joint`. For
the average over pairs, h=μ₁−Q/6−1 where μ₁ is the average sum of
principal cosines. The implementation uses 60 times each cleared difference (multiplying the first two by five first)
and introduces no variables. Run
`python -S search/degree30/check_angle_line.py` from the repository
root for the scalar comparisons and a coefficient-by-coefficient
check in both models. A violation by an approximate solution rules
out only those moments, leaving other moment choices open.
