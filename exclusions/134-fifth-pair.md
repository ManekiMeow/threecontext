# Coupling the fifth and fourth frame moments to every pair of contexts

**Theorem 3.48ba.** In any positive (10,10,10) realization over either
field let E be the reduced frame sum minus 3I/2. Work on the actual
span and use the corrected trace τ, subtracting one value at −3/2 for
every dimension beyond 19. Mark the lowest eigenvalues beyond the top
eighteen of S=2E and write e=∑(3+s) over the marked positions.
For each of the three pairs of contexts set q=∑(κ−1/2)² using the nine
reduced principal cosines of that pair. Then for x=Q−20, h=1/4−q,

    τ(E⁵) − τ(E⁴)/2 + 5x/4 + 5h/12 + 8/125 ≥ 9e/4.                (1)

The angle and both moments here must belong to the same realization.
The inequality is linear, so it remains valid on averaging. For
example, at Q=20.075138, mean h=.077839, fourth moment .202462,
it requires a fifth moment greater than −.08913 even if e=0. The
line in [note 113](113-fifth-line.md) alone gives about −.09837.
These figures illustrate the comparison and play no role in the proof.

## The eighteen unmarked positions

Write U_j,V_j for the sums of j-th powers of negative magnitudes
and positive values of **E** on the unmarked positions. Put

    y=(2/3)(U₃−V₃),      z=U₃^(1/3),      T=1/2+y,
    P=∑ s²(3+s) over the marked positions.

Then U₂+V₂=T−P/12 and V₃=z³−3y/2. We first suppose e≤7/10.
From the two sign comparisons in [note 124](124-angle-line.md),
in particular U₂≤3(U₂+V₂+e/4)/4 and V₂≤3(U₂+V₂)/4, we have

    z² ≤ U₂ ≤ 3T/4,      0≤z≤3/4,      V₂ ≤ min(3T/4,T−z²).        (2)

Indeed P≥5.29e, and y≤1/4 by that note. These bounds use individual
eigenvalues to pass from the third to the second moment.

We need four lower bounds on H=h+3e/10,

    H ≥ −9y/4−1/16,    H ≥ −3y/2−1/100,    H ≥ −6y/5,
    H ≥ z²−1/4−y.                                                   (3)

For the last bound integrate (1) of [note 120](120-signed-angles.md)
over thresholds from zero to one. All |2κ−1|≤1 and the positive side
of that comparison is in S units, hence 4q≤4V₂+2e. Now use
V₂≤T−P/12−z².

For the other three, let w be the spread of the chosen pair.
By the spread estimate after compression in note 124,

    0≤w≤1/√2,     0≤h≤1/4−w²/2,     −y≤2wh/(1+w)+.3we/(1+w).

For (a,b)=(9/4,1/16),(3/2,1/100),(6/5,0) we have aw≤1+w.
Thus H≥−ay−b follows if

    (1+w−2aw)h + (1+w)b ≥ 0.

When the coefficient of h is negative use h≤1/4−w²/2,
since w²≤2q. When it is nonnegative use h≥0. For the first pair
the polynomial after substitution is (w−1/2)²(7w+5)/4, and for
the second it is positive on [0,.71] as checked below. For the third
the coefficient is always nonnegative.

## A one-variable certificate

We prove

    V₅−U₅−(U₄+V₄)/2 + 5y/4 + 5H/12 + 8/125 ≥ 0.                   (4)

For b≥1/4 and t≥0,

    t³−t²/2 − (3b²−b)t + b²(2b−1/2) = (t−b)²(t+2b−1/2) ≥ 0.

Multiply by t² and sum over the positive values of E. On the other
side use U₄≤z⁴ and U₅≤z⁵. Consequently a lower bound for (4) is

    L(b) = (3b²−b)(z³−3y/2) − b²(2b−1/2) M − z⁵−z⁴/2
           + 5y/4 + 5J/12 + 8/125,

for either upper bound M on V₂ in (2) and any lower bound J in (3).
The following five polynomials cover 0≤z≤.75. In each of the first
four rows take λL(b)+(1−λ)L(b+.05). This cancels y exactly. In the
last row use just L(b) and substitute y=4z²/3−1/2, a lower bound
by (2), since the coefficient is positive.

| Interval for z | b | λ | M | J |
|---|---:|---:|---|---|
| [0,.34] | .45 | 625/687 | 3T/4 | −9y/4−1/16 |
| [.34,.45] | .50 | 371/871 | T−z² | −3y/2−1/100 |
| [.45,.503] | .55 | 296/339 | T−z² | −6y/5 |
| [.503,.69] | .55 | 1664/3051 | T−z² | z²−1/4−y |
| [.69,.75] | .40 | 1 | T−z² | z²−1/4−y |

On its indicated interval each degree-five polynomial has all six
Bernstein coefficients greater than 1/5000. The
[checker](../search/degree30/check_fifth_pair.py) computes these
thirty rational coefficients directly. This proves (4).

## Restoring the marked positions

For each marked eigenvalue −a of E, put b=3/2. Replacing the
unmarked moments and y in (4) by the corrected moments and x adds

    b⁵−a⁵ + (b⁴−a⁴)/2 − (5/6)(b³−a³) ≥ (39/8)(b−a).

Indeed τ(E³)=−3x/2, and after division by b−a the constant term
is 39/8 and all other coefficients in a are nonnegative. This adds
at least 39e/16 overall. Replacing H by h costs e/8. This proves (1)
for e≤.7.

If e>.7, use |s/2|≤3/4 on the unmarked positions. Their fifth
moment minus half the fourth is at least −(45/64)(1/2+y−P/12).
Use y≥−11/112 by note 124 and h≥0. After the same restoration
the left side of (1) minus the right is at least

    3e/16 + (45/64) P/12 − 45/128 − (5/4−45/64)·11/112 + 8/125.

For e≥2 this is positive even with P replaced by zero. On [.7,2]
use P≥e(3−e)². The result is concave in e and positive at both
endpoints, proving (1). ∎

Run `python -S search/degree30/check_fifth_pair.py` from the root.
The row in [fifth_pair.py](../search/degree30/fifth_pair.py) uses
the mean h, tr H⁵ and tr H⁴ from [note 102](102-coupled-angles.md),
where H in that note denotes the Gram minus identity. It is included
in the spectral and joint relaxations in every dimension.
