# Spectral tests on the two sides of Q=20

For positive (10,10,10) realizations in any dimension write T=Q−39/2, R=τ(E³)=3(1/2−T)/2 and T_j=τ(E^j), using
the corrected trace of [note 101](101-angle-all.md) in dimensions above 19.

**Theorem 3.48z.** Write F for the sum of the three context projections
and E=F−(3/2)I on the state complement. The following bounds on E
concern this space.

* In any dimension, Q≥20 implies E≤(1/2−(Q−20)/3)I. In particular
  F≤2I off the state, improving the upper bound 41/20.
* In dimension 19, Q≤20 implies E≥−(1/2+3(Q−20)/2)I. In particular
  F≥I. At Q=20 we have both bounds in dimension 19.
* Even in arbitrary dimension, whenever Q≤20 one has

      T₅ ≥ T₄/2 + R/4 − T/8.                                        (1)

  At Q=20 this is T₅≥−(1/8−T₄)/2. In dimension 19 at Q=20,
  |T₅|≤(1/8−T₄)/2 by applying the two spectral bounds to
  E²(E∓1/2)²(1/2±E).

Here are more general conditional inequalities. For any b in [0,3/4]
with b≥min(3/4,1/2+3(Q−20)/2), and for any 0≤c≤1,

    T₅ ≥ (2c−b)T₄ + (2bc−c²) R − b c² T.                             (2)

They are linear in the existing moments for fixed b,c, and (1) takes
b=c=1/2. For example, on Q≤20.05 the choice b=.575 is valid
in all dimensions. The spectral bounds apply directly to the degree-conditioned Gram
matrices of [note 112](112-signed-paths.md) on suitable intervals.

## Proof

Use the eighteen unmarked eigenvalues y of E as in [note 113](113-fifth-line.md) and put
u=∑ y², r=∑ y³. Thus T≤u≤1 and r+(3/2)u≤3/4. Each unmarked value
lies in [−3/4,11/20].

First suppose T≥1/2. For any positive eigenvalue v one has

    v³ − (u−v²)^(3/2) ≤ r ≤ 3/4−3u/2.

Indeed the absolute third moment of the remaining entries is at
most their second moment to the power 3/2. For u≤1 the gap between
the extreme sides, right minus left, is decreasing. One may therefore
replace u by T if T≥v². This last condition is automatic here.
With x=T−1/2∈[0,1/4], set a=1/2−x/3. Direct expansion gives

    (a³+3x/2)² − (T−a²)³
       = x (32x⁵−720x⁴+6048x³−20304x²+3402x+729)/11664 ≥ 0.

The bracket is at least 729+(3402−11.25−5076)x>0 by x≤1/4.
Thus the inequality at v excludes v>a. Marked values are negative.

For the other sign put a=1/2−r. We claim every unmarked y is at least
−a. Indeed a>0 follows from r≤(11/20)u and r≤3/4−3u/2. If a≥3/4
there is nothing to prove. Otherwise a negative magnitude v must obey

    v³+r ≤ (u−v²)^(3/2),      u≤1/6+2a/3.

At v=a the left side is positive since a³+1/2−a>0. Moreover

    (a³+1/2−a)² − (1/6+2a/3−a²)³
        = (2a−1)²(108a⁴−90a²−16a+53)/216 ≥ 0

by completing the square in a². Thus v cannot exceed a. In dimension
19 there is no correction to the cubic moment and a=1/2−R.

For (2) put d=R−r=∑[(3/2)³−v³], summed over marked magnitudes v.
The preceding lower bound gives y≥−b−d even when b=3/4. Hence

    ∑ y²(y−c)²(y+b) ≥ −d (3/4+c)²,

using u≤1. For a marked magnitude v put h=3/2. Its contribution to
the corrected trace of the same polynomial is

    h²(h+c)²(h−b)−v²(v+c)²(v−b)
       ≥ (h³−v³)(h+c)²(1−b/h).

This follows since (v+c)²(1−b/v) is increasing for v≥b and the
second subtracted term is nonpositive when v≤b. As 0≤c≤1,

    (h+c)²(1−b/h) ≥ (h+c)²/2 ≥ (3/4+c)².

Summing gives τ(E²(E−c)²(E+b))≥0. Expansion proves (2). ∎

Equality at 1/2 in the first spectral bound forces T=u=1/2.
Equality in the third-moment estimate on the other seventeen entries
then forces precisely one of them to be nonzero, of value −1/2.
Thus the span has dimension 19 and E has rank two. The same conclusion
holds for equality at −1/2 in the dimension-19 bound when Q≤20.

## A maximum-probability event

**Corollary 3.48aa (degree test at a maximum).**

Throughout a positive (10,10,10) realization let P be its largest
probability. We have 1/10<P<1/9 by [Theorem 3.28a](15-uniform-exclusion.md)
and [Theorem 3.2a](116-deficit-floor.md). Any event attaining P has side degrees three or four,
in *every* triangle-free extension. Indeed the sector inequality
P≤h(m)=m(1−m)/(1+3m) for the corresponding neighbour mass m gives

    P≤h(2P)        if degree at most two,
    P≤h(1−5P)      if degree at least five.

The respective intervals lie to the left and right of the maximum
of h at 1/3. Both bounds imply P≤1/10.

There is an extra restriction if both degrees are four. Put e=1−9P
and write g for this event, u,v for its projections to the two
other contexts. The neighbour images are mutually orthogonal and
their total state mass is at least 2−12P. The vector g−u−v is
orthogonal to them with state coefficient −√P. Thus

    ‖u‖²+‖v‖² ≤ 1−P/(12P−1),
    ⟨g,Eg⟩ ≤ −e(5+4e)/(6(1−4e)) < −5e/6.

Since e=4⟨g,E²g⟩, this requires a negative eigenvalue of E strictly
between −3/10 and 0, with nonzero weight on g. In particular at rank
two in dimension 19, some side of every maximum-probability event
has degree three. On such a side its squared projection is at least
1/3, by Cauchy and maximality of P.

The same fact holds if E has no eigenvalue in that open interval,
without any dimension restriction. For a (3,3) maximum the same computation using the two lower
bounds 1/3 gives ⟨g,Eg⟩≥e/6, extending E by zero on the state here
and in the preceding calculation.

## Tangent bounds on both sides in dimension 19

**Proposition 3.48ab.** In dimension 19 put T=tr E² and t=tr E³=(3/2)(1/2−T). Then

    tr E⁵ ≤ (10/3)r² t + (40/27)r³ T   for all r≥3/8,              (1)
    tr E⁵ ≥ (10/3)r² t − (40/27)r³ T   for all r≥4/9.              (2)

These include sharp tangents at the two *formal* energy endpoints of
[note 106](106-spread.md). In (1) take r=3/4 at T=3/4. In (2) take r=3(√3−1)/4 at
T=3−3√3/2. For instance (1) at r=3/4 gives tr E⁵≤45/32−35T/16.
Both families are linear in the existing moments for each fixed r.

For (1) use the positive list v and negative magnitudes u from
[Theorem 3.48a](94-dimension-spectral.md). The list v majorizes the list formed by replacing
every u_i with three entries u_i/3, padding both by zeros. Indeed
the comparison of partial sums is known at every multiple of three,
and follows in between by concavity of the partial sums of v.

Put c=(10/3)r² and h(y)=cy³−y⁵. At any entry x of the split list,
the tangent to h lies below h on the whole interval of v. In fact

    h(y)−h(x)−h′(x)(y−x)
       = (y−x)² [(y+2x)(c−y²) − x²(3y+4x)].

The function y²+x²(3y+4x)/(y+2x), set to zero at the origin,
is increasing in x and y. At x=1/4, y=11/20 it is less than
15/32≤c. The derivative h′ increases on the split interval since
h″(x)=20x(r²−x²). Summing the tangent inequalities and using
summation by parts therefore gives

    c V₃−V₅ ≥ c U₃/9 − U₅/81.

Consequently

    tr E⁵ ≤ c t + (8c/9)U₃ − (80/81)U₅
          ≤ c t + (160/81) r³ U₂
          ≤ c t + (40/27) r³ T.

The middle inequality is y⁵≥3r²y³−2r³y², whose slack is
y²(y−r)²(y+2r), and the last uses U₂≤3T/4.

For (2) exchange the signs. The tangent calculation now uses
x≤11/60 and y≤3/4. At these endpoints the same increasing function
is less than 160/243≤c. Repeating the argument proves (2). ∎

Optimizing over the allowed parameter gives tr E⁵ ≤ (5/2)t³/T²
when −3t/(2T)≥3/8, and tr E⁵ ≥ (5/2)t³/T² when 3t/(2T)≥4/9.
The dimension assumption in these comparisons is essential to the proof.
