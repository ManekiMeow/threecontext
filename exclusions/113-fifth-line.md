# A lower bound on the fifth moment from the two signs

**Theorem 3.48u.** Let T=Q−39/2=τ(E²) with τ subtracting one value at −3/2 for each
dimension beyond 19. For any positive (10,10,10) realization in any
dimension over ℝ or ℂ,

    τ(E⁵) ≥ (7/9)(81/4−Q)−15/64 + max(0,45/112−T).                   (1)

The bound without the maximum has equality on the formal upper endpoint spectrum of
[note 106](106-spread.md). It is equivalent to

    5760X − 1440(D+2C) − 992Q + 34803 ≥ 0,

where X is the fifth trace variable of [note 102](102-coupled-angles.md).
Indeed τ(E⁵)=10X−(5/2)(D+2C+Q)+1215/16. The strengthening when T
is small adds 576(45/112−T) to the required right side. The estimate
uses the fact that the spectrum consists of individual eigenvalues.
For example (∑ u_i³)^(2/3) ≤ ∑ u_i² for a list of magnitudes. This
need not hold for arbitrary fractional spectral weights.

Write c=7/9 and define

    f(y)=y⁵+c y²,       g(y)=y³+(3/2)y²,       b=3/2.

Then τ(g(E))=3/4, and (1) asserts τ(f(E))≥67/192 plus the extra term.

## A sign-majorized list

First take an eighteen-entry list as in Theorem 3.48a with positive and
negative power sums V_j and U_j of magnitudes, ordered by sign. Assume
∑g(y)=3/4 and |y|≤3/4 throughout. This includes dimension 19. In this
section T denotes the sum of squares of this list. The sign comparisons
are homogeneous, so they also hold on rescaling. They give

    U₂,V₂ ≤ 3T/4,       U₃ ≤ 9V₃,       V₃ ≤ 9U₃.

Thus ∑y³≥−(8/9)U₃≥−T/2, so T≤3/4. The maximum positive y is below
11/20 by the tangent estimate in Corollary 3.48b, which uses only sign
majorization, the bound y≥−3/4 and ∑g(y)=3/4. Thus ∑y³≤(8/9)V₃≤
11T/30, giving T≥45/112.

Put x=U₃^(1/3), r=3/4−3T/2 and v=V₃=x³+r. Then

    ∑ y⁵ ≥ v³ / min(3T/4,T−x²)² − x⁵.                               (2)

Indeed U₅≤x⁵ and U₂≥x², while Jensen with weights y² on the positive
side gives V₅≥V₃³/V₂².

For T≤23/50 use denominator (3T/4)². This expression increases with
x≥0, because 9v²≥5(3T/4)² x². Here v≥3/50+x³≥(27/100)x by the
minimum at x=3/10 of x³−(27/100)x. Since v≤9x³ one may replace x by
(r/8)^(1/3). This replacement lies between 19/100 and 27/100 since
2/5≤T≤23/50.

For T≥23/50 use denominator (T−x²)². Then y=√(4T/3) lies between
39/50 and 1, and 0≤x≤3y/4 by the bound on U₂.

It remains to check two polynomial inequalities. In both cases the
polynomial is v³+(15/64−c(3/4−T)−x⁵)d² on a unit square (u,z).
Here are the substitutions.

| Range | Substitution | d | Bidegree |
|---|---|---|---|
| Lower | x=19/100+2u/25, T=1/2−16x³/3, v=9x³ | 3T/4 | (11,0) |
| Higher | y=39/50+11u/50, T=3y²/4, x=3yz/4, v=x³+3/4−3T/2 | T−x² | (9,7) |

In the second row the terms x⁹ cancel. In the first row use degree one
in the unused variable. The [exact check](../search/degree30/audit_fifth_line.py)
uses Bernstein coefficients as in note 110. After one midpoint split
the four lower rectangles have strictly positive coefficients. In the
higher case ten final rectangles at depth at most two have nonnegative
coefficients. This proves ∑ f(y)≥67/192.

## Additional dimensions

Use the marking and enlargement of [note 101](101-angle-all.md), now
for E instead of 2E. Write y for the eighteen unmarked eigenvalues and
−a for the marked ones. The latter are negative since tr E=−3q/2
when there are q extra dimensions and every eigenvalue is above −3/2.
We have −3/4≤y≤11/20 by notes 101 and 106. Put

    e=∑ (b−a),       Δ=∑ (b²−a²) ≤ 3e,        u=∑ y²=T+Δ.

The marked contributions to τ(f(E)) are

    f(−a)−f(−b)=(b−a)[b⁴−cb+a(b³−c)+a²b²+a³b+a⁴].                   (3)

If e≥1/10 these contributions alone exceed 67/192+45/112+3e.
Indeed the bracket in (3) exceeds 11 for 1/10≤e≤1/2 since a≥1.
It exceeds 6 for 1/2≤e≤1 since a≥1/2, and exceeds 31/8 for e≥1.
The unmarked terms are nonnegative and T≥−3e, proving (1) here.

Now suppose e<1/10. Enlarge the three compressed projections to rank
nine on the unmarked subspace. This raises each ordered eigenvalue y
to y′, with total increase e. By continuity the enlarged list satisfies
Theorem 3.48a. Since every increment is at most e, the entries y′ lie
in [−3/4,13/20].

Rescale the enlarged list by a common nonnegative factor so that the
sum of g becomes 3/4. Such a factor exists before the sum of squares
exceeds 3/4: at sum of squares 3/4 every magnitude is at most 3/4 by
the sign comparisons, and the cubic sum is at least −(1/2)(3/4)
as above. The enlarged list is nonzero, since otherwise ∑g(y) plus
the marked terms would be at most (3/2)e²+(9/4)e<3/4. Thus throughout
the rescaling each entry stays in [−3/4,3/4].

On this interval |f′|≤3, |g′|≤4 and |f′|≤|g′|. For the last bound
cancel |y| and use |5y³+2c|≤3(1+y), checking endpoints and the critical
points of the cubics. Under common rescaling, each g changes in the
same direction since g′(y)=3y(1+y). The cost in the sum of f is
therefore at most the absolute change in the sum of g. This is at
most (4+9/4)e since g(−a)=a²(b−a). The initial enlargement costs at
most 3e in the sum of f. The normalized list has sum of f at least
67/192 by the preceding argument. Finally (3) contributes at least
16e since 5a⁴−2ca≥16 on [7/5,3/2]. Thus

    τ(f(E)) ≥ 67/192 + (16−3−4−9/4)e.

To obtain the second line it suffices to show 45/112−T≤5e.
Here u≤1 since g(y)≥(3/4)y², and ∑(y′)²≤u+(13/10)e. As cubes
are increasing, the sign comparisons on y′ give

    3/4 ≤ (3/2)u + (2/3)(11/20+e)(u+(13/10)e) + (9/4)e
        ≤ (28/15)(T+5e).

The last step uses u≤T+3e, u≤1 and e≤1/10. This completes the proof. ∎

Run `python -S search/degree30/audit_fifth_line.py` from the repository
root. Both linear bounds are included in the walk and projection product
tests of [notes 109](109-walks.md) and [112](112-signed-paths.md).

## A fourth-moment bound near Q=20

**Proposition 3.48v.** In any dimension, whenever T=Q−39/2>0,

    τ(E⁴) ≤ T²/2 + 9(T−1/2)²/(8T).                                   (4)

In particular at Q=20 this improves the upper bound to 1/8.
The right side is convex on T>0, so its secant on any specified
positive interval gives a valid linear cut there.

For any finite list y of real numbers, set u=∑ y²>0 and R=∑ y³.
Let a³,b³ be the sums of cubes of positive and negative magnitudes
respectively. Monotonicity of the ℓᵖ norms gives

    a²+b² ≤ u,        ∑ y⁴ ≤ a⁴+b⁴.

Increase a³ and b³ by the same nonnegative amount until a²+b²=u,
preserving a³−b³=R. Now (a+b)²u≤(u+ab)², whence

    |a²−b²| = |R| (a+b)/(u+ab) ≤ |R|/√u.

Thus ∑ y⁴≤(u²+R²/u)/2. This suffices in dimension 19, where
u=T and R=r=(3/2)(1/2−T).

In larger dimension take y to be the unmarked list of the preceding
proof. We retain u=T+Δ≤1 and |R|≤3u/4. The correction to the cubic
is at most (9/4)Δ in magnitude since, for 0≤a<3/2,

    ((3/2)³−a³)/((3/2)²−a²) ≤ 9/4.

Hence u²−T²≤2Δ and R²/u−r²/T≤(27/8)Δ. For the latter bound
one need only consider |R|>|r| and then use
(|R|+|r|)/u≤3/2. For every marked value −a, one has
a²≥9/4−Δ≥5/4. Therefore

    τ(E⁴) ≤ ∑ y⁴−(7/2)Δ ≤ (T²+r²/T)/2.

This proves (4). ∎
