# All side degrees are at most seven

**Theorem 3.116p (integer certificates).** In a (10,10,10)
realization, if x in C sees only b in B, then b has **at least
three actual contacts in A**. Consequently every event sees
**at most seven** events of each other context. These statements
hold over ℝ or ℂ in all dimensions and in every triangle-free
tripartite extension of the support.

## The last case

By [Proposition 3.116c](36-leaf.md) it suffices to exclude two
contacts in A. Complete x to H=A∖N_A(b) and take a maximal
extension as in [Theorem 3.116m](64-two-across.md). Write

    J = N_A(b) = {a,c},     D = B∖{b}.

By [Theorems 3.116m](64-two-across.md) and
[3.116n](65-seven-partition.md) the nine C-rows other than x
split into three disjoint groups

    S = N_C(b)∖{x},    R₁ = N_C(a),    R₂ = N_C(c),

of sizes 2,3,4 after a possible swap of a,c. Use the same
split model, reflected Bessel inequalities, difference of
projections and individual J-column test as in
[Theorem 3.116l](63-four-balanced.md), with these group sizes.
For the individual column test divide the two class sums by
3 and 4 respectively, clearing denominators by 12². The
D-neighbours of a meet every member of R₂ collectively and
number at most five. Those of c cover R₁ and number at most
four. Both statements follow from maximality and the total
degree bound, as in Theorem 3.116m.

## Integer column counts

For each column in D or H record the three counts in S,R₁,R₂.
Let k be its **full** degree in C, the sum of the three counts
plus one for columns in H. In each round test each entry
separately by requiring at least one such column. All tests
in a round use only the results of preceding rounds.

| Round | Degrees k excluded in D | Degrees k excluded in H |
|---|---|---|
| 1 | 1 | 2 |
| 2 | 7 | 8 |
| 3 | 2, 6 | 7, 6 |

H-columns already have degree at least two by
[Proposition 3.116b](20-single-neighbour.md), since a column
seeing only x would give two consecutive singleton steps.
After round 1 all A-columns have degree at least three in C.
A D-column of degree eight would have no possible A-neighbour,
so remove this degree before round 2.

Thus all columns of D and H have degrees between three and
five. The ninth certificate uses just these restrictions and
gives the final contradiction.

## Consequences

Apply the exclusion to the actual support to obtain three
actual A-contacts at b. In any extension x must miss these
three A-events. Conversely any event seeing at least eight
events on one side would have exactly one neighbour on the
other by [Theorem 3.93m](34-strict-total.md). This proves
the asserted bound. ∎

In a maximal extension the possible opposite degrees at a
singleton are now **5, 6 or 7** by
[Proposition 3.116g](52-leaf-four.md). At reverse degree four
only seven is possible by [Theorem 3.116l](63-four-balanced.md).

Run the [checker](../search/degree30/verify_no_eight.py) with
the [integer data](../search/degree30/no_eight.json.gz).

    python -S search/degree30/verify_no_eight.py

The checker uses the bounds of Theorem 3.116l. Each constant
plus the absolute bound for the residual terms is strictly
negative using only integer arithmetic.
