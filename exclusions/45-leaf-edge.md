# A singleton forces all nine other side degrees to be at least three

**Theorem 3.93w (integer certificates).** In a positive ten-event
context C, if one row has only one neighbour in B, every other row
has at least **three** B-neighbours. This holds over ℝ or ℂ in
every dimension. The other contexts can have arbitrary size.

We may restrict to the actual support, since a leaf in a
triangle-free extension remains a leaf on the actual support by
positivity, and the conclusion persists under additions.

## Reduction to three columns

Let row x see only column 1. By
[Theorem 3.93l](33-two-hall.md), every other row sees at least
two columns outside {1}. If another row has degree two, label
its neighbours 2,3. None of the eight remaining rows, called
external, meets both 2 and 3. Indeed by
[Proposition 3.92(d,e)](13-pair-reduction.md) all rows other than
x have pairwise incomparable B-neighbourhoods.

Encode contacts among the three columns by the sum of 2^(j−1)
over contacts j. The two fixed rows have codes 1 and 6.
External rows have codes 0,1,2,3,4,5. At least one external row
meets column 1 by [Proposition 3.83(a)](13-pair-reduction.md),
since singletons cannot be reciprocal.

## Truncating the lists of neighbours

A **closed** column has all its neighbours displayed, so its sum
equation can be used. The following tests all give contradictions.

1. If at least four external rows meet column 1, take any four.
   Their codes form a multiset from {1,3,5}. Up to swapping
   columns 2 and 3, assume the multiplicity of 3 is at least that
   of 5. This gives nine tests without any column equations.
2. Otherwise display all k external rows meeting column 1 and
   close that column. Again assume at least as many codes 3 as 5.
   Every remaining external row has code 0, 2 or 4.
3. Put r=2 if k=3 and r=3 otherwise. Display up to r rows of
   code 2 and up to r rows of code 4, taking all available up
   to the cap in each case. Denote the two displayed counts by
   a and b. Close column 2 if a<r and column 3 if b<r. If the
   initial multiplicities of 3 and 5 were equal, we can assume
   a≥b by symmetry.

| k | Multisets of codes meeting column 1 | r | Tests |
|---|---:|---:|---:|
| 4 selected | 9 | — | 9 |
| 3 | 6 | 2 | 48 |
| 2 | 4 | 3 | 52 |
| 1 | 2 | 3 | 26 |

## Certificates

Use the [forest Gram matrix G and target D](37-forest.md) on the
m displayed rows and the three columns. The row equations are
used only for the two fixed rows. Use the indicated closed
column equations, each of the form

    t_j − ∑_{i adjacent to j} [f_i,f_j] = 0.

External rows may have unlisted neighbours, so the inner product
of their B-projections is unrestricted for every pair of external
rows, even when their displayed contacts are disjoint. The
inequality D≤0 also holds for m=10, where the residual sum of
rows is empty and D=0.

The [integer data](../search/degree30/leaf_edge.json) give 135
positive definite matrices M of orders 19 to 40. In each test
tr(MG) equals a positive multiple of D modulo the equations above.
As G is nonzero positive semidefinite, this contradicts D≤0. ∎

Run the [checker](../search/degree30/verify_leaf_edge.py) from
the repository root to verify the coefficient identities and
leading principal minors.

    python -S search/degree30/verify_leaf_edge.py
