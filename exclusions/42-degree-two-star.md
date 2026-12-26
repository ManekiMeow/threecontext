# Degree-two neighbourhoods form a union of paths

**Theorem 3.93t (integer certificates).** In a positive ten-event
context C, at most **two** rows of degree two towards B can meet
the same B-column. The result holds over ℝ or ℂ in every dimension
and in a triangle-free extension. No size assumption on A or B
is needed.

Hence the forest of [Theorem 3.93o](37-forest.md) is a union of
paths of lengths at most three. In particular the three-edge star
is excluded among the cases in [the antichain proof](41-comparable-triples.md)
opposite a (6,3) event.

## Closing two columns

By [two-row expansion](33-two-hall.md), the only pattern requiring
exclusion has three rows meeting respectively {1,2}, {1,3}, {1,4}
and no other columns. Call the other seven rows external. We give
the argument with the matrix tests used at each step below.

1. An external row cannot meet both 1 and 2, even if its contacts
   at 3 and 4 are unrestricted. By symmetry, any external row
   meeting 1 sees only 1 among the displayed columns. Two such
   external rows are impossible. Thus column 1 has either no
   external neighbour or exactly one.
2. In each alternative, include that neighbour if present. Column
   1 now has all its neighbours listed, so use its column equation.
   If at least three external rows meet column 2, include any three
   of them. None meets column 1. Both alternatives are excluded
   even with their contacts at 3 and 4 unrestricted.
3. Otherwise include all zero, one or two external rows meeting
   column 2, and use both column equations. When column 1 had an
   external neighbour, the unrestricted test at 3 and 4 again
   suffices. When it had none, use the specified contacts there,
   up to swapping columns 3 and 4 and exchanging rows. In each
   case the test gives a contradiction.

## Certificates

Use the [forest Gram matrix and target D](37-forest.md) on the
m displayed rows and four columns. Use row equations only for the
first three rows and the column equations indicated above. Two
points matter here.

* Two external rows can have a common unlisted column. Their
  B-projections therefore have unrestricted inner product even
  if their contacts among the four columns are disjoint.
* For an unrestricted contact between a row and a column, keep
  both the overlap and the inner product of their A-projections
  free. When deciding if two rows have disjoint column support,
  count such a contact as possible.

Write a row code as the sum of 2^(j−1) over its contacts on the
four columns. A star on 14 or 15 means the contacts at 3 and 4
are unrestricted. Brackets denote a list of external rows.

| External rows | Column equations | Number of tests |
|---|---|---:|
| [15*] or [1,1] | none | 2 |
| Three copies of 14*, with or without a row 1 | 1 | 2 |
| [1] followed by zero, one or two copies of 14* | 1 and 2 | 3 |
| [], [2], [6], [14] | 1 and 2 | 4 |
| [2,2], [2,6], [2,14], [6,6], [6,10], [6,14], [14,14] | 1 and 2 | 7 |

The [integer data](../search/degree30/degree_two_star.json) give
18 positive definite matrices M of orders 22 to 34. In each case
tr(MG) equals a positive multiple of D modulo the indicated
equations, where G is the real Gram matrix. This is impossible
since D≤0 and G is nonzero positive semidefinite. ∎

Run the [checker](../search/degree30/verify_degree_two_star.py)
from the repository root to verify the coefficient identities
and leading principal minors.

    python -S search/degree30/verify_degree_two_star.py
