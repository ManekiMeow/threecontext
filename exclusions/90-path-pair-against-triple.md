# A path and a triple on opposite sides

**Theorem 3.93ao (integer certificates).** In a (10,10,10)
realization let three rows X of C have respective B-neighbourhoods
{1,2}, {2,3}, {4,5}. If two rows Y of C form a two-edge path
towards A, then **X and Y intersect**. The result holds over
ℝ or ℂ in all dimensions, also in triangle-free extensions.

Thus when two paths towards opposite sides are disjoint, any
third degree-two row on either side belongs to the opposite
path. Indeed, by [Theorem 3.93u](43-degree-two-path.md) such
an added row would have to be an isolated pair on its own side.

If both directions have three degree-two rows forming a path
and an isolated pair, **the two triples share at least two
rows**. Each shared row has degrees (2,2).

## 1. Disjoint groups of sizes three and two

Assume X,Y disjoint. Use the two coupled systems of
[Theorem 3.93an](83-opposite-triples.md), now on groups of
sizes three, two and five. In each direction write m for
the number of fixed rows. Make the following substitutions.

* Use 10−m choices of mark, 5−m of which belong to the
  other low group. The coefficient 7h−3 in the fixed-entry
  equations becomes (10−m)h−(5−m).
* For m=3 retain the eight masks of pattern 21. For m=2 use
  0,1,2,5 on the three named columns, by
  [Theorem 3.93ac](55-path-exception.md). The group then acts
  by path reversal. The lower bound on |z|² is
  max(0,m−1−|M|). With two fixed degree-two rows every remaining
  row has degree at least two by [Theorem 3.93w](45-leaf-edge.md).
* All variance inequalities use the actual group sizes.
  In particular the five low rows have mass at least four and
  the variance test on the five remaining rows is
  8[P_Z,T_Z] ≤ 4|F_Z|².

## 2. Two triples sharing one row

Suppose both directions have a path and an isolated pair.
Section 1 requires the triples to intersect. If they share
only one row s, then s lies on both paths since otherwise
a path would miss a whole triple.

Use pattern 12 on both sides. Order the fixed rows as the
isolated pair {1,2}, the path row {3,4}, and s with {4,5}.
Use the group of order two flipping 1,2. The masks on the
five columns up to this symmetry are

    0,1,4,5,8,9,16,17,20,21

by [Theorem 3.93am](82-path-isolated.md) and
[Theorem 3.93ac](55-path-exception.md). Let L consist of the
first two fixed rows, R the two rows on the other side
apart from s, and Z the five remaining rows. Apply the same
one-direction test with fixed triple L∪{s} and other low group
R of size two. There are seven choices of mark. When w lies in
R use in addition

    [P_R,f_w] = |P_w|²,

since the A-neighbourhoods of the two rows of R are disjoint.

Interchanging directions swaps L,R and keeps s. Equate
inner products of sums over L,{s},R and the sums of
same-row inner products over these groups and Z as in
[Theorem 3.93an](83-opposite-triples.md). As there we
can average the two systems. The mass of L∪{s}∪R is
at least four.

## 3. Verification

The same [checker](../search/degree30/verify_opposite_triples.py)
with [two additional certificates](../search/degree30/opposite_five.json.gz)
gives a strictly negative upper bound in both cases. ∎

    python -S search/degree30/verify_opposite_triples.py
    python search/degree30/audit_opposite_triples.py
