# A leaf allows at most one degree-two row

**Theorem 3.93v (integer certificates).** If a row in a positive
ten-event context C sees just one column of B, **at most one**
other row sees just two columns of B. This holds over ℝ or ℂ in
every dimension. The other contexts can have arbitrary size.

It suffices to work on the actual support. The result then holds
in any triangle-free extension as well. A leaf in the extension is
an actual leaf by positivity. Every other row has actual degree
at least two by [Proposition 3.83(d)](13-pair-reduction.md), so a
degree-two row in the extension has the same two actual neighbours.

## Contacts at the singleton column

Suppose there were two such rows. The three neighbourhoods have
union of size at least five by [Theorem 3.93q](39-leaf-triples.md),
so label them {1}, {2,3}, {4,5}. Each of the seven other rows,
called external, meets at most one member of each of the two pairs
by [Proposition 3.92(d,e)](13-pair-reduction.md). Indeed the nine
nonleaf rows have pairwise incomparable neighbourhoods. At least
one external row meets column 1, since reciprocal singletons
contradict [Proposition 3.83(a)](13-pair-reduction.md).

Encode external contacts among these five columns by the sum of
2^(j−1) over contacts j. A column is **closed** when all its
neighbours have been listed, so its sum equation can be used.
The matrix tests below refer to the certificates at the end.

Suppose two or more external rows meet column 1. Take any two.
Up to interchanging the pairs, swapping within them and
exchanging rows, all their possibilities are

    (1,1) (1,3) (1,11) (3,3) (3,5) (3,9)
    (3,11) (3,13) (11,11) (11,13) (11,21).

Nine pairs are excluded outright. The exceptions (3,9) and
(3,13) are excluded if column 1 is closed. Thus at least three
external rows meet column 1, every two fitting an exception.
After deleting column 1 their contacts are nonempty, disjoint,
and at most one row has two contacts. Two rows with one contact
must use different original pairs, so among any three there
are exactly two such rows. This gives (3,9,21), excluded without
closing any column.

## Closing another column

It remains to consider a unique external row meeting column 1.
Its code y can be taken to be 1, 3 or 11. If a further external
row meets column 2, its code z must be 2, 10 or 18. For y=1 or 3,
codes 10 and 18 are equivalent by swapping 4 and 5. All seven
possibilities for (y,z) are excluded with column 1 closed. Hence
column 2 is closed already with just y listed. The three tests
with y alone and both columns closed give a contradiction.

## Certificates

Use the [forest Gram matrix and target D](37-forest.md) on the
m displayed rows and five columns. Keep the sum equations only
for the original three rows and any closed columns specified
above. External rows may also meet unlisted columns, so leave
the inner product of their B-projections free for every pair
of external rows, even if their listed contacts are disjoint.

The [integer data](../search/degree30/leaf_pair.json) give 22
positive definite matrices M of orders 28 to 34. In each test
tr(MG) equals a positive multiple of D modulo these equations.
This contradicts D≤0 since G is nonzero positive semidefinite. ∎

Run the [checker](../search/degree30/verify_leaf_pair.py) from
the repository root to verify the coefficient identities and
leading principal minors.

    python -S search/degree30/verify_leaf_pair.py
