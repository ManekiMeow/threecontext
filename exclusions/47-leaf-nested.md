# A singleton with at least five neighbours in reverse

**Theorem 3.93y (integer certificates).** In a positive ten-event
context C let x see just the column b in B. If b sees at least
five rows in C, each of its neighbours other than x sees at least
**four** B-columns. This holds in the actual support or a
triangle-free extension, over ℝ or ℂ in any dimension. The other
contexts may have arbitrary size.

In particular, writing k for the number of neighbours of b in C,
the C–B graph then has at least 1 + 4(k−1) + 3(10−k) = 27+k
edges, hence at least 32. Here the remaining rows have degree
at least three by [Theorem 3.93w](45-leaf-edge.md).

## The three columns

By the same theorem it suffices to exclude a row y seeing exactly
three columns including b. Label the neighbourhoods of x and y
respectively {1} and {1,2,3}. No other row can see all three.
Indeed x is an actual leaf by positivity, so all pairs of rows
other than x are good by [Proposition 3.92(d,e)](13-pair-reduction.md).
Their ordered paths survive every triangle-free extension and
force incomparable neighbourhoods there as well.

Call the other eight rows external. Encode their contacts by
the sum of 2^(j−1) over contacts j among the three columns.
External rows meeting column 1 have code 1, 3 or 5. There are
at least three of them.

* Up to swapping columns 2 and 3, the triples (1,3,3), (1,3,5),
  (3,3,3), (3,3,5) are excluded directly. Hence at most one
  external row meeting 1 also meets 2 or 3. Four such external
  neighbours of 1 would give (1,1,1,1) or (1,1,1,3), also
  excluded directly.
* Display the resulting triple (1,1,1) or (1,1,3) and close
  column 1, using its sum equation. A further row of code 6 is
  excluded in both cases.
* The remaining rows have codes 0, 2 or 4. Display all of code
  2 up to a cap of two and likewise for code 4. Close column 2
  if fewer than two rows of code 2 were displayed, and likewise
  for column 3 and code 4. This yields nine tests for (1,1,3)
  and six for (1,1,1) by symmetry. All give contradictions.

## Certificates

Use the [forest Gram matrix G and target D](37-forest.md) on the
m displayed rows and the three columns. Use the row equations
for x and y and the indicated closed column equations. As in
[the preceding singleton proof](45-leaf-edge.md), the inner
product of the B-projections of two external rows is unrestricted.

There is one extra zero. Whenever a row i other than x meets
column 1, set [P_i,T_x]=0 in both G and D. Indeed T_x=Π_B f_x
is a scalar multiple of the vector of column 1, and P_i=Π_A f_i
is orthogonal to that vector by triangle freedom.

The [integer data](../search/degree30/leaf_nested.json) give 23
positive definite matrices M of orders 25 to 37. In each test
tr(MG) equals a positive multiple of D modulo these equations.
Since G is nonzero positive semidefinite and D≤0, this is
impossible. ∎

Run the [checker](../search/degree30/verify_leaf_nested.py)
from the repository root to verify the coefficient identities
and leading principal minors.

    python -S search/degree30/verify_leaf_nested.py
