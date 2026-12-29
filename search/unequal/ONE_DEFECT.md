# A four-regular pair needs at least two exceptional codegrees per side

Assume the [four-regular setting](FOUR_REGULAR.md) with arbitrary
probabilities, third context size and dimension, over either field.
Call an unordered pair of rows exceptional if they have zero or three
common neighbors. By [the first bound](REGULAR_DEFECT.md) the number
of exceptional pairs on the two sides is the same and positive.

**Result.** This common number is at least two.

## Local degree patterns

Suppose there is one exceptional pair per side. Take the side for
which the sum of the nine smallest diagonal entries of $(M+2I)^{-1}$
is smaller, allowing ties. By [the inverse bound](../../exclusions/14-pair-reflection.md#exact-rational-test)
this sum is at most $9/4$. Form $G=HH^T-3I-J$ as before. We have
$$
\det(3I+J+G)\text{ a square},\qquad
\text{sum of nine smallest diagonals of }(5I+G)^{-1}\le99/48
$$
since $(M+2I)^{-1}=(5I+G)^{-1}+J/48$. Both inverses are positive
definite for any genuine instance.

Label the exceptional pair $0,1$, and put $s=G_{01}\in\{-1,2\}$.
The other off-diagonal entries are binary. Each of the two special
rows has $3-s$ unit entries. Let $r$ be the number of common ones.
When $s=-1$ we cannot have $r=4$. Indeed the corresponding four
rows would each see two of the four neighbors of 0 and two of the
four neighbors of 1 in $H$. The other four would see one in each
list, so the two outside columns would be identical.

Order the eight remaining vertices by their contacts with $0,1$ in
$G$, taking both, just 0, just 1 and neither. The group sizes are
$r,n,n,8-r-2n$ with $n=3-s-r$. The ordinary graph induced by the
eight vertices has prescribed degrees $1,2,2,3$ on those groups.
Process them in order, assigning as many later neighbors as still
needed. Among later vertices with identical contacts to all earlier
vertices, including $0,1$, take an initial segment. This loses no
possibility by permuting those interchangeable vertices before
assigning the next row. It can leave redundant labelings.

The [integer checks](one_defect.py) give the following local counts.

| $s$ | $r$ | Degree patterns | Passing the two arithmetic tests |
|---:|---:|---:|---:|
| $-1$ | 0 | 76 | 1 |
| $-1$ | 1 | 212 | 9 |
| $-1$ | 2 | 238 | 0 |
| $-1$ | 3 | 97 | 0 |
| 2 | 0 | 30 | 2 |
| 2 | 1 | 4 | 0 |

Explicit permutations give one representative per surviving
$(s,|\det H|)$, namely $(-1,144),(-1,104),(-1,112),(2,112)$.

## The columns are forced

Put $L=3I+J+G$. The incidence columns must be orthonormal in the
$L^{-1}$ inner product. For any column $b$ with four incident rows
$U$, its weight satisfies
$$
\sum_{i<j\in U}G_{ij}=\sum_{c\ne b}\binom{|U\cap N(c)|}{2}
=3+d_b.
$$
The first equality counts the other columns on each pair of rows.
The second follows from the sum of the nine intersection sizes being
twelve, since $\binom h2=h-1+1_{h\in\{0,3\}}$ for $0\le h\le3$.
Thus eight columns have weight three and two have weight four.

Test individual four-subsets for unit norm and weight three or four.
At determinant magnitude 104 exactly ten pass. At 112 in each case
fourteen pass, and the graph joining orthogonal choices is two
complete graphs of size ten sharing six vertices. They are exchanged
by a single transposition preserving $G$. These facts are checked
by cofactors.

At 144 the unit edges of $G$ are two disjoint wheels with centers
$0,1$ and rims $U,V$ of size four. The only possible columns of
weight four are $U,V$. Write $X,Y$ for the four columns each
incident with 0 and 1 respectively. They are disjoint, hence account
for the remaining eight columns. Each column in $X$ contains two
adjacent $U$ rows and one $V$ row. Indeed zero or one $U$ row would
give weight at most two, and three would give weight five. Likewise
each column in $Y$ contains two adjacent $V$ rows and one $U$ row.

Number the $U$ rows cyclically. Each rim edge occurs together in
exactly one further column besides $U$, necessarily in $X$. Thus
$X_i$ contains $U_i,U_{i+1}$ and some $V$ row, which we label $V_i$.
The four $V_i$ are distinct since each meets 0 in precisely one
column. Likewise each $U_i$ occurs in one $Y$ column. Its $V$
partners there must be $V_{i+1},V_{i+2}$, since $U_i$ already shares
an $X$ column with $V_{i-1},V_i$ and shares exactly one column with
each $V$ row. All indices are taken modulo four.

For each of the four forced supports the [integer dual](one_defect.json)
on [zero rectangles](../../exclusions/27-thirty-one-edges.md) gives
a strict contradiction, treating columns as rows by transposition.
Run `python3 -B -S one_defect.py` with ordinary assertions to check
the arithmetic, relabelings, column tests and four duals.
