# A four-regular pair must have a codegree outside one and two

**Result.** In the [four-regular setting](FOUR_REGULAR.md), on **each**
side there are two rows with zero or three common neighbors. More
precisely, the number of unordered pairs with zero or three common
neighbors is positive and is the same on the two sides. The third
context size, probabilities and dimension are arbitrary. Both fields
are allowed.

Write $H$ for the incidence matrix and $G,G'$ for the two matrices
$HH^T-3I-J,H^TH-3I-J$. They have the same eigenvalues by restricting
to the constants and their orthogonal complements. Since
$(G^2)_{ii}=3+2d_i$, the square traces give the asserted equality.
Assume for contradiction that there are no such pairs. Then both
matrices are simple cubic adjacency matrices and
[the signed triangle obstruction](FOUR_REGULAR.md) forces a triangle
in each. Also $\det(3I+J+G)=(\det H)^2$ must be a square, the same
for $G'$.

For any column of $H$, its four rows must induce exactly three edges
of $G$. Indeed each of the three other columns meeting it twice
contributes one such edge. They are distinct since codegree three is
forbidden, and every induced edge arises in this way.

## The neighborhood of a triangle

Fix a triangle $012$ in $G$. Each vertex has one more incident edge.
We describe eighteen small determinants by looking at the endpoints
of these three edges. The cases need not be inequivalent. They concern
only the repeated-pair graph on one side.

**Three distinct endpoints.** Call the endpoints $3,4,5$ in order and
the other four vertices $6,7,8,9$. After removing the triangle, the
three endpoints have degree two, and the four others have degree three.
Write $l$ for the number of edges within the three endpoints. Among the
four other vertices the missing graph has $3-l$ edges. Its degrees give
the numbers of contacts needed with the endpoints.

* For $l=0$ each endpoint attaches to a pair of the four others.
  If the missing graph is a star or triangle the three pairs are
  determined up to relabeling by their degrees. For a path $6789$,
  either $69$ is a pair and $78$ occurs twice, or $6,9$ attach to
  different internal vertices and $78$ is the third pair. The latter
  gives two choices. This gives five cases.
* For $l=1$ the isolated endpoint attaches to a pair. In the missing
  graph of two adjacent edges this pair consists of the two leaves or
  the center and a leaf. In a matching the pair meets one or both edges.
  The two single attachments are determined up to exchange. This gives
  four cases.
* For each of $l=2,3$ the missing graph has at most one edge and the
  attachments are unique up to relabeling.

**Two endpoints coincide.** The triangle extends to a diamond
($K_4$ missing one edge). Its two tips each need one more neighbor.
If they use the same neighbor, it has degree one in the remaining
six-vertex graph. Deleting it leaves five vertices with degrees
$2,3,3,3,3$. The complementary degrees $2,1,1,1,1$ determine that
graph. Otherwise two vertices of the remaining six have degree two
and four have degree three. If the two are adjacent there is just
one missing edge among the four and the attachments are forced.
Otherwise there are two missing edges. Adjacent missing edges force
both attachments to the center and one to each leaf. For disjoint
missing edges their endpoints are paired either along those edges
or across them. This gives five cases.

**All endpoints coincide.** A $K_4$ remains separate from a cubic graph
on six vertices. Its complement on those six vertices is a six-cycle or
two triangles, giving two cases.

## Three square determinants

[The integer calculation](regular_defect.py) gives only three squares.
The same reasoning applies to $G'$.

* **Zero.** This case is $K_4$ together with $K_{3,3}$. A column's four
  rows must induce three edges, so exactly zero or three lie in the
  $K_4$. There would be a multiple of three incidences into those four
  rows, whereas there are sixteen.
* **$104^2$.** This is the $l=0$ case with a missing triangle. Write
  $M=3I+G-J/2$ as in the reflection argument. The nine smallest diagonal
  entries of $(M+2I)^{-1}=(5I+G)^{-1}+J/48$ sum to
  $1113/494>9/4$, by integer minors. The same holds on the other
  side, contradicting [the inverse bound](../../exclusions/14-pair-reflection.md#exact-rational-test).
* **$152^2$.** This is the $l=0$ case with missing path $6789$ and
  attachments $68,79,78$ for $3,4,5$ respectively. Here the incidence
  columns are forced up to relabeling.

## The forced columns

In the last case let $L=3I+J+G=HH^T$. Then $H^TL^{-1}H=I$.
For a four-subset $u$ identify it with its indicator. Of the
$\binom{10}4$ individual subsets, exactly nineteen induce three
edges and have $u^TL^{-1}u=1$. The pairs satisfying $u^TL^{-1}v=0$
form two complete graphs of size ten meeting at just one vertex.
One complete graph is
```
0126 0138 0235 0479 1249 1457 2578 3468 3679 5689
```
and the other is its image by $(01)(34)(69)(78)$. These statements
are checked by cofactors. Any ten mutually orthogonal choices must
therefore be this displayed set or an equivalent relabeling.

Apply [the zero-rectangle dual](../../exclusions/27-thirty-one-edges.md)
to this one forced matrix, treating the displayed columns as rows
by transposition. The [integer dual](regular_defect.json) has zero
diagonal, value $-20$ at incidences, and positive definite restrictions
on the separate zero-sum subspace and on the equal-sum subspace of
every maximal zero rectangle. This contradicts realizability.

Run `python3 -B -S regular_defect.py` with ordinary assertions to check
the determinants, inverse diagonal sum, column identities and dual
with integer arithmetic. The dual was proposed by
`reflected_31.propose(columns())`.
