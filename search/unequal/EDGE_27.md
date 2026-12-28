# At least 27 edges between a ten and an eleven

**Theorem.** In any positive three-context GHZ realization with
$|A|=10, |C|=11$, there are at least 27 edges between $A,C$. The
third size is arbitrary. This holds in any dimension over either
field and for every triangle-free extension.

The [four-low theorem](FIVEANY.md) gives at least 26 edges. At
equality every event of $A$ has degree at most three toward $C$.
Indeed, with no singleton at most four have degree two. With a
singleton at most two others have degree two by the simplex bound
and the unit deficit. In either case all other degrees must equal
three. Write $d_a$ for each degree and note
$$
\sum_{a\in A}(3-d_a)=4.
$$

Suppose there are 26 edges. Let $\ell,m$ count the events of $C$ with
one and two neighbors in $A$, respectively. Then $2\ell+m\ge7$. By
[the six-low theorem](SIX_LOW.md), $\ell+m\le6$, hence $\ell\ge1$
and $m\le5$. Two identical neighbor lists in $C$ would allow a
merger, adding the orthogonal weighted event vectors and taking the
union of the opposite lists. This would give fewer than 26 edges
from $A$ to its new target, contradicting the four-low theorem.

Draw each degree-two list as a simple edge between its endpoints in
$A$ and place each degree-one list as a mark at its unique vertex.
Include isolated vertices. Each connected component has at most
one cycle by [shifted Hall](SHIFTED_HALL.md), since no component of
three through five edges can have fewer vertices than edges.

For a component let $l,e$ count its marks and edges, respectively,
and put $d=\sum(3-d_a)$ over its vertices. Its cost sums $1-9p_i$ over
those vertices and the $C$ events represented by marks and edges.
We prove the component inequality
$$
\mathrm{cost}\ \ge\ \tfrac78 l+\tfrac38 e+\tfrac1{16} d, \tag{1}
$$
strictly when $l+e>0$. This suffices, since the total budget is three
whereas the summed bounds give
$$
3>\tfrac18(7\ell+3m+2)
=\tfrac18(3(2\ell+m)+\ell+2)\ge3 .
$$

## Component bounds

Use the [cost test](LOW_COST.md) with one further observation.
At each vertex $a$ the combined mass of the outside $C$ masks
containing it is at most
$$
(D_a-\text{number of incident marks and edges})/9
$$
whenever $d_a\le D_a$. Use $D_a=3$ unless specified. Each mark is
a separate distinguished row whose complete mask has one bit.
All decimal bounds below are exact.

**No marks.** For an isolated vertex use the probability cap for
degree three, the simplex bound for degree two, and the leaf bound for
degree one. For one or two edges and $d\ge1$, test (1) directly.
Assign each $D_a=d_a$ between its component degree and three, keeping
$1\le d\le4$. Order the two end degrees increasingly. For $d=0$ the
[earlier bounds](LOW_COST.md) already suffice. For three edges those
same bounds suffice for $d\le3$. If $d=4$, a triangle is impossible
and some vertex of a three-edge tree has $d_a\le2$. Setting its
$D_a=2$ gives strict cost above $1.375$, whether the vertex is a
leaf of the star, or an end or interior vertex of the path. For
a four-edge tree use the earlier bound $1.830$. Use
[the stronger bounds](SIX_LOW.md) for five edges and for four-edge
components containing a cycle. In particular every
five-edge component exceeds $2.25$, sufficient even for $d=4$.

**One mark.** With no edges the cost exceeds $.90$, or $1$ when
$d_a\le2$ by setting $D_a=2$. With one through four edges the strict
lower bounds are
$$
\begin{array}{c|rrrr}
e&1&2&3&4\\ \hline
\mathrm{cost}&1.44&1.875&2.39&2.87 .
\end{array}
$$
For one edge $d\le3$, and for all others $d\le4$, proving (1).
The tests put the mark at each vertex of component degree at most
two up to symmetry. For three edges use a triangle, path or star.
For four use a triangle with a pendant edge, a square, a path or a
tree with arm lengths $2,1,1$. A four-edge star would need a vertex
of degree four. A five-edge component would contain a connected
four-edge subgraph through the mark. The remaining edge contributes
more than $8/53$ by the simplex bound, so the cost exceeds three
and this case cannot occur.

**More marks.** With two marks there is at least one edge. One edge
with a mark at each end costs more than $2.4$. A two-edge path
with two marks costs more than $2.75$, whether one mark is central
or both are at the ends. This proves (1) in these cases. A third
mark would already add at least $.64$ to the latter bound. For at
least three edges take three connected edges through a marked vertex.
The one-mark bound $2.39$ and another mark's $.64$ together exceed
three, again impossible. This proves (1) in every case.

Run `python3 -B -S edge_27.py` to verify [39 certificates](edge_27.json.gz).
The [checker](edge_27.py) uses the integer residual test with coordinate
bound one. The optional command `python3 -B edge_27.py --generate` rebuilds
and checks the data.
