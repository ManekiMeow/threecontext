# Charging a degree-two event and its neighbors together

**Local theorem.** Fix any positive three-context GHZ realization, in
any dimension over either field. Take any $1\le m\le 8$ events of $C$ having
degree at most two toward $A$. Let $S$ be their union of neighbors in
$A$ and put $\delta_i=1-9p_i$. If their two-neighbor lists form a
pseudoforest on $S$ after repeated edges are merged, then
$$
\sum_{c\text{ selected}}\delta_c+\sum_{a\in S}\delta_a>3m/8.
$$
Here a pseudoforest means every connected component contains at most one
cycle. Only the cases of at most eight selected events are needed below.
The estimate counts every endpoint just once, independently of its
degree. There is no uniformity, minimality or dimension assumption.

**Application.** For $|C|=11, |A|=10$ in any triangle-free extension,
at most **seven** events of $C$ see at most two events of $A$.
Indeed any selection of eight satisfies the pseudoforest condition.
Each subset of three through eight selected events has at least as
many neighbors as events by [shifted Hall](SHIFTED_HALL.md). In a
simple graph a component with more edges than vertices would violate
this. But the total deficit of the two contexts is only $2+1=3$.
In addition, the graph of all degree-two lists cannot contain a tree
of seven edges. The third context's size is arbitrary.

## Deficits on small trees

For a simple graph $H$ of two-neighbor lists, one event per edge, sum
the deficits of its edges and vertices. Call this its cost. A rooted
cost omits the deficit of one designated vertex. The following are
strict lower bounds, with decimals denoting exact rationals.

| Shape | Cost | Rooted cost for any root |
| --- | ---: | ---: |
| Single edge | .378 | .248 |
| Two-edge path | .822 | .6455 |
| Three-edge path | 1.323 | 1.173 |
| Three-edge star | 1.350 | 1.177 |
| Four-edge path | 1.830 | |
| Four-edge star | 1.969 | |
| Four-edge tree of maximum degree three | 1.899 | |
| Triangle | 1.370 | |
| Four-cycle | 1.940 | |

Use the [small-neighborhood Gram matrix](ROWCAPS.md) for all marked
vertices and edges of the given shape. It leaves the other events
grouped by nonempty contact masks, allowing arbitrary group sizes.
Use $9p_i\le1$ at every marked vertex. If the bound is $b/10000$
and $t$ deficits are charged, contradict it by imposing
$$
90000\left(\sum_{\text{edges}} p_c+
\sum_{\text{charged vertices}}p_a\right)\ge10000t-b.
$$
The [checker](low_cost.py) verifies the [16 certificates](low_cost.json.gz)
including all root positions up to symmetry. Use
`python3 -B -S low_cost.py`. The optional
`python3 -B low_cost.py --generate` rebuilds and checks the data.
The integer residual check is decisive regardless of the optimizer's
reported status.

## Trees and cycles

First discard the singleton lists. Each costs at least $1-9/25=16/25$
from the event alone by the leaf bound. Merge any repeated pair of
neighbors by adding its orthogonal event vectors and taking the union
of the opposite lists. This preserves triangle freedom. Each removed
copy adds exactly one unit of deficit when unmerged. It remains to
treat the components of a simple graph. Deficits are nonnegative, so
unused vertices can be ignored.

When two trees meet only at a vertex, add their full and rooted costs,
omitting the shared vertex in the second. For a tree with five to
seven edges there is a split of this kind with one part of three or
four edges, except that a five-edge tree uses parts of sizes two and
three. To see the split for five to seven edges, take a centroid
vertex, so each branch including its attachment edge has size at most
half the number of vertices. Such a vertex exists by walking toward
a component containing more than half the vertices until none remains.
For five edges take a branch of size three or combine branches into
two and three. For six edges take a branch of three or split into two
and four. For seven take any branch of size three or four, or combine
branches of sizes one and two to reach three or four.

This gives the following strict lower bounds for the full cost.
$$
\begin{array}{c|c|c}
\text{edges}&\text{split}&\text{bound}\\ \hline
5 & 3+2&1.323+.6455=1.9685\\
6 & 3+3\text{ or }4+2&
\min(1.323+1.173,1.830+.6455)=2.4755\\
7 & 4+3&1.830+1.173=3.003
\end{array}
$$
In particular each cost exceeds $3/8$ per edge. An eight-edge tree
already contains a seven-edge tree.

For a pure cycle of length at least four, orient the cycle and add
the rooted costs of the three-edge paths starting at each vertex,
omitting the starting vertex. Each edge and each vertex occurs three
times, giving a cost above $1.173/3$ per edge. A triangle is covered
directly.

In a component with one cycle and at least one branch, remove a cycle
edge to get a spanning tree. The removed event by itself contributes
more than $8/53>.1509$ by [the simplex bound](SIMPLEX.md).
For five, seven and eight edges in the component, the respective
spanning tree bounds $1.830,2.4755,3.003$ plus $.1509$ exceed $3/8$
per edge. For four edges the component is a triangle and one pendant
edge, of cost above $1.370+.248$. For six edges remove a cycle edge
avoiding a fixed branching vertex on the cycle. The remaining five-edge
tree has a vertex of degree at least three. Keep three of its incident
edges and extend them to a connected four-edge subtree. Its cost
exceeds $1.899$, and the fifth tree edge adds more than $.248$. With
the cycle edge this exceeds $2.25$. This proves the claimed bound.
