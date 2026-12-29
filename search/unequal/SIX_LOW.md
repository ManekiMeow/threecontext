# At most six low events from an eleven to a ten

**Theorem.** In any positive three-context GHZ realization with
$|C|=11$, $|A|=10$, at most six events in $C$ have degree at most
two toward $A$. This holds in every triangle-free extension, over
either field, in any dimension, with arbitrary probabilities and
arbitrary third context size.

Assume seven such events have been selected. Their two-neighbor lists
form edges of a graph on $A$. Use the [endpoint cost bounds](LOW_COST.md)
throughout. The cost of a graph sums the deficits $\delta_i=1-9p_i$ of
its edges (events of $C$) and its vertices (events of $A$), counting
each endpoint once. The entire budget is three. Each component has
at most one cycle by [shifted Hall](SHIFTED_HALL.md). All decimals are
exact.

## Components of four through seven edges

The following additional bounds use the same local tests with no
assumptions on other events.

| Shape | Cost strictly above |
| --- | ---: |
| Triangle with one pendant edge | 1.90 |
| Five-edge path | 2.25 |
| Every other five-edge tree | 2.375 |
| Triangle with two pendant edges | 2.51 |
| Triangle with a two-edge path attached | 2.45 |
| Four-cycle with one pendant edge | 2.51 |
| Five-cycle | 2.45 |
| Five-cycle with one pendant edge | 2.76 |
| Six-cycle | 2.76 |
| Six-edge path | 2.63 |
| Seven-cycle | 3 |

For all but the last two rows apply the [small component test](LOW_COST.md)
directly. A nonpath five-edge tree is a star, a degree-four vertex with
one arm extended, two degree-three vertices joined by an edge, or a
degree-three vertex with arm lengths $2,2,1$ or $3,1,1$. For a triangle
with two pendant edges, allow equal or distinct attachment points.
These are the only shape distinctions used in the direct tests.

For the last two rows use only the Gram matrix for the path
$0,1,2,3,4,5$, with bits $2^j$ for vertex $j$. Denote the sums of
its edge and vertex probabilities by $q,w$.

* On a seven-cycle average these matrices over the seven choices of
  starting point. Each edge occurs five times and each vertex six times.
  The contrary cost bound gives
  $9(42q+35w)\ge330$ in the averaged matrix.
* On a six-edge path $0,1,\ldots,6$, average over the two orientations,
  using the first six vertices in each. The omitted vertex and edge
  have the same averaged probabilities as vertex $0$ and edge $01$.
  Thus cost at most $2.63$ gives
  $900(q+w+p_0+p_{01})\ge1037$. Impose equality under reflection
  $j\mapsto6-j$ of probabilities of internal vertices $1$ through $5$
  and the four edges joining them. On the same five vertices, mark
  every nonempty contact mask in $B$ and in $C$ outside the four
  internal edges. Its mass equals that of its reflection after averaging.
  Specifically for an even mask $k=2,4,\ldots,62$ the mass is the sum
  for masks $k,k+1$ of the original Gram test, plus $p_{01}$ in $C$
  when $k=2$. The original mask $32$ in $C$ includes the omitted
  edge $56$ and hence has averaged mass at least $p_{01}$.

Both averages preserve all linear conditions and positive
semidefiniteness. No symmetry of the realization is assumed.

Consequently every six-edge component costs more than $2.623$.
A nonpath tree can retain a vertex of degree at least three when pruned by
one leaf, giving $2.375+.248$. A component with a cycle and a leaf
gives at least $2.45+.248$ by the same step. The path and cycle
are covered directly.

Every seven-edge component exceeds the entire budget. For a tree
this was proved [earlier](LOW_COST.md). For a cycle with branches,
if a two-edge tree can be detached at one vertex, the cost is above
$2.45+.6455$. Such a detachment exists if a vertex off the cycle
has children, rooting the branches at the cycle. Take a deepest
vertex with children. Use two of its leaf children if possible,
otherwise its one leaf child and its own edge to its parent. Also
detach two leaves with the same parent on the cycle if present.
It remains to consider leaves at distinct cycle vertices. On a
four-cycle remove two leaves, giving $2.51+2(.248)>3$. On a
five- or six-cycle remove one, giving $2.76+.248>3$. A triangle
cannot carry four leaves at distinct vertices.

## Two remaining arrangements of seven edges

Repeated pairs are impossible. Merging one duplicate leaves six low
events of cost above $6(3/8)$, plus one unit when unmerged. Two
singletons would already cost at least $2(.64)$ besides the cost
above $5(3/8)$ for five other events.

One singleton would leave six edges with at most $2.36$ available.
For any component of at least two edges the cost exceeds $.378$
per edge by at least $.066$ in total, and by at least $.18$ for
three or more. Hence at most one two-edge component and no larger
component could occur, requiring at least eleven vertices.

Thus there are seven distinct edges. A six-edge component and one
edge cost more than $2.623+.378>3$. A five-edge component and two other edges cost more than
$2.25+.756>3$. For a four-edge component, three separate single edges require
the component to contain a cycle, giving $1.90+3(.378)>3$. Otherwise
the other three edges cost more than $.822+.378$, so even a tree
would give $1.830+.822+.378>3$.

There must be a three-edge component since pairs and single edges
alone need at least eleven vertices. Two three-edge components cost
above $2(1.323)$ besides the final edge, too much. With two more
two-edge components a triangle is impossible since $1.370+2(.822)>3$.
With one more two-edge component and two single edges the three-edge
component must be a triangle to fit on ten vertices. With four
single edges even a triangle needs eleven vertices. This leaves

1. a three-edge tree and two two-edge paths,
2. a triangle, one two-edge path and two disjoint single edges.

Both arrangements use all ten vertices.

## The four remaining rows

In either arrangement the selected rows outside any given
component have no neighbors on its vertices. Thus the nonempty
$C$ masks of that component outside its edges have total probability
at most $4/9$. This extra inequality in the small component test
raises the isolated-edge cost to above $.381$. If a vertex of
degree $t$ in the component has total degree at most two toward $C$,
also impose that the sum of those mask masses containing it is at
most $(2-t)/9$. The resulting strict bounds are

| Component with such a vertex | Cost above |
| --- | ---: |
| Single edge | .44 |
| Two-edge path | .88 |
| Three-edge path or star | 1.39 |
| Triangle | 1.43 |

Use either vertex position on a path up to reversal and only a leaf
on the star. In the first arrangement the basic costs total more than
$1.323+2(.822)=2.967$. In the second they total more than
$1.370+.822+2(.381)=2.954$. In either case substituting even one
of the strengthened bounds exceeds three. Thus every event of $A$
has at least three neighbors in $C$.

The four remaining rows of $C$ have combined deficit below $.046$.
For each such row let $u$ be its neighbor mass in $A$. Since each
vertex of component degree $t$ must appear at least $3-t$ times,
$$
\sum u\ge \sum_{a\in A}(3-t_a)p_a
 = 2-\sum_{a\in A}(t_a-1)p_a
 \ge 2-4/9=14/9.
$$
Here $\sum_a t_a=14$ and every vertex is used. The sector bound,
minimized over the other neighbor mass, gives
$$
p\le\frac{u(1-u)}{1+3u},
\qquad \delta\ge f(u)=\frac{(1-3u)^2}{1+3u}.
$$
This function is convex and increasing above $1/3$. The deficit of
the four rows is therefore at least $4 f(7/18)=2/39>.046$, a contradiction.

## Checking

Run `python3 -B -S low_cost.py` and `python3 -B -S six_low.py`. The latter
[checker](six_low.py) verifies the [24 additional integer certificates](six_low.json.gz)
by the same residual method with every Gram variable bounded by one.
The optional command `python3 -B six_low.py --generate` rebuilds and
checks the data.
