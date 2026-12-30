# Orthogonal rank of four-cover graphs

We use $G$ for prescribed orthogonality and $H=\overline G$ for allowed
nonorthogonality. Each of four disjoint covers is a $d$-clique of $G$.
Write $\xi(G)$ for the least dimension $D$ of a representation by complex
unit vectors that are orthogonal on every edge of $G$. Nonadjacent labels
may coincide or be orthogonal. The corresponding real rank is $\xi_\mathbb R(G)$.

**Why the rank matters.** We always have $D\ge d$. Equality makes *every*
$d$-clique an orthonormal basis. If the prescribed graph has no independent
transversal meeting all these cliques, any representation with $D=d$ gives
a KS set. Indeed a colouring on the resulting rays would pull back to one
on the labels. This handles both the absence of transversals (Route A) and
the existence of a missed basis for each transversal (Route B). Conversely,
the full orthogonality graph of a four-cover KS set would attain $D=d$.
Thus a universal strict inequality for these uncolourable graphs would settle
the question. This note proves strict inequalities for particular families.

## A trace bound for both routes

Allow each vertex $v$ a rank-$r$ orthogonal projection $P_v$ in dimension $D$,
with $P_vP_u=0$ on $G$-edges. Equivalently replace each vertex of $H$ by
$r$ independent clones, with all possible edges between groups originally
adjacent in $H$. Choosing orthonormal bases for the projected subspaces proves
the equivalence in one direction. Taking spans proves the other. The
infimum of $D/r$ over such representations is the projective rank.

For nonnegative weights $w_v$ of positive sum, put
$x_{uv}=\operatorname{tr}(P_uP_v)/r$. By trace Cauchy–Schwarz on
$\sum_v w_v P_v$,

$$
\frac{D}{r}\ \ge\frac{(\sum_v w_v)^2}
{\sum_v w_v^2+2\sum_{uv\in E(H)} w_u w_v x_{uv}}.
$$

Here edges are unordered. For every $v$ and every independent set $C$
of $H[N_H(v)]$, we have $\sum_{u\in C}x_{vu}\le1$, since the projections
on $C$ sum to a projection. Maximizing the denominator subject to these
linear inequalities and nonnegativity gives a lower bound computable by LP.

For example, if every $H$-neighbourhood is perfect, the projective rank is
$\chi_f(G)$. Take optimal dual fractional colouring weights $w$ of $G$.
They sum to $\chi_f(G)$ and have sum at most one on every clique of $H$.
On a perfect neighbourhood the vector $(x_{vu})_u$ is a convex combination
of incidence vectors of cliques of the neighbourhood, by the stable-set
polytope theorem on its complement. For each such clique $C$, the set
$C\cup\{v\}$ is a clique of $H$. Thus $\sum_{u\in N_H(v)} w_u x_{vu}\le1-w_v$.
The denominator is at most $\sum_v w_v$. Conversely an integral multiple
of a rational fractional colouring gives subspaces spanned by disjoint
coordinate sets on adjacent vertices, attaining that ratio.

For any four-cover graph as above with no colouring, $\chi_f(G)>d$.
Otherwise a fractional colouring of total weight $d$ covers each vertex of
every $d$-clique to weight at least one. Each positive-weight independent set
must therefore meet every such clique, providing a colouring. This argument
alone does not turn $\chi_f(G)>d$ into a rank gap for arbitrary neighbourhoods.

## Route A examples

Let $H$ be the Shrikhande graph on $\mathbb Z_4^2$ of
[§5.9](../RESULTS.md#59-route-a-exact-rejection-of-combinatorial-candidates-dimensions-19-and-20).
Each neighbourhood is a six-cycle and has two independent colour classes.
Taking $w=1$ gives $D/r\ge16^2/(16+32)=16/3$. In fact, for every
$r\ge1$ the minimum real and complex dimensions of the cloned graph are

$$
D_{\min}=\lceil16r/3\rceil .
$$

For three copies, use all sixteen translates of the triangle
$\{00,01,11\}$. Every vertex occurs three times. For one or two copies
use the respective lines below, with one coordinate per group separated
by a vertical bar. Each group is a clique of $H$.

```text
00 01 11 | 02 03 13 | 10 20 21 | 12 22 23 | 30 31 | 32 33
00 01 11 | 00 01 11 | 02 03 13 | 02 12 13 | 03 10 | 10 20 21 | 12 22 23 | 20 30 31 | 21 31 32 | 22 32 33 | 23 30 33
```

Combining these constructions proves the upper bound. In particular
the original graph needs dimension 6, and the fivefold example with
four covers of size 20 needs dimension 27.

## Route B examples

For the two [graphs of §5.4](../RESULTS.md#route-b-graphs-with-every-transversal-blocked),
each underlying graph has 32 groups. The second uses two clones per group.
Here are exact bounds from the sum of squared norms below.

| Cover size | Clones $r$ | Lower bound on $D/r$ | $\xi(G)=\xi_\mathbb R(G)$ for the graph with these clones |
|---|---|---|---|
| 8 | 1 | $1135241263877/125000000000$ | 10 |
| 16 | 2 | $1111194945257/125000000000$ | 18 |

For the lower bounds, work over the reals in matrix space with inner product
$\operatorname{Re}\operatorname{tr}(A^*B)/r$, allowing complex matrices.
Use the global list $I,(P_v)_v$ and one local list
$P_v,(P_uP_v)_{u\in N_H(v)}$ for each root $v$. Each certificate row is
an integer linear combination of one list. Its squared norm is nonnegative.
By cyclicity, idempotence and reversal of real traces, the sum of the squares
can be written as

$$
L D/r + C + \sum_K c_K t_K,
$$

where $K$ ranges over edges and triangles of $H$. Here $t_K$ is the real
trace divided by $r$ of the corresponding projector product. The three
roots of a triangle give the same variable. We have $|t_K|\le1$ because
each product has rank at most $r$ and operator norm at most one.

| Cover size | $L$ | $C$ | $\sum_K |c_K|$ |
|---|---|---|---|
| 8 | $10^{12}$ | $-9082496761466$ | $566650450$ |
| 16 | $10^{12}$ | $-8889770607808$ | $211045752$ |

Consequently $D/r\ge(-C-\sum_K |c_K|)/L$ for **any** common rank $r$ on
the underlying graph. The integral colourings from §5.4 give the matching
integer upper bounds for the stated copies by using one coordinate per
colour and clone index. These upper bounds allow extra zeros and coincident
rays across groups. They give no faithful or distinct-ray realization.

Run `python ks/route_b_examples.py` and `python ks/route_b_rank.py`
from the repository root with standard Python and assertions enabled.
The second script checks the integer coefficients and the colourings.
The optional `ks/route_b_rank_search.py` reconstructs the tests from
a semidefinite program. It is not needed for verification.
