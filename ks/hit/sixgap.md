# A dimension gap from the number of row memberships

**Theorem.** Consider any list of $d$-cliques in a graph prescribing
orthogonalities on four disjoint covers of size $d$. Suppose no
transversal avoiding prescribed edges hits the list. For rank-$r$
projections in dimension $D$ respecting the graph, put $s=D-dr$.

* If $d\le10$ and **every vertex occurs at most twice** in the list,
  then $s/r>1/3000$, regardless of list length.
* If $d\le7$ and **at most six rows** are needed, then $s/r>1/750$,
  with arbitrary membership counts. The same gap holds at $d\le7$
  for lists with at most two memberships per vertex.

As in [the five-row bound](fivegap.md), one may use any generating list
modulo rows already hit by every transversal. In particular at $d=10$
a six-row obstruction at $D=dr$ must have a vertex in exactly three
rows, even at arbitrary rank. The [full-row bound](hidden.md)
excludes a vertex in four or more.

## Reductions

Assume to the contrary $s/r\le1/3000$, or $s/r\le1/750$ if $d\le7$.
Up to five rows use the [five-row bound](fivegap.md).
At six rows, a vertex in at least three rows leaves at most three
more to hit, impossible by [the three-row test](hidden.md) at
$d\le7$. Thus it suffices to treat six or more rows with at most
two memberships per vertex. Call the sets of vertices with zero,
one and two memberships $O,L,M$, and also write these letters for
their projection sums.

Counting gives at most eight rows. At eight every vertex belongs
to two rows, so any transversal hits them all. A transversal exists
by the [two-row bound](hidden.md) applied to two cover rows at a
vertex of a different cover.

At seven rows there is a singleton. Indeed, otherwise subtraction
of the resolutions gives
$$
 O=\tfrac12 I-E_C+\tfrac12 E_R,
$$
where $E_C,E_R$ sum the unused projections over covers and rows.
There must be an omitted vertex by counting. Trace against its
projection to get $r\le r/2+7s/2$, impossible.

At six rows with $O$ empty, use test **six124** of the
[six-row argument](six.md). To justify this even with unused
dimensions, fix a doubly used vertex and take $W$ on the intersection
of its range with the spans of the three remaining covers and
four missing rows. This has rank $q\ge r-7s$. The counting identity
is now $M=2I+E_C-E_R$, so $MW=2W$. Grouping the vertices in
contact with $W$ yields the very same equations as in that test,
including the expansion in each cover. Every transversal through
two doubly used vertices would hit all six rows. The
[reflection argument](hidden.md) gives the same cap on each group.
With traces divided by $q$ the certificate requires
$D/q>62/5$, contradicted by $D/q\le(10+1/750)/(1-7/750)$.

## A nearly complete expansion using only double vertices

There remain two cases. At six rows fix an omitted vertex $x$.
At seven fix a singly used vertex $x$. Put $P=P_x$.
For any five of the rows, let $Q$ sum the projections of vertices
omitted by those five. The [cubic estimate](fivegap.md) gives
$$
 \operatorname{tr}(Q^2-Q)\le49s/2 .
$$
It applies without any assumption about transversals through those
five rows. At six rows delete one row in all six ways. At seven
delete the row of $x$ and one other row in all six ways.
In each case $x$ is omitted, and every other member of $O\cup L$
is omitted at least once. Each pair is counted in both orders.
Consequently
$$
 \sum_{y\in(O\cup L)\setminus\{x\}}\operatorname{tr}(PP_y)
 \le6\cdot49s/4 .
$$
In each of the three other covers take only the double vertices
in contact with $P$. Denote their sum projections by $R_i$, and
put $e_i=\operatorname{tr}P(I-R_i)$, $e=\sum_i e_i$. Accounting
for the unused projections in these covers yields
$$
 e\le 3s+6\cdot49s/4=153s/2 .                              \tag{1}
$$

The retained double vertices have no contact triangle, since such
a triangle would give a transversal through $x$ hitting all rows.
If there are $n$ retained vertices, set $Z=\sum_i R_i$,
$u=\operatorname{tr}Z=nr$ and $v=\operatorname{tr}Z^2$.
Then $\operatorname{tr}Z^3=3v-2u$. Cauchy–Schwarz gives
$v^2\le u(3v-2u)$ and $u^2\le Dv$, whence $nr\le2D$.

For a retained vertex $y$ in cover $i$, let $T_y$ be the sum of
projections of its retained neighbours in the other two covers
$j,k$. These neighbours are mutually orthogonal by triangle
freeness, so $2T_y-I$ is unitary. We have
$$
 3PP_y=P(2T_y-I)P_y+2P(I-R_j)P_y+2P(I-R_k)P_y .
$$
Take the Euclidean sum of squared Hilbert–Schmidt norms over all
$y$, followed by the square root, and apply the triangle inequality.
The left side has norm $3\sqrt{3r-e}$. Each first summand has
squared norm at most $r$. Order $i,j,k$ cyclically. For fixed $i$,
the sum over $y$ of $\|P(I-R_j)P_y\|_{\rm HS}^2$ is at most $e_j$
by orthogonality within cover $i$. The same holds for $k$. Thus
$$
 3\sqrt{3r-e}\le\sqrt{nr}+4\sqrt e
 \le\sqrt{2D}+4\sqrt e .                                    \tag{2}
$$

Divide by $\sqrt r$. At $d\le10$, $s/r\le1/3000$ gives
$e/r\le0.0255$. The left side exceeds $5.16$ and the right side is
below $5.12$. At $d\le7$, $s/r\le1/750$ gives $e/r\le0.102$.
The left side exceeds $5.10$ while the right side is below $5.03$.
Both contradict (2). $\square$
