# Four crossings force a contact triangle

Suppose there are four crossing vertices and their contact graph has
no triangle. Then the graph is bipartite, so [all four crossings are
doubles](four_bipartite.md). Take any two contacting crossings
$x,y$. They use distinct singleton labels within each triple. For the
unused label $k$ of $A$ let $R$ be the projection onto the rays of
$S_k^A$ seeing both $x$ and $y$. Define $T$ likewise on side $B$.

The retained lists are disjoint, since a shared ray would be a
crossing seeing both $x,y$. No ray of one list sees a ray of the
other, since together with $x,y$ this would give a transversal
hitting all six rows. Thus $R\perp T$.

Set $h=\langle x,y\rangle$. Removing rays missing $x$ or $y$ does
not change the matrix element, so
$$
 \langle x,Ry\rangle=\langle x,S_k^A y\rangle
 =\langle x,Ey\rangle=h .
$$
Here the three double groups on side $A$ are mutually orthogonal
and the singleton projections are $E+D_i^A$. Similarly
$\langle x,Ty\rangle=h$. Hence
$\langle x,(I-R-T)y\rangle=-h$.
Cauchy on the three orthogonal summands gives $3|h|\le1$.

The ordered sum of squared overlaps among distinct crossings is
therefore at most $8/9$, contradicting the
[lower bound of $5/4$](pure.md).
