# Four crossings with bipartite contact graph are all doubles

Assume [exactly four crossings](four_independent.md), with bipartite
contact graph. Then each carries one label on each side. In particular
a star is impossible by [the pure-star exclusion](pure.md).

Write $X,Y$ for the two orthogonal sets, with span projections
$P_X,P_Y$. Thus $Z=P_X+P_Y$. In bipartite order the Gram matrix is
$$
 G=\begin{pmatrix}I&H\\H^*&I\end{pmatrix}.
$$
If $H$ has rank two then $X,Y$ are pairs and $Z-P$ is strictly
negative on the complement of $X$ in the crossing space, since no
nonzero vector of the span of $Y$ is perpendicular to $X$. Thus the
projection of $\operatorname{ran}(PE)$ onto the span of $X$ is
injective and hence surjective, by $\operatorname{rank}(PE)\ge2$.
Neither member of $X$ can miss $E$. By symmetry none of the four
rays misses $E$ or $F$, and so none can be a mixed triple.

Now assume $H$ has rank one. Since there are
[at least three edges](twoedges.md), no vertex is isolated.
Choose unit vectors $x_0,y_0$ in the spans of $X,Y$ along the
nonzero singular directions. The form $Z-P$ on the crossing space
has one positive and one negative direction on the plane of
$x_0,y_0$, and kernel
$$
 K=(\operatorname{ran}P_X\cap x_0^\perp)\oplus
   (\operatorname{ran}P_Y\cap y_0^\perp).
$$
Each image $\operatorname{ran}(PE)$ and $\operatorname{ran}(PF)$
contains one line $K_E,K_F$ of this kernel. They are perpendicular by
the [equality argument](twoedges.md), and so they span $K$. Moreover
$E$ annihilates $K_F$. Indeed every $w\in K_F$ lifts to
$v=w+Uv$ in the range of $F$, with $Ev=0$ by equality, and $EU=0$.

If a crossing $z\in X$ satisfies $Ez=0$, then $z$ is perpendicular
to $K_E$, so its projection onto $K$ belongs to $K_F$. Subtracting
that projection gives a nonzero multiple of $x_0$, since $z$ has
a neighbour. Therefore $Ex_0=0$. But on $x_0^\perp$ in the
crossing space the form $Z-P$ is strictly negative off $K$, since
$0<|\langle x_0,y_0\rangle|<1$. This would force the entire image
of $PE$ into $K$, contradicting that its intersection with $K$ is
only one line. The argument applies to both sides and both parts.
Thus there is no mixed triple.
