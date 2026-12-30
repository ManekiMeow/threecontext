# Two crossing vertices must be in contact

Use the notation of the [crossing argument](crossings.md). In either
triple of labels the residual rank $e_A$ is at least two, and
$1\le t_A,t_B\le6$. Write $U=T_A,V=T_B,E=E_A,F=E_B$,
$q_A=\operatorname{tr}(EV)$, $q_B=\operatorname{tr}(FU)$ and
$c=\operatorname{tr}(UV)$. Suppose all $m$ crossing vertices are
mutually orthogonal, so the sum of their projections is a projection
$P$. Then $P\perp U,V$ and
$$
 O=U+V+P-E-F\succeq0.
$$
Testing this on the range of $E$ shows $E\preceq V+P$ and $E\perp F$,
since $E\perp U$ and $V+P$ is a projection. Likewise $F\preceq U+P$.
Consequently
$$
 e_A-q_A=\operatorname{tr}(EP),\qquad
 e_B-q_B=\operatorname{tr}(FP),\qquad
 e_A+e_B-q_A-q_B\le m\le10-t_A-t_B+c.                       \tag{1}
$$
The last inequality uses that the intersection of $U,V$ has dimension
at most $c$.

## An estimate at a crossing

For every crossing $z$ we claim
$$
 \|Ez\|^2\le(e_A-1)/8 .                                      \tag{2}
$$
Assume $q=\|Ez\|^2>0$. Then $z$ carries exactly one $A$ label $i$
and lies in its singleton group $S_i$. Write $j,k$ for the other
two $A$ labels and $u=Ez/\sqrt q$. For $l=j,k$ let $R_l$ project
onto the vertices in $S_l$ seeing $z$. Then
$$
 R_l z=S_l z=Ez,\qquad R_lu=u,\qquad R_jR_k=R_j E R_k.
$$
Indeed $z\in E\oplus D_i^A$, and the three residual double
subspaces are mutually orthogonal.

Take one further orthogonal set of vertices as follows. If $z$ has
one $B$ label $h$, take $D_h^B$ to supply the other two. If $z$ has
two $B$ labels, take the row of the missing label. Let $Y$ project
onto those members of the chosen set in contact with $z$. In the
first case $Yz=z-Fz$ by the decomposition of the $B$ singleton
group of $z$, and in the second $Yz=z$. In both cases $E\perp F$
gives $|\langle u,Yz\rangle|^2=q$, so $\|Yu\|^2\ge q$.

Since all other crossings miss $z$, the two retained singleton
lists are purely on side $A$ and the list for $Y$ purely on side
$B$. The lists are disjoint, and a contact triangle would complete
$z$ to a transversal hitting all six rows. Therefore
$$
 0=\operatorname{tr}(Y R_jR_k)
  =\operatorname{tr}(E R_k Y R_j E).
$$
Choose an orthonormal basis of $E$ diagonalizing $E R_j E$, including
$u$ as an eigenvector of eigenvalue one. Its contribution to the
trace is $\|Yu\|^2$. For any other basis vector $w$ put
$a=\|R_jw\|^2$ and $b=\|R_kw\|^2$. Then
$\langle R_kw,R_jw\rangle=ab$ by $R_kR_j=R_k E R_j$ and
$E R_jw=aw$. Using the unitary $2Y-I$ gives
$$
 \operatorname{Re}\langle R_kw,Y R_jw\rangle
 \ge(ab-\sqrt{ab})/2\ge-1/8.
$$
Summing proves (2). In particular
$$
 e_A-q_A\le m(e_A-1)/8.                                    \tag{3}
$$

## The possible residual ranks

If $e_A=2$, the [plane bound](plane.md) and (3) give
$2-t_B/9\le(10-t_B)/8$, impossible. If $e_A=3$, the
[three-space bound](sign3.md) gives
$3-t_B/3<(10-t_B)/4$,
impossible for $t_B\le6$.
Thus both residual ranks are at least four.

Always $q_A\le t_B-c$ and $q_B\le t_A-c$ by orthogonality.
In fact $q_A<t_B$. Otherwise $V\preceq E$ and each actual vertex
in $V$ lies in the span of each $S_i$ of $A$ and of $V$ itself.
These four disjoint orthogonal sets exhaust its four units of squared
overlap. Every transversal through it would hit all six rows, contrary
to the [root argument](README.md#existence-of-a-transversal-through-the-root).
It follows from (1) that $e_A+e_B<10$, using the strict inequality
when $c=0$.

Hence each residual rank is four or five. In these dimensions
$q_A<(t_B-c)/2$. Indeed for an actual vertex $y$ of $V$ we have
$\|Uy\|^2\le t_A/9<1$ by the [pair bound](../pair_labels.md).
If $\|Ey\|^2\ge(1-\|Uy\|^2)/2$, then
$\sum_i x_i\le1$ in the [three-factor argument](disjoint.md).
This forces $p\ge(3/4)^3$ and the trace there is at least
$5p/4-1/2>0$ using at most two negative eigenvalues, a contradiction.
The same reasoning applies to $q_B$.

Substitution in (1) yields $e_A+e_B+(t_A+t_B)/2<10$. Thus
$e_A=e_B=4$ and $t_A+t_B\le3$. Now $t_B\le2$, but (3) gives
$4-t_B/2<3(10-t_B)/8$, impossible. This proves that the crossings
include a contacting pair.
