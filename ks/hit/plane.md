# The projection onto a common plane at complementary triples

Take six contained rows with no pairwise contacting transversal hitting all
six. Partition them into triples $A,B$. Assume that none of the rays
of $T_B$ belongs to a row of $A$, where $T_B$ is the intersection of
the three rows in $B$. In dimensions through ten this follows from
the [two-basis theorem](hidden.md). Use the notation of the
[common-subspace argument](disjoint.md). In particular $E=E_A$ is
orthogonal to $T=T_A$ and to the three mutually orthogonal double groups
$D_i$. The single groups resolve $S_i=E+D_i$. The unions of the two
triples may intersect.

**Proposition.** Suppose $e=\operatorname{rank}E\le2$. Each actual
ray $y\in T_B$ satisfies
$$
 9\|Ey\|^2+\|Ty\|^2\le1.
$$
For $e=1$ we have $Ey=0$. For $e=2$ the same conclusion holds if at
least two of the $D_i$ are empty.

To prove this, assume $q=\|Ey\|^2>0$. Put $w=Ey/\sqrt q$ and $W=P_w$.
For each $i$ project onto the rays of $S_i$ in contact with $y$, giving
a projection $R_i$. The compression $C_i=E R_i E$ on the $e$-space
satisfies
$$
 I\succeq C_i\succeq a_i W,\qquad
 a_i=\frac1{1+x_i},\qquad x_i=\frac{\|D_i y\|^2}q.
$$
Indeed $R_i y=S_i y$, so one can compress the projection onto that line.
Call the rays counted by $R_i$ active. For each $i$ collect the lines of the nonzero projections onto $E$ of
rays in $R_i$. These lines span the range of $C_i$. A triple of pairwise
contacting lines, one in each family, would give three contacting rays,
since the three residual spaces $D_i$ are mutually orthogonal. Together
with $y$ these rays would hit all six rows. This already excludes $e=1$.

For $e=2$ at least one family consists of one line. Otherwise, a line
shared by two families would force the entire third family into its
perpendicular line. So the families are disjoint. Pick contacting lines
$u,v$ in the first two families. Then the third must consist precisely
of $u^\perp,v^\perp$. In particular $u^\perp$ does not belong to the
second family. Every member of that family therefore contacts $u$, and
repeating the argument shows it equals $v$, a contradiction.

Take the first family to consist of one line, necessarily $\mathbb C w$.
The other two families each have a line contacting $w$. These lines
must be orthogonal, so the two families have only one such line each,
say $v,v^\perp$. Neither is along $w$ or $w^\perp$. Since both families
must span $w$, both also contain $w^\perp$.

Using a unit representative of $v$, let $c=|\langle w,v\rangle|$ and
$s=\sqrt{1-c^2}$. The second compression is
$C_2=tP_v+uP_{w^\perp}$ for positive $t,u$. From $C_2\preceq I$,
$$
 0<t<1,\qquad u\le \frac{1-t}{1-tc^2}.
$$
The determinant of $C_2-a_2 W$ is nonnegative, giving
$$
 \frac{c^2}{a_2}\ge \frac1t+\frac{s^2}u
 \ge 1+s^2+\frac{1-t}t+\frac{s^4t}{1-t}
 \ge 1+3s^2 .
$$
Thus $x_2\ge4s^2/c^2$. Likewise $x_3\ge4c^2/s^2$.
Both double groups are nonempty and $x_2+x_3\ge8$. Now
$1-\|Ty\|^2=q(1+x_1+x_2+x_3)\ge9q$, as required.

In particular
$$
 9\operatorname{tr}(E_A T_B)+\operatorname{tr}(T_A T_B)\le t_B.
$$
For $e_A=2$, if $T_A,T_B$ have a contacting pair and $t_B\le9$ then
the crossing rays have projections spanning $E_A$. Indeed if $R$ is
the sum of the crossing projections, the omitted rays have projection
sum $T_A+T_B+R-E_A-E_B\succeq0$. On a unit vector in $E_A$ missed by
all crossings, this forces expectation one on $T_B$, contrary to
$\operatorname{tr}(E_A T_B)<1$. In particular at least two crossing
rays are single within $A$, since $D_i$ and $T_A$ miss $E_A$.
