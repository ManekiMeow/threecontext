# At least two contacts between crossing vertices

Continue the [argument excluding mutually orthogonal crossings](crosscontact.md).
Suppose the $m$ crossing vertices have just one contact, between $z,w$.
Let $K$ project onto their span, let $P_0$ project onto the other $m-2$
crossings, and write $R=P_z+P_w+P_0$. With the same notation as before,
$$
 O=U+V+R-E-F\succeq0,\qquad
 m\le10-t_A-t_B+c .
$$
Here $R$ has rank $m$ since $z,w$ are distinct rays and all other
crossings are isolated.

## Removing the contact

For $v\in\operatorname{ran}E$, using $v\perp U$ and $V\perp K,P_0$ gives
$$
 \langle Kv,(P_z+P_w-K)Kv\rangle
 \ge \|Fv\|^2+\|(I-K-P_0-V)v\|^2.                       \tag{1}
$$
In the plane $K$ the form on the left has one positive and one
negative eigenvalue. Consequently $\operatorname{rank}(KE)\le1$.

For an isolated crossing $h$ put $v=Eh$. We claim $Kv=0$.
Indeed a nonzero $Eh$ requires $h$ to be a singleton within $A$.
The two vertices $z,w$ have disjoint $A$ labels, so at least one,
say $z$, misses that singleton label. If $z$ is a double within
$A$ then $Ez=0$. Otherwise $\langle z,Eh\rangle=\langle z,h\rangle=0$
by the orthogonality of the different double groups. In either
case $Kv\perp z$. A nonzero vector in $K$ perpendicular to $z$
would make the left side of (1) strictly negative, since it cannot
be parallel to $w$. Thus $Kv=0$, and also $FEh=0$ by (1).

The [estimate at a crossing](crosscontact.md) applies to $h$, giving
$\|Eh\|^2\le(e_A-1)/8$. Its proof needs only that the other crossings
miss $h$ and $FEh=0$. On $\operatorname{ran}E\cap\ker K$, which
has dimension at least $e_A-1$, (1) forces containment in the range
of $P_0+V$. Therefore
$$
 e_A-1-q_A\le \operatorname{tr}(E P_0)
 \le (m-2)(e_A-1)/8.                                     \tag{2}
$$

## The contradiction

For every $e_A\ge2$,
$$
 \frac{q_A}{e_A-1}\le\frac{t_B-c}{6}.
$$
For $e_A=2,3$ this follows from [the plane](plane.md) and
[three-space](sign3.md) inequalities. For $e_A=4,5$ use
$q_A\le(t_B-c)/2$ as before. For $e_A=6$ the same argument gives
$q_A\le3(t_B-c)/5$ since at a ray $y\in T_B$ with
$\|Ey\|^2>3(1-\|Uy\|^2)/5$ we would have
$\sum_i x_i<2/3$, $p>(9/11)^3$ and a positive lower bound
$5p/4-5/8$ for the vanishing trace.
For $e_A\ge7$ use $q_A\le t_B-c$.

By (2) we obtain
$$
 \frac{t_A+t_B-c}{8}\le \frac{10-m}{8}
 \le \frac{q_A}{e_A-1}\le \frac{t_B-c}{6}.
$$
Adding the inequality with $A,B$ exchanged would give
$t_A+t_B+c\le0$, a contradiction.
