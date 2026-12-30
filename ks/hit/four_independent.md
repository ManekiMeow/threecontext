# Four crossings are linearly independent

Use the [dimension-ten notation and rank bounds](crossings.md).
There are precisely four crossings, whose projection sum is $Z$.
Write $P$ for the projection onto their span. Set
$U=T_A,V=T_B,E=E_A,F=E_B$, with $q_A=\operatorname{tr}(EV)$,
$q_B=\operatorname{tr}(FU)$, $c=\operatorname{tr}(UV)$,
$u=t_B-c$ and $v=t_A-c$. By the [pair bound](../pair_labels.md)
every cross entry between $U,V$ has modulus at most $1/3$, so
$c\le t_A t_B/9$ and $0<u,v\le6$. We first prove a general observation
about four orthogonal sets, each spanning the same unit vector.

## Two pairs on a common line

Let $X,Y,R,T$ be four disjoint sets of rays, each orthonormal, each
spanning a common unit vector $w$. Suppose $X,Y$ have two members each,
with all four cross inner products nonzero. Then there are pairwise
contacting representatives of all four sets.

Retain only rays seeing $w$ in $R,T$ and use the same letters for the
projections onto the retained sets. We have $Rw=Tw=w$. Write $x$ for
the difference of the two components of $w$ on the two rays of $X$,
and similarly $y$ for $Y$. Both are unit vectors. For every retained
$r$ in either $R$ or $T$ put
$$
 a(r)=\frac{\langle r,x\rangle}{\langle r,w\rangle},\qquad
 b(r)=\frac{\langle r,y\rangle}{\langle r,w\rangle}.
$$
Suppose there are no such representatives. For every contacting
$r\in R,t\in T$, either the two have disjoint neighbourhoods in
$X$, or they have disjoint neighbourhoods in $Y$. Each sees at least
one ray of each pair. The first alternative gives $a(r),a(t)$ equal
to $1,-1$ in some order, and likewise for $b$ in the second.
Consequently
$$
 (1+\overline{a(r)}a(t))(1+\overline{b(r)}b(t))=0
 \quad\text{whenever }\langle r,t\rangle\ne0.
$$
Each retained ray sees a retained ray of the other set by expanding
$w$. Thus at each ray at least one of $a,b$ has modulus one.

Define $p_R=\sum_{r\in R} r\langle r,w\rangle a(r)b(r)$ and
$A=\|Rx\|^2+\|Ry\|^2$. Define $p_T,B$ analogously. Since
$|ab|^2=|a|^2+|b|^2-1$ on every retained ray,
$$
 \|p_R\|^2=A-1,\qquad \|p_T\|^2=B-1 .
$$
Multiply the contact identity by
$\langle w,r\rangle\langle r,t\rangle\langle t,w\rangle$
and sum over all pairs. We get
$$
 0=1+\langle Rx,Tx\rangle+\langle Ry,Ty\rangle+\langle p_R,p_T\rangle.
$$
For $z=x,y$ write $d_z=\|Rz\|^2+\|Tz\|^2$. Then
$2\operatorname{Re}\langle Rz,Tz\rangle=\|(R+T)z\|^2-d_z
\ge d_z^2-d_z$. Put $h=(A+B)/2\ge1$. Taking real parts and using
$d_x+d_y=2h$ gives the contradiction
$$
 0\ge 1+h^2-h-\sqrt{(A-1)(B-1)}
 \ge 1+(h-1)^2 .
$$

## The possible dependence

Write $h=7/13$ for the pair cap for two crossing rays. Their Gram
matrix $G$ satisfies $\operatorname{tr}G^2\le4+12h^2<8$ and
$\operatorname{tr}G=4$, so $\operatorname{rank}P\ge3$.
Suppose $P$ has rank three. We show that the contact graph of the
crossings is the complete bipartite graph on two pairs.

Three dependent crossings would have to contact pairwise, since the
Gram matrix of a triple with an orthogonal pair has determinant at least
$1-2h^2>0$. Any contact triangle uses all labels on each side, one per
vertex. Each triangle ray is therefore a singleton with a distinct label
on each side. In any relation supported on that triangle, projecting
onto the three separate double groups shows that each participating
ray $z$ satisfies $Ez=z$. Likewise $Fz=z$. This is impossible since
$$
 2\le \langle z,Zz\rangle\le1+3h^2<2.
$$
So the dependence involves all four rays.

Even an independent contact triangle is impossible. The fourth crossing
projects onto at most one double group on each side, since it is in
$D_i$ or $S_i=E+D_i$ for some $i$ on the first side, and likewise
on the second. Hence at least one triangle ray has both its associated
double groups unaffected by the fourth crossing. Projecting the
dependence onto these two groups gives the same contradiction.

The contact graph is now bipartite, since it has four vertices and no
triangle. In bipartite order the Gram matrix has identity diagonal
blocks and off-diagonal block $H$. Singularity requires $\|H\|=1$.
With three or fewer contacts $\|H\|^2\le3h^2<1$, so there are four
contacts forming two orthogonal pairs $X,Y$, all cross entries nonzero.
Write $P_X,P_Y$ for the two projections. Then $Z=P_X+P_Y$.

The planes of $X,Y$ meet in a line, so $Z$ has eigenvalue two.
Both $PE$ and $PF$ have rank at least two by
[the crossing argument](crossings.md). If $PE$ had rank three,
then $Z-P$ would be nonnegative throughout the crossing space, so
the positive eigenvalues of $Z$ would be $2,1,1$ since they sum
to four. Then $\operatorname{ran}(PF)$ would meet the eigenspace
at one, contrary to strict positivity of $Z-P$ on the intersection
of the two images by (3) of the crossing argument. This proves by
symmetry that $PE,PF$ both have rank two.

Since $\operatorname{ran}E\cap\ker P$ lies in $V$, we have
$q_A\ge e_A-2$ and $q_B\ge e_B-2$.
In particular $e_A,e_B\le4$. Indeed at rank five we would have
$q_A<u/2\le3$. At ranks six and seven we have $q_A\le3u/5\le18/5$
by the [three-factor estimate](oneedge.md), since both ranks allow at most
three negative eigenvalues. At larger ranks use $q_A<t_B\le6$ as in
[the contact argument](crosscontact.md).

## Eliminating mixed triples

One observation suffices whenever a crossing $w$ satisfies $Ew=w$ and
all crossings have only one label on side $B$. The [trace estimate at a
crossing](twoedges.md) gives
$$
 1-\|Fw\|^2\le(e_A-1)/8\le3/8 .
$$
Indeed $w$ is a singleton on side $A$ as well, and the completing
double group on side $B$ has no crossing. Thus the retained lists
are disjoint and the estimate applies unchanged. But $O\succeq0$
tested at $w$ gives $\|Fw\|^2\le2h^2<5/8$, impossible.

Suppose a crossing $z\in X$ carries two $A$ labels, missing $i$.
The two members of $Y$ have only the $A$ label $i$. Neither can
carry two $B$ labels. Otherwise one edge joins two triply used
vertices and has modulus at most $1/3$, two others have modulus at
most $1/2$ by the [pair bound](../pair_labels.md), and the last
has modulus at most $h$. Then
$\|H\|^2\le1/9+2/4+h^2<1$.

Write $w$ for the other member of $X$. It cannot have two $A$ labels,
since $Ez=Ew=0$ would contradict $\operatorname{rank}(PE)=2$ inside
the three-dimensional crossing space. Thus $w$ has one $A$ label,
different from $i$. Projecting the dependence onto its associated
double group gives $Ew=w$, as the other three all belong to
$E+D_i$. By the preceding observation $w$ must carry two $B$ labels,
so $Fw=0$.

Now the images of $PE,PF$ are the two planes in the crossing space
perpendicular to $z,w$ respectively. Their common line is perpendicular
to $X$, so its unit vector $v$ has
$\langle v,Zv\rangle=\|P_Yv\|^2\le1$.
This contradicts strict positivity of $Z-P$ on the intersection of
the two images, by (3) of the [crossing argument](crossings.md).
This excludes mixed triples on either side.

## The remaining two pairs

All crossings now carry one label on each side. No label can occur
just once among them. Otherwise projecting the dependence onto the
corresponding double group gives $Ew=w$ or $Fw=w$ for that crossing,
contrary to the same observation. Thus both rays of $X$ carry the
same two labels, and likewise both rays of $Y$, with disjoint label
sets across the pairs.

The two planes $P_X,P_Y$ intersect in a line. Its unit vector belongs
to $E$, since the planes are contained in two distinct singleton
spaces $E+D_i,E+D_j$. Likewise it belongs to $F$. Thus the remaining
singleton group on side $A$ and the remaining singleton group on
side $B$ both span this vector. These two groups and $X,Y$ are
disjoint. The common-line observation gives four contacting rays
hitting all six rows, impossible. Therefore the four crossings
are independent.

## Four crossings force a residual plane

In fact at least one of $e_A,e_B$ is two. Suppose instead
$e_A,e_B\ge3$. Then
$$
 e_A-q_A>3-u/3,\qquad e_B-q_B>3-v/3.
$$
Indeed at rank three apply the [three-space bound](sign3.md) to
each ray of the opposite triple group. The result is strict since
its squared overlap with the whole triple group on this side is at
most $6/9$. At ranks four and five use $q_A<u/2$ as in
[the contact argument](crosscontact.md). At rank six use
$q_A\le3u/5$ as in [the one-edge argument](oneedge.md).
At larger ranks use $q_A\le u$ and $u\le6$, with the only potential
equality at $e_A=7,u=6$ ruled out by $q_A<t_B$ as in the contact
argument. The bounds for $B$ follow by symmetry.

Write $m$ for the dimension of the intersection of $U,V$.
Since $P$ has rank four, $t_A+t_B-m\le6$, so
$$
 Q=e_A+e_B-q_A-q_B>6-(u+v)/3\ge4+(2c-m)/3.
$$
This contradicts [the principal-angle bound](principal_angles.md),
which gives $Q\le4+(c-m)/3$.

### The other rank is at most four

Take $e_A=2$. Then $t_A,t_B\le5$ since
$t_A+t_B-m\le6$ and $c\le t_A t_B/9$. Put $s=c-m$.
We have
$$
 u+v\le6-m-2s,\qquad Q\le4+\min(s/3,4/9),
$$
since there are at most three nontrivial principal angles.
At $e_B=6,7$ we get $Q\ge8-u/9-3v/5>4+4/9$
using $u+v\le6$ and $v\le5$. At $e_B\ge8$ use
$Q\ge10-u/9-v>4+4/9$.

At $e_B=4,5$ we have $Q>2+e_B-u/9-v/2$.
Comparing with $4+s/3$ and substituting $v=t_A-m-s$ gives
$$
 7t_A>18e_B-48+9m+5s.
$$
This excludes rank five and requires $t_A\ge4$ at rank four.
At $e_B=3$ we have $Q>5-u/9-v/3$ and similarly
$$
 2t_A>3+3m+s .
$$
Thus the possible residual ranks, up to exchange of the triples,
are $(2,2),(2,3),(2,4)$, with $t_A\ge2$ in the second case and
$t_A\ge4$ in the third.
