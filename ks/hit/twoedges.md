# Four crossings require at least three contact edges

Use the notation of the [contact argument](crosscontact.md).
Suppose there are four crossing vertices. Given the exclusions of
zero and [one contact](oneedge.md), suppose there are precisely two contacts
between the crossings. We treat both possibilities, two disjoint
edges or a path on three vertices and an isolated vertex.

Let $Z$ sum the four crossing projections and let $P$ project onto
their span. Put $h=7/13$. A contacting pair of crossings carries
at least four labels, so its overlap has modulus at most $h$ by
the [pair bound](../pair_labels.md). The Gram matrix minus identity
has spectrum in $[-\sqrt2h,\sqrt2h]$, by putting the two sides of the
bipartite contact graph in separate blocks and using the Frobenius
norm of the off-diagonal block. Hence $P$ has rank four and
$$
 Z\succeq(1-0.77)P,\qquad
 \operatorname{tr}(Z^2-Z)\le4h^2<1.17 .                     \tag{1}
$$
All decimals here are exact rationals.

Write $u=t_B-c,v=t_A-c$ where $c=\operatorname{tr}(UV)$.
As in the [three-crossing proof](threecross.md),
$t_A+t_B-c\le6$. In fact $t_A,t_B\le5$. Otherwise, say
$t_B=6$, we would have $c\ge t_A$ despite $c\le t_A t_B/9$
from the complementary-pair cap. Thus $u,v\le5$ and $u+v\le6$.

## All four crossings are doubles

Recall from the [crossing argument](crossings.md) that
$\operatorname{ran}(PE)$ and $\operatorname{ran}(PF)$ have
dimension at least two, and the form $Z-P$ is nonnegative on both.
For vectors $x\in\operatorname{ran} E$ and $y\in\operatorname{ran}F$
whose projections $Px,Py$ lie in the kernel of this form, we have
$$
 Fx=0,\quad Ey=0,\quad x=Px+Vx,\quad y=Py+Uy.
$$
This follows by equality in the quadratic form comparison with
$O=U+V+Z-E-F\succeq0$. Hence $\langle Px,Py\rangle=0$.

For two disjoint contact edges, the crossing space is the orthogonal
sum of the two edge planes. Each plane has one positive and one
negative direction for $Z-P$. If a crossing $z$ were perpendicular
to $E$, its edge plane restricted to $z^\perp$ would be strictly
negative since a nonzero vector in that line is not parallel to the
other endpoint. Thus the restriction to $z^\perp$ within the whole
crossing space has one positive and two negative directions, impossible
for the image of $PE$. The same applies to $F$.

In the path case, the two leaves are orthogonal. Resolve their span
into the line of the centre's projection onto their span and its
perpendicular line $K$. Write $w$ for the isolated crossing. The
form $Z-P$ on the crossing space has one positive and one negative
direction on the plane of the centre and the first line. Its kernel
is $K\oplus\mathbb C w$. The line $K$ is in contact with both leaves,
since both contact the centre.

The two image spaces each contain at least one kernel direction, by
intersecting with the orthogonal complement of the positive direction.
Their intersections with the kernel are orthogonal as proved above.
Thus each contains precisely one kernel line. The centre cannot be
perpendicular to $E$ or $F$, since the restriction to the centre's
perpendicular space is negative off the kernel and would force the
corresponding entire image into the kernel.

Neither kernel line of the images can be $\mathbb Cw$. For example,
suppose this is the kernel line for $PE$. A subspace of
$\operatorname{ran}E$ of dimension at least $e_A-1$ projects into that
line, by imposing orthogonality to the positive direction. It is
therefore contained in $\operatorname{ran}V\oplus\mathbb Cw$.
To see that $FEw=0$, note that a nonzero $Ew$ requires $w$ to be an $A$ singleton. If the
centre has a different $A$ label, then $Ew$ is orthogonal to it by
the orthogonality of the different double groups. If the centre has
the same $A$ label, then $Ew$ is orthogonal to both leaves instead.
In either case its projection onto the centre plane is perpendicular
to one of the two generating lines. Nonnegativity on the image forces
this projection to vanish, whence $FEw=0$ by the equality argument.
The [estimate at a crossing](crosscontact.md) now applies to $w$,
since every other crossing misses $w$ and $FEw=0$. We get
$$
 e_A-1-q_A\le\|Ew\|^2\le(e_A-1)/8 .
$$
But $q_A\le(e_A-1)u/6\le5(e_A-1)/6$ by the residual-dimension
bounds in the one-edge argument. This is impossible.

If a leaf were perpendicular to $E$, the kernel line for $PE$
would have to be perpendicular to that leaf, hence equal to
$\mathbb Cw$. If $w$ were perpendicular to $E$, the kernel line
for $PE$ would equal $K$, forcing the other image's kernel line
to be $\mathbb Cw$. The same reasoning applies to $F$.

Thus in both graph types every crossing has nonzero projection onto
both $E$ and $F$. It has just one label on each side.

## Comparing the two residual projections

Put
$$
 a=e_A-q_A,\quad b=e_B-q_B,\quad
 A_0=\operatorname{tr}(EZ),\quad B_0=\operatorname{tr}(FZ),
 \quad L=A_0+B_0-a-b.
$$
Since $P\perp U,V$, we have $\operatorname{tr}(P(E+F))\le a+b$.
Also $P(E+F)P\preceq Z$ by positivity of $O$. Trace this last
inequality against $Z-P+0.77P\succeq0$ and use (1) to obtain
$$
 L\le1.17+0.77(4-a-b).                                    \tag{2}
$$

For a crossing $z$ put $q=\|Ez\|^2$, $q'=\|Fz\|^2$. The
[trace estimate at a crossing](crosscontact.md) still gives
$\|Y(Ez/\sqrt q)\|^2\le r_A=(e_A-1)/8$. Indeed the vertices of
the completing double group $D_l^B$ carry no $A$ label, since
there are no mixed triples. The three retained lists in the argument
are therefore disjoint and a contact triangle still hits all six
rows with $z$. Now $Yz=z-Fz$. Thus
$$
 q-\operatorname{Re}\langle Ez,Fz\rangle
 \le\sqrt{r_A q(1-q')}.
$$
Summing and applying Cauchy–Schwarz gives
$$
 A_0-\operatorname{Re}\operatorname{tr}(EFZ)
 \le\sqrt{r_A A_0(4-B_0)}
 \le\frac{\sqrt{r_A}}{2}(4+A_0-B_0).                       \tag{3}
$$

Put $p=\operatorname{tr}(EF)$, $X=\operatorname{tr}(EO)$ and
$Y_0=\operatorname{tr}(FO)$. Expanding $Z=O-U-V+E+F$ gives
$$
 A_0=a+p+X,\quad B_0=b+p+Y_0,\quad L=2p+X+Y_0,
$$
and $\operatorname{Re}\operatorname{tr}(EFZ)\le2p+(X+Y_0)/2$
by tracing $(E-F)^2$ against $O$. Substituting in (3) and dropping
nonnegative terms, using $r_A\le1$, yields
$$
 2a-L\le\sqrt{r_A}(4+a-b).                                \tag{4}
$$
There is a symmetric inequality on side $B$. Here $4+a-b$ and its
symmetric counterpart are nonnegative since $a\le A_0\le4$ and
$b\le B_0\le4$.

## The remaining bounds

The [plane](plane.md), [three-space](sign3.md) and
[three-factor](threecross.md) bounds give
$$
 a\ge\begin{cases}
 2-u/9 & e_A=2,\\
 3-u/3 & e_A=3,\\
 4-u/2 & e_A\ge4.
 \end{cases}
$$
For the last line use $q_A\le u/2$ at ranks four or five,
$q_A\le3u/5$ at rank six, and $q_A\le u$ at larger ranks since
$u\le5$. The symmetric bounds hold for $b$ with $v$.

If either rank is two, take $e_A=2$, choosing $a\ge b$ if both
are two. Since $\sqrt{r_A}<0.36$, (2) and (4) imply
$2.41a+1.13b\le5.69$. If both ranks are two, $a+b\ge10/3$ so the
left side is at least $1.77\cdot10/3=5.9$. Otherwise
$b\ge3-v/3$ and the left side is at least
$2.41\cdot2+1.13\cdot3-(1.13/3)6=5.95$.

If the smaller rank is three, take $e_A=3$. We obtain
$2.27a+1.27b\le6.25$, while the left side is at least
$3(2.27+1.27)-(5\cdot2.27+1.27)/3>6.25$ since $u\le5$.
Finally if both ranks are at least four then $a+b\ge5$, so
$L\le0.4$ by (2). But (4) with $\sqrt{r_A}\le1$ gives
$a+b\le4+L$, another contradiction.
