# Four crossings cannot form a star, even with mixed triples

Use the notation of the [two-edge proof](twoedges.md). Suppose the
contact graph of the crossings is a star with centre $x$. We may
assume some crossing carries three labels by [the pure case](pure.md).
The three leaves are orthogonal. Let $l$ be the line of the centre's
projection onto their span, and let $r$ be the norm of that projection.
The Gram spectrum is $1,1,1+r,1-r$, where
$r\le7\sqrt3/13<0.933$ by the [pair bound](../pair_labels.md). Thus $Z$ has rank four
and we still have $u,v\le5$ and $u+v\le6$.

## The two kernel directions

On the crossing space, $Z-P$ has one positive and one negative
direction on the plane of $x,l$, and kernel $K$ equal to the
orthogonal complement of $l$ in the leaf space. The form is
nonnegative on the images of $PE$ and $PF$. Each image contains
at least one line of $K$ since its dimension is at least two.
Their intersections with $K$ are orthogonal as in the two-edge
argument. Thus each image has dimension exactly two and contains
exactly one kernel line. Since $Z-P$ is negative off $K$ on the
centre's perpendicular space, both $Ex$ and $Fx$ are nonzero.
Furthermore for $E_0=\operatorname{ran} E\cap x^\perp$,
each $w\in E_0$ satisfies $Pw\in K$ and $w=Pw+Vw$. Similarly
for $F_0=\operatorname{ran} F\cap x^\perp$ with $U$ replacing $V$.
Consequently $a,b\le2$, since $E,F$ each have at most one dimension
outside these subspaces and project into just one kernel line on them.

The centre therefore carries one label on each side. Let $z$ be
a mixed leaf, with $Ez=0$ after exchanging sides. It carries two
$A$ labels and one $B$ label. Put
$$
 t=|\langle x,z\rangle|^2<0.29,\qquad s=r^2-t .
$$
The kernel line of $PE$ is perpendicular to $z$ and thus has nonzero
coordinates along both other leaves, since both see $x$. The kernel
line of $PF$ is the line of the projection of $z$ onto $K$. Its
squared overlap with $z$ is $s/(s+t)$, and all three leaf coordinates
are nonzero. Hence $z$ is the only mixed leaf. For $b_z=\|Fz\|^2$,
$$
 b_z\ge t+(b-1)\frac{s}{s+t}.                              \tag{1}
$$
Indeed the projection of $F_0$ onto $K$ has squared Hilbert–Schmidt
norm at least $e_B-1-q_B=b-1$, by the decomposition above. The
remaining unit direction in $F$ is along $Fx$ and contributes at
least $t$ since $\langle Fx,Fz\rangle=\langle x,z\rangle$.

We have $L\le r(1+r)<1.81$ as in the pure case. Also
$$
 L\le\operatorname{tr}((E+F)(Z-P))\le\sqrt s+r.             \tag{2}
$$
For the $F$ term use the positive eigenvalue $r$. For $E$, drop
$P_z$ since $Ez=0$. The three remaining vertices form a star with
two leaves, so the positive part of $Z-P_z-P$ has trace $\sqrt s$.

## Adjusting the two trace estimates

Write $\alpha=\sqrt{(e_A-1)/8}$ and
$\beta=\sqrt{(e_B-1)/8}$. The first inequality of the two-edge
argument still holds.
$$
 2a-L\le\alpha(4+a-b).                                     \tag{3}
$$
The mixed vertex contributes zero on this side since $Ez=0$.
At the other crossings the completing double group within $B$ is
purely on side $B$, as required in that argument.

For the other side the new inequality is
$$
 2b-L\le\beta(4+b-a)+(4-2\beta)t .                         \tag{4}
$$
Here are the changes in the proof. At $z$, use its missing $A$ row
to complete the $A$ labels, removing the centre $x$. At $x$ use
its completing double group within $A$, removing $z$. The retained
lists used in the Jordan estimate are now disjoint. At the two
other leaves no change is needed, since they miss $z$.
Call the resulting completing projection $Y$ at each vertex.
The estimate $\|Y(Fz/\sqrt{b_z})\|\le\beta$ gives
$$
 b_z-t\le\beta\sqrt{b_z(1-t)}
$$
since $Yz=z-P_x z$. At the centre we have $Yx=x-Ex-P_z x$.
Thus at each of these two vertices $w=x,z$ the local inequality is
$$
 \|Fw\|^2-\operatorname{Re}\langle Fw,Ew\rangle-t
 \le\beta\|Fw\|\sqrt{1-\|Ew\|^2-t}.
$$
Summing with the unmodified estimates at the other leaves loses
$2t$ on the left but subtracts $2t$ from $4-A_0$ in the
Cauchy–Schwarz step. This gives (4).

## The ranks and angles

Each residual rank is at most four, since $a,b\le2$ and the
bounds of the two-edge proof at ranks five and above give
$a>2$ or $b>2$. At rank three, $a\le2$ requires $u>3$ by
the strict three-space bound, and at rank four it requires
$u\ge4$. Thus at least one rank is two. If only $e_A=2$, then
$b\ge3-v/3$ and (3) gives
$$
 L\ge1.64(2-u/9)+0.36(3-v/3)-1.44>1.81 ,
$$
a contradiction. Hence $e_B=2$ and $\beta=1/\sqrt8$.

Put $d=b_z-t$. Then
$d\le\beta\sqrt{(d+t)(1-t)}\le\beta(1+d)/2$, hence $d<0.215$.
By (1),
$$
 (b-1)\frac{s}{s+t}<0.215,\qquad b-1\ge1-v/9.             \tag{5}
$$
Adding (3) and (4) gives
$$
 L\ge(1-(\alpha-\beta)/2)a+(1+(\alpha-\beta)/2)b
       -2(\alpha+\beta)-(2-\beta)t .                        \tag{6}
$$
The last subtracted term is less than $0.48$.

* If $e_A=2$, then $b-1\ge4/9$ and (5) gives $r<0.75$.
  Thus $L\le r(1+r)<1.313$, whereas (6) gives
  $L>10/3-\sqrt2-0.48$.
* If $e_A=3$, then $v\le3$, so (5) gives $r<0.655$ and
  $\sqrt s<0.372$. Thus $L<1.027$ by (2). But (6) gives
  $L>0.926(3-u/3)+1.073(2-v/9)-1.708-0.48>1.07$
  since $u\le5$ and $u+v\le6$.
* If $e_A=4$, then $v\le2$, so (5) gives $r<0.634$ and
  $\sqrt s<0.334$. Thus $L<0.968$. But (6) gives
  $L>0.87(4-u/2)+1.129(2-v/9)-1.933-0.48>1.02$.

All cases are impossible.
