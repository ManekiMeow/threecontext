# The common neighbors of two rigid events

[Arithmetic check](check_rigid11.py)

In a positive three-context GHZ realization on $(10,11,11)$, suppose
$x,y$ are two rigid events (probability $1/9$ each) in the ten $A$. Use any triangle-free extension
in any dimension over either field. In the two elevens $B,C$, the events
seeing both $x,y$ are singletons $P,Q$, respectively, of probability
$q=1/12$ each. **Each of these singletons has just two or three neighbors
in the opposite eleven.** Neither sees all four positions
missed by $x,y$. This conclusion applies before assuming any minimum degree.

Use unit vectors for $x,y$, with state overlaps $1/3$. For all other events
use the weighted vectors $f_i$ of squared norm and state product $p_i$.
Take real parts in all inner products after making the projections. By
[Theorem 3.1](../../exclusions/01-basic-bounds.md), in either eleven the
groups seeing both, just $x$, just $y$ and neither have respective masses
$1/12,1/4,1/4,5/12$. The cap $1/9$ forces sizes $1,3,3,4$.
An added zero-amplitude edge at a rigid event is impossible by its edge
formula. Write $O_B,O_C$ for the sums of the two groups seeing neither.

Only the four events of $O_C$ are available to $P$. The
[single-neighbor bound](../../exclusions/20-single-neighbour.md) $p\le1/25$ excludes degree one.
Suppose $P$ sees all four. Let $E$ be the other neighbors of $P$ in
$A$ besides $x,y$. Put $e=|E|$ and $r=\sum_{a\in E}p_a$. The product
of $P$ with each unit vector $x,y$ is $q$, so
$\sum_{a\in E}(P,f_a)=q/3=1/36$ and $r>0$.
All of $E$ miss $O_C$ by triangle freedom.

First $e\le2$. Split the state orthogonally into $x/3,y/3$, the sum
on $E$, $O_C$ and the residual. Their products with $P$ are
$q/3,q/3,q/3,q,-q$. The residual has positive squared norm
$13/36-r$ since its product with $P$ is nonzero. Bessel gives
$$
12\ge 2+\frac{1}{9r}+\frac{12}{5}+\frac1{13/36-r}.
$$
At $r=2/9$ the right side is $12.1$ and it increases thereafter.
Hence $r<2/9$. The other $10-e$ events are capped by $1/9$, proving
$e\le2$.

Put $T=P_B+P_C$ for the sum of the two full projections and define
$$
D=(P_C-P_B)(x+y)=O_B-P-O_C+Q .
$$
Indeed $P_B(x+y)=\psi-O_B+P$ by the rigid edge formula. Rigidity gives
$T(x+y)=\psi+(x+y)/2$. The operator $P_C-P_B$ annihilates $\psi$
and satisfies $T(P_C-P_B)=(P_C-P_B)(2I-T)$, so $TD=3D/2$.
Since $(P_C-P_B)^2=T(2I-T)$, we get
$\|D\|^2=(3/4)\|x+y-2\psi/3\|^2=7/6$. Also $D\perp\psi$ and
$$
 (D,P)=-2q,\qquad (D,Q)=2q.
$$
Call the two groups seeing exactly one root private. For each weighted
event $b$ in either private group of $B$ one has
$(D,b)=-p_b/2$. This follows by writing
$D=T(x+y)-2P_B(x+y)$ and using the single rigid contact at $b$.

For $a\in E$ put $p=p_a$, $u=(f_a,P)$, $v=(f_a,Q)$, and
$R=(2T-I)f_a$. Triangle freedom yields $\|R\|^2=p$, and $R$ has
the same product as $f_a$ with every neighbor of $a$ on either side.
Let $M$ sum the neighbors of $a$ in the two private groups of $B$.
Write $Q_a=Q$ if $a$ sees $Q$, and zero otherwise. The vector
$$
 Y=2\psi+D+P-3M-7Q_a
$$
has squared norm at most $21/4$. In fact $2\psi+D+P$ has squared
norm $21/4$, its products with $M,Q$ are $3\|M\|^2/2,4q$, and
$M\perp Q$. Thus $\|Y\|^2=21/4-7\|Q_a\|^2$.

The identity $O_B+O_C=\psi-(x+y)/2+P+Q$ and $f_a\perp O_C$ imply
$(f_a,O_B)=p+u+v$. Thus $(f_a,M)=-2u-v$ and $(f_a,D)=p+2v$.
Consequently
$$
 (R,Y)=6p+2(p+2v)+u-3(-2u-v)-7v=8p+7u.
$$
Sum over $E$ and use Cauchy on the direct sums of the vectors
$R,Y$ indexed by $a$ to obtain
$$
 (8r+7/36)^2\le (21/4)er .
$$
For $e=1$ the left side divided by $r$ is at least $56/9>21/4$.
For $e=2$ the cap imposes $r\ge 1/9$. The left side divided by $r$
increases there and already equals $169/16>21/2$ at $r=1/9$.
This finishes the contradiction. The same proof applies to $Q$.

## When a common neighbor has only two neighbors in the opposite eleven

Now use the graph of **nonzero overlaps**. Suppose $I=N_C(P)$ has size
two. Define $J=N_B(Q)$, $H=O_C\setminus I$, and $K=O_B\setminus J$,
using $O_C,O_B$ also for their underlying sets. Then **all contacts of
$O_C$ with $O_B$ are in $I\times J$**. Also
$$
 59/300 < t = p(I) < 35/162.
$$
This additional result does not assume $|J|=2$.

For a weighted event $c$ of $O_C$, set $R_c=(2P_A+2P_B-I_{\rm op})c$,
where $I_{\rm op}$ is the identity operator. Then
$(R_c,\psi)=3p_c$, $\|R_c\|^2=p_c$ and $(R_c,x+y)=2p_c$.
Indeed $c\perp x,y$ and
$(c,P_B x)=(c,(x+\psi)/2-P_C x)=p_c/2$, and likewise for $y$.
Since $P_B(x+y)=\psi-O_B+P$, we have
$(c,O_B)=(c,P)$, also exchanging $B,C$.
These last equalities hold as Hermitian products before taking
real parts. Thus a sum of zero cannot come from just one nonzero
contact, even if it is purely imaginary.

Let $L=\sum_{c\in I}R_c$. By Cauchy $\|L\|^2\le 2t$.
The products with $\psi,x+y,P$ are $3t,2t,q$ since each $c\in I$
sees $P$. The Gram matrix on these test vectors is
$$
 G=\begin{pmatrix}1&2/3&q\\2/3&2&2q\\q&2q&q\end{pmatrix}.
$$
Projection gives
$$
 2t\ge (3t,2t,q)G^{-1}(3t,2t,q)^\top =
 \frac{12}{23}(19t^2-14qt+28q^2).
$$
The right side minus $2t$ is $28/50301$ at $t=35/162$ and
increases thereafter, proving the upper bound.

For $h\in H$ the contacts of $h$ in $O_B$ contribute zero in total.
If there are any, there are at least two. Their sum $U$ then has
mass $m\ge 5/12-2/9=7/36$. On these contacts $R_h$ agrees with $h$,
so $(R_h,U)=0$. Cauchy against $\psi-U$ gives
$9p_h\le 1-m\le29/36$. Thus $p(H)\le29/324+1/9=65/324$,
forcing $t\ge35/162$, impossible. Every $h\in H$ sees only the
six private positions of $B$, of total mass $1/2$.

### The opposite missed positions

The two members of $H$ have lists in $B$ of union mass at most
$1/2$. Apply the [two-row reflection bound](PAIR_UNION.md) to
obtain $t>5/12-11/50=59/300$. If $b\in K$ contacts $O_C$, its contacts there contribute zero in
total. Hence it must see both members of $I$, and $(L,b)=0$.
Its probability is at least $5/12-3/9=q$ by the cap on the other
three events in $O_B$. Use $b'=qb/p_b$ as a
fourth test vector after $\psi,x+y,P$. Its products with them are
$q,0,0$ and its squared norm is at most $q$. Replacing that last
diagonal entry by $q$ preserves Gram positivity. Projection with this
enlarged matrix gives
$$
 0\ge (3t,2t,q,0)
 \begin{pmatrix} G & v\\ v^\top&q\end{pmatrix}^{-1}
 (3t,2t,q,0)^\top -2t
 = \frac{2664t^2-648t+25}{246},\qquad v=(q,0,0)^\top .
$$
But the numerator is positive at $59/300$ and increasing thereafter.
Thus all contacts lie in the claimed rectangle.

## The possible rectangles

In the two-neighbor case the $I\times J$ rectangle has no isolated
row or column, since every $c\in I$ has
$(c,O_B)=(c,P)\ne0$ as a Hermitian product, and likewise in $J$.
**At most one member of $J$ sees both rows.** Indeed, if $b$ sees
both, its $C$-list contains the $C$-list of $P$. By the
[chain bound](CHAIN.md), $p_b<8/45-q=17/180$.
Two such positions cannot occur since any two members of $O_B$
have combined mass at least $7/36$. The $A$-neighbors of
such a $b$ lie outside $x,y$ and miss every $C$-neighbor of $P$. They
can therefore all be joined to $P$ before taking a maximal extension.
There are at least two of these neighbors by the single-neighbor bound.

Thus if $|J|=2$, the rectangle is a matching or a path of three
edges. If $|J|=3$, it has three or four edges. The remaining cases
of two or three neighbors on each side are open.

Run `python3 -B -S check_rigid11.py` for rational checks of both
projection polynomials and the scalar comparisons.
