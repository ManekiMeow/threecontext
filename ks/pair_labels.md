# An overlap bound for a pair missing any number of rows

**Theorem.** In four disjoint bases fix two vertices $x,y$ in different
covers. Suppose no pairwise contacting transversal containing them hits
a specified list of contained bases. Let $k$ count the rows missing both
vertices. Then
$$
 |\langle x,y\rangle|\le c_k
 =\frac{k^2+k+1+\eta}{k^2+3k+3+\eta},\qquad
 \eta=\begin{cases}0&k\text{ even},\\1&k\text{ odd}.\end{cases}           \tag{1}
$$
This is dimension independent. For projections of rank $r$ in dimension
$dr$ replace the left side with $\|P_xP_y\|$. As usual it suffices to
block transversals in the prescribed graph. A contact, meaning a nonzero
projection product, avoids any prescribed orthogonality.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [Common neighbours alone](pair_cover.md) | $1/3$ | $1/2$ | $3/5$ | $2/3$ | $5/7$ | $3/4$ | $7/9$ |
| Including exclusive vertices | $1/3$ | $1/2$ | $7/13$ | $7/11$ | $21/31$ | $8/11$ | $43/57$ |

As an application take a vertex with at most three contacts into one
other cover. A contact there has modulus at least $1/\sqrt3>7/13$.
Thus **any two further bases can be hit through that vertex** in any
dimension. At most two contacts suffice for **any four further bases**
since $1/\sqrt2>21/31$.

## Count the projections

Use unit vectors $u,v$ in the two endpoint ranges, phased so that
$s=\langle u,v\rangle\ge0$. There is nothing to prove if $s=0$.
Call the two remaining covers $B,C$. It suffices that $u,v$ lie in
the spans of $B,C$ and the $k$ additional rows missing both endpoints.
For a projection $P$ put
$$
 t(P)=\operatorname{Re}\langle u,Pv\rangle,\qquad
 U(P)=\|P(u+v)/2\|^2,\qquad V(P)=\|P(u-v)/2\|^2.
$$
Then $t=U-V$, $U(I)=a=(1+s)/2$, $V(I)=(1-s)/2$.
Each of the $k+2$ expansions has total $t$ equal to $s$ and total $U$
equal to $a$.

Classify vertices according to whether their projections are nonzero
on both vectors (**common**), just one (**exclusive**), or neither.
Only common vertices contribute to $t$, and all common vertices in
these expansions are in $B,C$. Give each vertex its number $m$ of
memberships in the $k$ additional rows. If a common vertex of $B$
and one of $C$ have counts summing to at least $k$, they are orthogonal.
Indeed a contact implies disjoint memberships, and in this case
they would give a transversal hitting every row. Any two distinct
vertices with counts summing to more than $k$ are orthogonal by a
shared membership.

For each $j=0,\ldots,k$ the following vertices form an orthogonal set.

* In $B$ take common vertices with $m\ge j$ and exclusives with $m>j$.
* In $C$ take common vertices with $m\ge k-j$ and exclusives with $m>k-j$.
* In the two endpoint covers take exclusives with $m>\max(j,k-j)$.

Sum the $k+1$ bounds on $U$ given by these sets, each at most $a$.
Each common vertex occurs $m+1$ times. Exclusives in $B,C$ occur
$m$ times and those in the endpoint covers occur $(2m-k-1)_+$ times.
Subtract the sum of $U$ over the $k$ additional rows, which equals
$ka$. Let $F_m$ be the total $U$ on endpoint-cover exclusives with
membership count $m\ge1$. Since the common vertices contribute at least
$2s$ in $B,C$ together, we obtain
$$
 2s-a\le \sum_{m=1}^k \min(m,k+1-m) F_m.                     \tag{2}
$$
At $k=0$ this proves the claim. Assume $k\ge1$ below.

## Bound the exclusive mass

Let $H$ project onto the common vertices of membership $k$.
They are mutually orthogonal. Write $t=t(H)$. Taking just the common
vertices of the sets for $1\le j\le k-1$ and summing their $t(P)$ gives
$$
 ks-t\le(k-1)a,\qquad 1-t\le(k+1)(1-s)/2.                  \tag{3}
$$
Each common vertex occurs $m$ times in that sum except those of
membership $k$, which occur $k-1$ times. Also $t\le1$. If $s=1$ the
vectors coincide and all exclusive masses vanish, contradicting (2).
For $s<1$ we have $t<1$.

Every endpoint-cover exclusive with positive membership is perpendicular
to $H$. In the cover of $v$ it is also perpendicular to $v$ and its
$U$ is one quarter of its squared projection of $u$. Put
$p=1-\|Hu\|^2$, $q=1-\|Hv\|^2$. Projecting $u$ off $H$ and then
off $(I-H)v$, and interchanging $u,v$ for the other cover, gives
$$
 \begin{aligned}
 F=\sum_{m=1}^k F_m
 &\le \tfrac14\left(p+q-(s-t)^2(1/p+1/q)\right)\\
 &\le \tfrac12\left(1-t-\frac{(s-t)^2}{1-t}\right)
   =1-s-\frac{(1-s)^2}{2(1-t)}
 \le \frac{k}{k+1}(1-s).
 \end{aligned}                                                \tag{4}
$$
Here $(p+q)/2\le1-t$ and the last step uses (3). A vanishing
denominator $p$ or $q$ implies $s=t$, so drop its term and apply the
second line directly.

For even $k$, the right side of (2) is at most $kF/2$. For odd $k$
it is at most $(k-1)F/2+F_{(k+1)/2}$. These central exclusives all
share a row pairwise. Since $U=V$ on each exclusive vertex, their
total $U$ is at most $V(I)=(1-s)/2$. In either case
$$
 3s-1\le\frac{k^2+\eta}{k+1}(1-s),
$$
which rearranges to (1).

## A lower bound in incomplete representations

Let $D=dr+\delta r$ and $p_{xy}=\operatorname{tr}(P_xP_y)/r$. For
each endpoint intersect its range with the spans of $B,C$ and all
$k$ additional rows. The resulting subprojections $X,Y$ have ranks
at least $r-(k+2)\delta r$, and the proof gives $\|XY\|\le c_k$.
Now
$$
 P_xP_y-XY=(P_x-X)P_y+X(P_y-Y)
$$
has rank at most $2(k+2)\delta r$. By the singular value min-max
principle, at most this many singular values of $P_xP_y$ exceed $c_k$.
All are at most one, and at most $r$ are nonzero. Therefore
$$
 \boxed{\quad p_{xy}\le c_k^2+2(k+2)(1-c_k^2)\delta.\quad}
$$
This is a linear inequality in the same variables as the
[pair-cover lower bound](pair_cover.md). It requires no assumption
on the phases of the representation.
