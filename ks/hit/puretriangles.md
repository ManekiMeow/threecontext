# Four crossings cannot all be doubles

Suppose four crossings each have one label on each side.
Use the [angle notation](pure.md), in particular
$g=\operatorname{tr}(Z^2-Z)$ is the sum of squared overlaps on
ordered pairs of distinct crossings. Put
$$
 b_x=\langle x,Ox\rangle,\qquad
 B=\sum_x b_x=4+g-A_0-B_0 .
$$
We will use
$$
 g-B>5/4 .                                                    \tag{1}
$$
In fact $g-B=A_0+B_0-4=a+b+L-4$, so the [angle proof](pure.md) gives
$g-B\ge (3-\sqrt{r_A})a+(1+\sqrt{r_A})b-4(1+\sqrt{r_A})$
directly from its lower bound for $L$, and all the case estimates
there apply unchanged since the [crossings are independent](four_independent.md).

## An edge estimate

For any contacting pair $x,y$ of crossings put
$h=\langle x,y\rangle$ and let $J$ project onto the common crossing
neighbours. They have the same two unused labels and so are orthogonal
to one another. Put $c=\langle x,Jy\rangle$. Then
$$
 3|h-c|+|c|\le1,\qquad b_x b_y\ge |c|^2.                    \tag{2}
$$
Indeed, take the projections $R,T$ onto the members of the two unused
singleton lists seeing both vertices, as in the
[triangle-free proof](triangle.md). Their matrix elements between
$x,y$ are $h$. The shared portion of the two lists is exactly $J$.
Every remaining cross-list pair is orthogonal, since a contact
completes $x,y$ to a transversal. Thus the four mutually orthogonal
pieces $J,R-J,T-J,I-R-T+J$ have matrix elements $c,h-c,h-c,c-h$,
so Cauchy gives the first inequality. Also
$\langle x,Oy\rangle=c$ since the terms from $E,F$ exactly cancel
the two endpoints in $Z$. Positivity of $O$ gives the second.

There is a triangle, and no four-clique since only three labels are
available on each side. Suppose first there is only one triangle.
Its largest edge modulus $a$ satisfies $3a-2a^2\le1$ by (2),
so $a\le1/2$. Write $b,c$ for the two other moduli.
Summing $b_x+b_y\ge 2\sqrt{b_x b_y}$ on its three
edges gives $B\ge ab+bc+ca$. The at most one extra edge has modulus
at most $1/3$. Thus
$$
 g-B\le2(a^2+b^2+c^2)-ab-bc-ca+2/9\le3/4+2/9
$$
by separate convexity on $[0,1/2]^3$, contradicting (1).

## Two triangles

Let $x,y$ be the common edge and $z,w$ the two noncontacting tips.
Rephase to make $h=\langle x,y\rangle>0$, so $h\le7/13$ by the
[pair bound](../pair_labels.md). Put
$$
 t=\operatorname{Re}\langle x,(P_z+P_w)y\rangle,\quad
 S=\sum_{j=z,w}(|\langle x,j\rangle|^2+|\langle y,j\rangle|^2),
 \quad m=b_x+b_y.
$$
We have $m\ge 2t$ by (2). For each tip $j$ its two incident edges
have moduli $a,b$ satisfying $3a-2hb\le1$ and $3b-2ha\le1$
by (2). Thus $a,b\le1/(3-2h)$ and
$$
 S\le4/(3-2h)^2,\qquad
 B\ge m+h^2 S/m.                                           \tag{3}
$$
Indeed $b_x b_j\ge h^2 b^2$ and $b_y b_j\ge h^2 a^2$, so $m>0$
and adding gives the second bound.

If $h\le1/3$, (3) gives
$g-B\le 2(h^2+S-h\sqrt S)$.
By convexity in $\sqrt S$ test zero and $2/(3-2h)$.
At the latter value the expression in parentheses is at most
$4/(3-2h)^2-h/3$, which is convex in $h$ and strictly below $5/8$
at both endpoints of $[0,1/3]$. This contradicts (1).

Now $h\ge1/3$. Set $K=9+6h+4h^2$. We claim
$$
 18h m\ge36h t\ge K S-4.                                  \tag{4}
$$
For each tip $j$ write $u=\langle x,j\rangle$,
$v=\langle y,j\rangle$. By (2),
$3|u-hv|\le1-h|v|$. Squaring and using
$|v|\ge(3-2h)|v|^2$ gives
$$
 18h\operatorname{Re}(u\bar v)\ge9|u|^2+(4h^2+6h)|v|^2-1 .
$$
Swap $u,v$ and sum both inequalities over both tips to get (4).

If $h\le1/2$, we have $S\le1$ and
$$
 2S-m\le\frac{(36h-K)S+4}{18h}
 \le\frac{36h-K+4}{18h}\le1 ,
$$
since $36h-K\ge0$ on $[1/3,7/13]$ and $K-18h-4\ge0$ on
$[1/3,1/2]$. As $S/m+m\ge 2\sqrt S\ge2S$, (3) gives
$$
 g-B\le2h^2+(1-h^2)(2S-m)\le1+h^2\le5/4.
$$

## The larger common edge

Suppose $h>1/2$. An additional estimate comes from the
[exclusive mass proof](../pair_labels.md). The common vertices
carrying both missing labels there are exactly $z,w$, so its $t$
is the one above. With $k=2$, (2) and the upper bound for $F$ in
that proof give
$$
 (3h-1)/2\le 1-h-\frac{(1-h)^2}{2(1-t)},\qquad
 t\le T=\frac{2-3h-h^2}{3-5h}.
$$
Put $d=h-1/2$ and $W=(4+36hT)/K$. Then (4) gives
$$
 S\le W\le1-3d,\qquad
 2S-m\le\frac{(36h-K)W+4}{18h}=2W-2T\le1-d.
$$
For the two numerical inequalities the differences, multiplied by
$2(3-5h)K$, are respectively
$$
 (2h-1)(60h^3+70h^2+179h-111),\qquad
 (2h-1)(12h^3+30h^2+193h-105),
$$
both nonnegative at and above $1/2$.

For $S\le1/2$ use $g-B\le2(h^2+S-h\sqrt S)$ as before.
At $\sqrt S=0$ or $1/\sqrt2$ this is strictly below $5/4$.
Otherwise $S/m+m\ge2\sqrt S\ge(2+3d)S$ by $S\le1-3d$.
Thus
$$
 g-B\le2h^2+(1-h^2)(2S-m)-3d h^2 S
 \le 5/4+d(d-h^2/2)\le5/4,
$$
the last contradiction.
