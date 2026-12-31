# Weighted size of the union of two lists

In any positive three-context GHZ realization take two distinct events of
probabilities $p_1,p_2$ in one context. Let $\mu$ be the mass
of the union of their neighbor lists in **one** other context.
Use any triangle-free extension. No condition on context sizes,
dimension or field is needed. Write $h=\sqrt{p_1}+\sqrt{p_2}$.
For every $-1/2<k<3$,
$$
 (1+2k)(3-k)^2 h^2
 \le 4(1+k)\big[1+(4\mu-2)k+k^2\big].
$$
In particular, if $\mu\le1/2$, taking $k=1/14$ yields
$h^2\le2955/6724$ and $p_1+p_2<11/50$.
At $\mu=1$, taking $k=-5/17$ yields $h^2\le108/343$.
For either statement on $h$, if its upper bound is $H\ge1/3$
then $p_1+p_2\le1/9+(H-1/3)^2$ by convexity and the cap.
For example $\sqrt{2955/6724}<663/1000$ suffices for the first
numerical conclusion.

## Reflection proof

Let $w$ be the vector of square roots of target probabilities.
Use the unit event frames phased toward the state. Let $F_i$ be
the two source rows of the reflection through the third context
compressed between the frames. Take real parts after reflecting.
The two-row matrix is a contraction. Let $Y_i$ equal $w$ with signs
reversed on the list of row $i$. The state equation and triangle
freedom yield $(F_i,w)=\sqrt{p_i}$ and $(F_i,Y_i)=3\sqrt{p_i}$.
Indeed on a listed contact the reflection entry is the negative of
the real part of the direct overlap.

Put $F_\pm=(F_1\pm F_2)/\sqrt2$ and similarly $Y_\pm$. Set
$s=(F_+,w)=h/\sqrt2$, $z=(Y_+,w)$ and $\rho=(Y_1,Y_2)$.
Counting the two list memberships gives
$\rho=3-4\mu-\sqrt2z$. Indeed if $a,b$ are the individual
masses and $u$ the common mass then
$\rho=1-2(a+b)+4u$, $\sqrt2 z=2-2(a+b)$ and $a+b-u=\mu$.

Choose $\alpha>0$, $\beta=\alpha/(1+2k)$. Use
$$
 \|\alpha F_+-Y_+\|^2\ge(\alpha s-z)^2,
 \qquad \|\beta F_--Y_-\|^2\ge0 .
$$
Expanding the squares and using $\|F_\pm\|\le1$ gives
$$
3h\le\frac{\alpha+\beta+1/\alpha+1/\beta}{2}
       -\frac{k\rho}{\alpha}
       -\frac{(z-\alpha s)^2}{2\alpha}.
$$
Substitute for $\rho$, complete the square in $z$ and drop
$-(z-\alpha s-\sqrt2k)^2/(2\alpha)$. This gives
$$
 (3-k)h\le \frac{1+k}{1+2k}\alpha
              +\frac{1+(4\mu-2)k+k^2}{\alpha}.
$$
The numerator of the last fraction is
$(1-\mu)(1-k)^2+\mu(1+k)^2>0$, since $\mu>0$.
Minimizing over positive $\alpha$ proves the result.

## A sharper estimate for complete coverage of one side

Suppose two events $x,y$ in $A$ cover all of $B$. Here use weighted
vectors, write $p=p_x+p_y$ and let $v$ be the mass missed by both in
$C$. Then
$$
 p\le\frac{27v(1-v)}{64-37v}\le
 \frac{27}{(8+\sqrt{27})^2}.
$$
In particular a pair in a ten facing another ten cannot cover either
side while missing at most three positions on the other. The
[eight-row estimate](EIGHT_ROW_STRICT.md) gives $p>1.080319/9$,
whereas for $v\le1/3$ the displayed bound is at most $18/155$.

Write $G$ for the sum of common neighbors in $B$, $g=\|G\|^2$,
and $V$ for the sum of uncovered events in $C$. There is no common
neighbor in $C$, since it would be orthogonal to all of $B$ and
therefore to the state. Let $S,T$ be the sums of first-only
neighbors minus the sums of second-only neighbors, in $B,C$
respectively. Also write $D=x-y$, $F=x+y$ and $m=(F,G)$, taking
real parts. Triangle freedom gives
$$
 (S,T)=-(\psi-G,\psi-V)=-(1-v),\qquad
 \|S\|^2=1-g,\quad\|T\|^2=1-v.
$$
The vectors $S+T,T$ are orthogonal with squared norms
$v-g,1-v$ and products $2p-m,p$ against $D$. Thus
$$
 (2p-m)^2\le p(v-g)K,\qquad K=1-\frac{p}{1-v}.
$$
The orthogonal vectors $V,F,\psi-V-F$ have products $g,m,-m$
against $G$, so Bessel also yields
$$
 m^2\le p g(1-g/v)K .
$$
Here $v\le1-p$ by orthogonality of $F,V$ and $v<1$ by positivity.
If $v=0$ then $G=0$ and the first inequality is impossible.
If $v+p=1$, the last orthogonal component is zero, forcing
$m=0$ and contradicting the first bound with $K=0$. If $v=g$ the
first bound means $2p=m$, also impossible by the second. Taking square roots and writing $a=\sqrt{g/v}$ gives
$$
 2\sqrt p\le\sqrt{vK}\,(1+a)\sqrt{1-a^2}\le
 \frac{3\sqrt3}{4}\sqrt{vK}.
$$
The last maximum occurs at $a=1/2$. Rearrangement gives the first
bound, and optimizing in $v$ gives the second at $v=8/(8+\sqrt{27})$.

When $g=0$ keep $a=0$ in the estimate, giving
$p\le v(1-v)/(4-3v)\le1/9$ as in the
[covered-side identity](FAR_COVER.md#a-covered-side). Thus a pair in
a ten facing a ten that covers either context must have at least one
common neighbor there.

## Complete coverage at 31 events

In a maximal triangle-free extension for $(10,10,11)$ with all
directed degrees at least three, take a pair in one ten covering
a partner context. The maximum degree is [six](SEVEN_SHADOW.md)
and [at most one six goes between tens](SIX_INTO_TENS.md).
The two rows have only the following options up to interchanging them.

| Covered | Degrees there | Degrees on the other side | Misses on that side |
| --- | --- | --- | ---: |
| ten | $(6,5)$ | $(3,3)$ | 5 |
| ten | $(6,5)$ | $(3,4)$ | 4 |
| eleven | $(6,6)$ | $(3,3)$ | 4 |

Indeed there is exactly one common position on the covered side,
none on the other. A six forces a three by the
[results on sixes](SIX_ROLES.md). At least four positions must be
missed by the probability estimate above.

**The other eight rows have incomparable lists on both sides.**
In the four-miss case $v\le4/9$ gives $p\le15/107$. For five misses
use the [five-row bound](FIVE_ROW.md) on the missed positions, which
face a ten. The function above is increasing up to $8/(8+\sqrt{27})$,
so in both cases
$$
p < \left.\frac{27v(1-v)}{64-37v}\right|_{v=4.96687889/9}
 = \frac{600960723062171037}{3922254810700000000}<109/711 .
$$
The eight remaining rows therefore have total deficit
$9p-1<30/79<2/5$. Apply the [chain bound](CHAIN.md) and
[the far-pair argument](PAIR_FIVE.md) to conclude incomparability
and at most one far pair among the eight. With four misses the
deficit is at most $28/107<67/200$, so no two of the eight differ
by [one exchange in both lists](ONE_STEP.md) either.

The argument gives necessary conditions only. It does not show
that any of the three patterns occur.
