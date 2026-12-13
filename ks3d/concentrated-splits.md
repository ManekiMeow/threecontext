# All three splits concern one survivor

**Theorem 98.1.** In the real order with five short bases,
the three splits of [§97](no-two-splits.md) must all lie
on the two copies of a single survivor interval.

Suppose both survivors have splits. They cost at least
eight places by §83. With $E\le10$ and two doubles there
are at most two further pole lines. With one double there
is a payment line and at most $9-8=1$ additional line.
Thus at most five pole lines occur. The returning chain
of §94 requires
$$
 T\ge 1/\cos^6(\pi/6)=64/27.
$$

## Locating the two cuts

Write $d$ for the larger of the two survivor angles and
$c=\cos d$. Denote the corresponding survivor by $i$ and
the other by $j$. Put
$$
 t=\frac{1+1/c}{2},\qquad q(c)=\frac{1+1/\sqrt{1-c^2}}2 .
$$
An individual split contributes at most $t$ at $i$, and
at most $\min(t,q(c))$ at $j$. Thus $T\le t^2 q(c)$.

In fact
$$
 1/3<c<13/25 .
$$
The lower bound is §94. For $d\le\pi/4$ even $t^3<64/27$.
On $[\pi/4,\arccos(13/25)]$ the bound $t^2 q(c)$ is
log-convex in $d$. Indeed $1+\sec d$ is log-convex, as is
its reflection $1+\csc d$. At the first endpoint the bound
is still below $64/27$, and at the second it is at most
$(19/13)^2(543/500)<64/27$. This proves the claim and
gives $q(c)<543/500$ throughout the remaining range.

If $i$ had only one split then $T\le t q(c)^2<1/c$,
contrary to §77. If both of its splits were on the same
copy, their joint factor would be at most $\cos^3(d/3)/c$.
Since $d>1$ and $(543/500)\cos^3(1/3)<1$, again $T<1/c$.
So there is exactly one split on each copy of $i$.

## No duplicate at the untranslated cut

Two pairs there would consume at least two more places,
forcing $E=10$, two doubles and just three pole lines.
The splits would have the minimum cost eight before adding
the duplicate, hence one uses a middle member. By §83 this
must be $M_i$. No other interior cuts fit.

A returning chain with three lines requires $T\ge4$, so
$c<2/5$ by $T\le t^2 q(c)$. Fix $M_i$. Its line already
occurs, hence both the pinned ratio and $c^2T$ are at most
$$
 ((1+c)/2)^2 q(c)<(7/10)^2(543/500)<1-2c^2.
$$
This contradicts the pinning inequality (2) of §92.

## Joining the two endpoint walks

There is now just one pole pair at the untranslated cut.
The bound of §96 gives
$$
 1\le c^2 F_i G_i^2 B_j^2
 \le\frac{(1+c)^3}{8c}\,q(c)^2 .
$$
The right side is log-convex in $c$ on $[1/3,13/25]$.
For the first factor the second derivative of its logarithm
is $1/c^2-3/(1+c)^2>0$. The function $(1-c^2)^{-1/2}$
is log-convex, so its sum with one is also log-convex.
At $1/3$ use $q<33/32$, and at $13/25$ use $q<543/500$.
Both endpoint bounds are strictly below one. This proves
the theorem.
