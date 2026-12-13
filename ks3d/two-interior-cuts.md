# Two cuts and the middle members

Use [§78](five-short-bases.md), with the interval copies and
the contradictory component $J$ at $x=1$. Write $i\in J$ for
membership of the survivor pair $L_i,R_i$. Let $T=T_J>1$ and
$$
 E=n-16-2D-3(5-D-k).
$$
Thus $5\le E\le D+3k-1$. In this note and the next two assume
$E\le6$. We will exclude this whole range.

## The allocation of the cuts

**Lemma 80.1.** Exactly two interior cuts occur, in different
copies. There are no further alternative pairs on lines interior
to the ten intervals. If the two cuts concern different survivors,
neither pair has a survivor member.

Indeed two splits already cost at least five by §78. Here and
below the five-ray bound for two splits assumes these are all
the splits of $J$ on copies of survivors in $J$. With three or
more splits, only three costing two each could fit. These would
all use middle members in distinct survivors of $J$.

Let $m$ be the smallest of those three $d_i$. Then $m\le\pi/6$.
Every split contributes at most $\sec d_i$, so
$$
 T\le\frac{\sec^2 m}{\sin(2m)} .
$$
Indeed at fixed sum the product of three secants is maximized
by moving all excess over the lower bound $m$ to one term, by
convexity of log secant. But a middle member satisfies
$$
 H_{M_i}^2=\frac{\sin a_i\sin b_i}{\cos d_i}
 \le\frac{\sec d_i-1}{2}.
$$
For the smallest this gives $T H_{M_i}^2<1$, since
$\sin^2(m/2)<\sin^2 m$ and
$\tan m/(2\cos^3 m)<1$. This contradicts §77.

Thus there are exactly two splits, costing at least five.
Any further interior line would cost at least two. A second
pair on a split line costs two unless it uses a middle member
that the first pair did not use. In the latter case the two
pairs at that line cost four including the pole. The other
split would have to cost two. Then they concern different
survivors.

Whenever the two splits concern different survivors,
$$
 T\le(1+T)(1+\sqrt2)/4,\qquad T<8/5 .
$$
This follows from §78 because the smaller of their $d_i$ is
at most $\pi/4$. If either split pair in $J$ used a middle
member, its three original heights would all be at least
$1/\sqrt T$, so $\sin a_i,\sin b_i\ge1/T>5/8$. This implies
$\cos d_i\le 1-2(5/8)^2<1/T$, contrary to §77. This also
rules out the proposed second pair on a split line.

## An angular comparison

Call the translated copy of the $j$ interval its *middle*
copy. Give a direction in its interior the orientation obtained
by moving the projection of $M_j$ along that interval. Consider
an alternative $y$ on such a split in $J$, pointing this way.
It has positive horizontal dot product with $M_j,M_{j\pm1}$.
It has negative horizontal dot product with $M_{j\pm2}$.
Indeed the turns between successive middle directions are
$3\pi/2+b_i+\delta_i+a_{i+1}$, and moving one inside its
interval preserves this pattern with new positive parts of
$d_j$.

For $i=j+2$ or $j-2$ the magnitude of this last dot product
is $\sin C$, where $C$ is the part of the quarter-circle
**outside** the two intervening steps of the shorter index
path. In particular $C\ge s+\theta$, where $s$ and $\theta$
are the portions of the $j$ and $i$ intervals on this outside
arc, measured from the chosen directions to the respective
boundaries. Thus $0<s<d_j$ and $\theta$ is $a_i$ or $b_i$.

**Lemma 80.2.** Put $X=\sqrt{(T-1)/(T+1)}$. If $T<8/5$
and $\tan s\ge5X/6$, then $y$ cannot be perpendicular to
$M_i$. The same holds if $T<3/2$ and $\tan s\ge3X/5$.

To see this, a contact would require
$$
 \sin(s+\theta)\le \sqrt T\,H_{M_i}.
$$
If $i\in J$, both end heights in that survivor are at least
$1/\sqrt T$. Thus $H_{M_i}\le\sqrt T\sin\theta$. Moreover
$$
 \tan\theta\le \frac{T\cos d_i\sin d_i}{1+T\cos^2 d_i}
 \le X .
$$
The first inequality follows from
$\sin\theta/\sin(d_i-\theta)\le T\cos d_i$ by the end heights.
The fraction increases up to $d_i=\arccos(1/T)$ in the range
at issue, since $\cos^2 d_i\ge1/T^2>1/(T+2)$.
Consequently
$$
 T\ge\cos s+\sin s/X .
$$
The right side increases for $\tan s\le \tan d_j\le
\sqrt{T^2-1}<1/X$. At $\tan s=rX$ it equals
$(1+r)/\sqrt{1+r^2 X^2}$. For $r=5/6$ and $T\le8/5$
this exceeds $8/5$. For $r=3/5$ and $T\le3/2$ it exceeds
$3/2$.

If $i\notin J$, both copies of its interval are uncut by
Lemma 80.1. Retaining their factors in §78 gives
$T\le (1+T)^2\cos^2 d_i/4$. Thus
$$
 H_{M_i}^2\le \frac{(\sqrt T-1)^2}{4\sqrt T}
 \le \frac{(T-1)^2}{16}.
$$
But $\sin s\ge(3/5)X/\sqrt{1+X^2}=(3/5)\sqrt{(T-1)/(2T)}$
already exceeds $\sqrt T(T-1)/4$ for $1<T<8/5$.
This completes the comparison.

## Two different survivors

**Proposition 80.3.** If the splits concern different survivors,
a split pair on the line of $M_j$ cannot block a different
middle member with its ray pointing as $M_j$.

Indeed $T<8/5$, and $T\le(1+\sec d_j)(1+T)/4$. Thus
$\sec d_j\ge(3T-1)/(T+1)$. Each of $s=a_j,b_j$ satisfies
$$
 \tan s\ge\frac{\tan d_j}{1+T}
 \ge X\sqrt{\frac{8T}{(T+1)^3}}>\frac56 X .
$$
The first step uses the end-height ratio as above, now in
the other direction. Lemma 80.2 applies.
