# When all five bases have gaps four, four, seven

Use the required family of a smallest real counterexample through
order 30 and $h_x=5$, with every projection class of size at most
three. Consider the first row of [§31](fifteen-tests.md) for
**all five** survivors. These are exactly the orders with only
five marked positions.

Number slots by steps of four in angular order. Each survivor
occupies three consecutive slots, so the five triples tile the
circle. Write them $L_i,M_i,R_i$ in slot order, $i$ modulo five.
Write $a_i,b_i$ for the angular excesses over a right angle from
$L_i$ to $M_i$ and from $M_i$ to $R_i$, and $\delta_i$ for
the excess from $R_i$ to $L_{i+1}$. Thus
$$
 a_i,b_i>0,\quad \delta_i\ge0,\quad
 d_i=a_i+b_i,\qquad \sum_i (d_i+\delta_i)=\pi/2.
$$
The only repeated classes are doubles at $\delta_i=0$. Write
$D$ for their number, at least one by [§19](minimal-family.md).
Write $k$ for the number of direct contacts $R_i\perp L_{i+1}$.
They have $\delta_i>0$.

**Proposition 78.1.** There must be at least two further projection
lines in the interiors of the intervals described below, each
carrying an active alternative pair at $x=1$. They cost at least
five rays beyond the poles in required frames, the survivor rays,
$x$ and the payments for the $5-D-k$ missing spacing contacts.
In particular
$$
 n\ge16+2D+3(5-D-k)+5,\qquad D+3k\ge6 .
$$
Thus at least one direct contact is compulsory, and at least two
if $D\le2$.

## Two copies of each interval

At $x=1$ keep $L_i,R_i$ in each survivor. Their lines on the
projective circle are separated by $d_i$. In the notation of
[§77](winding-pairs.md), $c_i=\cos d_i$. Mark both the short
interval between these lines and its translate by $\pi/2$.
The ten intervals have disjoint interiors. Indeed modulo $\pi/2$
they are just two copies of the five successive intervals of
lengths $d_i$, separated by the $\delta_i$. The line of $M_i$
lies inside the translated copy at distance $a_i$ from its start.

Take the contradictory component $J$ of §77. For each survivor
pair in $J$, cut both copies of its interval at all endpoint
lines of $J$. Call the distinct interior cuts **splits**. They
can only come from pairs at poles. In calculating $T_J$ we can
insert the boundaries of the intervals as extra cuts, and drop
all cosine factors outside these intervals. Each unsplit copy
now contributes one, including its denominator $c_i$. A copy
split once at distance $s$ contributes at most
$$
 \frac{\cos s\cos(d_i-s)}{\cos d_i}
 \ \le\ \frac{1+\sec d_i}{2}.
$$
With no splits $T_J\le1$. If the splits are all in a single
copy their contribution is strictly below $\sec d_i$, even with
several cuts, since every piece has positive length. Both cases
contradict §77. Thus **at least two copies must split**.

## What the splits cost

Each split needs a new pole and a pair there. The only original
ray that can belong to this pair is $M_i$, at its particular cut
on the translated copy. This costs at least two new rays per
split, three if no original belongs to its pair. Distinct lines
use distinct poles and disjoint alternative pairs.

Suppose the cost is only four. There are exactly two splits,
each using a middle ray, so they belong to different survivors
$i,j$ with $d_i\ge d_j$. Put $u=\sec d_i$ and $v=\sec d_j$.
Then
$$
 1<u,\qquad v\le\sqrt2,\qquad
 u\le T_J\le(1+u)(1+v)/4 .
$$
As $\sqrt2<3/2$, this implies $u<5/3$ and $T_J<5/3$.
But all three heights in survivor $j$ are at least
$1/\sqrt{T_J}$ by §77. Thus both
$\sin a_j=H_{L_j}H_{M_j}$ and
$\sin b_j=H_{M_j}H_{R_j}$ exceed $3/5$, impossible since
$\min(a_j,b_j)\le\pi/8$.

Finally each positive $\delta_i$ without a direct contact
requires a payment by [Proposition 20.3](five-angles.md).
Its two end classes are singletons, and no two such spacings
share an end class. Each costs at least three rays, all in
that closed spacing modulo $\pi/2$. These payments cannot
overlap the interior splits. This proves the proposition.
