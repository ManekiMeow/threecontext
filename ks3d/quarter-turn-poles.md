# The two curves in the four-basis case

**Theorem 15.1.** Suppose a real KS set has $h_x=4$ and at most 30 rays.
Let $p_1,p_2,p_3$ be the squared overlaps of $x$ with the members of one of
the four pole-free bases. Up to permutation either

$$
p_1=1/2,\qquad\text{or}\qquad
\frac{p_1 p_2}{(1-p_1)(1-p_2)}=1/2 .
$$

Equivalently, one height is 1 or one gap is $\pi/4$. This eliminates the
common-normal exceptions in [Theorem 13.1](four-bases.md). The intersection
is the Conway–Kochen shape $(1/2,1/3,1/6)$.

Assume for contradiction that neither condition holds. Use the twelve tests and
cost bounds of [§14](quarter-turn-count.md). There must be a fourth pair of
perpendicular poles, with $r,s\ge1$ pairs of alternatives at the two poles.
It costs $2+2(r+s)$ extra rays, hence $r+s\le4$. Additional poles can be ignored
as in §14.

## Choosing the quadrants at the new poles

Put the new horizontal direction $\theta$ strictly inside the gap $a$ from group
$i$ to $j$, measured from $i$ at zero. Write $c$ for the gap from $k$ to $i$
and $b$ for the gap from $j$ to $k$. Thus $a+b+c=\pi/2$.
At each new pole take the two opposite oriented directions on the perpendicular
line. The lines at the two poles are quarter-turns of each other.

The quadrants in the tests of $i$ and of $j$ both contain the arc from $0$ to $a$,
up to quarter-turns. For $k$, the interval that the quadrant must contain runs
from $a$ to $\pi/2$ through $a+b$. The quadrant can include either $\theta$ or
$\theta+\pi/2$, by moving its left boundary to either side of $\theta$ inside
$(0,a)$. Rotate the chosen quadrant with the four tests of its group.

Thus we can choose either of two lists of required heights at the new poles.
Both poles use the same list. With $H_\ell$ the group heights, write

$$
A=\cos\theta/H_i,\quad B=\cos(a-\theta)/H_j,\quad
C=\cos(\theta+c)/H_k,\quad D=\sin(\theta+c)/H_k .
$$

The lists are $(A,B,C)$ and $(A,B,D)$. Each pole can stop at most two tests per
group, one per orientation, with precisely the listed height. Changing the list
exchanges the two poles' **sets of eligible tests of $k$**. For the six original
poles the selected directions do not change, since the endpoints of the required
interval and the central direction are the only three original lines in the quadrant.

## The weighted shape from §14

First suppose §14 assigned weight 2 to group $I$ and $1/2$ to the others.
We can choose a list in which the height for $I$ differs from 1, and the three
heights do not all lie in one reciprocal pair $\{u,1/u\}$.

* If $I$ borders the new direction, measure $\theta$ from $I$, reflecting if
  necessary. In the notation of the last part of §14 the two bordering heights
  are $\cos\theta/H$ and $\cos(a-\theta)/M$. Both exceed 1 and the latter is
  strictly larger since $M=H\cos a$.
* Otherwise the two bordering groups have the same height $M$ and their gap is
  $b_0=\pi/2-2a_0$, where $a_0$ is the repeated gap of §14. Both required heights
  exceed 1 since $b_0<a_0$ and $\cos a_0>M$. Take the smaller of the two options
  for $I$, at most $1/(\sqrt2 H)<1$. If the bordering requirements are equal then
  $\theta=b_0/2$. Their common value times the third requirement is
  $\cos(b_0/2)/(\sqrt2\sin a_0)=(1+\cot a_0)/2>1$, excluding reciprocity.

At a pole with one pair, at most one heavy test and two light ones can be
stopped if the pair has unequal heights. A pair of height 1 stops only light
tests. Thus the weight is at most three. With two pairs the cost is five.
To exceed it both heavy tests must be stopped. This uses both pairs at the
same reciprocal heights, leaving at least one light group out, so the weight
is still at most five. Three pairs already cost more than the six units of
weight available at a pole. Together with §14 this requires twelve extra rays,
a contradiction.

## Ordinary weights

We now use weight 1 throughout. A pole with $r$ pairs costs $1+2r$ rays.

* With one pair the pole stops at most three tests unless at least two entries
  of the list equal 1. In fact a pair of unequal heights stops at most one test
  per group.
* With two pairs, exceeding the cost of five requires stopping all six tests.
  If a required height $u$ differs from 1, covering both its orientations takes
  both pairs with heights $\{u,1/u\}$. Every entry must then be in this same
  reciprocal pair.
* Three or more pairs cost more than six.

### Can two unit entries be unavoidable?

If exactly one of $A,B$ is 1, choose a third entry different from 1. Indeed
$C=D=1$ would give $H_k=1/\sqrt2$ and $\theta+c=\pi/4$.
Then $A=(1+\cot c)/2$ and $B=(1+\cot b)/2$, neither equal to 1.
With just one unit entry neither pole can exceed its cost. Likewise if neither
$A$ nor $B$ is 1 but either choice for the third entry is 1.

If $A=B=1$, then $\sin a=H_iH_j=\cos\theta\cos(a-\theta)>\cos a$,
so $a>\pi/4$. In particular $H_i,H_j>1/\sqrt2$ and
$H_k^2=\sin b\sin c/\sin a<1/2$. Choose the larger of $C,D$, strictly above 1.
At either original line of $i,j$ a blocker of $k$ has required height
$\cos c/H_k$ or $\cos b/H_k$ respectively. Each is greater than $\sqrt2$:
indeed $\sin b\sin c\le\sin^2((b+c)/2)<\sin^2(\pi/8)$ gives $H_k<1/2$.
Such a blocker needs an extra mate and the mate cannot stop another test of $k$.
The same cost of two rays per test of $k$ applies at the new poles. The four tests
of $k$ thus use at least eight nonhorizontal rays. The two new poles cost two more.
At a new pole these pairs cannot stop $i,j$, whose entries are 1. At an old pole
they cannot either, by the strict product inequality in §14 and because the
height to stop the other group there is at most $1/H_i$ or $1/H_j$, less than
$\sqrt2$. At most one extra ray is left, insufficient for eight tests.

### No unit entry

Both choices of list now have no unit entries. To exceed the cost at least one
pole must have two pairs and stop six tests. If the other has one pair, the two
poles together cost eight and can stop at most nine. Thus all nine must be
stopped, and the remaining three must be stopped at the original poles.
This must hold for **both** lists. The one-pair pole stops exactly one test
of each group. Its missed test of $k$ is different for the two lists, since
the eligible sets exchange. The missed tests of $i,j$ are unchanged. The old
poles would therefore have to stop at least four distinct tests with three
rays. This contradicts §14.

The only remaining possibility is two pairs at each new pole. Together they
cost ten and must stop at least eleven tests. One pole stops all six and the
other stops at least five. At each pole some group is covered in both orientations,
so its two pairs have a common reciprocal pair of heights unequal to 1.

## The last case fails at $x=1$

Select $x$ and all four copies of a group of maximum height $H$. These are
compatible since $H<1$, and $H^2\ge1/2$. If the choices fail to extend, the
[implication argument of §12](rooted-bases.md) gives a chain from one selected
copy to a ray perpendicular to a selected copy. Use a shortest such chain.
Each internal alternative and its mate have strictly larger height than $H$.
This follows from strict increase along implications and the last perpendicular
contact, with equality there removable by truncation. Thus every internal
pair requires two extra rays. Only the four pairs at the new poles can occur.

No implication runs between those two lines because their projections are
perpendicular. On one line there are no implications between different pairs.
Thus there is a single internal pair. Its two members must contact two selected
copies. If the copies have perpendicular projections the two absolute horizontal
inner products have product at most $1/2$, with equality only if they are equal.
If the projections coincide as lines the two absolute products are equal anyway.
Their product is $H^2\ge1/2$, so in either case they are equal. Both members
of the pair would have height 1, a contradiction. This proves Theorem 15.1.
