# A full pair covering two targets requires a second pair

Use [§59](only-frames.md). Thus there are three or four triple
classes, no double classes and no additional poles. Recall that
$h$ counts strictly positive opposite pairs, a different quantity
from the five surviving bases $h_x$. Write $t$ for the number
of triples. As in [§49](weighted-targets.md), set aside the
positions $D$ and the endpoints of direct distance-six contacts.

**Theorem 60.1.** If $h=0$, then $t=4$ and $z=0$. In particular
three triples require a strictly positive opposite pair.

For $h=0$ each charged spacing needs a separate pair of two
extras, by the last argument of [§50](tight-signs.md). Thus
$10-2t+z\le7-t$. It suffices to exclude equality, which occurs
for $(t,z)=(3,0)$ or $(4,1)$. Every extra then belongs to a pair
with one full mark on a triple. Each pair has a lower marked
member and a higher opposite mate, relative to the original
heights in their respective directions. Indeed the original
opposite heights have product at most one. All these alternatives
point as occurrences.

## Why covering two requires another mate

Give each full mark two **possible** targets as in Lemma 52.2,
whether or not the contacts exist. An outgoing mark at $s$ has
$s-2,s+1$, incoming $s-1,s+2$. Only the higher mate can block
a remaining target. Assign each remaining target to one pair
actually blocking it.

**Lemma 60.2.** If a pair is assigned both its targets, then
another pair must list the nearer one among its two possible
targets. Its mate points three steps from the first mate.

Rotate and reflect to put the outgoing lower member at 0 with
height $y$. Its mate points as 7 and contacts 13 and 1. We show
that **another higher mate pointing as 10** is necessary. This
is the mate of a lower incoming 2 or outgoing 3, both listing
$1,4$. If another pair already blocks 1 this follows immediately
from the target lists, since a given direction can carry only
one mark.

Otherwise in the test for 1 switch the mate at 7 to the lower
member at 0. This still meets every obligation. It is compatible
with 1 by angular proximity and has no perpendicular on the
opposite line except the mate just removed. We check the rest
of the window $7,8,9,10$.

Write $\theta_0=0$, $\theta_{13}=-\alpha$, $\theta_{14}=-\delta$,
$\theta_4=\pi/2+a$, $\theta_8=\pi+\eta$, $\theta_9=\pi+b$ using
positive angles in these expressions. All the following inequalities
are strict.

* The contact at 13 gives $H_{13}=y\cos\alpha$. By the basis of 8,
  $yH_8=\cos(\alpha+\eta)/\cos\alpha<\cos\eta$.
* The full mark gives $yH_4\le\sin a$. By the basis of 9,
  $yH_9\le\sin a\cos(b+\delta)/\sin(a+\delta)<\cos b$.
* Positions 0 and 10 are in one basis, so $yH_{10}<H_0H_{10}$.

Thus no original or lower ray in this window conflicts. A selected
higher mate at 8 or 9 would have its lower member pointing
as 0, 1 or 2. The mark at 0 is already used. A lower member at
1 has height below $H_1=y\cos\theta_1<y$, whereas a conflict
with its higher mate requires height $y/\cos\theta_1$.

The last possibility here is an outgoing lower member at 2
with mate at 9. A conflict requires height $w=y/\cos\theta_2$.
But $w>H_1$ and
$$
 wH_6> H_1H_6=-\cos(\theta_6-\theta_1)
             >-\cos(\theta_6-\theta_2).
$$
Indeed six steps span less than $\pi$, and
$\theta_6-\theta_2>\pi/2$ for this mark. This contradicts its
full-mark inequality at 6. Only a higher mate at 10 can stop
the switch, proving the lemma.

## Counting the unused targets

Write $r$ for the number of remaining targets and $p=7-t$ for
the number of pairs. If $A$ pairs are assigned both targets,
then
$$
r-p\le A\le 2p-r .
$$
For the second inequality charge each such pair to an unused
entry of another pair's list, as supplied by Lemma 60.2. These
entries are distinct since the assigned targets are distinct.

* With three triples $p=4$ and $r\ge6$ by [§51](no-seven-matching.md).
  Thus $r=6$, $|D|=9$, $A=2$. The other two pairs each have
  one assignment and one unused entry. The unused entries are
  both among the six targets by the lemma. Consequently **every**
  one of the six has a partner at distance three among those six.
  Every row of [§52](nine-targets.md) has an isolated position
  at that distance.
* With four triples $p=3$ and $r\ge4$. Thus $r=4$, $|D|=9$ and
  a direct distance-six contact accounts for the other two
  positions outside $D$. Two doubly assigned pairs are excluded
  by Lemma 52.1. With one, the pair supplying its unused entry
  has one assignment. These two pairs therefore give **three**
  positions spaced successively by three, since their lists
  are $13,1$ and $1,4$ in the normalization above. No row in
  §52 has such a triple disjoint from a distance-six pair.
  The only triples are $4,7,10$ or $7,10,13$ in row two and
  $7,10,13$ in row three.

This proves the theorem. The case of four triples with $h=z=0$
still allows extras outside the two full-mark pairs or a split
mark.
