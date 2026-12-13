# The two cases with the most charges

**Theorem 72.1.** Under [§59](only-frames.md) the only remaining
counts $(t,z)$ are **$(3,0)$ and $(4,1)$**.

By §§65–69 we need to exclude $(3,1)$ and $(4,2)$. In either
case $Q=14-2t$ and $p=10-2t+z$ give $Q=2p-2$. By
[§71](one-positive.md) there is exactly one positive opposite
class. At most two marks have a survivor or marked mate, since
both kinds require that class. Every other marked direction
costs two extras. A split requires one more marked direction
than the number of charges. Thus **no mark splits**, both
ends of the positive triple are marked, and every other mark
is in a pair with an unmarked extra. No spare remains.

## The switch still works

Let $P=p-2$ be the number of these latter pairs. Set aside the
positions $D$ of §48 and the direct distance-six contacts. The
two marks at the positive triple cannot block a remaining
target. Each would need a **second** positive triple by §68.
Every other lower marked member has a higher mate since its
original opposite product is at most one. It is possible for
the lower member to cover a remaining target, but only at a
specific position of the positive triple.

We first check how this last possibility changes the
two-target lists of [§60](second-mate.md). Take an outgoing
lower mark at **angular** index 0. Its only possible remaining
target is 6, requiring the positive triple with outer members
6 and 14. Its mate at 7 cannot also hit 1 in the same basis.
In fact it cannot hit 13 either.

Indeed the two triples are $6,10,14$ and $7,11,0$. In slots
there is just one singleton between them, at angular position
3. Write $y$ for the lower height at 0 and $w$ for the one
at 14. Use angles
$$
 \theta_0=0,\quad \theta_{13}=-\alpha,\quad
 \theta_{14}=-\beta,\quad \theta_3=\pi/2-\gamma .
$$
Here $0<\gamma<\beta<\alpha<\pi/2$ by the order and the positive
spacing at 14. The contact at 6 gives $yH_6=\cos\beta$.
The mark at 14 has a survivor or marked mate at 6, so
$w\ge1/H_6$. But $wH_3=\sin(\beta-\gamma)$, and a contact of
the mate at 7 with 13 would give $H_{13}=y\cos\alpha$. Using
the basis of 3 gives the contradiction
$$
 \frac{\sin(\alpha-\gamma)}{\cos\alpha}
   =yH_3\le\cos\beta\sin(\beta-\gamma).
$$
Thus whenever the lower member hits a remaining target, the
whole pair reaches **only that target**.

## The number of pairs assigned two targets

Assign each remaining target to one pair that covers it.
Their number is at least $15-8-2z=2P-1$. Each pair must
therefore get at least one assignment, and at least $P-1$
pairs must get two. By the preceding argument the latter
always use their higher mate. Normalize such a pair to the
outgoing mark at 0, with higher mate at 7 covering 13 and 1.

The switch at 1 in [Lemma 60.2](second-mate.md) still forces
a higher mate pointing as 10. Indeed no other lower ray can
block 1 since its pair would then have no assignment left.
Any other higher blocker of 1 already points as 10. Otherwise
the switch proof applies verbatim, since the extra rays of the
positive class are lower and the exclusions there apply to
every lower copy in the window. The pair at 10 cannot be
assigned two targets. For that it would need both 1 and 4.

If $P=3$ at least two pairs are assigned two targets each,
leaving only one possible pair to supply the higher mate just
forced. To force the same higher direction 10, the two pairs
would need outgoing 0 and incoming 5 by the switch and its
reflection. The three higher directions $7,13,10$ then belong
to three different triples, since no two are opposite. But
$P=3$ means $t=3$, with only two nonpositive triples.

## Two pairs and three targets

Thus $P=2,t=4,z=2$. Exactly three targets are assigned. In
the normalization above the last target is either 4 from the
higher mate at 10 or a target of its lower member. An incoming
lower at 2 could hit 11 only if $3,7,11$ were the positive
triple by §68, overlapping $7,11,0$. An outgoing lower at 3
could hit 9 only if $9,13,2$ were positive.

Now the other twelve positions must split into four disjoint
nonnegative long pairs and two disjoint direct distance-six
contacts. Work in **angular residues modulo five**. Either
choice 4 or 9 for the last assignment gives residues $3,1,4$
for the three targets. The four long pairs use two positions
of each residue, less one at each residue of the positive
opposite pair. The direct distance-six contacts therefore have
endpoint multiset
$$
 \{0,2\}\ \text{together with the two positive opposite residues}.
$$
Since 0 and 2 cannot pair at distance six, the two additional
residues must be neighbours of 0 and 2 respectively. They
must also be non-neighbours of each other. Thus they are
$1,3$ or $1,4$. This rules out $9,13,2$ with outer residues
$4,2$. The three assignments are exactly $13,1,4$.

## The impossible partition

Now work modulo **three**. Only 7 and 10 remain in their
residue. They are three steps apart, so both need long pairs.
Their partners must have different residues modulo three.
Indeed the other two long pairs go between the other two
residues, and distance six pairs within a residue. Each of
the other residues started with five positions.

The possibilities for 7 and 10 are therefore respectively
$0,2$ or $14,3$. The first repeats the same long-pair label
modulo five. Thus $7,14$ and $10,3$ are forced. The long pair
between basis residues 0 and 2 is needed since it was not the
positive opposite pair. Only $5,12$ is still available.

This leaves $0,2,6,8,9,11$. Positions 6 and 11 have no long
partner left, so need 0 and 2 respectively at distance six.
The last two positions 8 and 9 are adjacent. This contradiction
proves the theorem.
