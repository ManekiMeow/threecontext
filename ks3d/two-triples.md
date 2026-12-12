# The repeated word forces two triple classes

**Theorem 34.1.** Under the hypotheses of
[§33](repeated-word.md), at least two classes have size three.

By [§31](fifteen-tests.md) the number $r_3$ of triple classes
satisfies $5r_3\ge r+2$, where $r=m_x$. If $r_3=1$, §33 leaves
only $r=2,3$. We sharpen the accounting at those two values.

## Tight costs

Let $g$ count the neighbouring pairs of bases lacking a direct
orthogonality at distance four. There are $14-r$ positive spacings
and $5-g$ direct ones, so

$$
D=9-r+g,\qquad 3D\le30-4r .
$$

Hence $g=0$. Every charged spacing has strictly positive inner
product at its ends by Lemma 32.1. Outside the fifteen occurrences,
$x$ and the $2r$ required poles the budget is $14-2r$.
If the triple class pays for two charges the following allocation is forced.

| $r$ | $D$ | budget | triple class | singleton classes | size-two classes |
|---|---:|---:|---|---|---|
| 2 | 7 | 10 | 2 charges, 2 rays | 4 charges, 6 rays | 1 charge, 2 rays |
| 3 | 6 | 8 | 2 charges, 2 rays | 4 charges, 6 rays | none |

In fact each charge costs at least $3/2$ on average within a class,
except at the triple where it costs at least one. A singleton taking
only one charge or a class in the interior of a spacing costs at
least three for one. At $r=3$ the budget requires equality throughout.
At $r=2$ taking only one charge at the triple would leave six charges
for nine rays, requiring three double-charged singleton classes.
This **additional allocation** has the same cost bound and must
also be considered.

## First remove the one-charge possibility

In that additional allocation the single charge at the triple costs
one ray, necessarily the mate of a survivor on the opposite outer
direction. Each double-charged singleton class spends three rays
and contains just one extra pair. The assignment is fixed by the
rays present. In particular no charge can be moved from its class
to the other end of the spacing. As in §32 every payment is a
contact with a survivor at the opposite end. Thus the extra ray at
the triple is strictly lower than the occurrence it points with,
and the opposite survivor heights have product above one.

Use the fifteen tests of §33. All charged rays are lower than
their corresponding occurrences. The singleton pairs give no
distance-six blockers, since their charged ray already contacts
the other two neighbouring bases and the opposite mate is never
needed as a blocker. At distance seven Lemma 33.2 allows at most
eight targets, as the opposite triple members use up one pair of
bases without being able to block each other. Only the single
charged ray at the triple can add distance-six targets, at most
two. This excludes the additional allocation.

## The two rows of the table

Now both charges at the triple cost just two rays together. Since
the total budget is exhausted, each class must take its indicated
number of charges in any assignment. In particular the extra rays
at the triple cannot be reassigned to a double class or vice versa.
Each charged ray is therefore perpendicular to a survivor at the
other end, and has strictly lower height than the occurrence
pointing the same way. As in §32, the two opposite triple members
have height product above one.

Run the tests of §33, choosing the pole in the quadrant at **each**
required frame through $x$. Again at most eight targets can be
blocked via distance seven by an original occurrence or a lower
replacement. And each charged ray can serve at most **one** of
the two distance-six targets. It already has a contact at $s+4$
or $s-4$, ruling out $s-6$ or $s+6$ respectively. The double-charged
singleton rays rule out both. This leaves two potential targets
at the triple and at most one at a double class.

At the triple the two extras are either mates to each other or
both paired with survivors, so there are no other extras there.
At $r=2$ the double class has an extra mate pointing in a direction
with no corresponding occurrence. Label its class $0,4$ with the
charged ray at 0, reflecting the circular order if necessary. The
mate points a half-turn from 0. A quadrant containing it must lie
strictly between the directions a quarter-turn and three
quarter-turns from 0. Only positions $5,\ldots,11$ can be inside,
since 4 lies at the first boundary and 12 lies beyond the second
by §20. Thus the possible windows start at $5,6,7,8$ with targets
$14,0,1,2$. Target 0 is impossible since its only perpendicular
on this projection line would be its own mate. This adds at most
three targets.

Even allowing $8+2+1+3=14$ targets cannot obstruct all fifteen
tests, proving Theorem 34.1.
