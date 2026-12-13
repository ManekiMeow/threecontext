# Opposite signs at the lower end of the repeated-order bound

**Theorem 50.1.** Under [§49](weighted-targets.md), suppose
$n=29+d\le30$. Thus there are no unpaired poles, and the exceptional
two poles in a singleton class from §49 are impossible as well.
Then every opposite pair in a triple has **nonpositive** inner
product when oriented towards $x$. In particular $h=0$.

For $n=29$ this forces exactly four triple classes and $z=0$.
For $d=1,n=30$ it forces $t\ge3+z$.

## A full mark cannot block target 6 cheaply

Take the full mark at 0 paying the outgoing spacing to 4, with
the notation of §49. If it contacts 6, put
$\beta=\pi-(\theta_6-\theta_0)>0$. Then

$$
yH_6=\cos\beta,\qquad H_{14}H_4=\sin(a+\delta),\qquad
yH_4\le\sin a .
$$

Consequently

$$
H_6H_{14}\ \ge\
\cos\beta(\cos\delta+\cot a\sin\delta)
>\cos(\beta-\delta).
$$

The strict inequality uses $a+\beta<\pi/2$ since 4 precedes 6.
Thus $6,14$ is a strictly positive distance-seven pair. Target
6 was already set aside in §49 unless $6,14$ is itself one of
the $h$ strictly positive opposite pairs.

## When could the sign count leave any room for $h$?

There is at most one unit of slack in §49, including $L+h-f$.
We sharpen [§48](coplanar-windows.md) slightly. In the coplanar
window for a mate of outgoing position 0 the four positions are
$13,14,0,1$. The path of possible nonnegative edges is

$$
10,\ 3,\ 11,\ 4 .
$$

Position 11 is in the class of 0, either a middle member of a
triple or in a double. Thus it cannot belong to a strictly positive
opposite pair. The central edge of a path can **never** be such
a pair, by reflection also for an incoming member.

Recall the number of missing labels $m$ in §48. If $m\ge1$
then $L\ge f$ by its proof. If $m=0$ there is at most one run.
For a single mark in the cycle, the two edges around the position
corresponding to 11 both contribute to $D$, so $L\ge1$.
For two consecutive marks the two central edges of their paths
are consecutive in the four-edge list and both contribute to $D$.
Thus $L\ge1$ and $L\ge2$ unless **both** exterior edges are strictly
positive opposite pairs.

It follows that $h>0$ requires either

1. $h=1$, $L=f$, or
2. $h=2$, $f=2$, $L=1$, with two such exterior edges.

In either case there is **no** further slack in §49. In particular,
each class counted in $h$ must actually use the additional unit
there. For outer members 0 and 7 this requires a marked lower ray
to block 6 or 1. Even for a half mark, blocking its additional
distance-six target only compensates for the smaller mark weight.

## Neither case attains the extra unit

In case 1, take the mark blocking 6 to be at 0 by reflection.
It cannot be full by the first calculation, since $6,14$ would
be a second strictly positive opposite pair. For a half mark
there must be a second lower ray at 4. Its class is different,
and there are no active alternatives at singletons. Thus this ray
has an extra mate. That mate cannot also be marked since their
two original heights have product at most one if both directions
are occupied. The pair needs three remaining targets for equality
in §49. But the lower member has only 10 and 13 available, and
its mate only 3, 5 and 6 by the reflection of §46. Only 6 can
cover residue 1. This duplicates the target at 0's mark, impossible.

In case 2, choose reflection and origin so the four-edge list is
$10,3,11,4,12$ and the first window is $13,14,0,1$. To see the
orientation, its exterior edge $10,3$ forces the internal vertex
11 to be the one in the mate's own class. Thus the window is the
outgoing case above. The other window is $6,7,8,9$, since its
central edge is $11,4$. The class with opposite members 3 and 10
can earn its additional unit only by blocking 9 or 4. Position 4
is in $D$, and 9 is already blocked by the second window's mate
whose own occurrence is 7 or 8. Again equality is impossible.

This proves $h=0$. Each charge now requires a pair of two extras.
One pair cannot contain two lower replacements pointing as opposite
members since the original height product is at most one. Thus
$2p\le Q$, including when marks split. Substituting $n=29+d$
gives $2t\ge7-d+2z$, and [§45](triple-order.md) gives $t\le4$.
