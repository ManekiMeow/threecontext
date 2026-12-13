# At least 30 rays for the repeated order

**Theorem 53.1.** In the setting of [§49](weighted-targets.md)
the repeated order with all projection classes of size at most
three requires **at least 30 real rays**. At 30, if there is a
double class then there are exactly four triples, one double,
one singleton and $z=0$.

## The last possibility at 29

Suppose $n=29$. By §§49–50 there are four triples and three
singletons, no extra poles and $h=d=z=0$. Thus $p=2$ and
$Q=5$. Each lower replacement needs its own pair of extra
rays. Neither mark can split, since that would require a third
such pair. There are two full marks and at most one spare ray,
necessarily a mate of a survivor. All active pairs are on
triple classes.

By §51 we have $L\ge1$. If $f=1$, then $L\ge2$ by §48 with
$h=0$, and $L\le2$ by the one unit of slack in §49. Now
Lemma 52.3 leaves $0,6,7,8$ for the two full marks. These cannot
give two disjoint pairs at distance three as required by Lemma 52.2.

Thus $f=0$ and $L=1$, with no further slack. Two disjoint pairs
at distance three are needed, together with two targets of the
spare ray. The latter have distance at most three by §46. The
table of [§52](nine-targets.md) leaves only

$$
\{3,6\},\quad\{7,10\},\quad\{13,14\}
$$

in the last row, with the last pair covered by the spare.
The spare cannot be on a middle line, whose two targets would
have distance two by §33. All extras therefore point as outer
occurrences.

## The forced lines and a flip

The first mark must be outgoing at 5 or incoming at 4. The second
must be outgoing at 9 or incoming at 8. An outgoing position $s$
lies in the triple $s-8,s-4,s$, and an incoming one in
$s,s+4,s+8$. Thus the possibilities are

| mark | outgoing triple | incoming triple |
|---|---|---|
| first | $12,1,5$ | $4,8,12$ |
| second | $1,5,9$ | $8,12,1$ |

Two different triples cannot intersect. Only the incoming first
mark and outgoing second mark survive. The spare covering 13
and 14 points opposite 0 or opposite 12 by §46, hence as 7 or 5.

Use the test for target 10, whose quadrant contains $1,2,3,4$.
Its only conflict is with the extra pointing as 1, the mate of
the second lower replacement. Indeed the target is outside $D$,
there is no direct distance-six contact and every extra's allowed
contribution is already needed without duplication. Switch this
pair to the lower ray pointing as 9. All obligations remain met.

* On its line the switched ray has only its own mate as a
  perpendicular, excluding contact with 1. It cannot contact
  the target 10 already perpendicular to that mate.
* Its mate contacts 7 by the first list of targets. This excludes
  contact of the switched ray with 2 in the same basis as 7.
  Contact with 3 is excluded by the full-mark argument of §46
  (position $9-6$).
* Positions 9 and 4 lie in the same basis. Lowering the height
  at 9 precludes contact with 4, even if 4 is also lowered.
  The only other selected extra that can be in this window is
  the first lower ray at 4. Its mate points as 12 and the spare
  points as 7 or 5.

There is no new conflict. This independent selection contradicts
the required family and excludes order 29.

## A double class at order 30

Here §50 gives $t\ge3+z$. If $t=3$ then $z=0,p=3,Q=6$.
If $t=4$ and $z=1$ then $p=2,Q=4$. Either way every extra
belongs to a full-mark pair. Thus $f=0$, $L=1$ by §§49 and 51,
and there is no other slack. The six positions outside $D$ must
split into three pairs at distance three in the first case, or
two such pairs and a direct distance-six contact in the second.
Both are excluded by Lemma 52.1. This proves the remaining claim.

The result is conditional on the local order. It does not improve
the unrestricted lower bound.
