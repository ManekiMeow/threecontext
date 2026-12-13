# Exactly one positive opposite pair

**Theorem 71.1.** Under [§59](only-frames.md), in the repeated
five-letter order of a smallest hypothetical real KS set through
30 rays with all projection classes of size at most three,
$$
 \boxed{h=1.}
$$
The two outer occurrences of exactly one triple have squared
overlaps with the centre summing to more than one.

Recall the $Q=14-2t$ extras and $p=10-2t+z$ charges of
[§49](weighted-targets.md). Use its marks on lower rays,
including the two half marks of each split charge. Call a
marked ray **paired with an unmarked extra** if its opposite
mate is such an extra. All other marked rays have a survivor
mate or a marked mate. In this latter group the height of
the mate is at most the original height in its direction.
In particular the group is confined to the $h$ positive
opposite classes.

## Counting distinct targets a second time

Use the set $D$ of positions at the ends of nonnegative long
pairs other than the $h$ positive opposite pairs. Initially set
aside $D$ and all direct distance-six endpoints. Assign each
other position to a single extra blocking it in the fifteen
tests of §§33 and 46.

Every assignment to a **full** mark with a survivor or marked
mate removes one distinct position from the allowance $D$.
To see this, take the incoming case in **slots** as in
[§69](lost-long-end.md). The triple starts at $j$ and the
assigned target is $j+6$. By §68 the triple starting at $j+4$
is positive. With $\phi=a_{j+2}+a_{j+3}$ the height $y$ of the
marked ray satisfies
$$
 yH_{j+6}=\cos\phi,\qquad yH_{j+2}\ge1,\qquad
 H_{j+2}H_{j+4}>1.
$$
So remove $j+2$ from $D$. This is the opposite occurrence to
the mark, distinct for distinct such assignments since a full
mark hits at most one distance-six target. Its only other long
direction is its own line.

If this removed position has no direct distance-six contact,
assign it too. Blocking it from $j+4$ requires a lowered height
$\cos\phi/H_{j+2}<1/H_{j+6}$, so its mate must be a higher
extra. **Count that blocker in the budget of its own pair**,
even though the position started in $D$. Thus no long blocker
of a removed position can be a mark with survivor or marked
mate. For a new assignment to a full mark with such a mate
at distance six, the only possible direction is incoming at
$j-4$. An outgoing mark at $j+8$ would require a triple starting
at $j+6$ overlapping the one at $j+4$. The triple starting at
$j$ is positive, so the removal argument applies again, as
in §69. Reflect for outgoing marks. Continue until every
removed position is assigned or has a direct distance-six
contact. Every new removal is an outer position in the original
$D$, and no position is assigned twice.

Let $b$ be the number of assignments producing removals.
We may now count at most $|D|-b+2z$ set-aside positions, and
these $b$ assignments cancel the subtraction.

## The other assignments

We show that the remaining assignments number at most
$2(Q-p)+f$, where $f$ counts unmarked mates of survivors
assigned three targets each. In other words each unmarked
extra gets two places, each half mark one, and each full mark
zero, with the $f$ exceptions just specified.

* An unmarked mate of a survivor can cover only three by §46.
  An unmarked pair of two extras covers at most four. Pick any
  occurrence on its line. Neither extra can contact that
  occurrence or its basis mates, by the projection and height
  argument of §65. Use one contact per other basis.
* A marked ray paired with an unmarked extra gives at most
  two assignments for the pair with a full mark and three
  with a half. These bounds include the newly assigned long
  targets. In **angular indices** take the outgoing mark at 0.
  The lower member can hit $6,8,9$ and its opposite mate
  $13,14,1$. The other long direction 7 is on the same line.
  Together the lists use only residues $1,3,4$. A full mark
  excludes 9 and 14 by §§46 and 49, leaving only two residues.
  This proves the bounds even when the lower ray hits 8.
* Consider a half mark with a survivor or marked mate. Take
  the outgoing one at 0, with height $y$, meeting the other
  half at 4 with height $w$. The original opposite members
  7 and 12 lie in one basis. Thus $yw=H_7H_{12}<1$, and
  $yH_7\ge1$ implies $wH_{12}<1$. The other half therefore
  **has an unmarked extra mate**. It is covered by the preceding
  bullet and cannot be the partner of any other split.

  The half at 0 can be assigned only 6 and 9, since long
  assignments with this kind of mate were excluded above.
  If assigned both, its extra assignment costs the pair at 4
  one of its three places. Indeed that pair's only possible
  assigned target in residue 1 is 6. The member pointing as 4
  could contact 11 at long distance, but 11 is the middle
  member of the triple at 0. Such a lower contact would place
  11 in $D$, and only outer members were removed. Its mate
  has just $3,5,6$ available. This proves the budget, including
  splits by reflection.

Finally [§70](consecutive-triples.md) gives $f\le L$ with
$L=10-2h-|D|$. Consequently
$$
 15\le 10-2h-L+2z+2(Q-p)+f
     =18-2h-(L-f)\le18-2h .
$$
This proves $h\le1$, and [§64](no-nonpositive-order.md) proves
the opposite inequality. In particular the total remaining
slack, including $L-f$, is at most **one**.
