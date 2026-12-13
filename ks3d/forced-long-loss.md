# A saved full mark forces a loss

Use [§73](middle-residues.md), with $Q=2p$, the positive
triple in slots $0,1,2$ and $c$ saved directions. Write $s$
for the number of split charges. The $p+s$ marked directions
cost at least $2(p+s)-c$ rays, so $2s\le c\le2$.

**Proposition 74.1.** There is at most one saved full mark.
Consequently either $c=1,s=0$ or $c=2,s=1$ with one of the
two half marks saved.

## The long pair across the opposite end

Suppose a saved full mark points as 2. Its height $y$ satisfies
$$
 yH_0\ge1,\qquad yH_3\le X_2 .
$$
The first inequality holds since its mate is original or lower.
As $H_{13}H_3=F_{13}=\sin(a_{13}+a_{14}+a_2)$, we obtain
$$
 H_{13}H_0\ge F_{13}/X_2>1 .
$$
Here $a_{14}>0$ because the triple starts at 0. Thus $S_{13}$
is strictly positive and its endpoints count in $D$. In particular
**0 is in $D$ exactly once** since its other long pair is the
positive opposite pair. But for target 0 the original 13 is no
blocker. Only a replacement can supply this contact. Reflecting
by $j\mapsto 2-j$, a saved full mark at 0 gives the analogous
loss at 2 in $S_2$.

## Removing the position

Delete 0 from the allowance $D$ when the mark at 2 is saved
and full, and similarly delete 2 for a saved full mark at 0.
With $\ell$ such marks the new size is $8-L-\ell$. For targets
outside this smaller allowance and the direct distance-six
contacts, use the assignments of [§71](one-positive.md).

* No original blocks a deleted target at long distance.
  The other direction is on its own line, and a replacement
  in the required direction cannot itself carry a saved mark
  since all saved marks lie on the positive triple.
* A saved full mark has no contribution to the old remaining
  targets, since it would require another positive triple
  by §68. It cannot block either outer position of its own
  triple. In particular the iterative step of §71 is unnecessary.
* All the other budgets of §71 apply. In the split calculation
  the middle position 11 in its angular normalization is still
  never deleted. The estimates for pairs with an unmarked extra
  already allowed all possible long contacts.

Thus with $f$ counting unmarked survivor mates assigned three
targets, [§70](consecutive-triples.md) gives
$$
 15\le 8-L-\ell+2z+2(Q-p)+f
     =16-\ell-(L-f),\qquad f\le L.
$$
This proves $\ell\le1$. By §73 we have $c\ge1$. The two
halves of one split cannot both be saved, since they belong
to different triples. The stated alternatives follow.
In either case $\ell=1$, $L=f$ and **all budgets must be
attained without duplication**.
