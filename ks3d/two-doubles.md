# Excluding two double classes

**Theorem 47.1.** In the repeated order of [§46](repeated-budget.md)
there is at most **one** double class.

Suppose $d=2$. We have $t\le3$, $p=8-2t+z$ and $q-p=2-z$.
There is at most $1-z$ slack in §46. Throughout this proof the
contribution of a pair is $c+3m$ as in that section. A loss means
that its contribution falls below the allowed amount, or that
an allowance goes unused.

## All marks are full

The pole alone at a singleton would lose three units, so none is
present. A pair of two extras with one half mark and no other mark
contributes at most $3+3/2$, losing at least $3/2$ out of six.
With marks at both ends including a half, §46 gives at most
$2+3(3/2)$ or $3+3$, losing at least $3/2$ out of eight.

Thus both halves of a split mark would be on mates of survivors.
If the two marked directions are at 0 and 4, their original mates
are at 7 and 12, in the same survivor. The heights of 7 and 12
have product strictly below one. The two replacements would
therefore have product above one and cannot be perpendicular.

## A strictly positive opposite pair loses at least one unit

Count a loss of one for each unused outer direction in the $2h$
allowance. With two marks in a class counted by $h$, if a pair
of two extras has one or both, the loss is at least one there
by §46. It remains to consider two marked mates of survivors.

Label the outgoing direction 0 and the incoming direction 7.
Write $H_j$ for the original heights. Then $H_0H_7>1$. The two
lower mates have only 6 and 1 respectively as possible remaining
targets. They cannot block both. Let $\alpha$ be the angle from
0 to 1 and $\beta$ the angle from 6 to 7. The two contacts would
give

$$
H_6=H_7\cos\beta,\qquad H_1=H_0\cos\alpha,\qquad
H_1H_6=\cos(\alpha+\beta)
$$

where the last equation uses their common survivor and the opposite
directions at 0 and 7. This contradicts
$\cos(\alpha+\beta)<\cos\alpha\cos\beta$. Hence at least one unit
is lost. We obtain $h+z\le1$.

If $h=0$ all $p$ marks need separate pairs of two extras, so
$8-2t+z=p\le q-p=2-z$. This forces $t=3,z=0$. If $h=1$ we
already know $z=0$. In either case there are exactly two places
in the budget beyond the marked rays.

## The residues available to a pair

We use the following consequences of §46 for pairs using **one**
of the two remaining places.

* Such a pair consists of a marked lower ray and an extra mate,
  or of a survivor and its unmarked extra mate. If its first ray
  points as an outgoing member at $s$, then the pair can cover only
  the three residues **outside** $\{s,s+2\}$ modulo five. For an
  incoming member the omitted residues are $\{s,s-2\}$. A middle
  member's mate covers at most two targets.
* If three targets are covered, the spacing at that end needs
  an extra ray. For a marked lower this is immediate. For a
  survivor at outgoing position $s$, contact with the original
  $s+4$ would preclude its mate from covering $s-1$ in that same
  basis. But $s-1$ is one of the mate's three targets. Reflect
  for an incoming member.
* At a triple the omitted residues are the residues of its two
  outer members. At a double the omission rule applies separately
  on each of the two lines. At a common spacing $s,s+4$ the two
  facing lines have omissions $\{s,s+2\}$ and $\{s+2,s+4\}$.

## No strictly positive opposite pair

Here $p=2$, so we have two marked pairs of two extras. If each
marked ray contacts an original at its spacing, together they
cover at most four remaining targets by §46. We need at least five.
Thus one spacing uses a marked ray and an extra of the other pair.
The other extra must be the unmarked mate, since an oriented
direction can pay at only one spacing and we have no split marks.
It is on an outer line of a triple, since both it and its mate
point as occurrences. The two pairs therefore have a common omitted
residue as above.

This is impossible even if there is slack in the ten distance-seven
targets set aside in §46. A given basis is in just two non-neighbouring
basis pairs, so at most two of its three members can be set aside.
There are no direct distance-six contacts since $z=0$. The common
omitted residue needs at least one target.

## One strictly positive opposite pair

Use 0 and 7 again for this pair. There is no slack beyond the one
unit lost there. Exactly eight distinct targets are set aside at
distance seven. The remaining multiplicities in residues $0,1,2,3,4$
are respectively

$$
(2,1,2,1,1),
$$

since the non-neighbouring pair of residues 0 and 2 was unavailable.
Exactly one target in residue 1 is supplied by the marks using no
spare place. Indeed two marks in a single pair give at most one such
target, and we saw the same for two marked survivor mates. A single
marked survivor mate can also only supply this residue. There are
no marks using no spare place outside this class.

For detail, an unmarked pair of two extras would lose at least
one further unit, and an unused place would lose three. Thus both
spare places are in separate pairs of the form just discussed.
Together they cover at most six, so they must each cover three,
leaving exactly the one target above. The two triples of residues
must be $\{0,2,3\}$ and $\{0,2,4\}$, with omitted pairs
$\{1,4\}$ and $\{1,3\}$. Neither line can be in the class of
0 and 7, whose omissions would be $\{0,2\}$.

Each triple of covered targets requires an extra at its facing
spacing. It must be at the **other** end of that spacing, in
addition to any marked ray on its own line. Indeed a marked
ray contacting an original would cover at most two with its
mate. In the survivor case there is no further extra on its line,
since the three lines in use have different omitted pairs.

The neighbouring line must share one omitted residue. Thus it
cannot be the line of 0 and 7. It has to be the other one of the
two spare pairs. The two classes are distinct, since a spacing
joins distinct classes. They share only one spacing since there
are at least five classes. Consequently both claims concern that
same spacing. Each pair must have a marked ray at its facing end,
since an unmarked survivor mate points away from that end and there is
no other extra on the line. This would split the mark between
two lower rays, which was excluded. This completes the proof.
