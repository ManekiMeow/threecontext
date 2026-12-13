# Charging the fifteen targets to pairs

We return to any repeated five-letter order in
[§31](fifteen-tests.md), with projection classes of size at most
three. As there, take a smallest hypothetical real KS set through
order 30 and the minimal required family of §19 at a centre with
five survivors. Write $t,d$ for the numbers of triple and double
classes, so $m_x=t+d$. Here assume $d\ge1$.

Index the rays in angular order modulo 15. The residue of an index
modulo five identifies its basis. Orient towards $x$ throughout.
Let $z$ count neighbouring basis pairs for which **all three** inner
products at distance four are strictly positive. Let $h$ count
triple classes whose two opposite members have strictly positive
inner product.

**Theorem 46.1.** Under these hypotheses

$$
3d+z\le7 .
$$

In particular the repeated word has at most two double classes.
The proof gives an additional constraint at equality or near equality.

## Two counts on the five basis pairs

There are $15-2t-d$ strictly positive **angular** spacings in the
step-four order. A zero angular spacing gives perpendicular
projections, hence strictly positive inner product in space.
Each neighbouring basis pair has at most one nonpositive
distance-four inner product by Lemma 32.1. Consequently the number
of strictly positive angular spacings with strictly positive
inner product in space is

$$
p=10-2t-d+z.
$$

Call these the charged spacings. The budget of extra rays beyond
the fifteen survivors, $x$ and $2(t+d)$ required poles is

$$
q=14-2t-2d,\qquad q-p=4-d-z.
$$

At most $z$ direct contacts have distance six. Indeed if the
nonpositive distance-four product is at $0,4$, the transition
matrix from $(0,5,10)$ to $(4,9,14)$ has the signs in §37 with
$a\le0$. Its other distance-four entries $e,j$ are positive by
Lemma 32.1. The entries $c,d,h$ in that matrix are positive by
angular proximity. Exactly as in §37 the distance-six entries
have signs $b,g<0<f$. Each other basis pair has at most one
contact by uniqueness of a common normal.

Use the fifteen tests of [§33](repeated-word.md), each with
target $v$ and window $v+6,\ldots,v+9$. Set aside the two ends
of each direct distance-six contact and the two ends of each
**nonnegative** distance-seven pair except the $h$ strictly
positive opposite pairs. Those $h$ cannot block, even by a
replacement pointing as the opposite member. On the target's
line only its own perpendicular mate could block it, and the
mate is omitted. Lemma 33.2 thus sets aside at most $10-2h+2z$
targets. Each remaining target needs an extra ray to block it.
When that ray points as an occurrence but has smaller height,
it can block a remaining target only at **distance six**. Indeed
its contact would give a positive original inner product.

## Which poles and pairs can enter?

By §20 each charged spacing needs an extra ray with class in that
closed spacing. A class without occurrences would require at least
six extra rays to be active on both lines. It can pay only at one
spacing. This exceeds $q-p\le3$, so we can disable any such
alternatives as in §36. A singleton with two perpendicular poles
would cost at least five rays since both poles need alternatives
and at most one alternative is a survivor. To pay even one spacing
it needs an extra pointing as its occurrence, with another extra
as mate, raising the cost to six. It can pay at most twice, again
impossible. These cost comparisons use the one-ray-per-spacing
bound of Proposition 20.3 on the other classes.

Thus we can select each unpaired pole unless a chosen survivor
forces it to zero. At each required frame choose the pole along
the selected projection line, as in §§20 and 33. This means that
in the spacing tests every offending edge uses just the two
oriented endpoint directions. At a charged spacing at least one
endpoint is replaced by a **lower** ray. Assign one mark to this
lower ray, splitting the mark equally if both ends are lower.
Fix one offending edge per charged spacing. An oriented direction
at a double or triple can be marked at most once. A singleton
can receive marks from both sides.

For an alternative pair let $m$ be its total mark weight and let
$c$ count remaining targets blocked by its extra members. For
each singleton use a common account including its pole. We show

$$
\sum(c+3m)\le3q+2h . \tag{1}
$$

The $2h$ allowance is one unit per outer direction in each of
the $h$ classes, used only by the pair with a mark there.

## The local bounds

Two members of an alternative pair cannot between them contact
two different rays in a disjoint survivor. Indeed one member
contacting both would be the third ray. Two cross contacts with
different endpoints would give a four-cycle. For the same reason
two extra members cannot both contact a common survivor, whose
ray would have to be their pole.

Here is the target list with a marked direction at 0, at the
**outgoing** end of a double or triple (the incoming case is
its reflection). Thus 11 and 0 have perpendicular projections.

* A lower ray pointing as 0 has remaining targets only at 6 and 9.
  With a full mark, target 9 is impossible. In fact it contacts
  a ray pointing as 4 at least as high as 4, so its inner product
  with 4 is nonpositive. A ray pointing as 0 perpendicular to 9
  would belong to the span of 14 and 4. Its projection is strictly
  between them on their arc of length less than $\pi$, giving
  positive coefficients and a positive inner product with 4.
* An extra mate pointing opposite 0 can block only targets
  $13,14,1$. A quadrant containing this direction lies strictly
  between the two perpendicular directions from 0, so its window
  is inside $4,\ldots,10$. The possible targets are $13,14,0,1$,
  with 0 impossible on the same line. For a triple the mate points
  as 7, which gives the same list.

The union of these two lists uses just the three basis residues
$1,3,4$. For an extra pair with one marked direction this proves
$c\le3$. If the marked ray contacts the original 4, then $c\le2$
because residue 4 is occupied by that contact. We now check (1).

1. An unmarked individual mate of a survivor in a double or triple
   blocks at most three targets by the second list and reflection.
   For a middle member of a triple at most two are possible by §33.
   An unmarked pair of two extras blocks at most five by the
   one-per-basis bound. These all cost three units per extra.
2. A marked mate of a survivor requires a strictly positive opposite
   pair, since the mate is lower. It satisfies $c+3m\le4$ by the
   first list, using the one-unit allowance for its direction.
3. With two extras and only one marked direction, $c+3m\le6$ by
   the lists. If both directions have marks, the two rays are lower
   on opposite sides, so the class contributes to $h$. Allow eight
   units. Two full marks give $c\le1$ since the possible targets
   6 and 1 are in the same basis. One full and one half give
   $c\le2$ by the same overlap. Two half marks give $c\le3$.
4. At a singleton the opposite ray cannot block. The pole is active
   only for its occurrence in the window or as the target, and the
   target cannot be blocked from its own line. An unmarked pair of
   two extras has $c\le4$. A marked ray needs a pair of two extras
   and can hit at most two remaining targets. With one full mark
   it loses one of them as above, with two full marks it loses both.
   Thus $c+3m\le6$ per pair, even before the pole is counted.
   A mate of the singleton occurrence is never needed.

All claimed costs are upper limits on $c+3m$. Summing gives (1).
Since $\sum m=p$ and all fifteen tests must fail,

$$
15\le10-2h+2z+3q+2h-3p=22-3d-z .
$$

This proves the bound. In particular if $d=2$, at most $1-z$
units can be lost anywhere in these estimates, including through
duplicate targets.
