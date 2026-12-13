# Three triples cannot use all six directions

**Theorem 66.1.** In [§59](only-frames.md), if $t=3$ then
$z\le1$. With $z=1$ at most two triples can be consecutive.

At three triples $p=4+z$ positive spacings need lower
replacements. Each charge needs at least one of the six outer
directions, and each such direction is usable at most once.
Two adjoining triples share a single spacing, losing at least
one unit of this capacity. This proves the assertion at $z=1$
and reduces the proof to $z=2$ with no adjoining triples.

## The only placement at capacity

All six directions carry full marks. There are eight extras,
including these six lower rays. For a triple with nonpositive
opposite product each lower ray needs a separate extra mate,
as in §50. Hence $h\ge2$.

There are six singletons in three nonempty runs, up to rotation
and reflection. Each spacing between singletons must be an
original contact by §59. In slots as in §51 the three possible
run lengths are as follows.

* At $2,2,2$ the triples start five slots apart. Their opposite
  pairs have the same basis label, allowing at most one positive
  pair by Lemma 33.2.
* At $3,2,1$ the triples start at $0,6,11$. The three mandatory
  contacts start at $3,4,9$, repeating a residue, contrary to
  Lemma 32.1.
* At $4,1,1$ the triples start at $0,7,11$. The contacts start
  at $3,4,5$. These are the only nonpositive short pairs. The
  two neighbouring basis pairs counted in $z$ therefore have
  slot residues $1,2$ and $2,3$.

## Two basis residues exhaust the budget

Use the last placement. No direct distance-six contact involves
residue 0 or 4 by §46. At most two positions in each of these
residues can be set aside at distance seven. Furthermore one
of the two triples starting at 0 or 7 has positive opposite
product since $h\ge2$. Its two outer residues are respectively
$0,2$ or $2,4$, removing another position from the allowance.
Thus **at least three** targets in residues 0 and 4 need extras.

In a triple starting at $j$ an incoming full lower mark can
contribute only $j+6$ outside the set of §48. The outgoing one
can contribute only $j+2-6$. Both have the middle residue
$j+1$, here always 1, 3 or 2. Thus only the **two unmarked
extras** can supply the three targets.

If they are paired together this fails by the one-contact-per-basis
rule. Otherwise each is either a mate of a lower mark or a mate
of a survivor.

* A mate of an incoming mark lists $j-4,j-7$ and a mate of an
  outgoing mark lists $j+6,j+9$, by §§46 and 49. Each list
  has residues differing by two modulo five and so cannot
  supply both 0 and 4. The same holds for the possible targets
  $m-4,m+4$ of a middle survivor's mate.
* An unmarked mate of an outer survivor cannot occur at a triple
  with nonpositive opposite product. The two marked directions
  there already require both available unmarked extras as their
  mates. On a positive triple a survivor mate has height strictly
  below the opposite original. Outside the set of §48 it can
  block only at distance six. Its two possibilities are six
  slots either side of its direction, again differing by two
  modulo five.

Each unmarked extra therefore supplies at most one of the three
required targets. This proves the theorem.
