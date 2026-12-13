# The repeated five-basis order requires at least 31 rays

**Theorem 76.1.** In a smallest hypothetical **real** KS set
through 30 rays choose an inclusion-minimal uncolourable family
of required bases, keeping all orthogonality edges. At a centre
$x$ with five surviving required bases suppose each projection
class modulo a quarter-turn has size at most three. Then the
fifteen occurrences in angular order **cannot repeat a word of
five distinct basis labels three times**.

The order cutoff and the minimality hypothesis matter. This is a
necessary condition on a putative record, with no claim that
such an order has a KS realization at 31.

## The last split

By [§74](forced-long-loss.md) and [§75](no-single-saving.md)
there are two saved directions and one split charge. In slots
use $0,1,2$ for the unique positive opposite triple and reflect
so its outgoing member 2 carries the saved half mark. The other
half is at 3, necessarily incoming in a triple $3,4,5$ since
there are no poles at singletons. The saved full mark at 0 pays
the spacing starting at 14. All other marked directions are in
pairs with an unmarked extra. The cost is exactly
$2(p+1)-2=Q$, leaving no spare.

The full mark at 0 forces $S_2$ strictly positive by §74.
Discard position 2 from the long-pair allowance, keeping 4.
All counts are tight, with $L=f=0$. In particular the four
nonnegative long pairs other than $S_0$ are disjoint, and the
seven retained positions use exactly their indicated places.

## What the split can supply

Here are the possible assignments for the split outside the
retained positions and direct distance-six contacts. Apply the
angular lists in §§46 and 71 by multiplying offsets by four.

| ray | slots | residues modulo five |
|---|---|---|
| lower at 2 | $11,8$ | $1,3$ |
| lower at 3 | $9,12$ | $4,2$ |
| mate pointing as 5 | $14,7,11$ | $4,2,1$ |

The lower ray at 2 cannot count a contact at 4 again. A long
contact by the lower ray at 3 with 1 would put 1 in the retained
set, since only 2 was discarded. Long contacts on the ray's own
line cannot block. The last two rows together are a single
pair with at most one target per basis. The first and last
rows can serve residue 1 only at the **same target**. Thus the
split can supply at most one position each in residues
$1,2,3,4$.

## The missing residue

Let $\delta_i(r)$ be one for $r=i$ modulo five and zero
otherwise. The seven retained long positions leave demand
$$
 1+\delta_0(r)+2\delta_2(r)
$$
in residue $r$. Indeed the excluded positive opposite pair
cost one place each in 0 and 2, and the discarded endpoint
cost a second place in 2.

Start with [Lemma 73.2](middle-residues.md), allowing the two
places per charge and both ends of each possible direct
distance-six contact. Remove residues 3 and 1 for the saved
full mark at cut 14. At cut 2 replace the ordinary places
1 and 4 by the four in the table, adding residues 2 and 3.
This gives
$$
 1+\delta_0(r)+2\delta_2(r)
 \le 1+b_{r-1}-z_{r+2}-\delta_1(r)+\delta_2(r).
$$
Hence
$$
 b_{r-1}\ge \delta_0(r)+\delta_1(r)+\delta_2(r)+z_{r+2}.
$$
Both sides sum to $t=3+z$, so equality holds.

There must be starts in residues 4 and 1 **in addition** to
the triples at 0 and 3. This requires four triples. The residue
4 start can only be 9 since 4 overlaps the triple at 3. The
residue 1 start can only be 6 since 11 overlaps the triple at
9. The extra start in residue 3 forces $z_1=1$ by equality
at $r=4$.

Thus the triple starts are $0,3,6,9$ and the positive angular
gaps are at $2,5,8,11,12,13,14$. The sole gap in residue 4
starts at 14. Since $z_1=1$ and $z=1$, its inner product must
be nonpositive. But the saved full mark at 0 needs precisely
this spacing **charged**, with strictly positive inner product.
This is the final contradiction.

## Proof dependencies

* [§19](minimal-family.md) and [§20](five-angles.md) turn five
  survivors into a circular order and mandatory spacing tests.
  [§33](repeated-word.md) gives the opposite-quadrant tests.
* [§45](triple-order.md) excludes five triples, independently
  of the word. [§59](only-frames.md) reduces a repeated word
  to order 30 with three or four triples and only their poles.
* [§64](no-nonpositive-order.md) requires a positive opposite
  pair. [§71](one-positive.md) makes it unique. [§72](one-fewer-charge.md)
  gives $Q=2p$ in both remaining cases.
* [§73](middle-residues.md) forces a saving at that triple.
  §§74–75 leave only the split handled here.

The argument does not exclude other words, classes of size four
or five, or configurations with more survivors at every centre.
