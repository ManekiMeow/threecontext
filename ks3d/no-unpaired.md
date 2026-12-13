# No unpaired pole in the repeated order

**Theorem 58.1.** Assume the repeated five-letter order with all
projection classes of size at most three in a smallest hypothetical
real KS set through 30 rays. Every pole has its perpendicular
partner among the poles.

Suppose otherwise. By §§49, 53–56 there is one unpaired pole,
at a singleton, $n=30$, $t=3$ or $4$, $d=h=0$ and $t\ge3+z$.
Use the counts of §49. In particular $L-f$ and all other losses
combined are at most one. By §§48 and 51, $L-f\ge1$ whenever
$f\le1$.

## Three triples

Then $z=0,p=4$ and only seven extra nonhorizontal rays fit.
The full capacity of three pairs of extras is necessary. The
same singleton ray pays both its incident spacings, and the
two other pairs carry one full mark each. The singleton pair
blocks no remaining targets, by the two full marks in §46.
There is at most one spare ray, a mate of a survivor.

These are exactly the two full marks on triples and one spare
of [§53](no-repeated-29.md). The argument there through the
table of the forced lines uses only this allocation, $h=z=0$,
and the one unit of slack. Thus the two marks are incoming at
4 and outgoing at 9 in angular indices. The spare must point
opposite 0 or 12 to cover 13 and 14. The second possibility
requires 12 to be incoming, whereas it is outgoing in $4,8,12$.
The three triples are therefore

$$
(4,8,12),\quad(1,5,9),\quad(7,11,0).
$$

Switch to slots as in §51. The triples occupy slots $1,2,3$,
$4,5,6$ and $13,14,0$. After the marks at spacings starting
in slots 0 and 6, the remaining starts with positive angular
gaps are $3,7,8,9,10,11,12$. Exactly two consecutive ones carry
the singleton marks. The other five need distinct residues,
so the two removed are 7 and 8 to remove a 2 and a 3 modulo
five. The unpaired pole is thus at slot 8, angular position 2.

In the flip at target 10 from §53, the only additional selected
ray is therefore a **lower** copy at 2. It cannot contact the
switched lower ray at 9. Indeed let $y$ be the latter height,
$\alpha$ the angle from 7 to 9 and $\delta$ that from 1 to 2.
The mate contact at 7 gives $H_7=y\cos\alpha$. Positions 2 and 7
are in one basis, with 1 opposite 9, so

$$
yH_2=\cos(\alpha+\delta)/\cos\alpha <\cos\delta .
$$

Lowering at 2 preserves the strict inequality. The flip therefore
still gives a colouring.

## Four triples with $z=1$

Now $p=3$ and five extra nonhorizontal rays fit. Again the singleton
must pay twice with one ray. There is one full mark on a triple
and at most one spare. There must be a direct distance-six contact
since the slack has gone to $L-f$. For $f=1$ we have $L=2$, and
the four positions of Lemma 52.3 contain no pair at distance three
for the full mark. For $f=0$ we have $L=1$. In [§52](nine-targets.md)
we need a pair at distance three, one at six and one at most three
for the spare. The first row has no pair at three. In the second
row the only disjoint choice at three and six is $7,10$ with
$4,13$, leaving $3,11$. In the third row it is $3,6$ with
$7,13$, leaving $10,14$. Both remainders are too far apart.

## Four triples with $z=0$

Here $p=2$. Both charged spacings must be incident to the singleton
with the pole. To see this, suppose one is elsewhere. It uses a
pair of extras on a triple. If both marks are on triples, the
singleton pole still needs a required alternative pair. This uses
the last place for the mate of its occurrence, which cannot block
and loses two units of §49. If one mark is at the singleton, it
must be full since there are only five extra nonhorizontal rays.
It cannot block a remaining target by §§46 and 50 with $h=0$.
Its opposite mate cannot block either, again losing two units.

Place this singleton at slot 0. The other fourteen slots are
four blocks of length three and two of length one. The five cuts
between them have nonpositive inner products and hence distinct
residues. In the middle four blocks there cannot be exactly one
singleton since their lengths would sum to ten. If neither is a
singleton, the five cuts are three steps apart, contradicting
Proposition 57.1. If there are two, they must be at the ends
of the middle four, since three successive middle blocks of total
length five are forbidden. Thus the six lengths are $3,1,3,3,1,3$,
giving cuts at $3,4,7,10,11$. But the triples in slots $12,13,14$
and $1,2,3$ forbid nonpositive products at all of $3,7,11$ by
[Proposition 57.2](short-products.md) translated by seven slots.
This final contradiction proves the theorem.

There may still be a *pair* of poles at a singleton, as distinguished
in §49. That case and the case with only the required poles remain.
