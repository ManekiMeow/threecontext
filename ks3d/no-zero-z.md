# A neighbouring pair with three positive short products is necessary

**Theorem 65.1.** In the repeated order through 30 real rays under
[§59](only-frames.md), the case $t=4$ requires $z\ge1$.

By §§61–63, at $t=4,z=0$ the singleton slots are $0,1,2$.
The middle pair in [§64](no-nonpositive-order.md) is compulsory,
leaving four extras for the charges at 5 and 11 and any spares.
We keep the slot conventions of §64. Put $K_i=H_{i-2}H_i$
for each triple ending at $i=5,8,11,14$.

## Which mark could cost a single extra?

Let $A,B,C,D,E,F,G$ be the gaps at $0,1,2,5,8,11,14$, and
use brackets for the sine of the sum. The squared heights
of §57 give
$$
 K_8^2=\frac{[E][BCD][EF][D]}{[FGA][GABC]} .
$$
The original contact at 1 reads
$$
 [E][EF][B]^2=[BCD][FGA][CD][GAB] .
$$
Consequently
$$
 K_8^2=\frac{[BCD]^2[CD][GAB][D]}{[B]^2[GABC]}>[D]^4.
$$
In fact $[BCD],[CD]>[D]$ and $[GAB]>[B]^2$.

Thus a full mark at 5 cannot be a mate of survivor 3. That would
give $H_6/H_3\le[D]$ and hence $K_8\le[D]^2$ since $H_3H_8=[D]$.
By reflection a full mark at 12 cannot be a survivor mate either.
At cut 5 a full mark using a single extra therefore has to be
at 6, with $K_8>1$. At cut 11 it must be at 11, with $K_{11}>1$.
The two cannot coexist, since
$$
 K_8K_{11}=(H_6H_{11})(H_8H_9)\le[E]^2<1 .
$$

## Why one such mark already costs too much

Suppose by reflection that the full mark at 6 is a survivor mate.
**None of the three targets in basis $1,6,11$ has an original
blocker.** For 1 this follows from Lemma 63.2. Position 6 has
strictly positive product with 8, and also with 4 since
$$
 H_4H_6=K_8\,\frac{H_4H_9}{H_8H_9}
 >\frac{[DE]}{[E]}>1 .
$$
Position 11 has strictly negative product with 9 by $K_{11}<1$,
and with 13 by Lemma 33.2 since the long pair starting at 6 is
already positive. All direct distance-six contacts are excluded
by $z=0$.

Each of the three targets therefore needs an extra. The middle
pair supplies at most one by the one-contact-per-basis rule.
The single marked extra at 6 supplies none. Indeed it is already
paired with 8, points as 6 and cannot contact a different member
of the basis of 6. More explicitly the angles from 6 to 1 and
11 give contacts at the **original** height, so lowering at 6
precludes either.

At cut 11 there are two possibilities.

* A full mark needs a pair of two extras. This pair cannot supply
  any target in $1,6,11$. The list of §64 excludes distance six,
  and for a long contact the only relevant outer directions
  here are 9 and 14. A ray at 9 cannot block 11 on its own line.
  A mate at 14 of a full mark at 12 cannot block 1 by the
  reflected inequality of §49. There is room for at most one
  further extra.
* A split mark costs at least three extras as in §62, so there
  is no spare. The pair on the line of 9 and 11 cannot block
  **any** member of this basis. A ray pointing as 11 cannot
  contact 1 or 6 at a different height, and a ray pointing
  opposite 11 has positive horizontal product with both.
  Neither can block 11 on its own line. The pair on the other
  line supplies at most one.

Either way only two of the three targets can be covered.

Thus every full mark needs two extras. Each split would need
at least three, so both marks are full. Proposition 64.3
excludes this last case, proving the theorem.
