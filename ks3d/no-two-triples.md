# Excluding exactly two triple classes

**Theorem 56.1.** For the repeated five-letter order with projection
classes of size at most three in a smallest hypothetical real KS set
through 30 rays, the number of triples is **three or four**.

By §§34, 45, 53 and 54 it remains to exclude $t=2$ at order
30 with no double class. There are $p=6+z$ charged spacings in
§46. The two triples can supply at most four marks. An unpaired
pole is excluded by [§55](one-unpaired.md). Thus the exceptional
case of [§49](weighted-targets.md) is necessary, with two extra
poles at a singleton. Call its position 0.

## Six marks force all pairs

The two extra poles leave just enough room at $z=0$. They spend
six rays, including a pair of two extras on each line. The
aligned member of the pair on the singleton's projection line
must pay both incident spacings. Each triple spends two rays and
must pay twice. Indeed the only possible directions for lower
replacements are the four outer directions of the triples and
the singleton direction. Each must be used to capacity, so no
mark is split. Both triples have strictly positive opposite pairs
by the argument of §46, since two lower replacements on an outer
line have either reciprocal heights or survivor mates.

In the fifteen tests choose the pole in the quadrant also at
the extra pair of poles. The requirement through $x$ there is
absent, but selecting this pole is allowed. As in §46 every
conflict must be with the target. The following bounds are
therefore necessary.

* At most six positions are set aside at distance seven since
  $h=2$. There is no direct distance-six contact.
* Each triple supplies at most one further target by §47. Its
  two full marks have their possible targets in the same basis,
  and the strict cosine inequality there also applies when
  the marked rays are survivor mates.
* The lower singleton ray cannot supply a remaining target since
  each full mark excludes one distance-six position. Its mate
  can supply at most $13,2$. Indeed a quadrant containing the
  opposite direction can contain only positions $4,\ldots,11$
  since three steps span less than a right angle. The possible
  targets are $13,14,0,1,2$. Target 0 cannot be blocked on its
  own line. The two full marks exclude 14 and 1 by §49.
* The pair on the perpendicular line supplies at most five
  targets by the one-contact-per-basis bound.

The total is $6+2+2+5=15$. Everything must be attained without
duplication.

## The basis residues disagree

Use step-four slots as in §51. All five nonpositive distance-four
products start in distinct residues modulo five. Thus of the fifteen
starts, exactly two per residue are either internal to a class or
charged. At a triple starting in slot $k$ these starts are
$k-1,k,k+1,k+2$, missing just residue $k+3$. At the singleton
they are $-1,0$. The two triple omissions must be precisely
$-1,0$, so the triples start in slot residues 1 and 2.

Return to angular indices. The strictly positive opposite pairs
therefore join basis residues $4,2$ and $3,1$ respectively. Each
basis is in two non-neighbouring pairs. Removing those two
positive pairs leaves the six set-aside multiplicities
$(2,1,1,1,1)$ in basis residues $0,1,2,3,4$. The extra perpendicular
line must then cover one target in each basis. What remains must
have residues $1,2,3,4$, once each.

But the two triple marks can add targets only in the intervening
residues 3 and 2 respectively (the lists at 0 and 7 in §47,
rotated). The singleton mate also needs 13 and 2, again residues
3 and 2. This contradiction proves the theorem.
