# A repeated five-letter word needs at least two bases through the centre

**Theorem 33.1.** Let $h_x=5$ through order 30 over the reals, using
an inclusion-minimal uncolourable family covering the rays. Suppose
each projection class has size at most three. If the cyclic order of
the fifteen occurrences repeats a word of five different bases three
times, then $m_x\ge2$.

We use two different sign rules. The first, [§32](interlaced.md),
compares each charged ray to the survivor ray pointing in the same
direction. The second limits how often a lower replacement can block
the [fifteen tests](fifteen-tests.md).

## Opposite members of two bases

Use indices modulo 15 in circular order. Call two bases neighbours
if their letters are consecutive in the word. Their nine pairs have
index distances $1,4,6$. For two non-neighbouring bases the distances
are $2,3,7$.

**Lemma 33.2.** Between two non-neighbouring bases at most one pair
at distance seven can have nonnegative inner product, with the rays
oriented towards $x$.

*Proof.* Put those three pairs on the diagonal of the orthogonal
transition matrix. Every off-diagonal entry is positive since its
horizontal angle is at most a right angle by §20 and both heights
are positive. Two nonnegative diagonal entries would give rows
with strictly positive inner product.

## A test with just one possible source of conflict

Suppose $m_x=1$. Label the triple class from §32 by $0,4,8$ with
successive projections a quarter-turn apart. The two outer directions
are opposite. For each target $v$ take a generic quadrant $Q$ containing

$$
W_v=\{v+6,v+7,v+8,v+9\}.
$$

Such a quadrant exists by §31. These four rays and $v$ hit all five
survivors, with $v$ in the opposite quadrant. Put $x$ at zero.

* Select the pole of the required frame whose line meets $Q$. At
  each of the other three poles select the pole unless its single
  survivor contact is among the five choices. These three poles
  are unpaired. A perpendicular pair among them would be in the
  same class, whereas they belong to distinct singleton classes.
* At an unselected pole take the member in $Q$ of every required
  alternative pair, except that if $v$ belongs to the pair take
  $v$ itself. This respects the choices already made. The lines of
  active pairs meet $Q$, and a ray chosen from a pair has no other
  pole neighbour.

All obligations are met. All chosen nonhorizontal rays except $v$
point into $Q$ and thus are mutually compatible. The only possible
failure is **a selected ray in $Q$ perpendicular to $v$**.

## Accounting for every possible blocker

Recall the twelve places outside $x$, the two original poles and the
fifteen survivor rays. By §32 three singleton classes each spend a
pole and a pair of extra rays. The triple spends at least two extras.
There is at most **one** place left.

In each charged singleton class the same extra ray pointing as the
occurrence $s$ must pay for both neighbouring spacings. Indeed a
second pair pointing that way would cost two more rays since its
opposite mate cannot be the occurrence. As at the triple in §32,
each payment is a contact to the original occurrence at the other
end. Otherwise that charge could be reassigned, contradicting the
forced allocation. Hence the extra ray has height strictly below
that of $s$ and contacts both $s-4$ and $s+4$.

If this singleton pole is active because of the target $v$ itself,
nothing on its line can block $v$. The only possible perpendicular on
that line is its mate, which was removed if paired and cannot be in
a different pair there. Otherwise the pole is active because $s\in W_v$,
so only the lower extra ray in the direction of $s$ can block. It
cannot do so at index distance six from $s$. Indeed $s\pm6$ belongs to
the basis of $s\mp4$. The extra ray is already perpendicular to that
latter member and cannot be perpendicular to another in the same basis.

At the triple, each of its two charged rays points as an outer
occurrence, and again has strictly lower height. Whenever selected in
$Q$, its corresponding occurrence is in $W_v$.

This leaves the following counts.

1. A survivor blocker in $W_v$ cannot be at distance six. Neighbouring
   bases already have their unique contact at distance four by §31.
   Thus all blockers discussed so far use distance seven, except
   possibly the two charged triple rays. At distance seven the
   corresponding survivor pair has **nonnegative** inner product,
   strictly positive if a lower replacement gives the contact.
   There are five non-neighbouring basis pairs. By Lemma 33.2 each
   permits just one such pair, paying for at most two targets.
   Moreover $0,8$ already have positive inner product by §32, and
   neither can block the other even by a replacement on that line.
   This leaves at most **eight** targets.
2. At distance six each charged triple ray can serve at most the
   two targets six positions from its occurrence. This adds at
   most **four** targets.
3. The possible spare ray can serve at most **two more** targets
   beyond these counts. At a singleton pole a spare ray must be
   paired with the occurrence itself and is never selected in the
   test. On an outer line of the triple its distance-six targets
   were already allowed in item 2, leaving at most two distance-seven
   targets. On the middle line it must be the mate of occurrence 4.
   It can be selected only when $Q$ contains no member of the triple
   class, since it points into its missing fourth direction. The
   only four-position windows avoiding $0,4,8$ start at $9,10,11$.
   Their targets are $3,4,5$, and the mate is removed for target 4.
   No further pole is possible by §32.

The bound is $8+4+2=14$ for fifteen targets. Some test succeeds,
contradicting uncolourability. This proves Theorem 33.1.
