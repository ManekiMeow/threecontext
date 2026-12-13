# The tests that survive a large projection class

Use [§111](large-columns.md) at five real survivors. Index
occurrences in angular order by $i$, with angles $\theta_i$
and $\theta_{i+15}=\theta_i+2\pi$. Put
$\epsilon_i=\theta_{i+4}-\theta_i-\pi/2$. Write $t_k$
for the number of classes of size $k$, $r=\sum_{k\ge2}t_k$,
$c$ for the number of repeated rays and $s$ for the
formal mark count.

**Theorem 112.1.** Exactly $15-t_4-2t_5$ of the indexed
windows in [§31](fifteen-tests.md) fit in a generic
quadrant. Each gives the same compulsory test as there.
At least
$$
 \left\lceil\frac{s-t_4-2t_5}{2}\right\rceil
$$
distinct pairs of occurrence labels at circular distance
at least five must be linked.

Among the $s-\sum_k(k-1)t_k$ positive spacings between
different bases, ignore those adjacent to a class of size
at least four. Let $D$ count the remaining ones whose
endpoints are not perpendicular. Then
$$
 n\ \ge\ 16-c+2r+D+
      \left\lceil\frac{\max(0,D-2t_3)}2\right\rceil .
$$

## Counting windows by a telescoping identity

For the four occurrences starting at $i$ we have
$$
 \pi/2-(\theta_{i+3}-\theta_i)
 =\epsilon_{i+3}+\epsilon_{i+7}+\epsilon_{i+11}.
$$
The right side is the sum of the last three spacings
leading to slot $4i\bmod15$. Thus precisely the fourth
and any fifth slot in a class fail the strict span bound.
When it holds, a generic open quadrant contains the four
occurrences. There is no additional occurrence, even at
a tie, since five cannot fit. These four hit four different
bases. As in §31 the ray opposite the quadrant in the
missing basis is the third member away from the gap
containing the window.

Each marked position is the target of at least one formal
window. Deleting the failed windows loses at most $t_4+2t_5$
distinct targets. Apply [§21](quadrant-implications.md)
to those remaining. Each chosen occurrence is at circular
index distance at least five from its target, since it
is strictly inside the opposite gap. A link can account
for at most two distinct target labels.

## Spacings away from the large classes

A positive spacing at $i$ has four-position subwindows
starting at $i,i+1$. Its left endpoint is the last slot
of a class. Thus the first subwindow is lost precisely
at a left class of size at least four. The slot for $i+1$
is three slots after that for $i+4$, the right endpoint.
Hence the second subwindow is lost precisely at a right
class of size at least four.

For a retained spacing with nonperpendicular endpoints
the five positions meet all five bases independently. The
two interior four-position spans are strictly below a
quarter-turn, and the ends span strictly more than a
quarter-turn and less than a half-turn. No two chosen
projections are perpendicular. There are no further
occurrences in this closed arc. For instance a tie with
an occurrence just before $i$ would give a span of at
least $\pi/2$ from $i$ to $i+3$.

Thus the same obstruction as in [Proposition 20.3](five-angles.md)
needs an extra ray at an endpoint or in the interior of
this spacing. A repeated original in the window need only
be selected once. All charged classes have size at most
three, since no other class lies inside a positive spacing.
The cost argument there still applies with the baseline
reduced to $16-c+2r$. Finally there are $15-s$ internal
one-slot steps, all strictly positive, giving the stated
number of positive spacings between bases.
