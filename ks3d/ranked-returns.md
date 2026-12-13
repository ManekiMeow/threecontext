# Ranking the unavailable choices at one basis

Work over either field. Fix a unit reference $x$ and a list
of $r$ distinct orthogonal pairs whose spans contain $x$,
with nonzero overlap on both members. Write
$p_v=|\langle x,v\rangle|^2$ for unit representatives.
The two probabilities of each pair sum to one. Such pairs
are disjoint since a member determines its mate by projecting
$x$ to its orthogonal complement.

Let $F$ be an orthogonal basis with positive probabilities.
A member is **unavailable** if it does not extend to an
independent transversal of just the $r$ pairs. Define
$$
 C_k=\cos^k(\pi/k),\qquad B_k=C_k/(1+C_k)\quad(k\ge3),
 \qquad C_1=C_2=B_1=B_2=0.
$$

**Theorem 106.1.** Suppose $F$ contains no member of the
list with probability strictly above $1/2$. For the
unavailable members of $F$, in decreasing probability order,
$$
 p_{(j)}\le B_{r+2-j}.
$$
In particular the hypothesis holds when the list is disjoint
from $F$, and also when all probabilities in $F$ are at most
$1/2$. Only positive indices on the right are needed.

## The largest internal probability

For each unavailable member take a shortest conflict back
to itself as in [§12](rooted-bases.md). No internal pair
contains the starting ray, by shortening. Order the $r$
pairs by decreasing larger probability, breaking ties
arbitrarily. In each conflict mark the earliest pair used
in this order.

Its higher member must contact the starting ray. Indeed,
along the implications the reached probabilities strictly
increase. If a pair has been entered at its higher member,
that member cannot lead to another pair in the walk.
If the lower member has been reached, the preceding
probability must be strictly below the minimum among all
internal pairs. Equivalently, no higher member of a marked
pair can contact any member of a different internal pair.
Such a contact would require strict increase above the
largest probability. A tie at $1/2$ for the marked pair
would leave every internal probability $1/2$, impossible
since a returning conflict needs at least two internal
pairs by Lemma 12.3.

Thus distinct unavailable members of $F$ mark **distinct**
pairs. Otherwise the same higher member would contact two
members of $F$ and be its third, contrary to the hypothesis.
For a mark of rank $i$ the conflict uses at most $r-i+1$
different pairs, giving at most $r-i+2$ projected directions
including the initial one. Lemma 12.3 gives probability at
most $B_{r-i+2}$. At most $j-1$ marks can precede rank $j$,
proving the stated order statistic.

## What if just one choice remains?

**Corollary 106.2.** With at most four pairs, if a basis
has two unavailable members, its remaining member has
probability **strictly above $1/2$**, without any restriction
on shared rays. Indeed a larger probability is always
available by §12. Otherwise the two unavailable probabilities
sum to at most
$$
 B_5+B_4<7/27+1/5<1/2 ,
$$
a contradiction. Here $C_5<7/20$ and $C_4=1/4$.

Consequently two such bases cannot together obstruct the
four pairs if both have just one available choice. Select
both high members and the higher member of each pair.
Break ties arbitrarily. There can be no contact involving
a selection above $1/2$, and two selections of probability
$1/2$ from distinct pairs cannot contact by strict increase.

**Corollary 106.3.** In a list of $r$ pairs at least the
last two in the above order have **both choices available**
when $r\ge2$. More generally the lower member of pair $i$
can be unavailable only if its probability is at most
$B_{r-i+1}$.

Indeed its shortest returning conflict uses only pairs
whose lower probabilities are strictly larger, by §12.
This uses at most $r-i$ internal pairs. In particular, if
four pairs have two forced choices then the excluded
probabilities are at most $1/5$ and $1/9$ respectively.

## Two more bases with four pairs

**Proposition 106.4.** Suppose the pairs belong to four
pairwise disjoint bases, and two further bases are disjoint
from one another and from those four. If two pairs have
forced choices, the six obligations can be met independently.
The first four obligations still require the specified pairs.

Fix the two forced choices, of probabilities at least $4/5$
and $8/9$. They are compatible with every member of the
remaining pairs since both choices in each occur in
transversals. If neither further basis loses two members,
Lemma 104.2 of [§104](five-prescribed.md) applies to the
four remaining obligations.

Otherwise one basis has a remaining member of probability
at least $1-1/5-1/9>2/3$, since a contact to a forced
choice costs at most its complementary probability.
In the other basis take a maximum-probability member.
It is compatible with both forced choices and with the
first remaining member. Each selection extends individually
through the two remaining pairs by Lemma 12.3, since its
probability is at least $1/3>B_3$. A chain between the
selections would require their probabilities to sum to
at most one by [§79](maximum-choices.md). Thus they
extend simultaneously by §12.
