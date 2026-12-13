# What can obstruct five bases after deleting some options?

Let $F_1,\ldots,F_5$ be pairwise disjoint bases of real
or complex rays in dimension three. Keep either two or
three choices per basis, calling these pairs or full bases.
Between any two bases there is at most one contact, and
the contact graph on rays has no square. These two properties
will suffice for the classification below.

For example, at a centre $x$ with five disjoint survivors,
put $x=1$, and select one member of every alternative pair
at a pole, compatibly. In each survivor delete every ray
perpendicular to a selection. If a survivor is already met
it needs no further attention. With at most four unmet
survivors, each still having two or more choices,
[Lemma 104.2](five-prescribed.md) finishes the colouring.
This note concerns the case of five unmet survivors.

**Theorem 105.1.** If no basis loses two choices, a failure
of extension requires one of the following in the surviving
list.

1. All five bases have lost a choice.
2. Four have lost a choice. At least three of those pairs
   have **forced** choices even before the full basis is
   considered, and those forced choices block the entire
   full basis. The cycles below describe how they arise.
3. Three have lost a choice. The three pairs form a directed
   triangle of implications. The two full bases contact
   opposite choices around this triangle as described below.

In the second and third cases the stated obstructions with
the specified contacts are also sufficient for failure of
this particular extension. The first case still needs a
binary feasibility test. There is no conclusion here about
other assignments at the poles.

## Up to three pairs

With at most two pairs choose a member of a full basis
avoiding the pairs, then use Lemma 104.2. With three pairs
the same works unless **both** full bases have contacts
to all three, one per member.

The last part of the proof of [§104](five-prescribed.md)
shows that three compatible binary assignments would suffice.
The count of at least three there used a common prescribed
ray to rule out a directed triangle. Here the only remaining
possibility is exactly that triangle. Label the choices
$a_i,b_i$ so $b_i\perp a_{i+1}$ cyclically. The only two
assignments take all $a_i$ or all $b_i$. For the first
assignment the numbers of options in the two full bases
are, say, $c,d$. For the second they are $3-c,3-d$.
If neither basis ever has zero options, one of the two
assignments has a basis with at least two options, and at
most one contact has to be avoided. Thus one full basis
must be completely blocked on the first assignment, the
other on the second. This gives the claimed contact pattern.

## Four pairs

The four pairs alone have a solution. A choice is forced
if every such solution uses it. Every member of the full
basis must have a contact with a pair. Since the four pairs
have at most four contacts in total with this basis, at
least two of its members have just one contact each. Those
contacts must be with forced choices in distinct pairs.

Suppose only two pairs are forced. Write $a_1,a_2$ for
their forced choices and $b_1,b_2$ for their mates. The
other two pairs have no contacts to $a_1,a_2$, since each
of their choices occurs in some solution. The third full
member $v$ must contact both free pairs. Otherwise the
full basis would extend. Write $c,d$ for the choices it
contacts. Their respective mates must contact each other,
or we could avoid $c,d$ simultaneously.

At least one of $b_1,b_2$ is compatible with the other
forced choice, say $b_1$ with $a_2$. Try them together.
To prevent completion $b_1$ must contact exactly $c,d$.
Indeed each free pair can lose only one choice, and the
only forbidden combination between them is the two mates.
But the common perpendicular of $c,d$ is already $v$.
This proves that at least three pairs are forced. With at
most one free pair the forced choices themselves must
block every member of the full basis, since any one member
can be accommodated on a single free pair.

## Certificates for the forced choices

Call the forced choices $a_i$ and their mates $b_i$.
On the forced indices draw $i\to j$ when $b_i\perp a_j$,
with $i\ne j$. Every vertex has an outgoing arrow. Otherwise
we could change just that choice among the forced pairs and
still fill the at most one free pair. There are no reciprocal
arrows, so there is a directed cycle of length three or four.
Its choices must be all $a$ or all $b$.

* On a four-cycle the four $b$ choices must contain a
  contact on a diagonal, or choosing them all works.
* On a three-cycle the $b$ choices are mutually compatible,
  since the three contacts between their bases are already
  used. Two of them must contact opposite choices of the
  remaining pair, or the cycle could be reversed. If that
  last pair is itself forced, its excluded choice contacts
  some $a$ on the cycle.

Conversely each such obstruction to reversing a cycle
certifies its forced choices, with the last contact certifying
the fourth forced pair when needed. Together with the three
contacts to the full basis this gives a short certificate
using only actual edges.

**Corollary 105.2.** In the second and third cases a directed
cycle of length three or four must occur on the reduced pairs.
In particular the reduced pairs cannot all span a common
ray with nonzero overlap on every member. This follows by
the strict increases of [§12](rooted-bases.md).
