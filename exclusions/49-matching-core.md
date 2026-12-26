# Perfect matchings after removing the singleton edges

**Corollary 3.93z.** Take any pair of contexts in (10,10,10),
using the actual support or a triangle-free extension. A leaf
here means degree one in this bipartite graph. Delete every leaf
together with its unique neighbour. The resulting square graph
has order 8, 9 or 10 per side and satisfies **strict Hall
expansion for every nonempty proper subset** on either side.

Consequently the leaf edges are exactly the edges forced in
every perfect matching. The other edges incident with their
endpoints are exactly those in no perfect matching. Every edge
of the remaining graph belongs to some but not all perfect
matchings.

## Proof

There is at most one leaf on either side and no two can be
reciprocal by [Proposition 3.83](13-pair-reduction.md). The
deleted edges are disjoint and forced. Let S be a nonempty
proper subset of the remaining left side. If there was a left
leaf x with neighbour b, adjoin x to S for the test. The original
neighbours of this enlarged set are exactly the remaining
neighbours of S together with b. Indeed any deleted right leaf
had its unique left neighbour deleted too. Without a left leaf
the neighbourhood size is unchanged. Thus the Hall surplus
is preserved.

For test sizes two through eight, strict expansion follows
from [Theorems 3.93k](32-middle-hall.md),
[3.93l](33-two-hall.md) and [3.93n](35-three-hall.md).
Size one can occur only without a left leaf, so it too expands.
Size nine can occur only without a right leaf. A missed column
would have to be a right leaf, since no column is isolated.
This proves the assertion, including its transpose.

Removing the endpoints of any remaining edge leaves ordinary
Hall expansion. So does deleting just that edge, since its column
has degree at least two and every proper subset had surplus at
least one. Hall's theorem and restoration of the forced edges
give both matching claims. ∎

On a side from which a leaf was removed, **any two remaining rows
see at least four remaining columns**. Adjoin the leaf and use
[Theorem 3.93q](39-leaf-triples.md). Hence any degree-two pairs
on that side after deletion are disjoint. They come from triples
containing the removed column by [Theorem 3.93w](45-leaf-edge.md).
If the removed column had five neighbours, there are no such pairs
by [Theorem 3.93y](47-leaf-nested.md).

## What remains for thirty events

[Theorem 3.93j](31-minimum-side-degree.md) ensures that even in
a maximal triangle-free extension some event x of C sees only
one or two events in B. Write D for this neighbourhood. Maximality
gives the exact equality

    N_A(x) = A ∖ ⋃_{b in D} N_A(b).

Any missing edge from x to A must otherwise be addable. The
two remaining cases call for different tests.

* **One neighbour.** At most one singleton occurs across all
  sixty side degrees by [Theorem 3.116ad](88-converging.md).
  Its neighbour b sees two or three rows back. Every other
  row of C has both side degrees in 3–5 by
  [Theorem 3.116ag](92-leaf-caps.md). The forced matching
  edge can be removed as above.
* **Minimum side degree two.** Every pair has strict expansion.
  The two B-events in D determine the entire opposite neighbourhood
  of x. The degree-two pairs towards B are isolated edges or
  two-edge paths by [Theorem 3.93u](43-degree-two-path.md).
  There are at most three such rows in that direction by
  [Theorem 3.93aj](72-disjoint-four.md) and at most one two-edge
  path by [Theorem 3.93ae](57-two-paths.md).

### Two different conjectures

A first target is that every maximal extension must have
**at least two distinct low events**, counting an event once
if either side degree is at most two. This would exclude the
following cases.

1. If x is the only low event and is a singleton, then
   [Theorem 3.116ah](93-sole-leaf.md) forces b to see three
   events back. Every B-column sees three or four in C.
   If x sees six in A, every A-column also sees three or
   four in C. If x sees seven, only those seven columns
   may additionally see five, and each such column meets
   one of the two other rows at b. In particular at least
   three A-columns must see four in the first case, since
   the C–A pair has at least 33 edges. A next test is to
   retain the two lists at the other rows of b jointly with
   the numbers of degree-four columns in each part.
2. If x is the only low event and sees a pair D, it sees
   two to six in A. The two distinct A-neighbourhoods of
   members of D each have size at least three, so their
   union has size at least four. A next test is to keep
   both projected vectors on their intersection.

A **stronger local conjecture** would settle the thirty-event
question. For each ordered pair C,B, require every B-column
meeting a low row *towards B* to meet a second such C-row.
A singleton cannot satisfy this by [Theorem 3.93w](45-leaf-edge.md).
Otherwise each nonempty forest of degree-two pairs has an
endpoint, again contradicting the requirement. Some direction
must contain a low row by [Theorem 3.93j](31-minimum-side-degree.md).
Two low events in unrelated directions would not suffice for
this argument. Both conjectures are open.
