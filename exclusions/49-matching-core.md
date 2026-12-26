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

* **One neighbour.** The forced matching edge can be removed as
  above. Its B-end sees two to five rows in C and at least two
  in A, with total at most eight by [Proposition 3.116c](36-leaf.md).
  The [reverse-five bounds](48-reverse-five.md) apply at the
  upper end. A useful next test would retain the residual matching
  and the exact complementary A-neighbourhoods simultaneously.
* **Minimum side degree two.** Every pair has strict expansion.
  The two B-events in D determine the entire opposite neighbourhood
  of x. The degree-two pairs towards B are isolated edges or
  two-edge paths by [Theorem 3.93u](43-degree-two-path.md).
  A next test would group each A-event by which members of D it
  sees, keeping both projected vectors on the common cell.

A narrower conjecture is that every maximal extension must have
**at least two distinct low events**. In the hypothetical unique
case, a singleton forces x to see five to seven in A, since b
has both degrees at least three and total at most eight. For a
pair D, x sees two to six in A, since the two distinct
A-neighbourhoods of size at least three have union of size at
least four. Numerical attempts with the two-root moment equations
in these two cases did not give verified separators. Neither
this conjecture nor the exclusion of thirty events follows from
the preceding results.
