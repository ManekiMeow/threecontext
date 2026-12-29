# The heavier three-by-three side needs five neighbors in the eleven

In any positive $(10,10,11)$ realization over either field and in
every dimension, choose **any maximal triangle-free extension**. Let
$X,Y$ be triples in the two tens with all nine cross edges, ordered
so $p(X)\ge p(Y)$. Then $X$ sees at least five distinct events of
the eleven $C$. Thus the disjoint set of C-neighbors of $Y$ has
size at most six. For equal masses both triples must see five or six
events. The use of maximality here matters.

## The four-event alternative

By [expansion](SHIFTED_HALL.md) at least four C-events see $X$.
Suppose exactly four do. Code exact subsets of neighbors among $X$
by bits 1, 2 and 4, using the same bit order on both sides. By
[the heavy-side test](THREE_BY_THREE.md), the opposite ten $B$ has
one of 13 mask-count vectors. Each of the three singleton masks
occurs in $B$. Therefore the three lists toward $C$ are pairwise
incomparable. Indeed for any two marks $x,x'$ the column private to
$x$ misses $x'$. By maximality it must share a C-neighbor with $x'$,
and this neighbor cannot see $x$.

No mark has degree one to $C$. Otherwise that singleton forces
the two other marks to have degree at least three by
[Theorem 3.93w](../../exclusions/45-leaf-edge.md). Both must avoid
the singleton column, so their two lists agree. Degree four would
contain the other two lists, also impossible. If all three degrees
equal two, the three distinct pairs on four positions form a star
or a path, both excluded by
[Theorem 3.93t](../../exclusions/42-degree-two-star.md) and
[Theorem 3.93u](../../exclusions/43-degree-two-path.md).

This leaves sizes two and three, with at least one triple. Each
pair must include the position missed by every triple, by
incomparability. Hence with one triple the two distinct pairs both
contain its missing position, with two triples the remaining pair
joins their missing positions, and three triples have three different
missing positions. The four C-masks are respectively 1356, 3356 or
3567 up to renaming the marks.

## Paired projections and forced witnesses

For each of the 13 choices on $B$ use these three multisets on $C$,
allowing relative permutations of the marks up to permutations
preserving the chosen B-counts. A missing incidence between a B-column
of mask $t$ and a mark requires a C-mask containing that bit and
disjoint from $t$. Also each of the four C-events needs some B-neighbor
of disjoint mask by the state equation. These filters leave 35 cases.

Use [the projected cell triples](THREE_BY_FOUR.md#closing-the-case-of-eleven)
for $X$, the B-groups and C-groups, with $p(X)\ge p(Y)$.
Whenever only one C-event can witness a missing incidence between
a mark and a B-group, that event is adjacent to the entire B-group.
Their projections on the span of A are orthogonal by triangle freedom.
Apply the same rule with B and C interchanged.

The integer test excludes 32 cases directly. In the remaining three
cases the B-count vector and sorted C-masks are
`12202003-1356`, `12202003-3356`, `22201003-3456`.
Individualize the one or two B-events with mask zero and any repeated
C-mask. For each of these B-events specify the exact subset of
neighbors among the four C-events. Their masks must cover all three
marks by maximality. For a chosen contact set the inner product of
the two A-projections to zero. For a chosen noncontact set the
unprojected product to zero. Up to exchange of identical labels these
give 61 further integer contradictions.

The [checker](four_inside.py) uses the extra bit 8 only to split
a repeated label. At most one side needs such a split in each case,
so this bit never changes an intersection test. The
[certificates](four_inside.json.gz) use the positive definite
combination test from the earlier projection calculations. Run
`python3 -B -S four_inside.py` from this directory. The result is
`[32, 61]`.

## What if the lighter side sees only four?

The same test without the mass order proves a further restriction.
If either triple sees only four C-events, its degrees toward C must
be $(2,2,3)$ or $(2,3,3)$, and each member still has a private
neighbor in the other ten relative to the other two marks. As a result,
when the six marked rows each have degree at least three toward C,
each triple sees five or six C-events. At most one C-event can then
miss both triples.

Here use the 59 B-profiles left by the [first stage](THREE_BY_THREE.md)
before imposing the mass order. All multisets of four nonzero masks
in C are tried up to permutations of the marks. Impose nonempty,
distinct neighborhoods on C, with any two seeing at least three
columns by expansion. A repeated list would allow a merger even if
the lists are in the eleven, giving a nine opposite a ten. Use
Theorems 3.93t,u,w as before, excluding a singleton alongside a
pair and the case of three pairs. This leaves 16 multisets. Apply
the witness and disjointness filters above, now also requiring every
missing incidence of a mark with one of the four C-events to have a
possible B-witness. The projected Gram argument with forced witnesses,
omitting any mass comparison, excludes 89 of the 107 joint profiles.
The 18 remaining profiles are listed in
[the checker](four_light.py), which verifies both assertions on
their counts. Run `python3 -B -S four_light.py` for the
[certificates](four_light.json.gz) after the earlier three-by-three
checks. The checker reads the first-stage certificate list to recover
the 59 inputs.
