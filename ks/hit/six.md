# The sixth basis forces triple memberships

**Proposition (computer-assisted).** Consider six contained bases in a
union of four disjoint bases through dimension ten. If no transversal hits
all six, some ray lies in three of them. In fact the triples of labels
occurring on such rays have **empty total intersection**. The rays
omitted by all six cannot be pairwise orthogonal. The [averaged proof](complement/triple10.md)
forces two nonorthogonal rays with complementary triples of labels
through dimension ten. [A further test](fourtriples/four.md) shows that
at least four vertices must be used three times. If complementary
contacts are forbidden, [the error estimate](complement/gap.md) gives
a dimension gap uniform in rank. There is also a [dimension-nine proof](triple.md)
and a [quantitative bound](sixgap.md) on the case of at most two
memberships. In a shortest list with six rows, the [two unions of
three rows must intersect](disjoint.md). In dimension ten there are
[at least four rays in the intersection](threecross.md).
They cannot be [mutually orthogonal](crosscontact.md) or have
[only one contact](oneedge.md). If there are precisely four crossings,
[at least three pairs are in contact](twoedges.md). When all four
are used exactly twice, [one of their overlaps](pure.md) has modulus
strictly above $1/\sqrt8$. A [star is excluded](star.md) and
[a four-vertex path](path.md) forces four doubly used rays.
In fact the four crossings are [linearly independent](four_independent.md)
and one of the two residual spaces is a plane. The proof uses
a [comparison in principal-angle coordinates](principal_angles.md)
which applies to any number of crossings.

Here a transversal chooses one ray per cover with all six pairwise
inner products nonzero. We use the [two-basis theorem](hidden.md)
to see that no ray can belong to four or more of the six. Every triply
used ray must see at least five rays in each other cover by the
[small-support theorem](../hit4/README.md). In dimension ten the
same restriction holds at [every doubly used ray](../fourk6/README.md).
There is also a [count of singly used neighbours](few-singles.md)
in terms of the squared overlap mass at a triply used ray.

## The case of at most two memberships

This step works in every dimension $d\le12$ for rays with at most
two memberships in the six bases. Write $O,L,D$ for vertices with
zero, one and two memberships. Remove any one of the six rows.
By the [five-row trace identity](five.md), the vertices now omitted
are pairwise orthogonal. They include $O$ and the singly used vertices
from the removed row. Varying that row shows that $O$ is an orthogonal
set perpendicular to every member of $L$.

Each ray lies on a transversal by the [root argument](README.md#existence-of-a-transversal-through-the-root). A transversal
through a member of $O$ has three members of $D$, which cover all six
labels. Thus $O$ must be empty. Subtraction of the four cover resolutions
from the six row resolutions then gives
$$
 \sum_{v\in D}P_v=2I.
$$

Fix $x\in D$, write $W=P_x$, and group the rays seeing it in the
remaining covers into $L_i,D_i$ by their one or two memberships.
Use the same symbols for their group projections. We have
$$
 (D_i+L_i)W=W,\qquad \left(\sum_i D_i\right)W=W .
$$
A transversal through two doubly used vertices would meet all six
rows, since the two other vertices have at least one membership each.
Thus no member of a $D_i$ extends with $x$ and
$\tau(D_i)\ge9\tau(WD_i)$ for ordinary trace $\tau$.
The trace of any triple of groups from distinct remaining covers
that includes a $D_i$ vanishes by expansion over vertices.

Test **six124** in [check.py](check.py) uses these restrictions in
the [same moment argument](README.md), averaging over the three covers.
Codes 1 and 7 stand for the singly and doubly used groups. The only
row projections used are the three cover sums. The second displayed
identity is multiplied by two further letters and traced. In particular
the $D_i$ are not required to be orthogonal across covers. The test
rules out $\tau(I)\le62/5$, with 13 used to bound rounding errors.
This proves the claim for this case.

## At a triply used ray

Fix $x$ in exactly three of the six rows and consider the three missing
ones. All rays seeing $x$ are absent from its three rows. Group the
positive rays by cover and by their number of memberships $0,1,2,3$ in
the missing rows. Let $B,A,C$ denote the sums of projections in groups
with counts $0,2,3$ respectively, over all three remaining covers.
$A+C$ is a projection since any two of their rays share one of the
three missing labels. The three remaining covers and the three missing
rows each sum to $3x$ when applied to $x$. Consequently
$$
 Bx=(A+2C)x .
$$
If the vertices of $O$ seeing $x$ were pairwise orthogonal, $B$ would be
a projection. Taking the squared norm and the inner product with $x$
gives $2\|Cx\|^2=0$. Thus the count-three groups are empty and $Bx=Ax$.
Any transversal through $x$ must now have remaining counts $0,1,1$,
since the three counts sum to at most two and two zeros are impossible.
These are precisely the hypotheses at the root of
[test five108](five.md), which gives a contradiction through dimension
ten. This proves that even the members of $O$ seeing $x$ cannot all be
mutually orthogonal.

In particular, if some label were common to all realized triples of
labels, removing its row would leave only vertices used at most twice.
The five-row trace identity would make $O$ orthogonal, a contradiction.

## Longer lists with at most two memberships

Through dimension ten a list with no ray used three times cannot obstruct
colouring even if it is longer. Counting memberships gives at most
eight rows. With eight, every ray has two memberships, so any
transversal works. With seven, removing any two rows makes the omitted
vertices pairwise orthogonal as above. Hence every vertex with at most
one membership misses every other such vertex. A transversal through
a singly used vertex has three doubly used ones and hits all seven
rows. If there are no singly used vertices, the seven rows give
$2\sum_{v\in D}P_v=7I$, forcing $\sum_{v\in O}P_v=I/2$, which is
impossible for an orthogonal set. For five or fewer rows apply the
[five-basis theorem](five.md).
