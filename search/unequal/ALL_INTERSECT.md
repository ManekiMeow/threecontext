# A missing intersection is compulsory on each side

**Theorem.** Suppose a triangle-free extension of a positive three-context GHZ realization has two tens whose mutual degrees are three or four. If within each ten any two events share at most two neighbors in the opposite ten, then **each ten contains a pair with no common neighbor in the other ten**. Probabilities, dimension and the size of the third context are unrestricted. Both real and complex realizations are covered.

With the [nearly flat hypotheses](FLAT_HOLES.md), at least one endpoint of each such pair must have degree three. This applies in particular to two flat tens facing an eleven of arbitrary probabilities by [the degree-five exclusion](FLAT_FIVE.md).

## Low lists and their intersections

Call degree-three events low and degree-four events high. Let $t$ be the number of lows per side, the same by counting incidences. On each side the sum of codegrees is $60-3t$. The number of pairs of codegree two is the number of four-cycles, so it agrees on the two sides. Hence the number of pairs of codegree zero agrees as well.

Suppose every pair meets. Then there are $15-3t$ four-cycles. There is at least one by [the four-cycle theorem](FOUR_CYCLE.md), so $t\le4$. The case $t=0$ is impossible by [the four-regular obstruction](REGULAR_DEFECT.md).

A low row has three neighbors and must meet all nine other rows through them. Each neighbor accounts for at most three meetings. Thus every neighbor is high, and every other row meets this low row exactly once. The same holds for columns. Each family of $t$ low lists consists of triples on the opposite high events, meeting pairwise in exactly one point.

Label each high event by the subset of low events it sees. An event with $r$ labels needs $4-r$ high neighbors. Their label sets **partition** the $t$ low events on its own side, allowing empty parts. Indeed every low on its own side must have one common neighbor with it. We will apply this rule to both rows and columns.

## Four or three lows

For $t=4$ the six high events have label sizes with sum twelve and sum of squares twenty-four, by counting the six intersections of the low lists. All sizes are two, so the labels are the six pairs. The two high neighbors of a high event have complementary labels. Each complementary pair on one side therefore joins a complete complementary pair on the other side. There is only one alignment to consider since all permutations of the three complementary pairs are induced by permutations of four labels.

For $t=3$ three pairwise intersecting triples either have a common point or use three distinct intersection points.

* If the lists have a common point, this high event has only one high neighbor, which must have all three labels. Thus both families are concurrent. The remaining six highs on either side come in three pairs, one per singleton label. Each of the nine blocks between pairs is a permutation matrix. Encode it by a bit for identity or exchange. Two different rows of this three-by-three bit array must be neither equal nor complementary. Otherwise some two high events with distinct labels would have three common neighbors or none. Thus the rows represent three of the four complementary classes of binary triples. Flipping coordinates by swapping members of column pairs puts the missing class at $000,111$. Flip individual rows using swaps within row pairs to obtain the three unit vectors, then order them.
* Otherwise the seven high labels on each side are three pairs, three singletons and the empty set. The unlabeled event must take all three opposite singletons and the opposite unlabeled event. Each pair-labeled event needs another pair and its complementary singleton, forcing a matching on the pair labels. Relabel to align this matching. Every remaining edge is forced by the same rule in the reverse direction and the unlabeled events' contacts.

These give two alignments for $t=3$.

## Two lows

On the row side use a center $P$ with both labels, two pairs of wings $p_i^0,p_i^1$ with singleton label $i\in\{0,1\}$, and three outsiders with no labels. On the column side use center $Q$, wings $q_j^0,q_j^1$ and three outsiders. A high event either sees just the center among the opposite labeled events or one wing of each label.

**Adjacent centers.** Each center has one more high neighbor, necessarily an outsider. Call these special outsiders $Z_*$ on the row side and $W_*$ on the column side. They see all three opposite outsiders. The two remaining outsiders on each side must each see one wing of each label and two outsiders, including the special one. Thus they form a matching between sides, written $Z_a W_a$ for $a=0,1$.

Label $p_i^a$ by its unique outsider neighbor $W_a$, and $q_j^a$ by $Z_a$. These are valid labels since each nonspecial outsider sees one wing of each label. Each wing-to-wing block is now a permutation matrix. At most one block in a block row can be the identity, since $p_i^a$ and $Z_a$ already share $W_a$ and share one more neighbor per identity block in that row. The same holds for block columns. If there are no identities, $p_0^a,p_1^a$ share three neighbors. Consequently there are one or two identities forming a matching, two choices up to permuting the wing labels.

**Nonadjacent centers.** Label the wings meeting the opposite center with superscript zero. Each such wing has two further high contacts, both outsiders. Hence each wing with superscript one sees the two opposite wings with superscript one and one outsider. For each of the two opposite superscript-one wings, a different outsider must meet it. Indeed each outsider has one wing contact per label and must meet the center of its own side via a superscript-zero wing. Thus one outsider sees both superscript-zero wings, and each other outsider sees exactly one superscript-one wing. The outsiders seeing two superscript-zero wings must each see the two opposite outsiders seeing one superscript-one wing, in order to meet both superscript-one wings on their own side. This leaves a matching between the two remaining outsiders on each side, unique up to independent label permutations. There is one alignment here.

## One low

Let the three high rows meeting the low column be $P_i$, and the three high columns meeting the low row be $Q_i$, with $i=0,1,2$. By the partition rule these groups are matched. Align the indices of the matching. The six remaining rows come in pairs $U_i$ meeting $Q_i$ and the six remaining columns in pairs $V_i$ meeting $P_i$.

Between $U$ and $V$ remains a six-by-six matrix of degree three on both sides. Each off-diagonal block $U_i\times V_j$ has no empty row or column since every row of $U_i$ must meet $P_j$ and dually. The full block is impossible since two rows of $U_i$ already share $Q_i$. Thus each such block is a permutation or has three entries. Diagonal blocks are partial matchings since a row of $U_i$ already meets $P_i$ at $Q_i$, and dually.

Draw an arrow $i\to j$ for a three-entry block. If $q_i$ arrows leave $i$, the diagonal block has $2-q_i$ entries. The column count therefore gives exactly $q_i$ incoming arrows as well. A balanced directed graph on three indices is empty, a reciprocal pair, an oriented triangle, two reciprocal pairs, or three reciprocal pairs. Indeed the arrows split into directed cycles of length two or three.

In each $U_i$ put the rows doubled in an outgoing block first, ordered by the target index, and likewise in $V_i$ for incoming blocks. These rows are distinct since each row has only three entries. Their positions determine every three-entry block. Match the remaining positions on the diagonal in order. Only the identity or exchange choices in the other off-diagonal blocks remain.

* With no arrows, swap within $U_j,V_j$ simultaneously for $j=1,2$ as needed to make both blocks from index zero identities.
* With one reciprocal pair on indices zero and one, use the same swap at index two to make the block from zero to two an identity.

The five cases have $4,3,3,2,0$ free bits respectively. Requiring all pairs to meet in one or two places, exactly once if either is low, leaves $6,2,2,0,0$ alignments. These small lists may contain equivalent cases.

## Certificates

[The checker](all_intersect.py) constructs these ten alignments for one low, three for two lows, two for three lows and one for four lows. Each of the sixteen has a [zero-rectangle dual](FOUR_CYCLE.md#exact-certificates), checked with exact integers. The contradiction uses only the graph between the two tens and holds even if some listed incidences have zero amplitude.

Run `python3 -B -S all_intersect.py` with ordinary assertions to check [the data](all_intersect.json.gz). Optional regeneration with `python3 -B all_intersect.py --generate` uses the existing proposal routine and checks every output.
