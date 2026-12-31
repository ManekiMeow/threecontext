# Three-context GHZ below 33 events

The [audited thirty-event exclusion](../audit30/README.md) leaves exactly three triples. **All three remain open.** The current bounds are $31\le n_{\min}\le33$ and $d_{\min}=20$. These notes develop the next cases on a branch based on the audit. They retain the source theorem numbers.

The same method of averaging marked configurations and certifying an integer contradiction works on restricted classes. Several inputs need to change with the sizes. The results here concern real or complex vectors in arbitrary dimension.

The [round 17 report](ROUND17.md) collects the exclusion of sixes from the eleven, the remaining directions, the pair bounds and the outcomes of the large solves.

The [reciprocal simplex tests](JOINT_DUAL_LABELS.md) detect violations in both earlier numerical proposals and use the existing two-root coordinates. The [sparse projection basis](JOINT_SECTORS.md) makes the 3,602-profile test smaller.

The [round 16 report](ROUND16.md) records the remaining alternatives, new restrictions, referee checks and results of both long solves. The [companion theorem](SIX_COMPANION.md) forces one partition and two antichains when the eleven has a six and the minimum degree is three.

The [round 15 report](ROUND15.md) closes the degree-three-through-five case with an [integer certificate for XYZ](joint_five_XYZ.json.gz). See the [proof and case split](JOINT_FIVE.md#exclusion-of-degrees-three-through-five) and [condition index](JOINT_INDEX.md). Earlier steps are recorded in [round 14](ROUND14.md), [round 13](ROUND13.md) and the [28 December checkpoint](CHECKPOINT31.md). The [joint model for unequal sizes](JOINT.md) develops the averaged conditions and positive controls.

**[No six starts in the eleven](SIX_ORIGIN.md)** if every directed degree is at least three. In a maximal triangle-free extension satisfying this hypothesis, one to four events must reach six. They all belong to tens. At most one six goes between the tens.

**At minimum degree three, every event with a six has exactly three neighbors on its other side.** The [case of a six into the eleven](SIX_ROLES.md) uses 222 integer certificates to exclude all four-neighbor partitions and 26 more for triples. A six between the tens cannot be adjacent to a six into the eleven from the opposite ten.

## New restrictions

* **[Two sixes from one ten into the eleven share at most one neighbor in the other ten](SIX_OVERLAP.md)** at minimum degree three. If the same source also has a six between the tens, the two triples must intersect in exactly one event.

* **[Two rigid events in the ten of $(10,11,11)$ constrain their common neighbors](RIGID_PAIR.md)**. Each common neighbor has degree two or three towards the opposite eleven. If either actual degree is two, all contacts between the two groups of four missed positions fit a two-by-three rectangle or smaller.

* **[If two events cover a partner context, the other eight have incomparable lists](PAIR_UNION.md)** at minimum degree three. The bound on their combined mass gives three possible degree patterns for the covering pair and at most one far pair among the other eight.

* **[98 distributions remain opposite a six into the eleven](SIX_TRIPLES.md)** after 25 additional direct tests. Of these, 46 allow a second common neighbor of the triple, required if the same source has a six between the tens.

* **[The three neighbors opposite a six into the eleven have pairwise incomparable lists](SIX_INCOMPARABLE.md)** on both sides. This removes the last comparable omission pattern and its eleven distributions, leaving 123.

* **[At most two companions of a six between tens at minimum degree three](SIX_TWO_COMPANIONS.md)** in a maximal extension at 31 events. Every other six from that ten must be a companion. The two triples in the opposite ten then meet in one or two positions if both occur.

* **[If a far pair in a ten covers one context, it misses at least eight events in the other](FAR_SHARP.md)**. A real example from two copies of H33 attains eight in a triangle-free extension of sizes $(10,24,16)$.

* **[Any pair in a ten misses at least four events](PAIR_COVER.md)** across the two partners, whatever their sizes. The two rows agree in at least five positions. In $(10,10,11)$ their union size is at most 17 and their Hamming distance at most 16.

* **[An explicit threshold for Theorem 3.1](RIGID_THREE.md)** gives at most two events of deficit at most $1/2500$ facing an eleven. Two require exactly one common neighbor. This addresses the ten in $(10,11,11)$.

* **[At most three companions of a six between tens](SIX_BALANCED.md)** have lists of at least three inside its six neighbors, regardless of the third size. Three force a single pattern of triples and total probability below $7/20$ across the four rows.

* **[A far pair in a ten misses at least five events](FAR_COVER.md)** across the two other contexts combined, for arbitrary sizes. The direct proof gives strictly more than $36p$ misses for combined mass $p$ in any source. At 31 events the endpoints have combined total degree at most 16. This includes the low-degree cases.

* **[All three remaining events see noncentral positions](SIX_EMPTY.md)** when a six starts in the eleven. The [matching proof](SIX_MATCHING.md) excludes the exception in Hall's theorem and forces exactly one extra neighbor of the common position.

* **[A six starting in the eleven is the only six](SIX_MEET.md)** at minimum degree three. The [new exclusion](SIX_ORIGIN.md) supersedes this reduction and settles the entire direction independently of [the test with one six](JOINT_ONE.md).

* **[At most two common neighbors of a triple](SIX_TWINS.md)** for an event in a ten seeing six in the eleven. Its three neighbors in the opposite ten have total degrees at most eight each and at most 23 together. This excludes 19 of the 153 remaining partitions.

* **[At most one extra neighbor at the common position](SEVEN_LABELS.md)** in the companion pattern. A projected simplex on seven events forces at least six of them to meet the group of three events avoiding the triple.

* **[Positive length-three path sums on seven rows](SIX_RIM.md)** when a six starts in the eleven at minimum degree three. The two orientations are strictly positive on all 21 pairs of rows outside its triple. The local degree bounds leave 3,584 ordered profiles.

* **At most 21 of the 62 directed degrees are at most two** in any maximal triangle-free extension at 31 events. Count each direction separately. The bounds are [five in each ten](FIVE_DIRECTIONS.md) and [eleven in the eleven](ELEVEN_DIRECTIONS.md). An event with both degrees two has scaled probability $9p<.64$ in a ten and $9p<.648$ in the eleven.

* **[At most five events of a ten can have degree one or two toward either side combined](FIVE_COMBINED.md)**, with arbitrary other sizes. The proof pairs the four remaining events and bounds the average of six scores using small projection matrices. It applies to the actual support and any triangle-free extension.

* **[Any five events facing a ten](FIVE_ROW.md)** satisfy $9\sum p_i < 4.96687889$. The proof uses the state equation across the two degree parity classes. At minimum degree three, if the eleven has a six towards a particular ten, [at most one event of the other ten can have a six towards the same target](FIVE_ROW.md#application-to-a-six-from-the-eleven).

* **[At most two events of an eleven facing a ten can have a single neighbor](EIGHT_ROW_STRICT.md)** in either direction combined, by a new probability inequality for any eight rows. In a ten facing a ten, [a singleton leaves at most one other low event](SEVEN_ROW_STRICT.md), counting degree one or two toward either side. Both proofs are analytic. Together with the next restriction this gives at most three distinct singleton events at 31.

* **[At most one of the forty directed degrees starting in the two tens can be one](OUTGOING_LEAVES.md)** at 31 events. This applies to the actual support and to any triangle-free extension. Its target sees [at most four events in reverse](LEAF_WIDTH.md), whether that target lies in a ten or the eleven.

* **[Any nine events facing a ten leave probability greater than $3/100$](AUDIT_HIGH_FLOOR.md).** In particular every event of a ten facing another ten has probability greater than $3/100$. In an eleven facing a ten this bounds every pair sum. The [independent reconstruction](audit_high_floor.py) also checks the exceptional sign matrices used for the earlier probability floor.

* **[At most one triple on four positions across two tens](UNIQUE_TRIPLE.md).** In either direction take three events, each with at least three neighbors in the opposite ten and with four neighbors in union. Across both directions together there is at most one such triple. Its mass is below $3/11$. The third context has arbitrary size. At 31 events with minimum degree three, this allows at most one event of the eleven reaching six in either direction.

* The [earlier restriction for two sixes from one ten](SIX_FOUR.md) is now covered by the [single-event result](SIX_ROLES.md). More generally the endpoints of any contact between the tens must leave at least one member of the eleven uncovered.

* **[At most one of the 42 directed degrees pointing into tens can be six](SIX_INTO_TENS.md)** at minimum degree three. The [same-direction proof](SIX_DISJOINT.md) and [opposite-direction exclusion](SIX_ADJACENT.md) allow only one between the tens. A six starting in the eleven excludes even that one. If there are two or more sixes, all but at most one must point into the eleven.

* **[Any six towards a ten forces exactly three neighbors on the other side](SIX_ACROSS.md)** in a maximal extension at 31 events with minimum degree three. Fifteen small certificates exclude four neighbors in the eleven when the six is between the tens.

* **[A six from the eleven forces a second common neighbor](SIX_COMMON.md)** under minimum degree three. Its three neighbors in the other ten have exactly two common neighbors in the eleven, including the original event. The [first step](SIX_FROM_ELEVEN.md) and the [second step](SIX_COMMON.md) leave two possible size patterns out of sixteen.

* **[Every maximal triangle-free extension at 31 events has a directed degree at most two or at least six](JOINT_FIVE.md#exclusion-of-degrees-three-through-five).** Degrees count neighbors in a single opposite context. Added edges may have zero overlap. All eight patterns of occurrence of degree five are excluded when every degree lies in $[3,5]$. The last proof covers all 2,420 ordered pair profiles for $XYZ$ without fixing any counts. [Ordinary variance](JOINT_LIST_VARIANCE.md) suffices among the new list tests for both $YZ$ and $XYZ$.

* **[One to four units above five](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)** if all directed degrees are at least three. Sum the positive excess of the larger degree at each event. Of the [eight count pairs](ROUND15.md#remaining-cases) covered by the [joint test](JOINT_HIGH.md), the [degree-seven exclusion](SEVEN_SHADOW.md) removes four. A [stronger joint test](JOINT_SIX.md) addresses one to four events reaching six. Extensions with a degree one or two remain a separate open problem.

* **[Allowing degree two while retaining the upper bound four](JOINT.md#allowing-degree-two)** permits at most four double fours in the eleven. [Matching each degree-two event to its pair of neighbors](JOINT_LOW.md) gives a joint test on 2,145 profiles with no restriction on the location of twos. The [earlier eight-certificate proof](JOINT_SHORT.md) and the [single 3–4 certificate](JOINT_FIVE.md#one-certificate-for-degrees-three-and-four) are alternative routes for the case where no degree five occurs and the minimum is three.

* **[Sign Gram defect at least 192](TT_SIGN_DESIGN.md)** between two tens for **every third size**, without a degree restriction. The 7,581 integer rectangle certificates cover the two smallest defect levels, including the 34-edge numerical example from round 11. The gap implies an [upper bound of 120](TT_SIGN_UPPER.md) on the absolute sign determinant divided by 512.

* **[The binary adjacency matrix of two tens is invertible](TT_SIGN_RANK.md)** for any third size. Its complement and sign matrix are invertible too, even if every optional cell is independently interpolated. The sum of the entries of the inverse adjacency matrix lies [strictly between two and five](TT_SIGN_ENDPOINT.md). Combining this with the [sign determinant floor](TT_SIGN_CUTOFF.md) gives absolute determinants of at least 8, 29 and 10,752 respectively. These lower bounds extend to [independent choices at every nonpositive real overlap](TT_POSITIVE.md). In particular the strictly positive real direct overlaps and the strictly positive real two-step overlaps each contain a perfect matching. The [complex disk theorem](TT_DISKS.md) also allows independent attenuation of the imaginary parts of the overlaps while preserving invertibility. There is also an [exact criterion for both families of disks at once](TT_SIMULTANEOUS.md).

* **[Positive overlaps alone give quantitative expansion](MIXED_LOW_POSITIVE.md)** between two tens. Even retaining only state-weighted real parts above $1/250000$, each set of two through eight rows has more neighbors than rows, and there is a perfect matching. The underlying inequality applies to arbitrary sizes. The [five-row bound](MIXED_LOW_POSITIVE_FIVE.md) forces 26 positive real entries in total from a ten to any side, with an explicit size-dependent threshold. Between tens [at least 27 entries exceed $1/6000000$ and some line has four strictly positive entries](MIXED_LOW_POSITIVE_FOUR.md). The [stability argument](MIXED_LOW_POSITIVE_STABILITY.md) forces four in a line above $4\cdot10^{-10}$.

* **[At least 54 quantitatively positive two-step overlaps](TT_CENTERED_STABLE.md)** between two tens, for any third size. The state-weighted real parts exceed $15/(94\cdot10^6)$ in at least 54 cells. At 46 contacts each of the 54 other cells exceeds $7.5\cdot10^{-6}$.

* **[Ten vertex-disjoint paths through the third context](TT_TRANSFER.md)** exist for two tens and any third size. Both the two-step overlap and the direct overlap minus the two-step overlap are invertible off the state. Every nine-by-nine minor of the full difference has absolute value above 0.00008. In particular, both tens intersect the third span only on the state, and the dimension is at least the third size plus nine.

* **The two tens have all nine principal cosines off the state strictly between [1/50000](TT_PRINCIPAL_FLOOR.md) and [4999/5000](TT_PRINCIPAL_SHARP.md)** for any third size. Hence the overlap is invertible and the two spans intersect only on the state, with explicit margins. Both proofs use the probability deficits on one side and the sums of deficits over neighbors on the other.

* **Two tens with any third size.** The ordered overlap sum [has lower bounds](Q_UPPER.md) and [reflected-plane upper bounds](Q_REFLECTED.md) giving $18+1/36<Q<22-1/\sqrt{18}$. With a degree at most two between the tens, $18+17/200<Q<22-\sqrt{17}/10$. For the off-state compression of $I+2P_C$ between the tens, of Frobenius norm $d$, the full relation is $18+2d^2\le Q\le22-2d$ with $d$ as defined in the linked note.

* **[If the reflection carries one ten onto the other](TT_UNITARY.md)**, then all six directions have incomparable lists after merging identical third lists. No three two-element lists from the third context into one ten can form a triangle. This is conditional on the endpoint $d=1$.

* **[At a degree-two event between the tens](MIXED_LOW_REVERSE.md)** the two neighbors have reverse degrees summing to at most twelve. Equality occurs at most once across both tens, for any third size. The same calculation gives costs for individual reverse degrees that apply to other context sizes.

* **[At most one of the twenty events has a single neighbor in the opposite ten](MIXED_LOW_OPPOSED.md)** for any third size. [That neighbor has reverse degree at most four](TT_LEAF_REVERSE.md) at 31 events. The proof uses a shifted sign column to rule out the last possibility from [the first test](TT_LEAF.md).

* **Each ten also has a joint bound on large degrees.** With **arbitrary** other sizes, [at most three events of a ten miss at most four members of a fixed target](MIXED_HIGH_ANY.md), generalizing [the ten-column result](MIXED_HIGH_SIX.md). At 31 events [a seven permits at most one six towards the other ten](MIXED_HIGH_SEVEN.md), and [an eight permits at most one seven towards the eleven](MIXED_HIGH_EIGHT.md). The excess over five towards the other ten and over six towards the eleven are therefore at most three each. When two tens are present, let $m$ be the smaller count of missed positions on either side of an event. [The sum of $(5-m)_+$ over a ten is at most four](MIXED_HIGH_TENS.md), for arbitrary third size. At 31 this permits at most four events per ten seeing at least six members of the other ten or at least seven members of the eleven.

* **The eleven has at most four units of degree above six.** With $h$ the larger of the two degrees at each event, [the new bounds](MIXED_HIGH_BUDGET.md) are $\sum(h-6)_+\le4$ and $\sum(h-7)_+\le2$. Thus any two maxima sum to at most 16 and any three to at most 22, even with directions chosen separately.

* **Degree at most seven between the two tens at 31 events.** The [remaining two-neighbor pattern](MIXED_HIGH_DOUBLE.md) forces one probability below the new floor. The proof uses all nine remaining rows and 207 integer contradictions, with no restriction on the dimension or other degrees. In fact [at most one event of each ten](MIXED_HIGH_PAIR.md) can miss only three neighbors on either side, counting both directions together.

* **Every event in either of two positive tens misses at least three members of the remaining context.** In particular **degree nine from a ten to the eleven is impossible** at 31 events. A [singleton followed by a doubleton](MIXED_HIGH_LEAF.md) requires probability below $1/40$ at its start, contradicting the floor below. This also reduces degree eight between tens to a singleton and a doubleton in the eleven.

* **Any two events of one ten miss at least seven columns in total opposite another ten.** The [two-step inequality](MIXED_HIGH.md) applies through a ten with arbitrary other sizes. In particular any two degrees from a ten to the eleven sum to at most 15. At most two events of the eleven can have degree at least eight towards either ten.

* **Every probability in either of two positive tens exceeds $2431/90000>0.027$.** A [shorter proof](TT_HIGH_FLOOR.md) gives $2413/120000>1/50$. The [minor argument](TT_HIGH_MINOR.md) reaches $47/1875>1/40$. The [strict bound](TT_HIGH_STRICT.md) handles two exceptional sign matrices with both row sums of the reflected matrix. It also bounds the combined mass of any two events in an eleven facing a ten. These bounds allow arbitrary third size, weights and dimension.

* **[At a degree-two event between the tens](MIXED_LOW_REVERSE.md)** the two neighbors have reverse degrees summing to at most twelve. Equality occurs at most once across both tens, for any third size. The same calculation gives costs for individual reverse degrees that apply to other context sizes.

* **[At most one of the twenty events in two tens can miss only three positions in the third context](MIXED_LOW.md)**, regardless of its size. This limits degree eight toward the eleven at 31 events and degree nine toward the twelve at 32 events. The argument charges one- and two-element lists to the deficits on both sides.

* **A sharp seventh-degree trace inequality for two tens.** For a third size $10+r$ with $r=1,2$, the [new frame polynomial](JOINT_SPECTRAL.md#a-sharp-seventh-degree-trace-inequality-for-two-tens) satisfies $\operatorname{tr}_{\psi^\perp} F P(2F-3I)\le191-27r$. The spectral relaxation attains the bound. The proof and projection-word expansion have an [integer and rational check](check_frame_cut.py). A [second sharp polynomial](JOINT_SPECTRAL.md#a-second-sharp-trace-bound-using-the-largest-positive-eigenvalue) also uses the comparison between the largest positive and the leading negative eigenvalues. Neither requires additional averaged coordinates.

* **Every event of a ten has a two-step path that branches at the second step.** In either order of the other contexts, [some actual neighbor has at least two onward contacts](NO_SINGLETON_COVER.md). In particular when only two columns are missed, some third-context neighbor has exactly those two contacts. [A stronger bound](SINGLETON_MASS.md) forces positive total signed contribution through nonsingletons and controls the total probability of leaves whose targets are missed.

* **One degree three and nine degrees four on each side.** At arbitrary weights such a pair of tens must have [15 to 18 squares](TT39_LAST.md) and [two degree-four events sharing zero or three neighbors](TT39_BOTH.md) on each side. The [spectral bound](TT39_BOUND.md) and [simultaneous test for potential columns](TT39_ONE.md) use no third size assumption.

* **30 to 46 edges between any two positive tens.** [The upper bound](TT_CENTERED.md) compares a centered nine-dimensional compression with the [classical order-eleven determinant bound](ORDER_ELEVEN.md). It applies to every triangle-free extension for any third size and weights. This excludes the last case from the [previous 47-edge bound](UPPER_47.md). [At 46 edges](TT_CENTERED46.md), all mutual degrees lie between three and seven, at most four are three and the complement has absolute determinant at least 277. [Every pair of rows or columns differs in three to eight positions](TT_CENTERED_SPLIT.md), with extra restrictions on how other rows split these positions. [Every third event sees at most three members of one of the tens](TT_DISTANCE.md). When it sees at least two in each, it has at most seven neighbors in total. At 31 events with minimum degree three, [the mutual degrees are at most five](TT_STAR.md) if the 46-contact complement determinant has magnitude at least 289. [If one side is cubic](CUBIC_OPPOSITE.md), the opposite degrees have counts $m,10-2m,m$ at degrees two, three and four with $1\le m\le3$.

* **Every event of a ten misses at least two members of each opposite context.** A [single squared norm](NO_CONSECUTIVE.md) excludes consecutive singleton steps out of a ten for arbitrary other sizes. In $(10,10,11)$, [at most one event per ten](TWO_SEVENS.md) sees seven or eight events of the other ten. [An eight forces every other degree on that side to be at most five](EIGHT_SIX.md#the-last-three-patterns-are-impossible). These bounds hold in all triangle-free extensions.

* **Two nearly uniform tens are impossible, regardless of the third context.** [The complete argument](TWO_TENS.md) forces some $|10p-1|>1/50000$ on the tens alone, including cases $(10,10,11)$ and $(10,10,12)$. It also forces a deviation of that size in some [orbit mean](TWO_TENS.md#a-symmetry-consequence) under any group preserving the pair graph.

* **No regular pair of tens in any dimension, at arbitrary probabilities.** [The last two spectral cases](FINAL_DEFECTS.md) exclude all four-regular supports. Each side must have a degree at most four. The result holds for actual supports and any triangle-free extension, for any third size.

* **Near uniformity in two tens alone forces all mutual degrees to be three or four.** [The new degree-five proof](NEAR_FIVE.md) assumes $|10p-1|\le 1/50000$ on the tens only. It applies for arbitrary size and weights in the third context.

* **Some four-cycle contains a degree-three event** [under the same nearly uniform hypotheses](HIGH_SQUARES.md). A [single integer matrix](PARTIAL_DUAL.md) can test all completions of a partially specified incidence pattern. The proof uses 168 such matrices.

* **Every four-cycle needs at least three degree-four corners** [between nearly flat tens of degrees three and four](LOWSQUARE.md). This applies to two flat tens facing an eleven with arbitrary weights. A cycle with a degree-three event leaves 24 local patterns.

* **At least 86 edges at 31 events.** [Charging four-cycles](TT_30.md) strengthens [the reflected-flow test](TT_29.md) to at least 30 edges between any two positive tens. The [ten-to-eleven bound](EDGE_28.md) gives at least 28 for each of the other pairs. These counts apply to actual nonzero products.

* **Disjoint neighborhoods are compulsory** [in both tens](ALL_INTERSECT.md) if all mutual degrees are three or four and all common counts are at most two. This holds at arbitrary probabilities and arbitrary third size. In the flat-tens case with an eleven, at least one endpoint of every disjoint pair must have degree three.

* **No 31-event example within 2% of uniformity.** [The combined proof](INTERVAL31.md) forces some $|s_i p_i-1|>1/50$, where $s_i$ is the context size. It uses two- through four-event Gram matrices and the exact count of pairs in each ten. It allows arbitrary dimension and assumes no symmetry.

* **Any two degree-four lists must intersect between nearly uniform tens of degrees three and four.** [The block argument](FLAT_HOLES.md) assumes $|10p-1|\le 1/50000$ only on the two tens. Each degree-three event lies on at most one four-cycle. Together with [the four-regular result](REGULAR_DEFECT.md) this forces an irregular pair in the flat-tens case below.

* **Four-regular pairs, arbitrary weights and third size.** A [signed triangle bound](FOUR_REGULAR.md) excludes the closed Petersen support between two tens. If every pair of rows and every pair of columns shares one or two neighbors, [the triangle requirement forces a contradiction](REGULAR_DEFECT.md). The two sides have the same number of exceptional pairs with zero or three common neighbors. That number is [at least two](ONE_DEFECT.md) and [at most three](REGULAR_MOMENT.md), using [a spectral bound](REGULAR_BUDGET.md). There is also [a direct analytic argument for at most four](REGULAR_SMALL.md).

* **Two flat tens, arbitrary probabilities in the eleven.** [The two tens must have all mutual degrees three or four](FLAT_FIVE.md). Any two events in a ten have at most two common neighbors in the opposite ten. Degree five forces equality in a sector estimate. Its neighborhood in the eleven would have mass exactly $1/4$ and must contain three or four events. Both choices give contradictions.

* **Low degrees out of the eleven at arbitrary probabilities.** [At most six](SIX_LOW.md) events can have degree at most two toward either fixed ten. [Each low event costs](LOW_COST.md) more than $3/8$ in combined probability deficit on average, counting each endpoint just once. A tree of seven two-neighbor lists is impossible. [Component bounds](EDGE_27.md) and [reflected flows](EDGE_28.md) force at least 28 edges between the ten and eleven.

* **Packing $K_{3,3}$ in $(10,10,11)$.** A complete three-by-three block between the tens [costs more than $3/4$ of their combined deficit](DISJOINT33.md). At most two are vertex-disjoint. For two blocks at least one of the opposite cross patterns is a perfect matching. In a maximal extension, [a triple meeting only four members of the eleven](FOUR_INSIDE.md#what-if-the-lighter-side-sees-only-four) must have a degree-two row toward it.

* **At most one inclusion by a single neighbor in a ten.** [The ten tests](ONE_STEP.md) work for arbitrary opposite sizes. In a maximal extension with all degrees three or four, a nested pair uses over $343/500$ of the unit probability deficit. A pair with exactly one private neighbor in each direction per row costs over $67/200$.

* **No $K_{3,3}$ between tens of mutual degrees at most four in $(10,10,11)$.** Without a degree restriction the [heavier triple](THREE_BY_THREE.md) in such a block has just 13 possible lists up to relabeling, with each degree at least four and some degree at least five. In a maximal extension [it sees at least five events in the eleven](FOUR_INSIDE.md).

* **At most one $K_{2,5}$ per orientation between two tens.** [The uniqueness result](UNIQUE_COMMON.md) works for any fixed target with five events outside the common list. Between tens [such a pair has mass below $109/711$](PAIR_FIVE.md), leaving eight incomparable rows and at most one far pair among them. [Eleven deficit bounds](COMMON_MASS.md) control the cost of common lists for sets of two through six rows.

* **No $K_{3,4}$ between the tens in $(10,10,11)$.** [Three marked rows](THREE_BY_FOUR.md) with four common columns force at least five distinct nonempty contact patterns in the third context, independent of its size. When the third context has eleven events, the remaining 19 multisets all have exact contradictions. This holds for arbitrary probabilities and in every triangle-free extension.

* **Pairs with no common neighbors.** If an event in a ten has $h>0$ such partners, its degree into any other context of size $s$ is [at most $s-2-h$](FAR_GROUPS.md). With five such partners it has at least sixteen nonneighbors across the two other contexts combined.

* **Common neighbors.** [The common list bounds](COMMON.md) forbid $K_{2,6}, K_{3,5}, K_{4,4}$ between the tens, and $K_{2,7}, K_{3,6}, K_{4,5}, K_{5,4}$ from a ten into an eleven. These restrictions apply to all probabilities.

* **Low degrees out of a ten.** [At most four](FIVEANY.md) events have degree at most two towards any fixed opposite context, giving at least 26 edges. The proof uses [probability bounds on small neighborhoods](ROWCAPS.md) and extends [the eleven-column test](FIVE11.md). Towards an eleven, [four such rows must cover at least seven columns](TWO11.md). Three degree-two rows forming a triangle on the columns require at least twelve events in the third context.

* **Counting double pairs.** At relative radius $1/50$, [each degree-two direction out of the eleven](C_DEGREE.md) uses two endpoints in a ten unavailable to far pairs or double pairs. At $1/61$ one or both have type $34$, and at [$1/75$ both do](C_DOUBLETONS.md). [At most one degree-two event points to each ten](C_BLOCK.md), precluding any far pair there. [At most one far pair](FAR_FIFTY.md) occurs in either ten. A [counting argument](DOUBLE_CHARGE.md) charges all double pairs to types $34,35,44$ and slots with at least three common neighbors.

* **Two-percent interval.** [The two tens have all their mutual degrees in $\{3,4\}$](TEN_FIVE.md) throughout relative radius $1/50$. This leaves degrees two through four out of the eleven.

* **Degree and probability.** [A simplex identity](SIMPLEX.md) gives $p\le2209/23425$ at every event of degree two on either side, with extra costs for shared neighbors. This holds for arbitrary sizes and probabilities. [Five inequalities](FIVE.md) exclude five neighbors from the eleven to either ten throughout relative radius $7/300$. See also [six other inequalities](NOFIVE.md) valid at arbitrary weights.

* **Two tens at arbitrary probabilities.** If the minimum degree between them is at least three, [they contain a four-cycle](FOUR_CYCLE.md), regardless of the third size. The proof uses 49 new small integer matrices. With the same two context sizes [the ordered overlap sum](Q.md) satisfies $Q>18+1/36$, improving to $Q>18+17/200$ if a degree at most two occurs between the tens.

* **Earlier interval.** [The wider interval proof](WIDER.md) excludes the entire relative radius $1/200$ around the contextwise uniform probabilities, including exact uniformity. This supersedes the earlier necessary condition below.

* **$(10,10,11)$.** [At least two of the eleven-event context's 22 directed degrees must be two or five](UNIFORM.md) if $|s p_i-1|\le1/2000$ in every size $s$ context. This includes actual nonzero supports. Two exceptional directions could belong to one event. Equation (1) gives a stronger bound depending on degrees in both tens. The proof couples local three- and four-event Gram matrices to a global count of common neighbors.
* **$(10,11,11)$.** [Every maximal triangle-free extension has some event of degree at least four towards another context](SUBCUBIC.md), for arbitrary probabilities. The [integer dual](maximal.json.gz) uses 552 positive semidefinite blocks. The word maximal matters since additional permitted edges can carry zero amplitude.
* **All three.** [The two-event tests](MODEL.md) exclude 230, 328 and 418 local profile orbits for uniform probabilities within contexts, in the order of the three unequal rows below. In any maximal extension, if two events in a ten share at least two neighbors in each other context, both common counts equal two. This last assertion uses uniform weights.
* **Expansion.** [Any nonempty zero rectangle](SHIFTED_HALL.md) between two positive contexts leaves at least eleven events outside its two sides combined, except possibly when the two outside counts are one and nine. In particular any two through eight events in a ten see at least one more neighbor than their number, even into a larger context.
* **Nested lists.** [Five small Gram certificates](CHAIN.md) bound the probability on chains of nested neighborhoods. In maximal completions, contexts of sizes 10, 11 and 12 contain subsets of at least 8, 7 and 6 events respectively in which each pair admits both orders of length-three paths.
* **Spectral inputs.** [The ordered cross-context squared-overlap sum and frame bounds](SPECTRUM.md) replace the equal-size bounds. Both triples with two tens retain $F<41I/20$ on the state complement. For $(10,11,11)$ the bound proved here is $F<9I/4$. The rank and triple-trace conditions alone permit $\sqrt5$ in that case. The example is a projection model only.

## Scale and strategy

The [profile catalogue](profiles.py) assumes a smallest positive example and a maximal extension. An exclusion using this convention at 32 events would still need to handle 31 to prove minimality of 33. The unfiltered support mode of [the model](MODEL.md) allows both nonmaximality and mergers. Root orders retain the three physical sizes, and identifying equally sized contexts uses averaging, with no automorphism hypothesis on the graph.

| Sizes | Oriented records | Profile orbits | Uniform orbits before local duals | Base variables | PSD blocks |
|---|---:|---:|---:|---:|---:|
| 10,10,10 | 8,657 | 3,234 | 178 | 78,541 | 4,172 |
| 10,10,11 | 37,487 | 13,492 | 737 | 332,458 | 17,182 |
| 10,10,12 | 50,974 | 18,132 | 1,078 | 452,087 | 22,775 |
| 10,11,11 | 51,970 | 18,453 | 1,435 | 459,528 | 23,208 |

[estimate.py](estimate.py) counts coordinates and blocks before optional constraints in the same model for all four rows. The last two columns use arbitrary probabilities. The equal-size row reproduces the audited catalogue before the 25 extra leaf deletions. The counts concern local data, and give neither a graph count nor a run time. The larger global models in the table have not been solved. The base system implements the order-four labelled moments, pair projections and grouped sums. Higher families of the full thirty-event proof, including the coupled spectral constraints, are still to be transferred.

**Next target.** Test [where degree five occurs](PLAN31.md#the-seven-degree-five-cases) in a maximal extension with all degrees between three and five at 31 events. Even a complete exclusion of this range leaves the low-degree and higher-degree cases open.

## Reproduction

Run in this directory with CPython 3.12 and ordinary assertions. The proof checks need only the standard library and the adjacent repository files.

```sh
set -e
for name in verify_shifted_hall chain_bounds check_spectrum check_catalog local fans robust doubleton simplex common common_mass unique_common pair_five one_step three_by_four three_by_four_masks three_by_four_eleven three_by_three four_inside four_light k33budget disjoint33 far_groups rowcaps low_cost six_low edge_27 edge_28 tt_29 tt_30 cubic_opposite upper_48 upper_47 balanced_47 two_sevens eight_six eight_six_last five11 fiveany triangle two11 wider nofive five ten_five flat_five c_doubletons c_degree double_charge far_fifty c_block regular_defect one_defect regular_moment final_defects tt39_bound tt39_one tt39_high tt39_two tt39_both tt39_seven tt39_last flat_holes lowsquare near_five all_intersect high_squares two_tens four_cycle subcubic control estimate
do
    python3 -B -S "$name.py"
done
```

[control.py](control.py) constructs exact assignments to the general, nonuniform equations on H33, an asymmetric split with two size-13 contexts, and a refinement with three different sizes. These controls supply observed profiles, bypassing the small-example catalogue. Both first and second projections pass. The 120 second-projection blocks also agree entry by entry with direct vector calculations.

Optional numerical generation used Clarabel 0.11.1, SciPy 1.18.1 and NumPy 2.5.4. The small pair and fan modules expose `generate` functions. For restricted global models the CLI below prints dimensions and only saves a dual after integer verification. Choose a new output file. Cases 1, 2 and 3 are the three unequal rows in table order. The next two arguments restrict every directed degree.

```sh
python3 -B pilot.py 3 1 3 --out candidate.json.gz
python3 -B pilot.py 1 1 12 --uniform --local --star --build
```

In $(10,10,11)$ the initial global run with maximal degrees restricted to three and four did not produce a verified separator. Neither did the uniform run with the 230 local orbits removed and additional root counts, or a uniform run adding second projections before those removals. The local combinatorial argument above adds information absent from those runs. Failure of an integer check establishes no feasibility claim.

For $(10,11,11)$, dropping maximality and allowing mergers increases the degree-at-most-three model from 396 to 833 profile orbits. Neither the first-projection test, its variant with root counts, nor the second-projection test separated that class by integer arithmetic. A degree-four event on the actual support remains an open strengthening.
