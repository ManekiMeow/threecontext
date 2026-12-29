# Conditions used with degrees three through six

This review of [joint_six.py](joint_six.py) asks which inputs need more
than [the check for degrees three through five](../check31/README.md).
It found no condition requiring a maximum degree of five. The checks
below isolate the conditions newly active at six. They do not reconstruct
every coefficient of the entire model or evaluate a joint separator.

## Scope of the test

Assume a positive realization with sizes $(10,10,11)$ over either field,
in any dimension, and choose a **maximal triangle-free extension** with
every degree into each opposite context at least three. Nonedges must
have zero overlap. An edge may have zero overlap as well.

* By the [thirty-event exclusion](../audit30/README.md) and the nine
  facing ten obstruction, equal lists are impossible in each ordered
  pair of contexts. Two events having equal lists could be merged by
  adding their state-weighted vectors.
* A list misses at least four positions, since the at least three
  neighbors on the other side would otherwise have identical lists of
  size three or be unable to fit. [Seven is excluded](SEVEN_SHADOW.md)
  and [strict expansion](SHIFTED_HALL.md) forbids two sixes at one root.
* Let $e$ count the events attaining six. [Theorem 1.19](JOINT_FIVE.md)
  and the [four-unit bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
  give $1\le e\le4$. [The triple theorem](UNIQUE_TRIPLE.md) permits at
  most one such event in the eleven. These results concern the chosen
  extension. No number or direction of fives is specified.
* Starting from [the independent domain](check_high_profiles.py), removing
  eight profiles with two sixes in the eleven leaves exactly 4,022.
  The production filters give the same set. There are 36 root labels
  with the two targets ordered, or 19 up to exchanging them.

## Previously inactive local bounds

**Five common neighbors.** The condition in `joint_counts.py` comparing
the common count with $b-5$ at a source ten now occurs on exactly seven
ordered profiles. A target eleven would require six common neighbors,
hence equal lists. For a target ten, the private counts are $(1,0)$ or
$(1,1)$ up to exchange. Use [the pair bound](PAIR_FIVE.md)
$p_x+p_y<109/711$. Two disjoint pairs would then have total mass
below $218/711<1/3$, impossible since the other six events have mass
at most $2/3$. Two qualifying pairs sharing $x$ give three rows with
at least $5+5-d(x)\ge4$ common neighbors. That contradicts
[the three-by-four exclusion](THREE_BY_FOUR.md), already used in
the correlation test. This gives both uniqueness rows without any
additional certificate for overlapping pairs.

**Six between tens.** [The two-ten bounds](MIXED_HIGH_TENS.md) give
$p_x<91/1000$ and $p_x+p_y<177/1000$ for two such rows on a side.
For a pair the intersection lies between two and five by counting
and distinctness. The additional high-degree sum in this generator
is at most $e$. The sums in `mixed_high_pair` and `mixed_high_budget`
vanish at maximum six. The [47-contact bound](AUDIT_HIGH_CONTACTS.md)
explicitly includes degrees up to six between the tens.

**Four misses with an intermediate ten.** Write $m$ for the number
missed and $k$ for the degree into the intermediate ten. For $m=4$
the source is the eleven. Strict expansion and the minimum degree
give $k=3$. The three intermediate lists are distinct subsets of the
four positions, each of size at least three. Their union is all four,
so their masks are $(7,11,13)$ or $(7,11,15)$ up to permutations.
The [two-step test](MIXED_HIGH.md) gives both $p_x<11/125$ and
$18p_x+6p(N_T(x))<3$ in these two cases. At $m=5$ the only possibilities
are still $k=3,4$, including now the case of six into the eleven.
For $m=6$, $k\le5$ and the elementary bound
$18p_x+6M\le24M/(1+3M)$ with $M=p(N_T(x))\le k/9$ suffices.
For $m\ge7$ use $M<1$. These last cases and $m=5$ are covered in
[the earlier cap review](../check31/reports/caps.md).

**List capacities.** At degree at least four, including degree six,
use $t=10p\le10/9$. Degree three uses $t\le71/64$ for arbitrary sizes.
Each cell member needs its own distinct list. Include all compulsory
marked positions. Exclude positions seeing any of the same marks.
A nonedge to a mark on the remaining side needs a witness by maximality,
which can also be a compulsory mark. Fill by descending degree as
the caps are nondecreasing. Cells of a ten use the floor
$9000t\ge2431$ per member. In an eleven sum the same floor on pairs.
For individual sector caps an independent exact check uses masses on
the grid $\frac1{54}\mathbb Z$. The minimum of the reciprocal sum
has all unpinned sectors equal by strict convexity. Pinned coordinates
are multiples of $1/9$, so the grid contains an optimizer.

## Other degree dependencies

* The base builder uses physical sampling factors $a-1,b,c$ and both
  orders of the tens. Its mass method replaces the equal-size lower
  bound. The singleton and degree-two conditions have no such events
  here. The simplex cost for a degree-three root and the one-step,
  far-pair and two-ten irregularity restrictions allow larger degrees
  at other events.
* Degree clipping in the swapped and path tests groups columns only.
  All multiplicities, cap slacks and incidence terms use actual degrees.
  The edge-total method uses balance only, without an inventory.
  The correlation bound uses at most two additional common neighbors
  of a triple between tens by the same three-by-four exclusion.
  Its stronger branch for maximum four is inactive.
* The angle and principal tests use the unrestricted two-ten constants
  $117/1000$ and $9997/10000$ for the defect parameter and squared
  cosine upper bound respectively. The sign gap and low-event options
  are off. The frame bound $41/20$, trace bounds and rank cut use
  the sizes alone besides the realization conditions.
* The three-list and outside tests require only the selected lists of
  size four, at least three neighbors at a center and at least three
  on the side of size ten. The packing test selects $h=4,5$ and
  requires distinct lists. Lists with $h=6$ are allowed. The
  four-position test charges pairs only when the high root misses
  **four** positions. With maximum six this means a six into a ten.
  The private-list identity uses maximality. Path labels test degrees
  at least four, and the compressed amplitude block is a congruence
  grouping by column kind and degree. The list variance and balance
  identities allow all actual degree coefficients, including $6-4$.
* Unit and frequency rows use contractions for projection words and
  projected incidence entries. A common cell with projection $P$
  forces orthogonal marked vectors, hence
  $10|\langle f_i,Pf_j\rangle|
  =5|\langle f_i,(2P-I)f_j\rangle|\le5/9$.
  No maximum-five estimate is needed for these rows.

## Weights formed before averaging

For a fixed root $i$ and any available mark $L_i$, the product at
threshold $k$ is
$$
 (1_{i\text{ reaches six}}-k)L_i+
 \sum_{j\ne i}1_{j\text{ reaches six}}L_i=(e-k)L_i.
$$
The sum includes partners in all three contexts. Use its negative
at $k=4$. Both weights are nonnegative. Similarly all count and
mass products in the population test use $1\le e\le4$ and $f=0$
for the number reaching seven. No directional presence test for
fives enters.

On this particular domain both projection marks are omitted at
every root label because either target could supply a six among
its partners. The retained marks are $1,t_i,t_i^2,M_B,M_C$ where
$M_X=10p(N_X(i))$. The hidden-sector Gram uses the two list sums
and their residual state component with sign reversed, against
$f_i$, all at Gram scale ten. Their cross entries with the root
are all $t_i$. For the three sectors the mass caps on this scale
are $10k_j/9$ with
$$
(k_1,k_2,k_3)=(d_B,d_C,\min(9,b+c-9-d_B-d_C)).
$$
The final entry is at least two by strict expansion. Cauchy in
each sector gives $9t_i^2\le10k_j Z_j$ for $Z_j$ equal to ten times
the root projection energy there. Summing after division by $k_j$
uses $\sum_j Z_j=t_i$. The weighted scalar slack therefore holds
even with both projection marks missing.

## Reproduction

From `search/unequal` with assertions enabled

```sh
for check in inputs preconditions screen weighted
do
    python3 -B -S "check_six_$check.py" || exit 1
done
```

* `inputs` independently rebuilds the two pair-mass tests, five
  six-between-tens tests and four tests with four misses. Every
  equation and inequality up to normalization and all 24,117 Gram
  entries match. A full expansion of each triangular factor by
  columns gives a largest integer upper bound of
  $-98\,835\,099\,972\,930\,148\,898$ using coordinate bound ten.
  The checker shares the stored inputs, coordinate names and order
  of columns with the production generators.
* `preconditions` checks the domain, all root caps and 31,502 cells
  with 63,004 target budgets by direct subsets. There are 2,650
  cells below the trivial mass cap.
* `screen` compares 71,863 generated forms on isolated profiles,
  counting repeated global rows. It treats the product and second
  moment as abstract marks and skips deduplication.
* `weighted` gives each ordered pair its own symbols, retaining
  the second-moment identifications. It checks the 8,549 nonzero
  terms of the 190 retained forms and the omission of all 76
  unavailable projections. These comparisons concern the marks
  passed into the weighted tests, before forming the final matrices.
