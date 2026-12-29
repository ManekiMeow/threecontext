# Review of the maximum-four model

The review concerns the 2,477 ordered profiles of `joint_screen.screened(2,4)`,
the marked tests in `joint_low.weights` and the degree-sensitive parts of
`joint_low.base`. I found no condition needing a minimum degree of three.
The checks reconstruct selected parts documented below. They do not
assemble the full model, evaluate a separation certificate, or prove
that this branch is impossible.

## Hypotheses

Assume a positive realization with sizes $(10,10,11)$ over either
field in any dimension. Work in a **maximal triangle-free extension
with maximum directional degree four**. Missing edges have zero overlap
and all arguments permit allowed edges with zero overlap.

* Every event has at least one neighbor in each other context by the
  state sum. At a singleton list the sole neighbor's list in the
  remaining context must complement the root's by maximality and triangle
  freedom. Two lists of size at most four cannot cover ten positions.
* All lists are distinct within each direction. Equal lists would
  permit merging by adding state-weighted vectors, giving three tens
  or a nine facing a ten. These are eliminated by the [thirty-event
  exclusion](../audit30/README.md) and its input results.
* Let $D$ count **events** with at least one two-element list, and
  $H$ count events of the eleven with two four-element lists. Then
  $D\ge1$ by the [degree three through five result](JOINT_FIVE.md)
  or its earlier three-four subcase. Separately $H\le4$ by
  [the maximum-four certificate](JOINT.md#allowing-degree-two),
  which explicitly allows arbitrary degree-two events.
  No restriction on the location of degree two is needed.

## Reconstructing the profile table

Take any order $(A,B,C)$ with sizes $(a,b,c)$.
Choose the two degrees of each mark from $2,3,4$.

* Across $A,B$ the common count on $C$ ranges from zero to the smaller
  list size. It is zero exactly on an edge, by triangle freedom and
  maximality. This determines all occupied cells including the subtraction
  of the partner on an edge. There are 621 ordered nonedge profiles and
  243 edge profiles.
* Within $A$, choose both intersections between zero and the smaller
  corresponding list size. All unions fit since each has at most eight
  members. Reject equal lists. Inclusion on either side is equivalent
  to reversed inclusion on the other. Indeed every vertex avoiding
  one list is a neighbor of its owner on the remaining side by maximality.
* If $h>0$ vertices in $C$ see both marks, their $B$ lists are confined
  to the $w$ unused $B$ positions. Thus $w\ge2+1_{h>1}$ by distinctness.
  [Strict expansion](SHIFTED_HALL.md) gives $w+c-h\ge11$, since both
  complementary counts are at least two. Also exchange $B,C$.
  This leaves 1,613 ordered same-context profiles.

These rules alone reproduce the entire screened table. They supply
a necessary superset of realizable profiles, without an assertion of
completability. There are 27 ordered root labels, 15 up to reverse order.

## Low-degree costs, list budgets and scalar products

Use $t_i=10p_i$. [The simplex bound](SIMPLEX.md) at a root $i$ of
degree two towards $B$ uses $x=8/39,y=12/65,\lambda=130/47$.
The two opposite and same-side factors have
$(a^2,sa)=(x,y),(1/x,y/x)$. With $g=2(1+sa)/(1+a^2)$
their cost for one common neighbor vanishes. For two common neighbors
$55225(2g-g^2)$ equals $3696$ on $C$ and $48336$ on $A$.
The list-mass coefficient vanishes and the root coefficient is
$585625/55225$. Thus the ordered row is
$$
552250 - 585625 t_i -3696\sum_{j\in C:h_j=2} t_j
                     -48336\sum_{j\in A-\{i\}:h_j=2} t_j\ge0,
$$
where $h_j$ is the number of shared $B$ neighbors. This uses the
$(A,C,B)$ view with multiplier $c$ and the $(A,B,C)$ same-context
view with multiplier $a-1$. The degree-three simplex costs $38,33,128/25$
also allow degree two elsewhere.

The degree caps for two, three and four are $22090/23425,71/64,10/9$
in $t$ units. With the sector cap they give $25/27$ on the three
$(2,2)$ labels, $4418/4685$ on the other twelve labels containing
a two, $71/64$ on nine and $10/9$ on three. To recover the sector
cap, minimize the reciprocal sum of the three masses. Free masses at an
optimum are equal, and bound endpoints are on the $1/9$ grid. Thus an
optimizer lies on the $1/54$ grid. With maximum four every missing count
is at least six. In particular with intermediate size ten and list
mass $M=10p(N)$, $9t+3M\le10+40/3<25\le5(m-1)$ for $m$ misses.
No special high-degree row is active.

For each group of events seeing the same marks, include all compulsory
marked positions, avoid positions seeing a shared mark, and witness every
missing edge to an opposite mark. A compulsory position can supply a
witness. Taking the largest caps of distinct available subsets bounds the
cell mass from above towards each target. This retains the cell seeing
neither mark. The individual floor $9000t\ge2431$ in a ten and the
pair floor $9000(t+t')\ge2431$ in the eleven are
[unconditional two-ten bounds](TT_HIGH_STRICT.md).
For a cell in an eleven with at least two members, sum the pair floors
over unordered distinct members and divide by the number of partners
per member. The scalar frequency, mass and moment tests in
`joint_screen.apply` use the upper cap slacks, the floors and their
products before averaging.

Every degree-two event contributes $1-9p_i>8/53$, so six is a valid
upper bound on their union in one ten. A [stronger theorem](FIVE_COMBINED.md)
gives five. The inherited direction bounds of
[four in a ten](FIVEANY.md), [six from the eleven to a ten](SIX_LOW.md),
and contact bounds [30 between tens](TT_30.md) and
[28 between a ten and the eleven](EDGE_28.md) permit degree two.
The upper bound 47 between tens is redundant here. The other same-side
conditions use [one-step inclusions](ONE_STEP.md),
[far pairs](FAR_GROUPS.md) and [two-ten irregularity](FINAL_DEFECTS.md).
Five common neighbors never occur here.

## Counting before averaging

For a fixed ordered root $i$ use the seven marks
$$
1,t_i,t_i^2,M_B,M_C,Z_B,Z_C,
\qquad M_X=10p(N_X(i)),\quad Z_X=10\|P_X f_i\|^2
$$
where $P_X$ projects onto the listed vectors.
For selection $F$ and threshold $k$, each available mark $L_i$
is multiplied by
$$
(F(i)-k)L_i+\sum_{j\ne i}F(j)L_i
=(\sum_j F(j)-k)L_i .
$$
Use $k=1$ for degree two and reverse the sign at $k=4$ for the
double fours of the eleven. A partner in the same context has
factor $a-1$ and the two other factors are $b,c$. On an edge
the partner belongs to the corresponding list. For class-count
products each ordered pair has the additional factor $a$ and each
diagonal root has factor $a$. Count, mass and sum of deficits of
each class are nonnegative against both weights.

The projection onto a partner's context is unavailable. For $D-1$
omit both projections. For $4-H$ both remain available at a root in
the eleven, only the ten projection at a root in a ten. In particular
the eleven is identified by the **source** of the selected partner.

The three orthogonal state sectors are the two list sums $S_B,S_C$
and $S_B+S_C-\psi$ with residual sign reversed. At Gram scale ten
each has cross entry $t_i$ against $f_i$. For a visible projection
take its Gram with the corresponding list. For all remaining sectors
together put their sums against $f_i$ minus its visible projections.
This gives the diagonal mass block, cross entries $t_i$, and last
entry $t_i-\sum_{\rm visible}Z_X$. Each sector has mass at most
$10 k_j/9$ for
$$
(k_1,k_2,k_3)=(d_B,d_C,\min(9,b+c-9-d_B-d_C)).
$$
The last cap follows from the mass floors on both lists and is
positive. Hence $9t_i^2\le10k_j Z_j$ by Cauchy, with $Z_3$ the
residual energy. Divide by $k_j$ before adding the hidden-sector
bounds. Weight all these matrices and slacks, the scalar moment
Gram of $1,t_i$, and cap and floor products before averaging.

## Other degree sensitivities

* The three-list and outside-score tests include the correction at
  every center with $d_A=2$ **or** $d_C<3$. A subset of $h$ selected
  endpoints can lose at most $2\binom h2\le(d_A-1)h$. Count the
  correction once per incident selected endpoint, scaled by the center
  deficit or by the full outside target deficit ten as appropriate.
* The [two-ten square bounds](JOINT_SQUARES.md) use the
  [three-by-three exclusion](THREE_BY_THREE.md) at mutual degrees
  at most four. The extra options assuming minimum three are off.
  The same three-by-three hypothesis suffices for the strengthened
  charge of `joint_corr_any`.
* The [threshold](JOINT_TRIPLES_THRESHOLD.md) and
  [witness](JOINT_TRIPLES_WITNESS.md) tests require maximality.
  For a pair $x,y$ in $A$, each vertex of
  $N_B(x)\setminus N_B(y)$ sees at least one in
  $N_C(y)\setminus N_C(x)$ and conversely. This gives the coverage
  lower bound by the larger cardinality. The threshold loop is empty
  for degree two. Missing edges between $i\in B$ and $v\in C$
  have between one and $d_A(v)$ common witnesses in $A$.
* The amplitude matrix uses actual minimum two for center degrees
  towards the third context. Grouping by tag and that degree is a
  congruence. Clipping to $[3,4]$ in the swapped moments groups
  labels only. The common counts and the degrees used in all
  denominators remain exact. The list balances permit negative
  coefficients $d-4$.
* The stronger angle settings requiring a low **between the tens**
  are off, as are the sign-gap option, high-degree population rows,
  packing and four-cover tests. The edge-total method uses balance
  without an inventory. No assumption about where a two occurs enters.

## Reproduction

From `search/unequal` with assertions enabled

```sh
for check in profiles screen marks positive
do
    python3 -B -S "check_low_$check.py" || exit 1
done
```

* `profiles` matches all 2,477 profiles, individual caps, 19,538 cells
  and their 39,076 target budgets using direct subsets. 374 cell
  bounds are strictly better than the trivial mass cap.
* `screen` checks 42,849 rows on isolated profiles, including repeated
  count rows. It treats products and second moments as abstract marks.
* `marks` compares 7,163 terms of 164 population rows and 6,138
  terms of 171 retained root marks. All 39 unavailable projections
  are omitted. Pair entries use independent symbols, retaining the
  production second-moment identifications.
* `positive` checks the simplex coefficients and compares the 309 scalar
  rows and 549 entries of 81 matrices produced from the weighted marks.

## The compact model

The [compact test](JOINT_LOW.md#two-versions-and-reproduction) retains
all 2,145 profiles surviving the additional maximality filter. For
same-side marks the independent domain check tries each possible
count of outside positions covered by common neighbors. For cross
marks it charges the partner's multiple witnesses against the total
number of positions needing any witness. This recovers exactly the
same profiles. There are 25 physical class labels. Direct summation
of each population product in the compact test gives 10,996 nonzero
terms in 380 rows, all reproduced by `check_low_marks.py`. This
includes the two counts of low directions out of the tens and the
one out of the eleven. The separate controls in
[the ordered subtraction](TRIPLES_TWO.md) and
[the unordered subtraction](TWO_CELLS.md) check the new Gram entries.
The compact model omits the weighted root and auxiliary screening
rows of the original version.
