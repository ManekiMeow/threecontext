# What does resolving the two transfers by degree buy?

The [ordinary list variance](JOINT_LIST_VARIANCE.md) subtracts a known
mean. Its two-by-two correction is fixed by the original pair data.
Resolving transfers by degree also uses [mixed class products](JOINT_QUOTIENT.md).
Their treatment in the numerical proposal makes a large difference.

**In the lean proposal there is only one scalar compatibility condition
between the two root sizes coming from these mixed products.** This is a
statement about the freedom to complete the cross entries. The ordinary
variance and the fixed principal submatrices of the larger Grams must
still be positive. The full model keeps additional tests on the mixed
products. None of the exclusions in [round 13](ROUND13.md) used either
list variance test.

## Exact rank calculation

Fix all coordinates except those named `quotient`. Consider the numerical
proposal with `--lean --cycles --triples --paths --frames --conditional
--variance --strata`, with or without `--compact`, with neither counts nor
edge totals fixed. This concerns the proposal before the extra rows for
fitting the residual. With these options the lean proposal omits every
previous Gram block using a mixed coordinate. None of its equations or
earlier scalar inequalities uses one. The last two scalar inequalities
are tests of the two stratified Grams themselves in fixed directions.

Within the stratified Gram for root size $a$, let $x^a_{jdk}$ be the
**change** in the entry between list $j$ and the single transfer to
context $k$ restricted to degree $d$, on varying only the mixed
coordinates. Use $j,k=0,1$ in the order of the two targets. This is the
only part that changes, apart from its transpose. The arrays obey
$$
\sum_d x^a_{jdk}=0, \qquad
x^{11}_{jdk}=x^{11}_{1-j,d^{\rm rev},1-k}.
$$
The first identity is the vanishing sum of the centered root classes.
The second exchanges the two tens. Each allowed pair of arrays also obeys
$$
\sum_d(d_1-3)x^{10}_{1d1}
=\sum_e(e_0-3)x^{11}_{0e0}. \tag{1}
$$
In the physical order with a ten $A$ and the eleven $C$, both sides are
the change of the same summed mixed product. It pairs the projection
onto $C$ of the classes of $A$ weighted by their degree towards $C$
minus three, with the reverse projection of the classes of $C$ weighted
by their degree towards $A$ minus three. The two sides exchange the
arguments of a real inner product. The common scale is 100. In
particular, the two sides are sums over both sets of events, with no
relative factor $10/11$.

These relations are sufficient for an array of changes to be attainable
by unrestricted real mixed coordinates. With $r$ classes at a ten there
are $4(r-1)$ free entries after the zero sums. With $s$ classes at the
eleven there are $2(s-1)$ after exchange and the zero sums. Equation (1)
removes one more since the weights are nonconstant. The following
[rational rank calculation](audit_list_coupling.py) reaches these upper
bounds on the actual pair catalogues.

| Case | Classes at ten, eleven | Separate ranks | Joint rank |
|---|---|---|---|
| YZ | 9, 4 | 32, 6 | 37 |
| XYZ | 9, 8 | 32, 14 | 45 |

## Positive completions

There is a useful interpretation for exact positive semidefinite
constraints. In the stratified Gram write $L$ for the two list columns,
$T$ for all the single-transfer columns split by degree, and $P$ for
the two double transfers. Form the four shared columns $U$ consisting
of $P$ and the two sums of $T$ over degree. Then the Gram of $(L,U)$
and that of $(U,T)$ are fixed. Assume at the eleven that the fixed data
and the starting cross entries respect exchange of the tens, as they do
for the physical averages.

For a **single** root size a completion with unrestricted mixed coordinates
exists exactly when both fixed Grams are positive semidefinite. Indeed
represent them by real vectors. Identify the spans of the identical
$U$ columns isometrically, placing the two orthogonal remainders in
separate spaces. This also works for singular $U$. The summed columns
still equal the sums of the corresponding vectors because the differences
have squared norm zero. At the eleven average the resulting Gram with its
exchange. The changes now have the required zero sums and symmetry, so
the separate rank calculation realizes them all.

For **both** sizes keep, for each root size, the range of its side of
(1) over those completions. It is a closed bounded interval whenever the
two fixed Grams for that size are positive semidefinite. Convexity gives
an interval, and fixed diagonals bound every free entry by Cauchy.
The two Grams can be completed simultaneously exactly when the intervals
intersect. Necessity follows from (1), and sufficiency from the joint
rank. Thus most apparent extra coefficients of the degree split can be
chosen independently by a lean solver. This argument concerns unshifted
Grams. Additional bounds on the mixed coordinates can only reduce the
set of completions.

## A one-coordinate example and a repair

Let $q$ have the key
`("quotient","full",(10,11,10),(3,3),(3,3),0)`.
It is zero in both [saved proposals](JOINT_LIST_VARIANCE.md#reusing-the-rejected-points).
On changing just $q$ to $-1/3$, both degree-dependent scalar rows switch
sign. The slopes are exact coefficients. Values are rounded for display.

| Case | Root size | Slope | Before | After |
|---|---:|---:|---:|---:|
| YZ | 10 | −1,500 | −335.76 | 164.24 |
| YZ | 11 | −3,000 | −329.97 | 670.03 |
| XYZ | 10 | −3,000 | −399.31 | 600.69 |
| XYZ | 11 | −4,800 | −305.18 | 1,294.82 |

This change preserves every row of the old lean proposal, as well as the
ordinary list test. The latter is still violated. Passing two scalar
rows does **not** make either stratified matrix positive. The example
shows why comparing the negative numbers of the two scalar tests alone
overstates the evidence for the degree split.

A small repair uses the nonedge blocks in
[`joint_quotient.resolve`](JOINT_QUOTIENT.md#partitioning-the-nonedge-column).
With all other coordinates fixed, each mixed entry of such a block is
bounded by the square root of the product of its two fixed diagonals.
The coefficient map into these entries has full column rank, 172 in YZ
and 268 in XYZ. Thus these blocks bound all mixed coordinates whenever
there is a completion. There are only 22 blocks in YZ and 26 in XYZ,
each of order at most 13. This rank argument supplies no numerical
separation by itself.

Use `python3 -B -S audit_list_coupling.py YZ XYZ` for the rank, support
and slope checks. Add `--resolve` to a `--lean` numerical proposal to keep
these blocks. This choice needs no corresponding flag in the integer
checker, which already retains them in every model.

[Small compressions of the quotient](JOINT_LIST_MEANS.md) constrain
the combinations directly used in the variance test. There is also a
[14-column test](JOINT_LIST_BALANCE.md) independent of all mixed
coordinates, and a [centered frame test](JOINT_LIST_FRAMES.md).

For the stratified test together with the local mean Gram, one can
[eliminate the mixed coordinates exactly at either root size](JOINT_LIST_PENCIL.md)
using a single positive parameter.
