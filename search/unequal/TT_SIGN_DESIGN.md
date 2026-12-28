# A gap above the two smallest sign Gram defects

**Theorem.** In a positive three-context GHZ realization,
let $H$ be the adjacency matrix between two tens in any triangle-free
extension. Write $S=J-2H$ where $J$ is all ones. Then
$$
\boxed{\mathcal V=\|SS^\top-10I\|_F^2\ge192.}
$$
This holds for any third size, any positive probabilities, in all
dimensions over either field. The measure depends on the binary matrix
alone. In particular it excludes the two lowest possible arithmetic
levels, $160$ and $168$.

The [34-edge example](https://github.com/ManekiMeow/threecontext/blob/c99807b/search/minimality_work/round11/ten_ten.json)
from the numerical pair optimization has $\mathcal V=168$.
Its ten row masks are $134,788,58,322,81,269,100,416,648,547$,
coding the first column by the lowest bit. Its entry in the exact
[certificate file](tt_sign_design.json.gz) has key
`896,588,547,323,300,138,133,112,25,22`.
This certifies that **no third context of any size** completes that
example, including if some of the specified edges have zero amplitude.
The numerical optimum is not needed.

## Why only two levels?

Two rows of the same degree parity have sign inner product equal
to two modulo four. Opposite parities give zero modulo four.
If $k$ is the smaller parity class size the baseline for the sum
of squares over **ordered distinct** rows is
$$
8\left(\binom{k}{2}+\binom{10-k}{2}\right)
=160+8(k-5)^2.
$$
Departing from this baseline adds at least 32 since a pair occurs
twice. Thus $\mathcal V<192$ forces $k=4,5$, inner products
$\pm2$ on the same parity and zero across parities. The same
facts hold on the column side since transposition preserves
$\mathcal V$. Only the row conditions are needed in the reduction.

## Reduction to ten sign matrices

Row and column permutations and sign changes preserve these Gram
conditions. A row sign change preserves degree parity since the order
is even. Each column sign change interchanges the row parity classes.

1. Choose a first row in a smaller class and use column flips to
   make this row positive. After row flips, the other $k-1$ rows
   in that class have negative sets of size four. Any two intersect
   in one or two points, as their Hamming distance is four or six.
   Take the remaining $10-k$ negative sets of size five, choosing
   the member of each complementary pair that omits position zero.
2. In the first class take a lexicographically least list of integer
   masks under row and column permutations, with lower bits first
   in the column order. The masks increase. In a block of columns
   with identical prefixes, all ones of the next row can be put
   before its zeros, as that minimizes its integer mask. These
   necessary conditions are the two pruning rules in `initial`.
   They may keep multiple copies.
3. Each five-set meets every four-set in exactly two points, and
   any two five-sets meet in two or three points. Take these
   five-sets in the order of the fixed subset list. This gives
   152 lists for $k=4$ and 94 for $k=5$.
4. To discard copies, make one row and one column positive by
   sign flips. Compare the resulting matrices after permutations.
   For an earlier representative try each of the 100 pivots, and
   for a new one the first pivot suffices. Equality in any comparison
   gives an explicit equivalence through signed permutations.
   Five representatives remain for each $k$. One of the ten is
   singular, excluded by [sign invertibility](TT_SIGN_RANK.md).

The permutation routine `canon` first arranges columns by weight.
It then chooses rows with lexicographically largest counts of
ones within the current column classes, puts the ones first within
each class, and subdivides those classes for the next row. Ties
between row choices are resolved by comparing the outputs from
the remaining rows. Each result is an actual permuted matrix.
For coverage it only matters that equality implies equivalence.

## Returning to the physical orientations

Sign flips are **not** asserted to preserve realizability. Recover
the original orientations of each representative $S_0$ explicitly.
Choose a sign vector $v$ on columns with first sign positive since
simultaneously negating both sign vectors has no effect. Equalities
of permuted matrices after making one column positive by row flips
allow reuse of all row orientations. The remaining choices are the
row signs $u$. Put $S=\operatorname{diag}(u)S_0\operatorname{diag}(v)$.

Retain only degrees from one to [eight](NO_CONSECUTIVE.md), [30 to 47 edges](UPPER_47.md)
and the exact necessary inequality
$$
v^\top S_0^{-1}u=\mathbf1^\top S^{-1}\mathbf1\ge5/3
$$
from [the scalar invariant](TT_SIGN_RANK.md#a-scalar-invariant).
At this stage equality up to permutations or transposition is
sufficient to reuse a certificate. No sign changes are allowed
when comparing the final physical graphs.

Handle maximum degree at most five separately. For the larger
degrees also apply the following necessary tests in both directions.

* At most [three degrees at most two](../../exclusions/72-disjoint-four.md),
  at most [three at least six](MIXED_HIGH_SIX.md), and
  [at most four units](MIXED_HIGH_TENS.md) of excess over five.
  At most [one degree one](MIXED_LOW_OPPOSED.md) occurs across both sides.
* Charge degrees one through eight respectively
  $640,151,0,0,47,181,388,658$ units against a budget of $1000$ in
  each ten. These are lower bounds on $1000(1-9p_i)$.
  Use the [singleton and doubleton estimates](SIMPLEX.md)
  $p_i\le1/25,2209/23425$ and the
  [three large-degree bounds](MIXED_HIGH_TENS.md)
  $1000p_i<91,68,38$. For degree five the neighbor mass
  $m$ is at least $4/9$ by the cap on the five missed events.
  The [three-sector inequality](MODEL.md#coverage) gives
  $9p_i\le 9m(1-m)/(1+3m)\le20/21$, since the latter function
  decreases from $m=1/3$ onwards.

## Positive integer certificates

Each remaining matrix has an exact [zero-rectangle dual](FOUR_CYCLE.md#exact-certificates).
There are 26 tests at maximum degree four, 489 at five and
[another 7,066](tt_sign_high.json.gz) at degrees six through eight
(3,950, 2,938 and 178). This gives 7,581 in total.
For clarity, the dual is a symmetric integer matrix $D$ of order
twenty, zero on its diagonal and $-20$ at the cross contacts.
For the Gram $G$ of the twenty weighted event vectors,
$\operatorname{tr}(DG)=-40$ since both sides sum to the state and
noncontacts are orthogonal. Resolve the vectors into projections
onto the third context events and their orthogonal complement.

* On the complement the two sides each sum to zero. The first
  positive-definiteness test restricts $D$ to this subspace.
* At each third event the two sums agree. Its nonzero coefficients
  are supported on a zero rectangle by triangle freedom. Each
  remaining test restricts $D$ to equal sums on a maximal zero
  rectangle. A vector having only one nonempty side already
  satisfies the first test.

Thus each contribution is nonnegative, contradicting $-40$. The
real symmetric forms apply to complex coefficients by separating
real and imaginary parts. All tests use positive leading pivots
with exact integers. The [checker](tt_sign_design.py) rebuilds the
orientations and the [rectangle tests](four_cycle.py) independently
of the solver. Run `python3 -B -S tt_sign_design.py` from this
directory. To propose replacement integers with Clarabel use
`python3 -B tt_sign_design.py --generate`.
