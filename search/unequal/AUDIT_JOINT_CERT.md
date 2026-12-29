# Independent arithmetic for the 17 degree-three-or-four certificates

Run `python3 -B -S audit_joint_cert.py` from this directory, with
assertions enabled. [The script](audit_joint_cert.py) uses the standard
library and the repository sources. It regenerates the indexed linear
forms and matrices with `joint_cert.test`. It reads the compressed
certificates directly, checks the domains and recomputes the integer
combinations independently. It never calls the original verifier.

The mathematical inputs remain those of [the joint model](JOINT.md),
including the earlier exclusions that prohibit merging two events.
The code shares the generation of the constraints. The checks below
do not independently derive every inequality or PSD block.

## Index and hypothesis checks

* In a maximal triangle-free extension, distinct-context marks are
  adjacent exactly when their common count is zero. For same-context
  marks, lists toward one target are distinct and inclusion reverses
  toward the other. Let $u$ count the union in a target of size $b$
  and $h>0$ the intersection in the target of size $c$. They span a
  zero rectangle. Since $4\le u\le8$, [strict expansion](SHIFTED_HALL.md)
  gives $c-h\ge u+11-b$. The $h$ distinct lists confined to $b-u$
  slots give $h\le\binom{b-u}3+\binom{b-u}4$. Apply this in both
  directions. These tests alone reproduce all **611** ordered profiles,
  **527** after excluding double fours in the eleven and **348** after
  excluding them everywhere.
* Start with decompositions of each ten into four class counts. Balance
  edge totals to get the counts in the eleven. The script compares the
  full [population](JOINT_INVENTORY.md) domains, checks the indices for
  class masses and locates the equality forcing zero weight on any
  still-indexed population with a forbidden double four in the eleven.
  In the two final tests it selects multisets of neighbor classes from
  both orders of each permitted population and compares both
  [weighted list domains](JOINT_DEGREE_LISTS.md). A class of size zero
  supplies no picks. Interchanging the tens exchanges the two middle
  classes of the eleven.
* The last scalar test is reconstructed separately for each certificate.
  In particular the root frequency $r_{ij}$ at order $(10,10,11)$
  averages both tens, so $q=20(r_{34}+r_{43}+2r_{44})$.
  The last two tests omit $r_{44}$ and require $13-q\ge0$ and
  $q-14\ge0$ respectively. The former uses all nine populations, the
  latter eight by the earlier $U\le33$ result. Their contradictions
  cover both alternatives for this integer.

## Bounds used in the arithmetic

The common absolute bound is ten. The script checks the coordinate
families against the following list. Averages include their indicators.

* [Base moments and pair Grams](MODEL.md), including second projections,
  use probabilities or ten times real products of vectors of norm at
  most one. For [joint](JOINT.md) overlap squares this gives one.
  Products and second moments of $t=10p\le10/9$ are below two.
* [Spectral entries](JOINT_SPECTRAL.md) use the indicated scale divisors.
  The off-diagonal defect products have bounds three and nine before
  division by four and sixteen. The [incidence](JOINT_INCIDENCE.md)
  variables are unscaled products of unit-bounded vectors, with the
  nonedge sums bounded by Bessel. [Quotient](JOINT_QUOTIENT.md)
  products have divisor 25 and both factors have norm at most five.
* [Swapped, path and wedge moments](JOINT_SWAPPED.md) use
  $|v_X|\le\sqrt{10}$, $t\le10/9$ and class overlap sums at most one.
  The path covariance has divisor twice the size of the center context.
  [Rescaled defect entries](TT_HIGH_RESIDUAL.md) lie in $[0,1]$.
* [Rectangle](JOINT_RECTANGLES.md) weights are at most ten,
  [mixed rectangle entries](JOINT_RECTANGLE_COV.md) below four in
  modulus, [residual traces](JOINT_RESIDUAL.md) at most ten and
  [scatter](JOINT_SCATTER.md) entries at most $10/9$.
* Population weights sum to one. Each class mass is bounded by the
  context total ten. The two list weights $t,10-9t$ are in $[0,10]$.

For the additional $1\pm x$ rows the script checks the exact coordinates,
positions and signs. Projection words are contractions. The raw `inc_A`
coordinates use products of projected vectors of norm at most one,
with the factor 100 applied only in the model expressions. The remaining
coordinates are common-cell products of orthogonal marked vectors.
For the cell projector $P$, the isometry $2P-I$ gives
$10|f_i^*P f_j|\le 5/9$.

## Integer combination

The script checks coefficient types, row counts, multiplier signs,
matrix dimensions and symmetry. It expands each supplied triangular
factor by columns, adding $v^\top Bv$ over **all ordered pairs** for
each column $v$ and PSD block $B$. Each line prints the case, variable
count, PSD block count and the upper bound $c+10\sum_{j>0}|r_j|$
for the resulting nonnegative expression $c+\sum_{j>0}r_jx_j$.
All 17 bounds are strictly negative. The last two are
$-270906825244131824377550$ and $-341761790541688247399348$.

The conclusion concerns maximal extensions with every directed degree
three or four. Other degree ranges remain open in this argument.
