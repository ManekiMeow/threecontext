# The eleven cannot have six low rows toward each ten

**Theorem.** In every maximal triangle-free extension of a positive
$(10,10,11)$ realization over either field and in any dimension,
at most **eleven of the twenty-two directed degrees** out of the
eleven are at most two.

Together with the [five-direction bound](FIVE_DIRECTIONS.md) on both
tens, this gives at most **twenty-one low directions** out of 62.
The proof uses a marked row from the eleven and the costs of small
connected components.

Write $C$ for the eleven and $A,B$ for the tens. Set $t_i=9p_i$,
$\delta_i=1-t_i$. All scaled masses lie in $[0,1]$.
Each low event has $t_i\le Q=9(2209/23425)<45/53$ by the
[simplex bound](SIMPLEX.md) or the
[singleton bound](../../exclusions/20-single-neighbour.md).

## An event low on both sides

For any event $x\in C$ low toward both $A$ and $B$ we have
$$
t_x<.648 . \tag{1}
$$
This is automatic for a singleton. Otherwise use the
[averaged test at an event of degrees two and two](FIVE_DIRECTIONS.md)
with the following changes.

* The displayed row $y$ ranges over **ten** rows other than $x$.
  Replace nine by ten in all three averaging identities and the
  divisor. The remainder $R$ has size nine. Each unmarked group
  opposite $C$ has size at most eight.
* The masks of $y$ include one more pattern $(3,1)$, seeing both
  marked events on one side and one on the other. Indeed a row
  seeing both $a$'s can only see the two $b$'s in $B$, and it must
  see at least one. Seeing both would permit merging $x,y$ to
  [the excluded thirty-event size](../audit30/README.md).
  The same reasoning applies after exchanging sides.
* The integer test labeled `eleven` in
  [five_directions.py](five_directions.py) contradicts
  $125p_x\ge9$. Run **python3 -B -S five_directions.py** to
  replay it. The model has 2,971 variables and maximum block order 43.

## Counting the overlaps

By [the six-low bound](SIX_LOW.md) only six low directions toward
each ten must be excluded. Suppose both sixes occur. Call an event
of $C$ of type $D$ if counted on both sides and $S$ if counted on
just one side. Let $d$ count the type $D$ events, so there are
$12-2d$ of type $S$. Since the deficit of $C$ is two,
$$
.352d+(8/53)(12-2d)<2,
$$
giving $d\le3$.

Toward either fixed ten, take the cost of the six low events to be
the sum of their deficits and those of their neighbors in that
ten, each neighbor counted once. This cost exceeds $2.4$.

* If a singleton occurs, use its own deficit at least $.64$ and
  [the cost bound](LOW_COST.md) above $5(3/8)$ for the other five.
* Otherwise draw the six two-element lists as edges on the ten
  events. Repeated lists allow a forbidden merger. Each component
  has at most one cycle by [shifted Hall](SHIFTED_HALL.md).
  By [the small component costs](LOW_COST.md) and
  [the larger ones](SIX_LOW.md), components of one through six edges
  cost more than $.378,.822,1.323,1.830,2.25,2.623$ respectively.
  A component of at least three edges already gives the claim,
  allowing $.378$ per edge outside. Otherwise at least two two-edge
  paths occur since the six edges use at most ten vertices.
  Two paths and two more edges cost above $2(.822)+2(.378)=2.4$.

The two costs together are at most $4+\sum_D\delta_i$, using the
unit deficits of the two tens and allowing the type $D$ events twice.
Thus $\sum_D\delta_i>.8$. The remaining $12-2d$ low events cost more
than $(12-2d)8/53$ in $C$. This forces $d\ge3$, so $d=3$.

There are now three type $D$, six type $S$ and two other events.
Every type $D$ event has $t_i\ge9-2-2(.648)-6Q>.61$ and every
type $S$ event has
$$
t_i\ge9-2-3(.648)-5Q>.812 .
$$
Thus no singleton occurs. Two type $S$ edges on one side cannot
meet, since [the two-edge bound](ROWCAPS.md) gives combined scaled
mass below $9(.1793)<2(.812)$.

## The refined costs

For each component with $m$ edges the cost exceeds
$$
.4225m+2\sum_{i\text{ an }S\text{ edge}}(t_i-.84) . \tag{2}
$$

For $m\ge3$ at most three type $S$ edges can appear on one side,
and only two for $m=3$ by disjointness. Each contributes less than
$.018$ in the correction. The preceding component bounds therefore
suffice.

For one or two edges use the [endpoint cost test](LOW_COST.md).
The four possibilities are $S,D,SD,DD$. Use the masks $3$ on a
single edge and $3,5$ on a two-edge path. Charge both the edge
and endpoint deficits. Add $t_i\ge.812$ on type $S$ edges and
$t_i\le.648$ on type $D$ edges. Impose the negation of (2).
Run **python3 -B -S eleven_directions.py** to [check](eleven_directions.py)
the [four integer contradictions](eleven_directions.json.gz).
All variables are unscaled Gram entries of modulus at most one.
The signed constant plus absolute residual sum is strictly negative
in each case. Optional regeneration uses
**python3 -B eleven_directions.py --generate**.

Finally the six type $S$ events have total scaled mass at least
$9-2-3(.648)=5.056$. Adding (2) over both sides gives combined cost
above
$$
12(.4225)+2(5.056-6(.84))=5.102 .
$$
But $4+\sum_D\delta_i<6-6(8/53)<5.095$. This contradiction proves
the theorem.

## Additional checks

Run `python3 -B -S audit_directions.py` from this directory. The
[audit](audit_directions.py) checks the contact patterns, rational
bounds and all twelve certificates in this and the
[ten-event test](FIVE_DIRECTIONS.md). A separate expansion on the same
conditions gives largest integer upper bounds $-19052160859819490$
for the eight projection tests and $-99999945832409379632$ for the
four cost tests. The [formal control](control_directions.py) checks
the averaged identities at both sizes, including all 1,556 and
2,209 equations respectively.
