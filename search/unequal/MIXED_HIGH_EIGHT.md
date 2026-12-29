# A degree eight leaves room for at most one seven

**Theorem.** In every positive $(10,10,11)$ GHZ realization let $A$
be a ten, $B$ the eleven and $C$ the other ten. Then
$$
\boxed{\sum_{x\in A}(d_B(x)-6)_+\le3.}
$$
This holds over either field in any dimension and in every
triangle-free extension. Together with [the bound between tens](MIXED_HIGH_SEVEN.md)
this gives an excess of at most three **separately in each direction
out of a ten**. The [union bound](MIXED_HIGH_TENS.md) remains four
for the sum of the two excesses after taking their maximum at each
row.

By the [upper degree bound](MIXED_HIGH_LEAF.md),
[at most one eight](MIXED_HIGH.md) and
[at most three large rows](MIXED_HIGH_ANY.md), we need only exclude
degrees $8,7,7$ at three marks $x,y,z$ into $B$. Pass to maximality.
None of these degrees can increase.

## Reversing the two target sizes

Apply the [seven-six-six method](MIXED_HIGH_SEVEN.md) with the
roles of the target sizes reversed. Here are all changes.

* Write $i,j,k$ for the pair intersections into $B$ in the order
  $xy,xz,yz$ and $h$ for the triple intersection.
  Use $4\le i\le j\le6,\ 3\le k\le6,\ 0\le h\le5$ by counting
  and [the common-list theorem](COMMON.md).
  The counts at masks $1,\ldots,7$ become
  $(8-i-j+h,7-i-k+h,i-h,7-j-k+h,j-h,k-h,h)$.
  Fill mask zero to eleven. The first projection test excludes
  22 of 28 nonnegative count vectors.
* For the other six, use
  $p_x<1/16,\ p_y,p_z<11/125$ by the
  [two-step bounds](MIXED_HIGH.md). None is a leaf towards $C$,
  since $1/25+2\cdot11/125<2/9$ and seven unmarked rows
  have mass at most $7/9$. The $C$ neighbors of $x$ see only
  the three missed columns of $B$. They number **exactly two** by
  [strict expansion from a ten](SHIFTED_HALL.md).
* Their two lists on these columns are distinct, nonempty and cover
  all three. Distinctness follows by the merger to
  [a nine opposite a ten](../audit30/input/inputs.md).
  A singleton together with a doubleton is impossible by
  [Theorem 3.93w](../../exclusions/45-leaf-edge.md) in $C$.
  Retain all other possibilities up to permutations preserving
  the column masks, for 42 tests.
* The remaining $C$ groups have masks $0,2,4,6$ as before.
  The size bound on the zero group becomes six, by expansion
  of the three marks into $C$. The degree bounds towards $C$
  at $y,z$ become three, since each neighbor set sees at most
  four events of $B$.
  Apply the same witness, distinct-list and probability tests.
  In the marked mass bounds use $1000p_x\le63$,
  $1000p_y,1000p_z\le88$.

No refinement of the remaining $C$ groups is needed. The
[checker](mixed_high_eight.py) verifies [64 integer contradictions](mixed_high_eight.json.gz)
using the same Gram rules and residual allowance as in the
[seven-six-six test](MIXED_HIGH_SEVEN.md#the-final-gram-test).
Run `python3 -B -S mixed_high_eight.py`.
