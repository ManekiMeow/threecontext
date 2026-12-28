# At most three large rows between tens

**Theorem.** In any positive GHZ realization with two tens $A,B$,
at most three events of $A$ see six or more events of $B$.
This holds in every dimension over either field for arbitrary size
of the third context $C$, and survives triangle-free extensions.

The [four-unit bound](MIXED_HIGH_TENS.md) already shows that if four
rows have degree at least six, then all four have degree exactly six.
The table there gives the strict upper bound $177/1000$ on the mass
of any two of the rows. The cap $1/9$ on each of the other six rows
forces the four marked rows to have mass at least $1/3$. Thus **every**
pair within the four has mass greater than $1/3-177/1000>31/200$.

## Pair intersections and column masks

The intersection size of the two six-sets of a pair is at least two
by counting. It is at most five by [the common-list theorem](COMMON.md).
Five would force pair mass below $109/711<31/200$ by
[the five-intersection bound](PAIR_FIVE.md). For size two use
the same [partition test](pair_five.py) with $A$ sizes $(1,1,8)$,
$B$ sizes $(0,4,4,2)$ in mask order, and all four sizes of $C$
unspecified. The first integer certificate contradicts pair mass
at least $31/200$. Hence all six intersections have size three or four.

Here is the entire count under that restriction. For the first
three rows order their three pair intersections as $i\le j\le k$.
Every permutation of the three pairs is induced by a row permutation.
If the triple intersection is $h$, the counts of column masks
$1,\ldots,7$ are
$$
6-i-j+h,\quad 6-i-k+h,\quad i-h,\quad 6-j-k+h,\quad
j-h,\quad k-h,\quad h .
$$
Use $0\le h\le4$ and fill mask zero to ten. Keep nonnegative counts.
For each mask split its count by contact with the fourth mark.
Require six contacts and intersection size three or four with
each of the other marks. Up to permutation of all four marks this
gives **38 profiles**, including triple intersections of size four.

## The projection triples

Use the [three-row projection test](THREE_BY_FOUR.md) on four rows.
One Gram matrix uses the state, one triple for each marked row,
and one triple for each nonempty column mask. A triple consists of

* the sum $f_i$ of state-weighted vectors in the group,
* its projection $t_i$ to the opposite ten,
* its projection $c_i$ to the remaining context $C$.

Take real parts after projection. Use the mass
$p_i=\|f_i\|^2=(f_i,\psi)$ as the state product of all three
columns. The column groups sum to the state in each slot.
Distinct groups on the same side are orthogonal in the first
slot. Projection gives
$(t_i,t_j)=(f_i,t_j)=(t_i,f_j)$ on the same side,
and $(c_i,c_j)=(f_i,c_j)=(c_i,f_j)$ on either side.
Across sides $(t_i,f_j)=(f_i,f_j)=(f_i,t_j)$.
On forbidden cross pairs $(f_i,f_j)=0$ and on complete pairs
$(c_i,c_j)=0$ by triangle freedom.

For a group of size $n_i$ use $9p_i\le n_i$ and
$8(t_i,c_i)\le(n_i-1)p_i$, with equality in the second relation
for a singleton. Indeed for an individual event the two projected
vectors are orthogonal, so $2t_i+2c_i-f_i$ has squared norm $p_i$.
Apply Cauchy to the sum over the group. Apply both inequalities
also to the six undisplayed rows, with triple given by the state
in each slot minus the sum of the four marks.

## Verification

Run `python3 -B -S mixed_high_six.py`. The [checker](mixed_high_six.py)
reconstructs the profiles and checks [39 integer contradictions](mixed_high_six.json.gz).
Each certificate combines equality rows, nonnegative rows and factored
positive semidefinite multipliers. The constant plus ten times the sum of the
absolute nonconstant coefficients is strictly negative. All free
variables have modulus at most one by Cauchy, except the trace
variables of the pair test which may reach ten.
