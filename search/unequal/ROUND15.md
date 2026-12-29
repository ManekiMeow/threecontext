# Round 15 · 29 December 2026

**The unrestricted $XYZ$ solve produced an exact exclusion.** This
closes the last of the eight cases in which all directed degrees lie
in $[3,5]$. See the [theorem and integer bound](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
and the [new certificate](joint_five_XYZ.json.gz).

Take a positive $(10,10,11)$ GHZ realization in arbitrary real or
complex dimension. In every maximal triangle-free extension there
must be a degree **at most two or at least six** towards one other
context. A maximal extension can include zero overlaps. In particular
the high-degree alternative need not be witnessed by six nonzero
overlaps in the original support.

## What changed

Within the assumed range there are three ways a degree can equal
five. Write $X$ for a five from the eleven to a ten, $Y$ from a ten
to the eleven and $Z$ between the tens. [Round 13](ROUND13.md)
excluded six patterns of presence, including the empty pattern.
[Round 14](ROUND14.md) excluded $YZ$. This solve requires all three
families and leaves their counts and every contact total free. It
keeps all 2,420 ordered pair profiles for $XYZ$. These profiles are
local data, so the proof covers asymmetric graphs as well.

The [ordinary variance test](JOINT_LIST_VARIANCE.md) connects
each event's two neighbor lists to the projections obtained by
going through the other contexts. Summing a list over all roots counts
each neighbor by its reverse degree. The sum is therefore already
known in the averaged coordinates. Subtracting the Gram matrix of
this sum gives a sharper necessary inequality. The difference is
positive semidefinite because it is a sum of Grams of pairwise
differences with the normalization in the linked derivation.

This adds two matrices of order six and two scalar inequalities to
the [earlier compact proposal](ROUND14.md#next-decision), without
adding variables. The [old numerical point](ROUND13.md#a-condition-that-both-points-violate)
violated this test. The new certificate shows that imposing it together
with the other conditions excludes the **entire** $XYZ$ case. The
larger combination of list tests was unnecessary. The earlier failed
rounding leaves open whether the old conditions already suffice.

The [multipliers by source](joint_index.txt) also show how the
[marked products](JOINT_FIVE.md#products-before-averaging) enter the
proof. For each family with count $N$, the plain inequality $N-1\ge0$
gets zero direct weight. Of the 138 distinct rows multiplying this
inequality by a class count, mass or deficit, 68 get nonzero weight.
All 121 [count-weighted root Grams](JOINT_FIVE_MARKS.md) get nonzero
matrix multipliers. This supports retaining these products for the
next case. Zero direct weight still allows use in interval propagation.

## Solve and verification

The run used Clarabel 0.11.1 on three threads, starting from
[`c1817708`](https://github.com/ManekiMeow/threecontext/commit/c181770828264b295830a832695153b11729749f).
To repeat the numerical proposal use fresh output names.

```sh
python3 -B joint_five_solve.py XYZ --lean --compact --cycles --triples --paths --frames \
    --conditional --variance --localize --intervals --threads 3 --quick \
    --save XYZv.npz --out XYZv.json.gz
```

The compact proposal retained 9,130 of 11,117 equations, with 70,623
nonnegative forms and 365,142 triangular Gram entries. It returned
`AlmostSolved` at iteration 63 after 7,527 solver seconds. The shifted
primal and dual values were $9.77728\cdot10^{-6}$ and
$9.77136\cdot10^{-6}$, with dual residual $5.76\cdot10^{-8}$.
The [coordinate fit](JOINT_FIVE.md#faster-fitting-by-coordinate-updates)
gave an estimated upper bound of $-8.81\cdot10^{-6}$ in its first
stage. Only the integer replay gives the contradiction.

The full verifier used all 11,117 equations, 79,035 nonnegative forms
and 9,731 Gram blocks. Four outward interval sweeps gave a strictly
negative bound without forcing any coordinates to zero. For these
same multipliers the absolute bound ten alone would give the positive
upper estimate $8582142730722853408987473$ before scaling by $D=2^{50}$.
The separate arithmetic code agreed on all coefficients, endpoints
and the bound for all eight direct cases.
Both implementations use the same generator. An independent mathematical
audit of every model entry remains outstanding.

To check the new proof and its inputs from this directory, the Python
standard library and repository suffice. Leave assertions enabled.

```sh
python3 -B -S joint_five_check.py XYZ --localize --cycles --triples --paths --frames \
    --conditional --variance --intervals
python3 -B -S audit_five.py XYZ --localize --cycles --triples --paths --frames \
    --conditional --variance --compare
python3 -B -S audit_list_variance.py XYZ
python3 -B -S control_list_variance.py
python3 -B -S control_five.py
python3 -B -S control_intervals.py
python3 -B -S index_joint.py --domains
python3 -B -S index_joint.py --check
python3 -B -S joint_min_three.py
```

The [variance coefficient audit](audit_list_variance.py) matched all
72 entries and both scalar rows for the ordinary test. The
[direct vector check](control_list_variance.py) passed on H33, two
refinements and a formal complex example. The formal example tests identities
only. The [condition index](JOINT_INDEX.md) includes all eight direct
cases, two auxiliary tests for coincident sets and the earlier eight
tests for degrees three and four.

For a separate arithmetic replay of just the eight direct cases use
the following commands in Bash. Each test specifies the families
present. The first two also pass with an absolute bound of ten.

```bash
set -e
python3 -B -S audit_five.py 34 --localize --cycles --compare --both
python3 -B -S audit_five.py X --localize --compare --both
flags=(--localize --cycles --triples --paths --frames --compare)
for case in Y Z XY; do
    python3 -B -S audit_five.py "$case" "${flags[@]}"
done
python3 -B -S audit_five.py XZ "${flags[@]}" --conditional --coverage --packing
python3 -B -S audit_five.py YZ "${flags[@]}" --conditional --variance --strata
python3 -B -S audit_five.py XYZ "${flags[@]}" --conditional --variance
```

## Remaining cases

For minimum directed degree at least three, let $e$ and $f$ count events
whose larger degree reaches at least six and at least seven respectively.
An event reaching seven contributes to both. Combining the new proof
with the [four-unit bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
gives $1\le e+f\le4$ and $0\le f\le e$. The remaining count pairs are

$$
(1,0),\ (1,1),\ (2,0),\ (2,1),\ (2,2),\ (3,0),\ (3,1),\ (4,0).
$$

The first pair has exactly one exceptional event. It reaches six in
at least one direction and no event reaches seven. It is the smallest
test of whether the same variance method transfers to larger degrees.

Extensions with a degree one or two remain a separate problem. Even
excluding all eight pairs would leave this regime. The event minimum
remains between 31 and 33 and the minimum dimension is 20.
