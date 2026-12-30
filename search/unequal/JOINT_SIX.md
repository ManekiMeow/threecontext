# One joint test for all four possible counts of sixes

[Model and checker](joint_six.py) · [Positive controls](control_six.py) · [Proposal](joint_high_solve.py) · [Previous attempt](JOINT_HIGH.md#first-numerical-attempt)

Use a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. They are at most six by the
[degree-seven proof](SEVEN_SHADOW.md). By [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
and the [four-unit bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three),
the number $e$ of events with a six satisfies $1\le e\le4$. No count
or direction of a five or six is fixed. An event with degrees $(6,6)$
is impossible by [strict expansion](SHIFTED_HALL.md).

## Data and conditions

Start with the 4,030 ordered [profiles for degrees three through six](JOINT_HIGH.md#local-data).
By [the triple theorem](UNIQUE_TRIPLE.md), at most one event of the
eleven can reach six, so remove all eight profiles of two such marks.
All 4,022 remaining profiles are kept. Neither the [more detailed
partition](SIX_COMMON.md) nor a probability improvement is needed
for the test.

Use the same [base tests](JOINT_HIGH.md#other-inputs-and-reproduction)
at the new degrees, including the [population products](JOINT_HIGH.md#population-bounds-before-averaging)
with $f=0$. In addition use the following groups. All products and
matrix tests are formed before averaging over the two tens.

* Add the [covariance, screening and edge total tests](JOINT_INDEX.md#generators-and-proofs)
  with the full degree labels. Use [the screening bounds](JOINT_SCREEN.md)
  in the interval three through six. Edge totals are computed from
  both ends. No external list of possible totals is used.
* Keep the [private list](JOINT_TRIPLES_PRIVATE.md), [two-edge path](JOINT_TRIPLES_PATHS.md)
  and [packing](JOINT_TRIPLES_PACKING.md) tests. Use both
  [four-position tests](JOINT_TRIPLES_COVER.md) with the extra
  partner column in the unrestricted one.
* For [the amplitude Gram](JOINT_TRIPLES_AMPLITUDE.md) sum all
  columns of the same kind and same degree towards the last context.
  Thus the two types of neighbor columns and the center tags are
  grouped separately. This is a fixed congruence of the original Gram.
* Use the seven [root marks](JOINT_FIVE_MARKS.md#multiply-before-averaging)
  with each of $e-1$ and $4-e$ as weight. The label is now membership
  in the single class $\max(d)=6$. For a threshold $k=1$ or $4$,
  compute the marks times $e-k$, including the root itself exactly
  once. Negate the result at $k=4$. Drop a projection mark whenever
  its target can contribute a partner to the count and that mark is
  unavailable. All [weighted Gram and scalar arguments](JOINT_FIVE_MARKS.md#nonnegative-count-slack)
  use only the nonnegative weight and the root's cap. They apply
  without requiring any fives.

## Check of conditions at maximum degree six

The [additional review](REVIEW_SIX.md) examines which hypotheses
change from Theorem 1.19. It independently reconstructs the eleven
local tests that become relevant and checks the list caps, screen
and root weights. For both weights in this particular domain neither
projection is available at any of the 19 root labels, so the tests
use the five remaining marks. The review does not give a second
implementation of every condition in the joint model.

## Reproduction

The [control](control_six.py) reconstructs the domain from scratch.
It also splits one H33 line into three events of weights $1,2,5$
in units of one eighth of its old mass, with a second example splitting
two more lines. Orthogonal refinements preserve the state sums and
scale each old cross product by the product of the two fractions.
The new Gram matrices are checked for positivity. Each example has
exactly three events reaching six. Direct physical sums give the seven
marks wherever available, and integer checks cover the compressed
amplitude matrices, root tests and population inequalities. The
examples have different sizes, so the specialized probability and
list bounds for two tens are disabled on them.

```sh
python3 -B -S control_six.py
python3 -B -S joint_six.py
```

With the numerical dependencies, use fresh filenames.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --six --threads 3 --sdp-seconds 15100 --save six.npz --out six.json.gz
```

The solver saves the proposal before fitting. Only a strictly negative
integer residual bound gives a certificate. To check a certificate use
`python3 -B -S joint_six.py --file six.json.gz --compare` with assertions enabled.

The full model has 54,984 coordinates, 13,533 equations, 97,869
nonnegative forms and 8,655 Gram blocks. Four outward interval
sweeps bound every coordinate and force 99 zeros. The numerical
proposal uses 11,760 equations, 89,495 nonnegative forms and 273,320
triangular Gram entries before the solver's internal reductions.

## First attempt and the model with witnesses

The first attempt on the 4,022 profiles returned `NumericalError`
at iteration 29 after 4,112 solver seconds. The shifted primal and
dual objectives were about $3.56\cdot10^{-4}$ and $3.38\cdot10^{-4}$
with dual residual $0.00246$. After coordinate fitting and rounding
at $10^{14}$ the integer upper bound at scale $2^{50}$ was
$21669472399054412507465302112615427561283>0$. This gives
**no contradiction**. The trial point violated several omitted
[witness](JOINT_TRIPLES_WITNESS.md) and [threshold](JOINT_TRIPLES_THRESHOLD.md)
tests. Its moments need not correspond to a graph.

The `--witness` version keeps all 4,022 profiles and both count weights.
It adds both of those tests and uses the full
[amplitude matrix](JOINT_TRIPLES_AMPLITUDE.md). For the auxiliary
covariance blocks only, merge indicators of partners with the same
two degrees clipped above at four, retaining the contact and clipped
intersection labels. This groups disjoint events in the covariance
sum. Every actual degree in the remaining tests stays unchanged.

In addition let $c$ count events of the eleven reaching six, in
either direction. The [triple theorem](UNIQUE_TRIPLE.md) gives
$c\in\{0,1\}$. Use $c,1-c$ in the same seven root marks as above,
selecting partners of source size eleven only. A root in the eleven
now retains both projection marks. A root in a ten retains the
projection onto the other ten. This tests correlations with the six
in the eleven without two separate solves.

The resulting system has 54,984 coordinates, 13,749 equations,
99,662 nonnegative forms and 8,967 Gram blocks. For the numerical
proposal only, compute four interval sweeps on the complete system.
Drop the 99 zero coordinates, then omit empty scalar rows and any
Gram column whose diagonal becomes identically zero. This last step
takes a principal submatrix. As before, only the verification step
requires all the unit and localization rows. The reduced proposal
keeps 54,885 coordinates, 12,031 equations, 91,093 nonnegative
forms and 237,106 triangular entries. Restore the original indices
and pad the omitted multipliers with zeros **before** fitting.
The verifier uses the complete matrices and all coordinates.

```sh
python3 -B -S joint_six.py --witness
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --witness --threads 3 --sdp-seconds 11300 --save plus.npz --out plus.json.gz
```

If an exact certificate is written use
`python3 -B -S joint_six.py --witness --file plus.json.gz --compare`.

## Result of the witness test

The solver returned `AlmostSolved` at iteration 51 after 11,537
seconds, with objectives about $6.5032\cdot10^{-7}$ and
$5.7161\cdot10^{-7}$. The fitted integer upper endpoint in units
of $2^{-50}$ was
$$
-2358048071753126303683060699821506560
+355876505418295262064990808221407112397
=353518457346542135761307747521585605837.
$$
This is **inconclusive**. The first term was negative but the bound
on the residual coefficients more than cancelled it.

Use `python3 -B joint_trial.py witness plus.npz` to diagnose the
approximate point. It gives a mean of 1.167969 events with a six,
of which 0.145033 start in the eleven. Of the 465 unordered event
pairs it assigns weight about 0.096217 to profiles violating the
new degree or edge conditions and a further 0.802111 to profiles
violating the [list tests](SIX_PROFILES.md). These are sums of
frequencies times sampling multiplicities. Across the six physical
orders, use $ab/2$ for two marks in different contexts and
$a(a-1)/4$ in the same context. The extra factor two in the second
denominator accounts for exchanging the two unmarked contexts.

The point also violates all eight omitted population projection
matrices, both compressed [center tests](JOINT_HUB.md), and the
[walk identities](JOINT_WALK.md) with maximum coefficient-normalized
error about 0.00149. The [matching test](JOINT_SELECTED.md) at
level two shows what the extra three columns contribute. Combining
labels by the two flags for degree at least four, the least eigenvalues
in the two orders with targets of size ten and eleven were as follows.

| Target | Original five columns | Plus two selected columns | All eight |
| --- | ---: | ---: | ---: |
| 10 | 1.146 | -5.009 | -10.51 |
| 11 | 2.278 | 0.139 | -0.934 |

These values are specific to the candidate and the scaling. They
motivate the [next system](SIX_PROFILES.md#joint-test-on-the-reduced-tables),
which now includes the [companion constraints](SIX_COMPANION.md)
and builds with 49,382 coordinates, 13,592 equations, 88,762
nonnegative forms and 8,158 Gram blocks. The new system has
not been solved. It does not impose all the omitted population
projection tests.
