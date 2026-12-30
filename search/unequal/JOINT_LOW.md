# A joint test allowing degree two in all six directions

[Builder](joint_low.py) · [Checks of the conditions](REVIEW_LOW.md) · [Checker](joint_six.py) · [Numerical proposals](joint_high_solve.py)

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension whose directed degrees
are at most four. If an event has a unique neighbor in one context,
their lists in the remaining context are complementary by maximality.
Their sizes sum to at most eight, too small. Hence every degree is
two, three or four. Equal lists permit merging to a smaller realization,
impossible by [the thirty-event result and its inputs](../audit30/README.md).
There is no assumption on where the twos occur.

## Common conditions

Use the [joint model](JOINT.md) with the directed range $[2,4]$,
including the [tests used for six](JOINT_SIX.md) up to and including
the private lists and two-edge paths, with the following specifications.

* Use the degree-two corrections of the [three-list](JOINT_TRIPLES_LISTS.md)
  and [outside](JOINT_TRIPLES_OUTSIDE.md) scores. Use the ordinary
  [variance](JOINT_LIST_VARIANCE.md), [balance](JOINT_LIST_BALANCE.md)
  and [square tests](JOINT_SQUARES.md), the last without the extra
  options requiring minimum degree three. Include the
  [threshold](JOINT_TRIPLES_THRESHOLD.md) and [witness](JOINT_TRIPLES_WITNESS.md)
  rows and group the [amplitude](JOINT_TRIPLES_AMPLITUDE.md) columns
  by kind and degree toward the third side. No packing, four-position
  coverage or count of sixes enters.
* Write $D$ for the number of events with at least one degree two.
  [Theorem 1.19](JOINT_FIVE.md) implies $D\ge1$. Write $H$ for the
  number of events in the eleven with both degrees four. The earlier
  [maximum-four bound](JOINT.md#allowing-degree-two) gives $H\le4$.
  Multiply each of $D-1,4-H$ by one, and by the count, mass and
  deficit of each class in each physical context, before averaging.
  The class label is the ordered pair of degrees.

## Filtering by maximality

Before any further restrictions the [screen](JOINT_SCREEN.md)
keeps 2,477 ordered pair profiles. The following two conditions reduce
the number to 2,145 without fixing a degree count.

**Same context.** Take marks $x,y$ in $A$. In $B$ let $r,s,t$
denote the numbers seeing $x$ only, $y$ only, both, respectively.
Write $u,v,h$ for the corresponding sizes in $C$. Maximality
forces each of the $r$ positions in $B$ to see at least one of
the $v$ in $C$ and conversely. This costs at least $\max(r,v)$
contacts. Similarly the $s,u$ classes need at least $\max(s,u)$.
Of the $c-u-v-h$ remaining positions, at most $4t$ can see a common
$B$ neighbor. Any other such position needs a contact in **both**
private classes. Hence
$$
c-u-v-h\le4t+\min(4r-\max(r,v),4s-\max(s,u)).
$$
Repeat with $B,C$ exchanged.

**Different contexts.** Let $x\in A,y\in B$, put $e=1$ on a
contact and zero otherwise, and let $r$ count the other $B$ neighbors
of $x$. In $C$ use sizes $s,t,h$ for $x$ only, $y$ only, both.
All $b-1-r$ nonneighbors other than $y$ need a witness in the $s+h$
positions. Those positions also supply $h$ contacts to $y$. On the
other hand all $c-s-h$ members of $C$ missing $x$ need a witness in
$B$, of which $y$ witnesses exactly $et$. Hence
$$
b-1-r+h\le4(s+h),\qquad c-s-h-et\le4r .
$$
Repeat with $x,y$ exchanged.

For example, even with no second mark, if the degree toward $B$ is
two, the degree toward $C$ must be at least $c-8$. Thus a ten
cannot have an event of degrees $(2,2)$ in this regime. Both
neighbors of each remaining doubleton together see the entire
complementary list, which leads to the following model.

## Two versions and reproduction

* `--low` keeps all 2,477 profiles, full partner covariance,
  the scalar screening and edge-balance rows, and uses $D-1,4-H$
  also on each of the seven root marks where available.
* `--matched` uses the reduced domain. Add the
  [ordered pair subtraction](TRIPLES_TWO.md) and
  [two projected sums](TWO_CELLS.md) at every degree-two center.
  For each physical side multiply the unused [five](FIVE_DIRECTIONS.md)
  or [eleven](ELEVEN_DIRECTIONS.md) low directions by the same
  population marks as above. Count a $(2,2)$ event twice here.
  For memory reasons omit the auxiliary covariance, screening
  inequalities, edge-balance and weighted root rows of the first
  version. The profile screen and population products remain.
  Use the [interval reduction](JOINT_SIX.md#first-attempt-and-the-model-with-witnesses)
  for numerical proposals only.

```sh
python3 -B -S joint_six.py --low
python3 -B -S joint_six.py --matched
python3 -B -S control_triples_two.py
python3 -B -S control_two_cells.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --matched --threads 1 --sdp-seconds 10900 --save slim.npz --out slim.json.gz
```

If a certificate is written run
`python3 -B -S joint_six.py --matched --file slim.json.gz --compare`.
The original 35,242-coordinate solve and an intermediate matched
test retaining auxiliary covariance were stopped by the memory guard
while sharing the machine with the sixes test. Neither produced a
certificate. The compact matched model has 29,447 coordinates.

## Result of the matched test

The 2,145-profile compact test returned `AlmostSolved` at iteration
38 after 2,822 solver seconds. The shifted objective was approximately
$3.02\cdot10^{-10}$. After fitting and rounding, the integer upper bound
at scale $2^{50}$ was $110207090392135188895339938922536408>0$.
This **fails to exclude maximum four**. The trial point assigned
about 8.51 events a two, with about 4.58 of them in the eleven.
These are moments of a numerical relaxation. They do not specify
a graph and do not prove exact feasibility.

The eight [degree-class projection blocks](JOINT_SPECTRAL.md#projecting-entire-degree-classes)
omitted from this test all had eigenvalues below $-10^{-5}$ on the
trial point. The smallest eigenvalue was approximately $-6.07$.
The [projected partner tests](JOINT.md#strengthening-without-new-coordinates)
grouped by the two low-degree indicators had a least eigenvalue
near $-.0551$. The trial point also violated the projected balance
equations by about $.00066$ after dividing rows by their largest
absolute coefficient. For these numerical diagnostics use
`python3 -B joint_trial.py matched slim.npz`.

## Test with projected classes

The `--frames` version keeps the matched data and adds the projected
partner tests including those balances, using `mode="flags"`, and
the full degree-class projections. It also uses the
[rooted neighborhood](JOINT_NEIGHBOR_ROOT.md),
[neighborhood-frame](JOINT_NEIGHBOR_FRAME.md) and
[neighborhood projection](JOINT_NEIGHBOR_PROJECTION.md) tests with
threshold three. Group each of the two degrees by whether it is at
least three. The first test omits its optional augmentation.

To keep the memory requirement down, omit the 75 original second
projection blocks and the 52 threshold and 50 witness blocks. Keep
the equations and scalar inequalities from those families. The
resulting 29,447-coordinate test uses 9,288 equations, 40,200
nonnegative forms and 4,254 PSD blocks. It retains both degree-two
subtractions. This test and the previous one use different subsets
of the necessary conditions.

```sh
python3 -B -S joint_six.py --frames
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --frames --threads 1 --sdp-seconds 8500 --save frames4.npz --out frames4.json.gz
```

If a certificate is written run
`python3 -B -S joint_six.py --frames --file frames4.json.gz --compare`.

This test returned `AlmostSolved` after 2,804 solver seconds, stopping
at iteration 37. The returned objective was about $1.02\cdot10^{-9}$.
The rounded integer upper bound at scale $2^{50}$ was
$319457210403559572954332712585345096>0$, so again there was
**no exclusion**. In the numerical point, the count of events with
a two was about 7.96 including 4.27 in the eleven. The eight class
projection blocks now had minimum eigenvalue about $.000782$.
Nine of the fifty omitted [witness blocks](JOINT_TRIPLES_WITNESS.md)
had eigenvalues below $-10^{-5}$, the worst near $-.0472$.
Use `python3 -B joint_trial.py frames frames4.npz` to check a saved
trial. Both trial points fail necessary tests, although the tests
they fail differ. In particular these numbers do not give a feasible
point of the combined model.

## Twos only in the eleven

Restrict the matched domain to profiles in which **both degrees of
each marked event of a ten are at least three**. The resulting
[model](joint_two_x.py) has 1,183 ordered profiles, reconstructed by
[the independent profile check](check_low_profiles.py). The split is
851 within one context, 248 missing pairs across contexts and 84
contacts across contexts. By [the earlier bound](JOINT.md#allowing-degree-two)
the number of events with a two lies between one and eight in this
case. The new test uses the lower bound and the direction caps.

Use the [indexed joint tests](JOINT_INDEX.md#generators-and-proofs)
with degrees two through four, including the full refinements,
population, covariance, screening, projection and rectangle tests.
Use the same threshold-three neighborhood tests as in `--frames`.
Keep the second projections, threshold and witness blocks this time.
Also use the terminal, capacity, angle, simplex and edge tests,
ordinary square constraints and the unrestricted angle limits with
the optional sign-gap cut disabled. Include the triple, list,
path, defect and two-neighbor tests listed in the builder. In
particular the triple scores keep the corrections for centers
with degree two. Do not import packing or four-position subtraction
rules requiring minimum three in the eleven.

There are 25,798 coordinates, 7,476 equations, 39,695 nonnegative
forms and 5,125 PSD blocks before the numerical reduction. The
proposal omits 322 zero coordinates. As in the preceding tests, check
any certificate on the complete system.

```sh
python3 -B -S check_low_profiles.py
python3 -B -S joint_six.py --two-x
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --two-x --threads 1 --sdp-seconds 5300 --save twoX.npz --out twoX.json.gz
```

For a certificate use
`python3 -B -S joint_six.py --two-x --file twoX.json.gz --compare`.
Numerical diagnostics use `python3 -B joint_trial.py two-x twoX.npz`.

This first solve stopped at a memory guard after iteration 28 while
a separate projection test was allocating its matrices. It did not
produce a proposal. The next test retains the same degree assumptions
and adds the following conditions.

## Including both endpoints

For the `--balanced` test start with the 1,183 profiles and remove
50 more. For two roots on the same side, suppose their $k>0$ common
neighbors on one side must place their lists among the $s$ positions
on the third side outside both root lists. Let $m=3$ if the common
neighbors are in a ten, $m=2$ if they are in the eleven. Then
$$
s\ge m+[k>1].
$$
Indeed their lists have size at least $m$ and must be distinct by
merging. The [separate check](check_low_profiles.py) recovers the
same 1,133 profiles by counting eligible individual lists in each
cell. This count tests the number of possible lists for that cell
and does not require that a simultaneous assignment exist.

Add the [endpoint balances and witness matrices](JOINT_ENDPOINT.md),
grouping by the two flags for degree two. Also include the population
and root-mark tests for $8-D$ as for $D-1$, now using the
[conditional bound of eight](JOINT.md#allowing-degree-two) in the
eleven. These tests are made before averaging over the two tens.
The system has 24,865 coordinates, 7,402 equations, 38,585 nonnegative
forms and 5,027 Gram blocks. Four interval sweeps did not force
any further coordinates to zero.

```sh
python3 -B -S joint_six.py --balanced
python3 -B -S control_endpoint.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --balanced --threads 1 --sdp-seconds 3850 --save balanced.npz --out balanced.json.gz
```

Check any certificate with
`python3 -B -S joint_six.py --balanced --file balanced.json.gz --compare`.
Use `python3 -B joint_trial.py balanced balanced.npz` for diagnostics.

The balanced proposal returned `AlmostSolved` at iteration 42 after
1,679 seconds. The upper endpoint after multiplying by $2^{50}$ was
$31670728365952611526464342716016649573$, positive. The averaged
number of events with a two was 4.425568. None of the previously
compared projection or witness families had an eigenvalue below
$-10^{-5}$ at the proposed point. Both new [center matrices](JOINT_HUB.md)
with exact degree labels did, with least eigenvalues about $-12.949$
and $-6.296$ in the generator's scaling. These are diagnostics of the
approximate point only.

## Testing both neighbor lists at once

Keep the whole balanced system and add the [smaller center matrices](JOINT_HUB.md#smaller-test-for-the-degree-two-solve)
and their associated equations. No new coordinates are needed. The
proposal has 7,939 equations after the addition.

```sh
python3 -B -S joint_six.py --hub
python3 -B -S control_hub.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --hub --threads 1 --sdp-seconds 2390 --save hub.npz --out hub.json.gz
```

Check any certificate with
`python3 -B -S joint_six.py --hub --file hub.json.gz --compare`.
Use `python3 -B joint_trial.py hub hub.npz` for diagnostics.

## Result of the center test

The solver reported `AlmostSolved` at iteration 49, after 2,136
seconds. The integer upper endpoint multiplied by $2^{50}$ was
$28016508127479267630954765919675143283$, positive. The average
number of events with a two in the proposed point was 4.392973.
There is no exclusion even in this restricted test.

The compressed center matrices passed at that point. On repeating
the test with exact degree labels **both** center matrices failed,
with minimum eigenvalue about $-9.426$ across the two. The marked
[walk counts](JOINT_WALK.md) had maximum coefficient-normalized
error about 0.000259. No [same-context endpoint](JOINT_SAME.md)
matrix had an eigenvalue below $-10^{-5}$. The
[matching matrices](JOINT_SELECTED.md) at level two using flags
for degree at least four had least eigenvalues of $-4.212$ and
$-6.195$ for targets of size ten and eleven. Even the principal
matrices on the original five columns failed here. These are
comparisons within the saved proposal. The numerical values do
not bound what a different feasible point could attain.
