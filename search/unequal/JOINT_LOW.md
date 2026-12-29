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
