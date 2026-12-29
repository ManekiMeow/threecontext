# One test for all the remaining cases with minimum degree three

[Model and checker](joint_high.py) · [Independent pair domain](check_high_profiles.py) · [Population controls](control_high.py) · [Numerical proposal](joint_high_solve.py)

Take a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension of its support. Assume
every event has at least three neighbors in **each** opposite context.
The test covers the eight [remaining count pairs](ROUND15.md#remaining-cases)
simultaneously. Building the test does not establish a contradiction.

## Local data

Write $A,B,C$ for the contexts in any order, with sizes $a,b,c$.
For $x\in A$ let $i,j$ be its degrees into $B,C$. The $j\ge3$ neighbors
in $C$ have distinct lists in $B$. Equal lists would allow a
[merger](MODEL.md#coverage) and contradict the exclusion of 30 or fewer
events. These lists lie in the $b-i$ positions missed by $x$. Three
positions allow only one list of size at least three. Thus
$b-i,c-j\ge4$. In particular only a ten towards the eleven can reach
seven. By [strict expansion](SHIFTED_HALL.md) of the zero rectangle
between the lists, $(b-i)+(c-j)\ge11$.

For two marks in $A$, use the usual bounds on both intersection sizes,
exclude equal lists and reverse inclusion from one side to the other.
Indeed a private neighbor forces an opposite private neighbor of the
other mark by maximality. If there are $h>0$ common neighbors in $C$
and the union in $B$ has size $u$, their $B$-lists fit into $b-u$
positions. As above, distinctness and expansion now give
$$
b-u\ge 3+1_{h>1},\qquad b-u+c-h\ge11.
$$
Here $c-h\ge4$. Exchange targets and repeat.

For marks $x\in A,y\in B$, the intersection size $h$ in $C$ is zero
exactly on an edge. On a nonedge, if $b-i=4$, every neighbor of $x$
in $C$ missing $y$ has the same three available $B$ positions, so
$j-h\le1$. Repeat with marks exchanged. With the ordinary intersection
bounds this finishes the independent construction. It agrees with the
entire production domain, before identifying profiles under relabeling.

| Maximum degree | Same context | Cross nonedge | Cross edge | Total |
|---:|---:|---:|---:|---:|
| 4 | 407 | 156 | 48 | 611 |
| 5 | 1,403 | 792 | 225 | 2,420 |
| 6 | 2,187 | 1,436 | 407 | 4,030 |
| 7 | 2,347 | 1,581 | 443 | 4,371 |

These are necessary local profiles. No extension of any profile to an
actual graph is assumed.

## Population bounds before averaging

Let $e$ count events whose larger degree is at least six and $f$ those
whose larger degree is seven. By [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
we have $e\ge1$. The [four-unit certificate](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
gives $e+f\le4$. A seven contributes twice to this last count.

Use the [population products](JOINT.md#counts-and-conditional-second-moments)
for the classes $i$ specified by physical context and both degrees.
Write $n_i$ for the class count and $T_i=10\sum_{x\in i}p_x$.
For $U=1,n_i,T_i,10n_i-9T_i$ include
$$
(e-1)U\ge0,\qquad (4-e-f)U\ge0.
$$
These factors are all nonnegative by the count bounds and $9p_x\le1$.
Also include $(e+f-1)(4-e-f)\ge0$ and the integer inequalities
$(r-k)(r-k-1)\ge0$ for $r=e,f,e+f$ and $k=1,2,3$.
Products are formed on each realization and physical labeling before
averaging. The tests use no fixed number of sixes, sevens or fives.

## Other inputs and reproduction

The [condition index](JOINT_INDEX.md#generators-and-proofs) gives the
base generators, including the [joint extension](joint.py), the
[angle](JOINT_ANGLES.md), [correlation](JOINT_CORR_ANY.md),
[two-ten](TT_HIGH_STRICT.md), [principal angle](TT_PRINCIPAL_SHARP.md)
and [defect](JOINT_DEFECT_PAIR.md) tests. Of particular relevance at
these larger degrees are the [unique pair with five exceptions](UNIQUE_COMMON.md)
in either target, its [sharper mass bound for target ten](PAIR_FIVE.md),
the [absence of a three-by-four between tens](THREE_BY_FOUR.md) and
the [47 contact cap](UPPER_47.md). For this last input a
[shorter determinant proof](AUDIT_HIGH_CONTACTS.md) applies because
the degrees between tens are at most six. The sign defect lower bound 192
is omitted.

The additional groups are the [cycle](JOINT_TRIPLES.md),
[three-list](JOINT_TRIPLES_LISTS.md),
[star](JOINT_TRIPLES_STARS.md), [outside](JOINT_TRIPLES_OUTSIDE.md),
[total](JOINT_REVIEW_TOTAL.md), [ordinary variance](JOINT_LIST_VARIANCE.md)
and [balance](JOINT_LIST_BALANCE.md) tests, followed by the population
bounds above. The verification stage adds the unit and
[frequency bounds](JOINT_FIVE.md#optional-bounds-proportional-to-class-frequency).
There are 56,640 coordinates, 14,056 equations, 77,360 nonnegative
forms (68,442 in the proposal) and 7,598 Gram blocks.

Run these checks from this directory with the standard library and assertions enabled.

```sh
for upper in 4 5 6 7; do python3 -B -S check_high_profiles.py --upper "$upper"; done
python3 -B -S control_high.py
python3 -B -S audit_high_moments.py
python3 -B -S joint_min_three.py
python3 -B -S joint_high.py
```

The population control uses the eight individual count pairs in both
orders of the tens, a mixture and two out-of-range controls. It tests
the new row formulas on exact synthetic populations. It does not check
how the underlying products are extracted from pairs.

The separate [coefficient check](audit_high_moments.py) starts from
the independently reconstructed profiles. It always places the class
with the mass mark first, including across contexts in the reverse
order from the population generator. It matches 76 root marginals and
all 240 new rows on the 38 physical class labels. It shares the pair
builder and uses its equations to justify identifications. It checks
only this part of the full model.

The [degree-seven proof](SEVEN_SHADOW.md) now excludes the four
cases with $f>0$ independently. The larger domain remains valid.

With the numerical dependencies installed, use fresh filenames.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -u -B joint_high_solve.py \
    --threads 3 --sdp-seconds 10200 --save high.npz --out high.json.gz
```

The proposal is saved before fitting. Only a strictly negative integer
upper bound writes the certificate. If one is obtained, use
`python3 -B -S joint_high.py --file high.json.gz --compare` for two
arithmetic checks with a common generator.

An optional [injection through four missed events](JOINT_TRIPLES_COVER.md)
uses the fact that the union of two distinct lists in four positions
determines the high event uniquely. It adds 37 Gram blocks with no new
coordinates. This group is separate from the model counted above.

## First numerical attempt

The joint calculation over all 4,371 profiles ended with
`AlmostSolved` at iteration 47 after 3,123 solver seconds. The shifted
objective estimates were $4.79\cdot10^{-8}$ and $2.99\cdot10^{-8}$,
with dual residual $2.45\cdot10^{-6}$. The original scratch run did
not pad the inequality multipliers for the additional verification
rows. Reusing the saved proposal with [the corrected fitter](joint_high_solve.py)
gave an integer upper bound of
$25359736597883223728133043172926720423$ at scale $2^{50}$.
Its **positive sign is inconclusive**.

The trial point assigned $e\simeq1.178$ and $f\simeq0.052$.
The largest contribution to $e$ was $0.803$ from tens toward the
eleven. These fractional moments describe a numerical relaxation.
There is no candidate graph here. Several omitted matrices have
negative eigenvalues on this point.

| Test added to the trial point | Smallest eigenvalue, approximate |
|---|---:|
| [Private lists](JOINT_TRIPLES_PRIVATE.md) | $-16.78$ |
| [Four missed events](JOINT_TRIPLES_COVER.md) | $-1.80$ |
| [Centered amplitudes](JOINT_TRIPLES_AMPLITUDE.md) | $-0.31$ |
| [Two-edge paths](JOINT_TRIPLES_PATHS.md) | $-0.13$ |

These values use different scalings. They motivate including those
families in a [fresh test of all four remaining cases](JOINT_SIX.md).
They give no separation estimate after reoptimization.
