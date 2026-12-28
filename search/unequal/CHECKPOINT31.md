# Research checkpoint, 28 December 2026

**The 31-event problem remains open.** The current bounds are $31\le n_{\min}\le33$ and $d_{\min}=20$. The 30-event result appears as [Theorem 1.16 in the updated results](https://github.com/ManekiMeow/threecontext/blob/31028160b4d5f4b10ea8794bfe2053e6bab97a08/RESULTS.md). Our [earlier audit](../audit30/README.md) applies to its pinned version. The three open triples are $(10,10,11)$, $(10,10,12)$ and $(10,11,11)$.

## What the joint approach settles

A contact joins two events with nonzero overlap. Complete the graph between contexts to a maximal triangle-free extension. Added edges can have zero amplitude. The degrees below count neighbors in a single opposite context. This distinction matters because a statement about every maximal extension need not hold on the original support.

**At $(10,10,11)$ a maximal extension cannot have all degrees three or four.** The [eight-certificate proof](JOINT_SHORT.md) uses the eleven individual events in the averages and works with arbitrary positive probabilities over either field in any dimension. Under the three-or-four hypothesis the first test rules out an event with degree four in both directions. The three edge counts then determine all class counts. After restricting these counts and the principal angles, the remaining eight possible populations would need both at least fourteen and at most thirteen degree-four directions starting in the two tens. The arithmetic was replayed independently on the same row construction. An independent derivation of the entire encoding would be a further audit.

The following division describes where an extension can still lie. Count each $x$ once, writing $d(x)$ for its larger outgoing degree.

| Regime | Exact restriction at 31 |
|---|---|
| Minimum degree at least three | Some $d(x)\ge5$. [The total excess](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three) $\sum_x(d(x)-5)_+$ is at most four. |
| Maximum degree at most four | A degree two is compulsory. A singleton would partition a context of size at least ten into two sets of size at most four. [At most four](JOINT.md#allowing-degree-two) events of the eleven can be double fours. |
| A degree at most two and a degree at least five | This mixed regime remains open. The [coupled simplex constraints](JOINT_SIMPLEX.md) and [reverse-degree costs](MIXED_LOW_REVERSE.md) apply without the three-or-four hypothesis. |

The full model retains the context sizes as parameters. Only the indicated triples and degree hypotheses have certificates. See [the catalog](JOINT.md#pair-coverage-and-counts) for the effect of degree restrictions on its size.

## What two tens force without fixing the third size

* The [34-contact example in round 11](TT_SIGN_DESIGN.md) cannot be completed by any third context. Its sign Gram defect is 168, below the proved minimum 192. The 7,581 exact rectangle certificates cover all surviving orientations at defect 160 or 168. This gives a precise explanation of that particular numerical near miss. A general exclusion of two tens is still open.
* With $H$ the binary contact matrix in any triangle-free extension and $J$ all ones, all three of $H,J-H,J-2H$ are [invertible](TT_SIGN_RANK.md). In particular $21\le|\det(J-2H)|/512\le120$ by the [floor](TT_SIGN_CUTOFF.md) and [ceiling](TT_SIGN_UPPER.md).
* There are [ten vertex-disjoint paths](TT_TRANSFER.md) through the third context between the tens. At least [27 direct](MIXED_LOW_POSITIVE_FOUR.md) and [54 two-step](TT_CENTERED_STABLE.md) state-weighted real overlaps are quantitatively positive. They occupy disjoint cells.
* The tens have [30](TT_30.md) to [46](TT_CENTERED.md) contacts. At 46, the [complement determinant](TT_CENTERED46.md) has magnitude at least 277. Every third event has [at most three neighbors in one ten](TT_DISTANCE.md). If it sees at least two in each, the total is at most seven. At 31 events and minimum degree three, a [degree six between the tens](TT_STAR.md) at this endpoint requires $|\det(J-H)|\le288$.

## Original nine-case proposal

The [updated plan after round 12](PLAN31.md) prioritizes $(0,0)$ and defers the other eight cases. The proposal below records how the count split was obtained.

Try to prove that **every maximal extension at 31 has a degree at most two**. This would dispose of the entire first row of the table. Use the existing excess bound as an integer constraint. With $e$ events reaching six and $f$ reaching seven, one has $0\le f\le e$ and $e+f\le4$, hence only nine count pairs before any sampling of the graph. The pair $(0,0)$ is the degree-three-through-five model. The other eight should retain separate marks for the exceptional events and their opposite lists. A marginal count slack by itself permits fractional mixtures of incompatible distributions, the obstacle addressed by the inventory and marked-population matrices in the solved case.

In parallel, a degree-two root has only two neighbors in one direction. Mark them jointly and retain the conditional second moments of the two projections. First test all low roots in the eleven with maximum degree four. In that case the [current bound](JOINT.md#when-low-events-occur-only-in-the-eleven) leaves one through eight low events if the tens have no low roots. These are proposed tests. No global maximum-degree-five bound has been proved.

The [nine-case builder](joint_excess.py) implements the first split. For one pair, append `joint_excess.apply(s,e,f)` to the minimum-three system **before** imposing any target violation. For each of the two fixed counts, multiply its defining equality by one, by each degree-class count and by each scaled class mass. These products are entries of the existing population Gram matrix. This is valid because exchanging the tens preserves the two totals. Testing a pair in isolation is conditional. The script constructs all nine branches and compares their unmarked equations with a separate sum over physical orientations. It does not solve the branches.

## Replaying the main checks

From this directory with assertions enabled, no solver is needed.

```sh
for check in joint_short joint_min_three joint_max4 joint_low_c control_full \
    tt_sign_design tt_sign_cutoff tt_sign_upper order_eleven tt_centered_stable \
    tt_centered46 tt_centered_split tt_distance tt_star joint_excess
do
    python3 -B -S "$check.py" || exit 1
done
```

The positive controls use H33 and two refinements on observed profiles. They do not impose an artificial degree cutoff or minimality on a nonminimal realization. Several numerical optimizations used to propose certificates ended with solver errors. Only the exact checks enter the conclusions.
