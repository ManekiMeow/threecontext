# Round 17 · Six neighbors and disjoint lists

**31 December 2026.** The minimum dimension is 20 and the minimum
number of events lies between 31 and 33. All three size triples
below 33 that survived the [thirty-event audit](../audit30/README.md)
remain open. The largest advance this round is a complete exclusion
of one direction of degree six. See also [the main results](../../RESULTS.md)
and [the previous checkpoint](ROUND16.md).

## What remains at 31

For a positive $(10,10,11)$ realization over either field in any
dimension, complete the nonzero overlaps to a maximal triangle-free
graph by adding allowed contacts, possibly of zero amplitude. Count
degrees separately towards the two other contexts. Every missing
cross pair now has a common neighbor. Consider any such completion.

* **At least one degree is one or two.** This remains the main
  obstacle to an unconditional bound. The [previous limits](ROUND16.md#the-two-remaining-possibilities)
  allow at most 21 of the 62 degrees to be low. The new two-row
  results below apply here too. The degree-six classification does
  not.
* **Every degree is at least three.** By [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five),
  the [degree ceiling](SEVEN_SHADOW.md) and [population bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three),
  one to four events attain six. **They all belong to tens.**
  Each sees exactly three on its other side. There is at most
  [one six between tens](SIX_INTO_TENS.md), counting both directions.
  Every other six points into the eleven.

A degree lower bound on the completion need not hold on actual
nonzero overlaps. No symmetry of the realization is assumed.

## Why these directions behave differently

* **Starting in the eleven is impossible.** The
  [companion partition](SIX_COMPANION.md) and [seven-event projection](SEVEN_LABELS.md)
  reduce this to covering three positions. [Six tests](SIX_EMPTY.md)
  force coverage, [nine](SIX_MATCHING.md) handle the possible failure
  of Hall's condition and the common position, and
  [four final tests](SIX_ORIGIN.md) give strict integer contradictions.
  Even without maximality, with the same minimum degree, the neighbors
  of each member of the eleven in one ten must see at least five
  positions collectively in the other ten. The
  [earlier restriction on simultaneous sixes](SIX_MEET.md) is unnecessary
  for this conclusion.
* **Between tens.** A row seeing six positions in the other ten has
  [at most two companions](SIX_TWO_COMPANIONS.md) whose lists lie
  inside those six. This uses the [balanced triple condition](SIX_BALANCED.md)
  and the [four missed positions](SIX_FOUR_POSITIONS.md). Every
  other six from this same ten is a companion.
* **Into the eleven.** The [role decomposition](SIX_ROLES.md)
  excludes all 222 distributions with four opposite neighbors.
  For three neighbors, 26 of 179 distributions fall to the first
  tests. The [common-neighbor and total-degree bounds](SIX_TWINS.md)
  remove 19, [incomparability](SIX_INCOMPARABLE.md) removes 11,
  and [another 25 tests](SIX_TRIPLES.md) leave **98 distributions**.
  Only 46 allow a six between tens from that same source.
  These numbers count local roles, with neither full graph data nor
  a claim of feasibility. The three neighbors in the opposite ten
  each have total degree at most eight, so none can itself attain six.
* **Two sixes from the same ten into the eleven.** Their
  [triples in the opposite ten intersect in at most one position](SIX_OVERLAP.md).
  The proof excludes 15 patterns with 71 certificates. If that
  ten also has a six between the tens, the intersection is exactly
  one. In particular any pair in the opposite ten can be used by
  at most one of the triples.

## Restrictions independent of minimum degree

* [Every pair in a ten](PAIR_COVER.md) jointly misses at least
  four events across both partners, with no restriction on their
  sizes. Their binary rows agree in at least five positions. For
  31 events their union size is at most 17 and their Hamming distance
  is at most 16.
* [A pair sharing no neighbor](FAR_COVER.md) misses strictly more
  than $36p$ positions for combined mass $p$, in arbitrary sizes.
  In a ten this means at least five. At 31 the total degrees of the
  two rows sum to at most 16. In particular a pair containing a
  six at minimum degree three has a second row of total degree at
  most seven if the rows share no neighbor.
* If such a disjoint pair in a ten covers one context it
  [misses at least eight in the other](FAR_SHARP.md). A two-copy
  H33 example attains eight for sizes $(10,24,16)$ in an extension.
  A [weighted bound on complete coverage](PAIR_UNION.md) applies also
  with common neighbors. At minimum degree three this gives three
  degree patterns and forces incomparable lists on the other eight rows.
* At 32 events the [explicit tolerance](RIGID_THREE.md) in the
  rigid-event count leaves at most two nearly rigid events in
  the ten of $(10,11,11)$. For two **exactly** rigid events, their
  [common neighbors](RIGID_PAIR.md) in the elevens have only two
  or three neighbors across. If one actual degree is two, the
  contacts between the missed groups of four fit a rectangle of
  size at most two by three. Neither this case nor $(10,10,12)$ is settled.

## What the long solves did

The [reciprocal simplex tests](JOINT_DUAL_LABELS.md) detect defects
in both earlier numerical proposals. The [sparse projection basis](JOINT_SECTORS.md)
reduced the coefficient matrix from 33,255,260 to 10,001,245 nonzeros
on 3,602 ordered profiles. The initial attempt hit the memory guard.
The new run reached iteration 26 before a workspace interruption.
No proposal survived. The [2,596-profile run](JOINT_ONE.md) restricting
the origin of the six to the eleven reached iteration 32 and timed
out. Integer verification rejected its proposed bound. Neither run
establishes feasibility or infeasibility. The local proof settled
the latter branch independently.

The links above give the replay commands. Each local certificate
comes with a second expansion and a reconstruction of its conditions.
These share some underlying code and earlier results. They check
the arithmetic and the indicated models, without replacing review
of the mathematical reductions. The sparse basis and label controls
include H33 and labeled refinements.

## Best next test

Test a single six between tens first, with zero, one or two companions.
The partition on its four missed positions persists without any other
six. For repetitions into the eleven use the new capacity one in
the [marked pair inequality](SIX_PROFILES.md#matrix-inequality).
If four such events in one ten use only six positions in the other,
[the last counting argument](SIX_OVERLAP.md#if-four-sixes-from-one-ten-use-the-fewest-possible-neighbors)
forces exactly four common neighbors in the eleven. The separate
low-degree branch still needs a test rooted at a degree one or two
that permits large reverse degrees.
