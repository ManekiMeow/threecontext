# Round 16 · What a 31-event example would have to look like

**Status, 30 December 2026.** The minimum dimension is 20. The
minimum event count is between 31 and 33. A 31-event example needs
$(10,10,11)$. The two 32-event cases $(10,10,12)$ and $(10,11,11)$
remain open as well. See [§1.5 of the main results](../../RESULTS.md#15-contexts-101011-excluded-in-part)
and [round 15](ROUND15.md).

Throughout, edges between distinct contexts denote allowed overlaps.
One can start with the actual nonzero overlaps and add edges, including
ones of zero amplitude, until every missing cross pair has a common
neighbor. Use such a maximal triangle-free extension below. Count
degrees separately towards each other context, giving 62 directed
degrees. All the necessary conditions below apply in arbitrary dimension
to positive events over either the real or the complex field.

## The two remaining possibilities

1. **Some degree is one or two.** There are
   [at most five such degrees per ten](FIVE_DIRECTIONS.md) and
   [at most eleven in the eleven](ELEVEN_DIRECTIONS.md), hence at
   most 21 total. At most [one degree starting in either ten](OUTGOING_LEAVES.md)
   is one, and its [reverse degree is at most four](LEAF_WIDTH.md).
   At most [two events in the eleven](EIGHT_ROW_STRICT.md) have a
   degree one. Thus at most three **events** have a degree one.
   A [seven-row inequality](SEVEN_ROW_STRICT.md) leaves room for at
   most one more low event in a ten containing such an event.
2. **Every degree is at least three.** [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
   then requires at least one degree six or more. The
   [degree-seven argument](SEVEN_SHADOW.md) and the existing
   [population bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
   leave one to four events of degree six. Each reaches six towards
   only one context. **At most one of the 42 degrees pointing into
   the two tens can be six.** Any additional six must point to the
   eleven. An event seeing six in a ten sees exactly three in the
   other context. An event seeing six in the eleven sees three or
   four in the opposite ten. If two or more events in the same ten
   see six in the eleven, all of these see exactly three in the
   opposite ten.

The second alternative is conditional. In particular there is no
claim here that degree seven has been ruled out in the first
alternative. Nor does a lower bound on a degree of the completion
give the same lower bound on the actual support.

## Why the direction of a six matters

A six targeting a ten misses four positions. Its other neighbors
have to fit distinct lists into those positions. Distinctness follows
by merging and [the exclusion at 30](../audit30/README.md).

* For a six starting in the eleven, [only one triple can fit four
  positions across two tens](UNIQUE_TRIPLE.md), a result for any
  size of the third context. Here [two common neighbors](SIX_COMMON.md)
  in the eleven are forced, including the original event.
  The [companion theorem](SIX_COMPANION.md) leaves just one
  partition. Each member of the triple sees four in the eleven.
  The ten containing the triple has **no two comparable lists**
  towards either context. The same holds among the four positions
  missed by the six in the target ten. Each missed position sees
  at most four members of the eleven.
* For a six between the tens, the other list is
  [a triple](SIX_ACROSS.md). Two such events from one ten cannot
  use [intersecting triples](SIX_SHARED.md) or
  [disjoint triples](SIX_DISJOINT.md). For two in opposite directions, separate proofs exclude
  [nonadjacent](SIX_OPPOSED.md) and [adjacent](SIX_ADJACENT.md) pairs.
* A six from the eleven and a six between the tens cannot coexist.
  [The last step](SIX_INTO_TENS.md) checks 39 possibilities for how
  the two sets of four missed positions fit together.
* For a six targeting the eleven there are five missed positions.
  The list restrictions come from [an uncovered position on every
  edge between tens](SIX_INTO_ELEVEN.md) and
  [the exclusion of a second six beside a four-six](SIX_FOUR.md).
  The [reduced pair tables](SIX_PROFILES.md) and the capacity at a
  pair of common neighbors use all these results.

Each certificate note links to its checker. The integer tests give
strict inequalities, with additional reconstruction and arithmetic
checks detailed in the individual notes. These checks do not constitute
a human review or a formalization.

## Referee questions

Two points in [the review of Theorem 1.19](../check31/README.md#what-a-referee-still-has-to-check)
received follow-up. A [graph inequality](PROFILE_COVERAGE.md)
removes all twelve profiles missing from the test set. The other
2,408 occur in the sample. Independent arguments give the
[47-contact cap](AUDIT_HIGH_CONTACTS.md) when every degree between
the tens is at most six, and the
[probability floor](AUDIT_HIGH_FLOOR.md). In fact any nine events
facing a ten leave probability **strictly greater than 3%**. This
bounds every single probability in a ten facing a ten and every
pair sum in an eleven facing a ten. The [five-row](FIVE_ROW.md),
[seven-row](SEVEN_ROW_STRICT.md) and [eight-row](EIGHT_ROW_STRICT.md)
bounds use the state equation in the reflection argument.

A second complete condition generator is still missing. Some small
certificates have no known physical example meeting their hypotheses,
and the proof still uses the computer-assisted exclusion of 30.

## What the solves taught us

Neither long solve gave an integer contradiction. Each ended with
`AlmostSolved` and a **positive** upper endpoint in the integer
test. The approximate points fail additional necessary conditions,
so neither supplies a realization.

* The [minimum-three test](JOINT_SIX.md#result-of-the-witness-test)
  took 11,537 seconds and stopped at iteration 51. The point put
  weight about 0.898 out of 465 unordered pairs on profiles already
  forbidden before the last companion restrictions. Both orientations
  of the [signed matching matrices](JOINT_SELECTED.md) failed at
  level two when the additional columns were included. The original
  five columns alone passed these two tests.
* The [degree-two test](JOINT_LOW.md#result-of-the-center-test) took
  2,136 seconds and stopped at iteration 49. Here twos occur only
  in the eleven, all other degrees are three or four, and at least
  one two is required. This is only a subset of the low-degree case.
  The mean number of events with a two was about 4.393. The
  [center matrices](JOINT_HUB.md) passed with degrees grouped
  together, then failed with exact degrees. Both matching tests
  failed as well. A previous attempt stopped at the memory guard.

## Next experiment

The [revised minimum-three model](SIX_PROFILES.md#joint-test-on-the-reduced-tables)
retains all directions of the one to four sixes. It uses 3,602 of
4,022 ordered profiles, with the same final set obtained by two
filters. The earlier list tests remove 380 profiles and the companion
result removes 40 more. The model includes the marked
[walk equations](JOINT_WALK.md), matching tests and the subtraction
for the exact pair profile forced on the triple. Its build and
controls pass. **No solve of this version has been run.**

First check factorization memory and time with a short pilot. The
priority is to learn whether this single test separates the whole
minimum-three case. If it does not, measure the weight on sixes out
of the eleven. In that branch the two antichain restrictions give
a way to use information about other pairs conditional on the six.
For the low-degree test retain the individual degree labels at
the center, with the same marked walks and matching tests. These
choices directly address violations observed in the earlier points.
Even success on both tests would leave other low-degree cases.
