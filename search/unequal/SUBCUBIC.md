# Degree four in a maximal extension for (10,11,11)

**Result.** In any positive realization of sizes $(10,11,11)$, every maximal triangle-free extension contains some event with at least four neighbors in one other context. This includes arbitrary probabilities, arbitrary dimension, and real or complex events. Here maximality concerns only the cross-context edges. One or more added edges might have zero overlap.

For triples with two tens the analogous conclusion is already known on the actual support, even within the ten-by-ten pair, by [Theorem 3.22e](../../exclusions/26-reflected-flows.md). The following argument addresses the remaining triple.

## Why the catalogue applies without global minimality

Assume every degree in a maximal extension is at most three. Equal lists towards one context would imply equal lists towards the other by maximality. Indeed the latter list is the complement of the union of the neighborhoods of the former. Likewise, if both path orders between two events of one context are absent, they have identical lists. A private neighbor forces a path by maximality.

If the two events lie in the ten, merge them into a single event. The resulting nine-event context needs at least twelve positive events on both other sides, impossible by the [nine-event argument](../audit30/input/inputs.md). If they lie in an eleven, the merge instead gives two tens. The original twin lists were identical, so the new ten-by-ten pair still has all degrees at most three. Taking an actual nonzero subgraph preserves those upper bounds. This contradicts Theorem 3.22e. Thus no such pair exists in any context. These are precisely the no-merger requirements of the maximal catalogue. To study only a globally smallest counterexample one can alternatively invoke minimality directly.

## Integer proof

[The model](MODEL.md) with degrees in $[1,3]$ gives 988 oriented profiles in 396 orbits. There are 167 same-context, 172 cross-nonedge and 57 cross-edge orbits. There are three different orders of sizes, with symmetry only between the two elevens. The run uses the first projections, with no second-projection blocks, optional root counts, uniform specialization or spectral inputs.

[The certificate](maximal.json.gz) has integer multipliers and triangular factors. Run `python3 -B -S subcubic.py` from this directory. The regenerated system has 9,648 variables, 4,745 equations, 9,347 scalar slacks and 552 Gram matrices. Its nonnegative combination is at most
$$
-99999984032522130248+3548540853563636370
=-96451443178958493878<0.
$$
This contradicts existence under the degree restrictions. A positive numerical objective on its own would not prove this.
