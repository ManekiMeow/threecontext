# One event cannot be a singleton on both sides

**Theorem 3.116ac (integer certificates).** In a (10,10,10)
realization no event has side degrees (1,1). In particular there
is at most one outgoing singleton direction per context, even
on the actual support. This holds over ℝ or ℂ in all dimensions
and in every triangle-free extension.

## 1. Two disjoint sets of reverse contacts

Suppose x in C sees just a in A and just b in B. Work on the
actual support. The sets

    S = N_C(b)∖{x},     T = N_C(a)∖{x}

are disjoint. A member of both could not be reached from x by
a length-three path in either orientation, contrary to
[Proposition 3.14](04-support-structure.md). Neither set is empty
by Proposition 3.116a. Each has at most two members, since
reverse degree at least five contradicts
[Theorem 3.116f](51-reverse-limit.md) and four contradicts
[Theorem 3.116u](77-four-unique.md) in the presence of the other
singleton. Up to exchange of A,B the sizes are (1,1), (1,2), (2,2).

## 2. Three local tests

For each choice display x,b,a in order, then S and T. The known
edges are xb, xa, all b–S and all a–T. No other displayed edges
are possible. The lists of x in A and B, and those of a,b in C,
are complete. Use the fixed-label projected Gram calculation of
[Theorem 3.93ab, §2](53-nested-seven.md), with all pattern blocks
and no averaging over permutations. Allow each extra event every
contact pattern respecting the closed lists and triangle freedom.

Use t_x≤9/25 and require at least three A-neighbours of b and
three B-neighbours of a by [Theorem 3.116p](67-no-eight.md).
The checker reads these counts directly from the state entries
of the pattern sums. All three tests give strict contradictions.
Two distinct singleton events in one context would have combined
mass at most 18/25, whereas any two have combined mass at least
one. Finally a singleton in an extension is present on the actual
support, proving the assertion. ∎

    python -S search/degree30/verify_double_singleton.py

The [checker](../search/degree30/verify_double_singleton.py)
uses [integer certificates](../search/degree30/double_singleton.json.gz).
Each variable is bounded by ten as in
[Theorem 3.93ak](74-seven-singleton.md).
