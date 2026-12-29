# A singleton cannot lead to a (4,4) column

**Proposition 3.116h (integer certificates).** In a (10,10,10)
realization let x in C see only b in B. If b has four neighbours
in C, it has at most three in A. This holds in every dimension
over ℝ or ℂ in the actual support and in every triangle-free
extension preserving the singleton.

By [Proposition 3.116c](36-leaf.md) it suffices to exclude four
neighbours in both contexts. As in the
[reverse-degree proof](51-reverse-limit.md), take

    S = N_C(b) ∖ {x},      R = C ∖ ({x} ∪ S),
    J = N_A(b),           H = A ∖ J.

Now |S|=3, |R|=6, |J|=4 and |H|=6. Join x to all of H.
Every row of R meets J, since otherwise one could add an edge
to b, contradicting [Theorem 3.116f](51-reverse-limit.md).
Every row in S misses J and sees a proper subset of H by
[Proposition 3.14](04-support-structure.md).

Use §§2–6 of the reverse-degree proof with these group sizes.
For both S and R use only the general lower bounds of two in A
and three in B by [Proposition 3.83(d)](13-pair-reduction.md)
and [Theorem 3.93w](45-leaf-edge.md). Retain the general upper
bounds of eight per side and nine in total. The additional
degree bounds specific to reverse degree five are omitted.

The new step uses the integrality of the H-column counts.
Write d for a column's number of neighbours in S ∪ R. In the
first two stages use the sum of the indicated counts from the
column table as a nonnegative form after subtracting one.

| Stage | Assumed on all of H | Additional hypothesis | Integer upper bound |
|---|---|---|---:|
| 0 | — | At least one d < 3 | −1998408694860399170175804819 |
| 1 | d ≥ 3 | At least one d > 3 | −327275284578279981208253337 |
| 2 | d = 3 | — | −7963747357738318832929535047 |

Each negative upper bound excludes its case. Thus the first two
stages force all six columns in H to see exactly three of the
other nine rows. Restricting the column table accordingly
then yields a contradiction. ∎

Run the [checker](../search/degree30/verify_four_four.py)
with the [integer data](../search/degree30/four_four.json.gz).

    python -S search/degree30/verify_four_four.py

Numerical discovery maximized the indicated count in the first
two stages. Round the dual factors at denominator 10¹⁴ without
normalization and give the added count inequality weight 10²⁸.
For the final stage use the common slack procedure in the
reverse-degree proof. Only the integer checks certify exclusion.
