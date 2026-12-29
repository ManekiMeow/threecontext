# The other nine rows at reverse degree five

**Proposition 3.116e (integer certificates).** Suppose x in C sees
only b in B, and b sees five rows of C in a (10,10,10) realization.
Then the other nine C-rows w satisfy

| Rows | Degree in B | Degree in A |
|---|---:|---:|
| Four seeing b | 4–5 | 2–4 |
| Five missing b | 3–4 | 2–5 |

This holds over ℝ or ℂ in any dimension, in the actual support
and every triangle-free extension meeting the hypotheses.
Distinctness and incomparability below refer to the current
neighbourhoods. The ordered paths witnessing incomparability
survive all such extensions.

The B-degree lower bounds are [Theorems 3.93w](45-leaf-edge.md)
and [3.93y](47-leaf-nested.md). The A-degree lower bound follows
from [Proposition 3.83(d)](13-pair-reduction.md). We prove the
upper bounds by separating a single violating row w in the
[proof of Proposition 3.116c](36-leaf.md).

## Four groups of rows

By Proposition 3.116c, b has two or three neighbours in A.
Complete the neighbourhood of x in A to their complement H
of size seven or eight. This preserves triangle freedom and
all degrees in the table. Use the four groups

    {x},    N_C(b) ∖ {x,w},    {w},    the rest.

Call the case linked when w sees b, and other when w misses b.
The sizes are 1,3,1,5 when linked and 1,4,1,4 otherwise.
Let Y be the side on which w violates its bound, and q one more
than that bound.

* Group middle events by their four counts as in §2 of the
  earlier proof. The unique B-event with d₀=1 is b. A-neighbours
  of any row meeting b belong to H. The A-tuple (1,0,0,0) would
  give two successive single-neighbour steps. Count at least q
  events with d₂=1 in Y. For a middle event with one or two
  neighbours in C apply the mass cap 9/25 or 14/15 respectively,
  as in Proposition 3.116c and Corollary 3.116d.
* For pairs in C retain the same vector entries as in §3 there.
  Group by the number of common neighbours on each side, distinguishing
  zero, one and at least two. The last two flags impose equality
  to the pair count or a lower bound of twice the pair count on
  the summed intersection size. Rows seeing b other than x share
  at least two A-neighbours with x and share b with each other.
  For groups (0,1) the first private B-cell and second private
  A-cell are empty. In the linked case these cells also vanish
  for (0,2), where keeping them as variables is a relaxation.
* In each pair containing w the mass on its Y-neighbours is at
  least q−1, by the cap on their complement. For each pair
  avoiding x, each private cell has mass at least 3/44 by
  [Proposition 3.92(d,e)](13-pair-reduction.md) and
  [Theorem 3.94a](19-small-probabilities.md).

The double counting equations and aggregate Gram construction
are unchanged with four groups. The latter has order 21 before
eliminating the three sums. Every scalar variable is bounded in
absolute value by 225. A table variable sums at most ten terms
of magnitude at most nine. Each pair profile sums at most 5²
terms, each of magnitude at most nine.

The [checker](../search/degree30/verify_reverse_five.py) reuses the
pair matrices of Proposition 3.116c. The [integer certificates](../search/degree30/reverse_five.json.gz)
give the following upper bounds on c + 225∑|a_i| in the notation
of that proof.

| Case | q | Variables | PSD blocks | Upper bound |
|---|---:|---:|---:|---:|
| linked_a | 5 | 1737 | 141 | −79337254182460057172 |
| linked_b | 6 | 1737 | 141 | −90057755823233977883 |
| other_a | 6 | 1899 | 154 | −98904813491594504753 |
| other_b | 5 | 1899 | 154 | −83637648086008256907 |

All four cases are impossible. ∎

    python -S search/degree30/verify_reverse_five.py
