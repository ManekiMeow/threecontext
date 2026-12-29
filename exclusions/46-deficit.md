# Counting low-degree events with a weighted extra row

**Theorem 3.93x (integer certificates).** Each context of a
(10,10,10) realization contains **at least four events with at
least three neighbours on both sides**. In a context containing
a leaf there are **at least seven** such events. In the latter
case, apart from the leaf, all events of degree two on some
side have that degree on the side opposite the singleton, and
their two-element neighbourhoods there are disjoint.

These conclusions hold over ℝ or ℂ in all dimensions and in
every triangle-free extension. They strengthen
[Theorem 3.93r](40-low-mass.md).

## 1. Deficits

Write t_i=9p_i and u_i=1−t_i. The deficits u_i are nonnegative
and sum to one per context. Choose m degree-two rows I **towards
the same other context** and p more distinct rows outside I.
The total deficit of the m+p rows exceeds b/1000 in this table.

| m | p | b | Patterns in I | Tests |
|---:|---:|---:|---|---:|
| 2 | 2 | 250 | 11, 2 | 7 |
| 3 | 1 | 380 | 111, 21 | 12 |
| 4 | 2 | 620 | 1111, 211, 22 | 27 |
| 5 | 1 | 750 | 2111, 221 | 36 |
| 2 | 3 | 360 | 2 only | 4 |

Digits denote path lengths. By [Theorem 3.93o](37-forest.md)
and [Theorem 3.93u](43-degree-two-path.md), the first four
lines cover every forest of the stated size.

It suffices to show for **any single additional row z** that

    ∑_{i in I} u_i + p u_z > b/1000.                              (1)

Indeed take z of smallest deficit among the p additional rows.
If z sees both columns of any pair i, then u_z+u_i>2/5 by
[Proposition 3.92(b)](13-pair-reduction.md). For m=4 the other
three degree-two rows have total deficit greater than 0.285,
and for m=5 the other four have total deficit greater than 0.450,
by [Theorem 3.93r, §1](40-low-mass.md#1-mass-estimates-on-one-side).
This proves (1) in all containment cases.

Otherwise, on an isolated edge z can see neither endpoint or
just one. On a two-edge path z can see none, one end, the middle,
or both ends. Up to reversing paths and permuting equal components,
this gives the stated test counts. For example, 221 gives ten
unordered choices for the two paths and two choices on the edge.

Use the [forest Gram matrix](37-forest.md) on I, z and the
columns meeting I. Only I gives row equations. Disjoint displayed
contacts of two rows guarantee disjoint full neighbourhoods since
only z can see unlisted columns. The
[86 integer matrices](../search/degree30/deficit.json) satisfy

    tr(MG) + ∑_{i in I} w_i (t_i − ∑_{j adjacent to i} [f_i,f_j])
      = (1000(m+p)−b)|ψ|² − 9000(∑_{i in I} t_i + p t_z).

All are positive definite. The row equations vanish and |ψ|²=9,
so strict positivity of the trace gives (1). Verify the identities
and leading determinants with the
[checker](../search/degree30/verify_deficit.py).

    python -S search/degree30/verify_deficit.py

## 2. Two directions

If a leaf occurs, say towards B, it costs at least 0.640 by
[Proposition 3.83](13-pair-reduction.md). All nine other rows
see at least three in B by [Theorem 3.93w](45-leaf-edge.md)
and at least two in A by Proposition 3.83(d). If three see
exactly two in A, take them with one more nonleaf row. The
cost exceeds 0.380, impossible. Even two with intersecting pairs
cost more than 0.360 together with three more nonleaf rows.

Otherwise suppose seven rows are low. Assign each of these seven
to a direction in which it has degree two. Each direction gets
at most five. In a 5+2 split, give one of the three remaining
rows to the first group and two to the second. The two deficits
sum to more than 0.750+0.250=1. In a 4+3 split, give two to the
first group and one to the second. Again the sum exceeds one,
using 0.620+0.380=1. Both are impossible. ∎
