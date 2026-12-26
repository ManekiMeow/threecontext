# Counting low-degree events in both directions together

**Theorem 3.93r.** In any (10,10,10) realization over ℝ or ℂ in
any dimension, each context has **at least three events seeing
three or more neighbours in each of the other two contexts**.
If that context contains an event with just one neighbour on
some side, there are at least four such events. Both conclusions
also hold in any triangle-free tripartite extension on the same
vertices.

Call an event low if it has at most two neighbours on at least
one side. This theorem and [Theorem 3.93j](30-six-four.md) give
opposite restrictions. There must be a low event somewhere, but
at most seven in any one context.

## 1. Mass estimates on one side

Use t_i=9p_i, so that each t_i ≤ 1 and each context has total
mass nine. Consider rows of a ten-event context C with degree
two towards B, using the notation of the
[forest proof](37-forest.md). A digit denotes a component path
by its length, S a three-edge star. Write d for the mass of
the selected rows. All decimals below are exact rationals.

| Number of rows | Pattern | Strict upper bound on d |
|---:|---|---:|
| 3 | 3 or S | 2.500 |
| 3 | 21 or 111 | 2.715 |
| 4 | 31 or S1 | 3.500 |
| 4 | 22 or 211 | 3.500 |
| 4 | 1111 | 3.550 |
| 5 | 311, 221 or 2111 | 4.285 |

The list is exhaustive by Theorem 3.93o. The bound for 31 or S1
follows by adding at most one to the first line. The key
improvement for four disjoint edges is that for **any** other row z,

    d + t_z < 4.500.                                              (1)

If z sees both columns of one of the pairs, neighbourhood
containment gives t_z+t_i < 8/5 by
[Proposition 3.92(b)](13-pair-reduction.md) for the corresponding
row i. Each other degree-two row has mass at most 14/15 by the
[sector estimate](35-three-hall.md), so d+t_z < 22/5. If z sees none
of the eight columns, its degree is at most two and hence
d+t_z < 3.550+14/15 < 4.500. Otherwise, up to permuting pairs
and swapping their endpoints, z sees the
first column of each of the first k pairs and none of the other
listed columns, for k=1,…,4. The certificates below give (1)
directly for these four cases.

## 2. Integer certificates

Use the real Gram matrix G for the scaled inner product, with
exactly the vectors and rules in [§1 of the forest proof](37-forest.md#1-the-certificate-for-a-set-of-rows).
In the four cases of (1) include z as a row. Its contacts with
unlisted columns are unrestricted. Two rows with disjoint listed
contacts still have orthogonal projections onto B because at least
one is confined to the list.

For each required bound b/1000 the [stored integers](../search/degree30/low_mass.json)
specify a positive scale L, weights w and a positive definite
matrix M. Let I denote the degree-two rows and K all the listed
rows, including z when used. They satisfy

    tr(MG) + ∑_{i in I} w_i (t_i − ∑_{j adjacent to i}[f_i,f_j])
        = L (b |ψ|² − 9000 ∑_{i in K} t_i).

The sum on the left vanishes. The trace is strictly positive,
and |ψ|²=9 gives the claimed strict bound. No row-sum identity
is imposed at z. The [checker](../search/degree30/verify_low_mass.py)
tests all coefficient identities and leading principal minors by
integer arithmetic. Run `python -S search/degree30/verify_low_mass.py`.

## 3. Combining the two directions

The total deficit ∑(1−t_i) in C is one. If a row has only one
neighbour on some side, its deficit is at least 16/25 by
[Proposition 3.83](13-pair-reduction.md). Every other low row
costs at least 1/15, so there are at most five more.

Otherwise suppose there are eight low rows. Select eight and
assign each to one side on which it has degree two. Each side
receives at most five by Theorem 3.93o. If the split is 5+3,
the eight have mass strictly below 4.285+2.715=7, impossible
since the last two have mass at most two.

For a 4+4 split, assign one of the two remaining rows to each
side. Each of the resulting five-row groups has mass strictly
below 4.5, by the table and (1). The total would be below nine,
again impossible. ∎
