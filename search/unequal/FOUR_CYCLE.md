# A compulsory four-cycle when neither ten has a low row toward the other

**Result.** In two positive ten-event contexts of a three-context GHZ
realization, if the minimum mutual degree is at least three, the pair
contains a four-cycle. This holds for arbitrary probabilities and arbitrary
third context size, in every dimension over either field. The statement
applies to the actual nonzero support and to any triangle-free extension.

Thus either a degree at most two occurs between the tens, or two events
in one ten share at least two neighbors in the other ten. The new cases
here are the 32-, 33- and 34-edge pairs.

## Reducing to two wings and a small residual matrix

Suppose no four-cycle occurs. The neighbors of a vertex of degree d
see at least 2d distinct other vertices on its side. Thus the degrees
are three or four. Call the latter vertices high. Counting the edges
of the pair, there are k high vertices per side, and 30+k edges.

For k=0 the actual pair would be subcubic, contrary to
[Theorem 3.22e](../../exclusions/26-reflected-flows.md).
For k=1 use [Proposition 3.22f](../../exclusions/27-thirty-one-edges.md).
That proof tests the listed edges against all zero rectangles and thus
works unchanged if listed edges have zero amplitude.

A high vertex sees at most one high neighbor, by the same count
(8 plus the number of high neighbors is at most 9). Consequently the
high-high edges are a matching, of size m say. Since the k high vertices
on one side send at least 3k incidences to the 10−k low vertices on the
other, k≤5. At k=5 equality would give five triples of high neighbors
on five vertices. These triples would need 15 distinct pairs, impossible.
It remains to consider 2≤k≤4.

Label the matching positions (i,i) for i=0,...,m−1. For each low vertex
record the subset of its high neighbors. On each side the resulting
list of 10−k subsets is called a wing. Each subset has size at most
three and any two intersect in at most one point. Index i occurs
4−[i<m] times. Conversely, these conditions include all necessary wing
choices. As low vertices can be permuted independently on either side,
use multisets of subsets. Choose the two wings up to interchange, since
transposition preserves the matching.

In the low-low submatrix each row and column has a prescribed number
of ones, three minus its wing size. Fill the rows in order and discard
a row if it shares two positions with a previous row, including a high
row. To avoid repetitions prefer one to zero in row-major order under
permutations of equal wing entries. In particular, consecutive rows
with equal wing entries have strictly increasing sorted neighbor lists.
Consecutive columns with equal wing entries and identical prefixes
cannot have a zero followed by a one on the next row. Both tests retain
the lexicographically preferred matrix in each orbit, since otherwise
swapping the offending rows or columns would improve it.

The remaining counts, allowing some repetitions, are

| k | m=0 | m=1 | m=2 | m=3 | m=4 |
|---|---:|---:|---:|---:|---:|
| 2 | 25 | 6 | 10 | | |
| 3 | 0 | 0 | 1 | 6 | |
| 4 | 0 | 0 | 0 | 0 | 1 |

## Exact certificates

For each of these 49 cases the [data](four_cycle.json.gz) give an
integer symmetric matrix D of order twenty with zero diagonal and
entry −20 on the listed cross edges. It is positive semidefinite on
vectors summing to zero separately on each side and on vectors supported
on each maximal zero rectangle with equal sums on the two sides.

Indeed these conditions suffice by the dual in Proposition 3.22f.
Let W be the Gram matrix of the twenty state-weighted vectors. As
each side sums to the state and nonedges are orthogonal,
tr(DW)=−40. But the component orthogonal to the third context has
zero sums on both sides. Each projection onto a single event of the
third context has equal sums and is supported on a zero rectangle
by triangle freedom. A zero sum with one side empty is covered by
the first test. Every contribution is nonnegative, also for complex
coefficients by separating real and imaginary parts. This contradicts
the trace.

Run `python3 -B -S four_cycle.py` from this directory. The
[checker](four_cycle.py) regenerates the 49 cases, constructs every
closed right side as the complement of a union of rows, and verifies
positive pivots on the indicated subspaces using integer arithmetic.
Optional regeneration with `python3 -B four_cycle.py --generate` uses
the earlier Clarabel proposal routine and checks every result before
saving the data.
