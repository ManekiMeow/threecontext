# A 39-edge pair requires two exceptional degree-four events

In the [39-edge setting](TT39_BOUND.md), one degree-three event per
ten and all others degree four, **on at least one side there are two
degree-four events sharing zero or three neighbors.** This holds in
any triangle-free extension and for any third-context size, field,
dimension and positive probabilities.

Consequently under the [nearly flat hypotheses](FLAT_HOLES.md)
there are **at most 38 edges** between the tens. Indeed the
exceptional pair just required is impossible, and 40 edges are
[excluded](FINAL_DEFECTS.md) without a probability assumption.
The same applies to two flat tens facing an eleven of arbitrary
weights by [the degree-five exclusion](FLAT_FIVE.md).

## Codegrees inside the low column

Use the notation of the [two-exception lower bound](TT39_ONE.md).
Suppose all high pairs on both sides have codegree one or two.
All $D$ exceptional pairs on each side must then involve the
low event of that side. Orient as in the reflection inequality,
so some nine diagonal entries of $\sqrt M$ sum to at least $27/2$.
Write $a,b,c$ for counts of high rows sharing zero, two, three
columns with the low row, respectively. Then
$$
a+c=D\ge2,\qquad b=a-2c-t,\qquad c\le1
$$
by the count and inclusion arguments in the spectral bound.

The three rows meeting the low column $\chi$ satisfy
$$
\sum_{i<j\,\in\operatorname{supp}\chi} h_{ij}=3+D-t.
$$
Indeed $\chi$ itself contributes three, and each other column
meeting it in $h$ places contributes $h-1+\mathbf1_{h\in\{0,3\}}$.
The sum of these nine $h$ values is $9-t$.

If $t=0$, all three rows are high, giving $D\le3$. If $t=1$
and $c=0$ the displayed sum is also at most six, giving $D\le4$.
When $c=1$, the unique containing row uses the low row's list
and one additional column. This column must meet every high row
disjoint from the low row, so $a\le3$ and again $D\le4$.

## Local degree counts

Assign $\chi$ on the $3-t$ high rows in it, up to permutations
preserving $r_i=h_{i0}-1$, where 0 is the low row. When $t=1$ no
disjoint partner of 0 lies in $\chi$. Any containing row uses
$\chi$ exactly when $t=1$. Take the ordinary pairs of codegree
two among the selected high rows in every way giving the required
sum inside $\chi$.

As in [the previous test](TT39_ONE.md), fill degrees
$3-r_i-\chi_i$ for the graph of codegree-two pairs among high
rows, keeping the selected rows distinguished. A containing row
shares one neighbor with every disjoint partner of 0 and two with
every codegree-two partner of 0. Use the same two determinant
tests, reflection bound and simultaneous dual on all possible
individual columns.

| $t$ | $D$ | $c$ | Codegree patterns | Square | Both determinants | After reflection |
|---:|---:|---:|---:|---:|---:|---:|
|0|2|0|2188|176|153|10|
|0|3|0|412|25|16|0|
|0|3|1|14|3|3|0|
|1|2|0|922|43|35|15|
|1|3|0|542|31|31|6|
|1|4|0|84|15|0|0|

All unlisted cases have no codegree patterns. As before all
remaining determinants of $L$ are positive. Run
`python3 -B -S tt39_high.py` for the
[arithmetic](tt39_high.py) and [31 integer duals](tt39_high.json.gz).
Optional regeneration uses `--generate`.
