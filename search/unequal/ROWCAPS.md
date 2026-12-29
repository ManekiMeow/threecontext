# Universal bounds for small neighbourhoods

Fix any triangle-free extension and any set $R$ of rows of $C$. Here $A$ is
the column side and $B$ is the third context. For each row in $R$ specify
its entire neighbourhood among the marked columns of $A$ by a binary
mask with the first column in the low bit. Put $q=\sum_{c\in R}p_c$.
For a nonempty mask $M$ let $u_M$ be the total probability of rows outside
$R$ whose neighbourhood restricted to these columns is exactly $M$.

The following strict bounds hold for arbitrary context sizes and arbitrary
real or complex dimension. These bounds require no information
on the probabilities of any other events except where indicated.

| Masks of rows in $R$ | Additional assumption | Strict upper bound on $q$ |
| --- | --- | ---: |
| 7 | | $71/640$ |
| 3 | $u_1\le 1/9$ | $93/1000$ |
| 3, 5 | | $1793/10000$ |
| 3, 5 | $u_1=0$ | $176/1000$ |
| 3, 5 | $u_6\le 1/9$ | $177/1000$ |
| 3, 5, 6 | | $255/1000$ |
| 3, 5, 9 | | $255/1000$ |
| 3, 5, 10 | | $255/1000$ |

In particular a row of degree three has $1-9p>1/640$.
The last three lines cover a triangle, a star and a three-edge path drawn
on columns by the pairs of neighbours.

## Proof by small Gram matrices

Take the real Gram matrix of the unit state, the marked $A$ vectors,
the $R$ vectors and cell sums from both $B$ and $C- R$, one per nonempty
mask of adjacency to the marked columns. All event vectors are state-weighted.

The product with the state is the diagonal for every entry. Distinct
vectors from one context are orthogonal. A marked column pairs to zero
outside its mask. A $B$ cell pairs to zero with an $R$ row or
$C-R$ cell whenever their masks intersect, by triangle freedom. Each marked
column's products against each opposite side sum to its diagonal since
zero masks make no contribution. Each row of $R$ has the analogous sum
equation against the listed columns since its entire neighbourhood is
listed. Impose the displayed additional assumption and the negation
of the strict upper bound.

The [integer data](rowcaps.json.gz) give contradictions for all eight
systems. [rowcaps.py](rowcaps.py) constructs them independently of any
solver. The checker adds integer multiples of the equations, nonnegative
integer multiples of the inequalities and a Gram factor contribution
$\mathrm{tr}(LL^T G)\ge0$. Every free variable is an actual Gram entry
of modulus at most one by Cauchy. The constant plus the sum of absolute
nonconstant coefficients is strictly negative. This proves every line.

## Consequence for five rows from a ten

In a positive ten, suppose five rows have degree two on some common side.
Their mass is at least $4/9$ by the cap on the five remaining events.
By the [simplex inequality](SIMPLEX.md) each row has probability at most
$Q=2209/23425$. No two masks coincide. Otherwise their sum is a single
degree-two row for the same argument (merge the two orthogonal vectors,
using the union of their $B$ neighbours), giving at most $4Q<4/9$.
Draw the five masks as edges between their two neighbours. No connected
component can have three or more edges, since it would contain a
connected three-edge subgraph and the last three bounds give mass below
$255/1000+2Q<4/9$. Thus the only possible component lengths are
$11111,2111,221$.

This argument uses no assumption on the target size. In particular it
works for a ten facing an eleven. The [five-row test](FIVE11.md) rules
out the three possibilities in that case.
