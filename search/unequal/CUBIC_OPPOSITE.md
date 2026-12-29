# Opposite a cubic ten

**Theorem.** Between two positive tens, if every row has degree three,
then **every column has degree two, three or four**. More precisely
the column counts are $m,10-2m,m$ at these degrees, with
$1\le m\le3$. The theorem applies to any triangle-free extension
in any dimension over either field. The third context size is arbitrary.

There are 30 edges. Both sides cubic would violate
[Theorem 3.22e](../../exclusions/96-subcubic-independent.md).
Use [the three-low limit](../../exclusions/72-disjoint-four.md)
and [the singleton rule](../../exclusions/45-leaf-edge.md) on the
columns. The only other lists to exclude are the five in the table.

## Reflected flows

Let $r$ count four-cycles. Apply the [base test](TT_30.md) to each
of these lists opposite the cubic list, imposing the specified lower
bounds on the two weighted cycle counts for the range tested.

| Column degrees | Range tested | Lower bounds |
| --- | --- | --- |
| $2^3,3^6,6$ | all | 0 and 0 |
| $1,3^8,5$ | all | 0 and 0 |
| $1,3^7,4^2$ | $r\ge3$ | 3 and 3 |
| $2^3,3^5,4,5$ | $r\ge3$ | 3 and 3 |
| $2^2,3^7,5$ | $r\ge5$ | 6 and 5 |

For the last row, a cubic vertex has at most eight length-two paths
ending elsewhere, and shares at most two neighbors with any other
row. Thus it lies on at most four cycles and the weighted count on
that side is at least $2r-4$. In rows three and four of the table
apply the [fixed-count test](TT_30.md) for $r=0,1,2$ separately.

## The last degree list

The degree-five column $v$ sees ten two-step paths ending among
nine other columns, so $r\ge1$. Use the fixed-count test directly at
$r=1$. At $r=2,3,4$ specify the multiplicities $H_t$ of the neighbor
degree lists $t$ of the cubic rows. Each $H_t$ bounds the total row
weight at that label. At every column root, the sum of the $u_c$ for
columns of the reflected-flow test representing rows of label $t$ is
exactly $H_t n$.

The two low columns have at most one common row by distinctness.
Hence $(H_{223},H_{225})=(g,h)$ takes the values
$(0,0),(0,1),(1,0)$. Write $j=H_{235}$ and take $0\le j\le4-2g-2h$.
Then
$$
H_{233}=4-2g-2h-j,\qquad H_{335}=5-h-j,
$$
and the remaining rows are $333$. This gives 11 histograms.

In the 33 fixed-count tests impose one additional restriction only at
$r=2$ and $(g,h,j)=(1,0,2)$. There the excess
$b_v=\sum_{u\ne v}(s(u,v)-1)_+$ is either one or two.
The initial test takes $b_v=2$, using $W=b_v-1$ in the notation
of [the cycle proof](TT_30.md).

## One repeated contact

For the same histogram and $r=2$, let $b_v=1$. Then exactly one
cycle uses $v$. Each low column meets $v$ just once, since its two
neighbors have labels $223$ and $235$. Thus this cycle has columns
of degrees $3,5$. Let $k$ of its two rows have label $235$, the rest
$335$. For any row class, the total weight of rows on a cycle with
columns of degrees $3,5$ is obtained by summing $M_i$ at
$S_i=(3,5)$ over that class. Indeed the partner is unique.
Use the bounds $k$ for rows meeting a low column and $2-k$ for the
others. Take $k=0,2$ separately.

At $k=1$ the other cycle has column degrees $2,3$ or $3,3$. In the
first case its row labels are $223,235$. In the second they are
$333,335$ or $333,333$. Two $335$ rows would also share $v$, giving
identical lists. These are three tests. In each, exclude all other
shared pairs, and for either cycle separately bound the weight of
its rows at label $t$ by the prescribed count. Likewise bound the
remaining weight at that label by $H_t$ minus that count.

Run `python3 -B -S cubic_opposite.py`. The [checker](cubic_opposite.py)
verifies [50 integer certificates](cubic_opposite.json.gz) using
the same cone and error checks. The optional command
`python3 -B cubic_opposite.py --generate` rebuilds and checks them.
