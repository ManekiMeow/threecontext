# A high exceptional pair is necessary on both sides at 39 edges

In the [39-edge setting](TT39_BOUND.md), one degree-three event per
ten and all others degree four, **each ten has two degree-four
events whose codegree in the opposite ten is zero or three**.
The dimension, probabilities and third size are unrestricted, over
either field. This strengthens the [one-side result](TT39_HIGH.md).

## Counts

Suppose all high pairs of rows have codegree one or two. In this
orientation we no longer assume that the row side satisfies the
stronger half of the reflection inequality. We use both sides below.

Use the same notation $a,b,c$ for counts of high rows sharing zero,
two or three columns with the low row, respectively. As before
$a+c=D$, $b=a-2c-t$, $c\le1$. If $c=1$ the private column of the
containing row meets all $a$ disjoint partners, giving $a\le3$.
If $c=0$ then $2D-t\le9$. Thus $3\le D\le5$ using
[the new lower bound](TT39_TWO.md).

Use the [same degree counts](TT39_HIGH.md) on the high rows, this
time requiring
$$
t+\sum_{i<j\,\in\operatorname{supp}\chi}(h_{ij}-1)<D.
$$
Indeed the left side counts exceptional partners of the low column.
Equality would mean neither side had an exceptional high pair.
The low column is filled up to exchanges of rows with the same
$r_i=h_{i0}-1$. Use the initial segment rule on the high rows,
with $r_i$ and $\chi_i$ fixed. Among any three rows disjoint from
the low row, at least two must meet twice. Otherwise their
four-subsets of the same seven columns meet pairwise in just one,
which makes their complementary triples pairwise disjoint.
Use also the same restrictions at a containing row as before.

## An integer two-sided bound from one codegree matrix

Write $W=J/2-H$, $M=WW^T$, $M'=W^TW$ and $L=HH^T$. For any
positive definite $R$, factoring $W=R^{1/2}(R^{-1/2}W)$ in
[reflection](../../exclusions/14-pair-reflection.md) gives
$$
\sum_i p_i R_{ii}+\sum_j q_j(W^TR^{-1}W)_{jj}\ge3.
$$
The sum of the nine largest diagonals on each side must therefore
total at least 27. Use $R=AB^{-1}\succeq\sqrt M$ from the
[four integer Newton steps](FINAL_DEFECTS.md). We test this from
$L$ without choosing the incidence columns.

First discard a negative or zero $\det(4M+I)$, and use the necessary
condition
$$
2\operatorname{tr}R-\min_i R_{ii}\ge27+9/10.
$$
Indeed the balanced reflection bound uses $\sqrt M,\sqrt{M'}$.
On the row side its diagonal sum omitting any one index is bounded
by that of $R$ omitting the same index. On the column side its trace
equals $\operatorname{tr}\sqrt M\le\operatorname{tr}R$.
Each diagonal of $\sqrt{M'}$ is at least $9/10$. To see this,
the [local count](TT39_BOUND.md) gives $d_i\le4$ at every high
column since $D\le5$. The formulas there give $(M'^2)_{ii}\le73/4$
at all columns. Hölder on the eigenvalue weights of a coordinate gives
$$
(\sqrt{M'})_{ii}^2\,(M'^2)_{ii}\ge(M'_{ii})^3=(5/2)^3.
$$

All remaining $L$ are invertible. Let $\mathcal V$ consist of the low
column and the possible individual high columns obtained from
$L^{-1}$ by the [column test](TT39_ONE.md). Write
$w_v=\mathbf1/2-v$. The second diagonal sum is at most
$$
\operatorname{tr}(MR^{-1})-
\min_{v\in\mathcal V} w_v^TR^{-1}w_v.
$$
The trace is exact by cyclicity and the minimum uses a superset of
the columns. Thus the sum of this expression and
$\operatorname{tr}R-\min_i R_{ii}$ must reach 27. All cases give
a strict inequality in the opposite direction.

## Verification

The [integer checker](tt39_both.py) first imposes
$\det(L-\chi\chi^T)=0$ and $\det L$ a square, as before. The
last column counts applications of the final bound after the
preliminary reflection test.

| $t$ | $D$ | $c$ | Codegrees | First determinant | Both | Final bound |
|---:|---:|---:|---:|---:|---:|---:|
|0|3|0|34619|827|397|91|
|0|3|1|2187|143|92|20|
|0|4|0|10107|100|8|0|
|0|4|1|1532|50|36|0|
|1|3|0|12334|450|306|172|
|1|4|0|8375|98|72|12|
|1|4|1|364|38|21|3|
|1|5|0|409|5|0|0|

Unlisted cases yield no codegree patterns. For the final bound the
checker uses $B\operatorname{adj}(A)$ as numerator of $R^{-1}$
and $2M,2w_v$ to keep everything integral. Run
`python3 -B -S tt39_both.py` with ordinary assertions.
