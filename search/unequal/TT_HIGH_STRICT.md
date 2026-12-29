# A strict bound on nine rows facing a ten

**Theorem.** In any positive GHZ realization with a ten-event context
$B$, take any set $I$ of nine events from another context $A$. Then
$$
H=3\sum_{i\in I}\sqrt{p_i}<\frac{887}{100},\qquad
\sum_{i\in A\setminus I}p_i>\frac{2431}{90000}>0.027.
$$
This holds over either field in any dimension, with arbitrary third
context. For two tens one may omit **any** event. For an eleven
facing a ten one may omit any pair.

A [later independent proof](AUDIT_HIGH_FLOOR.md) improves the two bounds
to $H<8.85435$ and omitted probability greater than $3/100$.

Here is a useful extra consequence for two tens. If the omitted
event $x$ has $p_x\le0.0276$, some other event on that side has
$p_i<0.09$. Otherwise minimizing the concave sum over
$0.09\le p_i\le1/9$ at fixed mass leaves seven upper endpoints,
one lower endpoint and a remainder. This gives
$$
H\ge 7+0.9+\sqrt{1.19-9p_x}
\ge7.9+\sqrt{0.9416}>8.87 .
$$
To justify the endpoint pattern here one may first apply the
second assertion of the theorem, so $0.027<p_x\le0.0276$.

## Proof

This sharpens [the minor argument](TT_HIGH_MINOR.md). The reflection
compression and its two row identities only use the selected rows.
In particular its sign matrix still has order $9\times10$. Write
$X=\sum_{i\notin I}p_i$ in the source context. If $X\le1/9$,
the same concave minimization gives $H\ge8+\sqrt{1-9X}$.
Hence the first claim implies the second.

Use $B$ also for the switched column Gram in the minor argument,
with $K$ the total weight, $d_i$ its weighted degrees, $c=K-\max d_i$,
and $D=(81/16)\operatorname{tr}((M-I)^2)$. We can again assume
rank nine and have $K\ge8$, $c\ge3$. At $D\ge299/40$ the
[trace estimate](TT_HIGH_FLOOR.md) with $a=37/40,b=293/200$
gives $H<8.87$.

### Deletion weight at least seven

Suppose $c\ge7$. If $10\le K\le15$, substitute $d=K-7$ in the
quadratic estimate
$$
D\ge K-1/2-m+\frac{10+d}{4Kd}m^2,\qquad 0\le m\le d.
$$
It decreases up to $d$ and there gives at least $299/40$. For
$K\ge16$, take $u=9$ in
$$
D\ge u-\tfrac12-\tfrac1{20}\sum_i(u-K+d_i)_+^2 .
$$
At most four terms are positive since $2K/(K-8)\le4$, and each
square is at most four. The case $K=8$ is impossible since all
degrees would be at most one.

If $K=9$ then $d_i\le2$, so all positive weights are one. There
is exactly one path component, possibly an isolated vertex, and
all other components are cycles, by the count of nine edges on
ten vertices. The identity
$$
n^\top Bn=(\textstyle\sum_i n_i)^2
 +4\sum_i(2-d_i)n_i^2+4\sum_{k_{ij}=1,\ i<j}(n_i-n_j)^2
$$
shows that null vectors vanish on the path and are constant on
each cycle with total sum zero. Rank nine requires exactly two
cycles. For the six pairs of lengths $3\le a\le b$, $a+b\le9$,
delete a vertex of the first cycle, giving an invertible minor
since the null vector is nonzero there. Only one determinant is
square, and the ordinary dual test below suffices.

### Deletion weight three through six

Delete a column of maximum weighted degree. The checker uses
the exact same Gram generation and necessary tests as in the
[minor argument](TT_HIGH_MINOR.md), now **without a bound on
the extra weight when $c=6$**. For invertible deletions the counts
are as follows.

| $c$ | Extensions kept | Variance suffices | Ordinary dual | State shift |
|---:|---:|---:|---:|---:|
| 3 | 15 | 1 | 14 | 0 |
| 4 | 320 | 136 | 182 | 2 |
| 5 | 718 | 573 | 145 | 0 |
| 6 | 3800 | 3715 | 85 | 0 |

The variance test uses the bound with $u$ above at any integer
$7\le u\le14$, requiring $D\ge7.5$. The ordinary dual uses
the largest nine coefficients in the positive definite trace
bound as before, with up to eight trial weight vectors to find
a rational witness. All comparisons are exact.

Only $c=6$ admits a singular positive semidefinite deletion. Its
changed pairs are two disjoint triangles of weight one. The
checker verifies that the other two failures of positive definiteness
have a negative quadratic form. For two triangles the difference
of their indicators is a null vector. Thus the entries of $h$
on the triangles have equal sums, where $h$ gives the inner products
of the deleted column against the other nine. Sort the entries on
each triangle and on the remaining three vertices independently,
and allow exchange of the triangles. Test all such triples from
$-7,-3,1,5,9$ for the degree conditions and variance bound.
Now delete a vertex of the first triangle instead, giving an
invertible minor since the null vector extends by zero. Again just
one case needs an ordinary dual.

### Two exceptional Grams

Index columns from zero. The first Gram has
$B_{01}=B_{29}=-3$, $B_{12}=B_{09}=5$. The second has $-3$
on the four edges from 4 to $0,1,2,3$ and the four from 9 to
$5,6,7,8$. Other off-diagonals are 1.

For each Gram we verify that there is just one sign realization
up to permutations and row and column signs. Write $G$ for the
first nine columns' Gram, and $h$ for their products with the
last column. If $U$ is the sign matrix on the first nine columns,
then $UG^{-1}U^\top=I$ and the last column is $UG^{-1}h$.
Choose row signs so the first entry is 1. Among the 256 possible
rows $r$, keep those with $rG^{-1}r^\top=1$ and
$|rG^{-1}h|=1$. Recursively pick nine mutually orthogonal rows
for this inner product. The checker gets 30 unordered sets for
the first Gram and 24 for the second. In the first case permuting
columns 3 through 8 suffices for equivalence. In the second,
permute the four leaves of each star, then restore the row signs.

Write $T$ for the representative and use the state shift from
[the minor argument](TT_HIGH_MINOR.md), with physical signs
$\operatorname{diag}(\theta)T\operatorname{diag}(\epsilon)$.
The checker generates a rational $L$ and checks $0\prec L\prec5I/4$.
Set
$$
a_i=\sum_j q_j T_{ij}(LT)_{ij},\quad
b_i=3\sum_j q_j\epsilon_j(LT)_{ij},\quad
c_i=\sum_j q_j\epsilon_jT_{ij}.
$$
Retain the exact squared row norm
$\sum_j q_j(T_{ij}-3\theta_i\epsilon_j)^2=10-6\theta_i c_i$
in the quadratic term. Thus
$$
2H\le\operatorname{tr}L^{-1}+
\sum_i\left(a_i-2u_i(a_i-\theta_i b_i)
 +\tfrac54u_i^2(10-6\theta_i c_i)\right).
$$
For each choice of signs fix
$u_i=(a_i(q^0)-\theta_i b_i(q^0))/20$. In the first case use
$q^0$ equal to $1/12$ on columns $0,1,2,9$ and $1/9$ on the rest.
In the second use $14/180$ on columns $4,9$ and $19/180$ on
the rest.

For fixed signs the displayed upper bound is affine in $q$, so
check the ten vertices of the capped simplex. At each vertex and
each of the 512 column sign choices with $\epsilon_0=1$, take the
larger summand over $\theta_i=\pm1$ independently for each row.
A global sign flip gives all other choices. Both cases yield
$H<8.8691$, finishing the proof.

Run **python3 -B -S tt_high_strict.py** for the [exact checks](tt_high_strict.py).
The script imports [tt_high_minor.py](tt_high_minor.py) and needs
only the standard library.
