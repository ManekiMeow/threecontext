# A product obstruction to five disjoint distance-seven pairs

**Theorem 51.1.** In the repeated five-letter order of
[§31](fifteen-tests.md) with all projection classes of size at most
three, five nonnegative distance-seven pairs **cannot be disjoint**.
This sign obstruction for real bases needs no upper bound on the
number of rays.

## Indexing by steps of four

Number slots so slot $i$ is at angular index $4i$ modulo 15.
Let $a_i\ge0$ be the excess over $\pi/2$ on passing from this slot
to the next. By §20 the sum is $\pi/2$ and at most two consecutive
excesses are zero. Put

$$
F_i=\sin(a_i+\cdots+a_{i+4}),\qquad T_i=\cos(a_i+a_{i+1}).
$$

The heights in slot order obey $H_iH_{i+5}=F_i$, since these
slots are in one basis and their angle is $\pi/2$ plus the five
excesses modulo $2\pi$. The distance-seven pairs have slots
$i,i+2$, separated by $\pi+a_i+a_{i+1}$. Thus a nonnegative pair
requires $H_i H_{i+2}\ge T_i$.

Suppose there are five disjoint such pairs. By Lemma 33.2 their
starts have all five different residues modulo five. Call this
set of starts $S$. Every basis contributes two of the ten endpoints,
as it has two non-neighbouring bases. Write its two chosen slots
in the unique order $j,j+5$, and collect these starts in $U$.
Multiplying the five inequalities now gives

$$
\prod_{j\in U} F_j \ge \prod_{i\in S} T_i .
$$

## Why the products are strictly ordered the other way

Traverse $S$ in order of adding two **on the residues**. Each
actual jump is $2,7$ or $-3$ modulo 15. A jump of two would share
an endpoint. If $k$ jumps are $-3$, closure requires
$35-10k\equiv0\pmod{15}$, so $k=5$ or $k=2$.

If all jumps are $-3$, both $S,U$ consist, up to translation, of
the multiples of three. Pair $F_j$ with $T_{j-3}$. Otherwise
the two $-3$ jumps are consecutive or separated by one jump in
the shorter direction. The following rows put the indices of
$U$ and their partners from $S$ in corresponding order.

| jumps starting at 0 | $S$ in traversal order | $j$ in $U$ | corresponding $i$ in $S$ |
|---|---|---|---|
| $-3,-3,7,7,7$ | $0,12,9,1,8$ | $9,10,3,11,12$ | $0,1,12,8,9$ |
| $-3,7,-3,7,7$ | $0,12,4,1,8$ | $10,1,12,3,14$ | $0,12,4,1,8$ |

In every pairing the five consecutive gaps for $F_j$ are disjoint
from the two for $T_i$. The remaining eight gaps are in at most
two intervals, so include a positive gap. The two angle sums
therefore total strictly less than $\pi/2$, giving $F_j<T_i$.
This contradicts the product inequality.

In particular, when $h=0$ in [§48](coplanar-windows.md) we have
$L\ge1$ even without any coplanar windows. At most nine different
targets can be covered this way, regardless of the class
partition. The proof concerns the full set of **nonnegative**
products, so also applies to contacts made using lower replacements.
