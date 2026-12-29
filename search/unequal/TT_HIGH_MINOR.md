# A one-fortieth floor from nine-column minors

**Theorem.** For any three-context GHZ realization with two positive
ten-event contexts, each event in those tens has
$$
p_x>\frac{47}{1875}>\frac1{40}.
$$
The third context is unrestricted. This holds in every dimension over
either field, and does not impose this floor on the third context.

We strengthen [the short one-fiftieth argument](TT_HIGH_FLOOR.md)
by inspecting a few small integral Gram matrices. An exceptional Gram
defeats the trace estimate alone, so we use the state identity as well.
Run **python3 -B -S tt_high_minor.py** to check all finite calculations
with integers and rational numbers. The [checker](tt_high_minor.py)
has no dependencies or input data.

## Reduction

Retain the notation of the short proof. Omit row $x$ from the first
ten and use the physical sign matrix $S$ of size $9\times10$, with
$-1$ on contacts. The reflection compression $F$ is a contraction.
It satisfies both
$$
\sum_j S_{ij}\sqrt{q_j} F_{ij}=3\sqrt{p_i},\qquad
\sum_j\sqrt{q_j} F_{ij}=\sqrt{p_i}
$$
since the reflection fixes the state. Thus the real Frobenius pairing
$H=\operatorname{Re}\langle F,S\sqrt Q\rangle$ satisfies
$$
8+\sqrt{1-9p_x}\ \le\ H=3\sum_{i\ne x}\sqrt{p_i}
\ \le\ \operatorname{tr}\sqrt{M},\qquad M=SQS^\top.
$$
We will show $H<222/25$, which gives the claim. Rank below nine
immediately suffices by $\operatorname{tr}\sqrt M\le\sqrt{8\cdot9}$.

Flip columns to have even parity, denoting the resulting matrix by $V$.
This preserves $M$. The Gram $B=V^\top V$ has off-diagonal entries
$1,-3,5,-7,9$, with respective weights $k_{ij}=(B_{ij}^2-1)/8$
equal to $0,1,3,6,10$. Put $K=\sum_{i<j}k_{ij}$ and $d_i=\sum_{j\ne i}k_{ij}$.
The short proof gives $K\ge8$ and $K-d_i\ge3$.

### A bound for any size opposite a ten

In fact let the first context have any size $a\ge9$ and select **any nine** of its events, keeping the second context of size ten. All upper bounds below use only those nine rows and their two state identities, together with the capped simplex of the second context. Thus
$$
3\sum_{i\text{ selected}}\sqrt{p_i}<222/25.
$$
Write $P$ for the mass outside the selection. If $P\le1/9$, the lower bound is $8+\sqrt{1-9P}$ by the same capped simplex argument. Thus every set of $a-9$ unselected events has mass greater than $47/1875$, also immediate for $P>1/9$. In particular **any two events of an eleven facing a ten have combined mass greater than $47/1875$**. This does not imply the same floor individually in that eleven.

In $(10,10,11)$ a degree of nine from the eleven to either ten forces probability below $1/120$ by the [two-step table](MIXED_HIGH.md). Two such events would have total probability below $1/60$. Thus at most one event of the eleven can have degree nine, counting both directions together.

## When the variance suffices

Let $\delta_i=1-9q_i$, $m=\sum_i d_i\delta_i$ and put
$$
D=\frac{81}{16}\operatorname{tr}((M-I)^2)
=K-\tfrac12-m+5\sum_i\delta_i^2+\sum_{i<j}k_{ij}\delta_i\delta_j.
$$
If $D\ge137/20$, the trace estimate at the end of the short proof
with $a=93/100$, $b=29/20$ gives $\operatorname{tr}\sqrt M<222/25$.
Two useful lower bounds are
$$
\begin{aligned}
D&\ge u-\tfrac12-\tfrac1{20}\sum_i(u-K+d_i)_+^2,\\
D&\ge K-\tfrac12-m+\tfrac12\sum_i(10-d_i)\delta_i^2
  +\frac{m^2}{2K}.
\end{aligned}
$$
The first drops the nonnegative cross terms and completes squares
using $\sum\delta_i=1$. The second uses Cauchy on
$\sum k_{ij}(\delta_i+\delta_j)^2$.

Suppose $K-d_i\ge6$ for every $i$.

* For $10\le K\le14$, put $d=K-6$. The second bound is at least
  $K-1/2-m+(10+d)m^2/(4Kd)$ since $\sum d_i^2\le2Kd$.
  This decreases up to $m=d$ and there gives at least $69/10$.
* For $K\ge15$, use $u=8$. At most three terms are positive since
  $2K/(K-7)<4$, and each square is at most four. This again gives
  $69/10$.
* For $K=9$ and at most two $d_i=3$, let $\alpha$ be the sum of
  $\delta_i$ on the two highest-degree vertices. Then $m\le2+\alpha$.
  The second bound gives at least
  $$
  \frac{13}2-\alpha+\frac{(2+\alpha)^2}{18}
  +\frac72\left(\frac{\alpha^2}2+\frac{(1-\alpha)^2}8\right)
  >\frac{137}{20}
  $$
  by Cauchy on the two groups.

## An invertible deletion

Delete a column of maximum $d_i$. Its nine-column Gram $G$ has total
weight $c=K-\max d_i$. For $c\le5$ the checker verifies directly that
every possible $G$ is positive definite.

It remains to justify the choice if $c\ge6$. By the variance bounds,
only $K=8$ or $K=9$ with at least three degree-three vertices in the
latter case need attention. All degrees are at most three. Take a nonzero
$n\in\ker V$. Deleting any index with $n_i\ne0$ gives independent columns
since $V$ has rank nine. If some degree-three vertex works, then
$K=9$ and $c=6$ as desired. Otherwise $n$ vanishes at every degree-three
vertex. Edges of weight three have both endpoints there. Now
$$
0=n^\top Bn=(\textstyle\sum_i n_i)^2
 +4\sum_i(2-d_i)n_i^2+4\sum_{k_{ij}=1,\ i<j}(n_i-n_j)^2 .
$$
Each term is nonnegative, so a nonzero entry belongs to a cycle
component of degree-two vertices where $n$ is constant. At least
two such cycles are needed for zero sum. Their degrees total at least
12. This rules out the remaining $K=9$ case since three further
degree-three vertices would give total degree at least 21.
For $K=8$ delete a cycle vertex, attaining $c=6$.

Thus a maximum-degree deletion with $G$ invertible exists in all
outstanding cases, $3\le c\le6$, and $c=6$ requires $K\le9$.

## Small integral calculation

Write $V=[A,v]$, $G=A^\top A$, $h=A^\top v$. The checker generates
all nine-column Grams by adding changed pairs of weights $1,3,6$ up to
total $c$, keeping one labelling per isomorphism class. At each step
at most two previously unused vertices can be needed. It sorts
connected components and relabels within equal incident weight lists.
All reductions are permutations and cannot lose a class.

Keep positive definite $G$ with square determinant $r^2$, since
$|\det A|=r$. Generate $h$ from the same five dot products. The
following tests are necessary.

* The leading principal submatrices of $G$ bordered by the corresponding
  entries of $h$ and the new diagonal 9 have nonnegative determinants.
  The final determinant is zero. Fraction-free elimination checks these
  as entries of $h$ are appended.
* $|h_i\pm h_j|\le9\pm G_{ij}$ by counting agreement or disagreement
  in two sign columns. Entries of $h$ can be sorted among indices
  exchangeable in $G$.
* $K\ge8$, the last column has maximum degree, and $c=6$ permits
  at most three more units of weight.
* Each entry of $rG^{-1}h=rA^{-1}v$ is a multiple of $2^8$. By
  Cramer's rule it is a signed determinant of a nine-column sign
  matrix. Subtracting the first row from the others proves divisibility.

The following counts are before any assumption of an actual GHZ support.

| $c$ | Gram classes before tests | Extensions kept | Variance suffices | Ordinary dual | Special |
|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 15 | 5 | 10 | 0 |
| 4 | 13 | 320 | 210 | 109 | 1 |
| 5 | 32 | 718 | 690 | 28 | 0 |
| 6 | 87 | 12 | 4 | 8 | 0 |

The variance column uses the first bound with integer $7\le u\le14$.
For the ordinary dual column, use any positive definite $P$. Completing
the square against a contraction gives
$$
2\operatorname{tr}\sqrt M\le\operatorname{tr}P+\operatorname{tr}(P^{-1}M).
$$
Indeed, for any contraction $U$ the squared Frobenius norm of
$P^{1/2}U-P^{-1/2}V\sqrt Q$ is nonnegative and $UU^*\preceq I$.
Maximize the real pairing over $U$. In the coordinates
$R=A^\top P A$, with $b_j$ the columns of $[G,h]$, this gives
$$
2H\le\operatorname{tr}(G^{-1}R)+\sum_j q_j b_j^\top R^{-1}b_j .
$$
The sum is at most the mean of the largest nine coefficients.
The checker generates $R$ by four rounded Newton iterations starting
from $G$ and trying at most five sets of trial weights. Only the final
positive definiteness and rational bound are used. Every ordinary dual
gives $H<8.8794$.

## The exceptional Gram

Index columns from zero. The only remaining Gram has
$B_{01}=B_{29}=-3$, $B_{12}=B_{09}=5$ and other off-diagonals 1.
The four special columns satisfy $v_0+v_1=v_2+v_9$, as the Gram
shows. Flip rows to make column zero positive. The possible patterns
on these four columns, in order $0,1,2,9$, and their counts are
$$
A_0=(+,+,+,+)\ (3),\qquad
B_0=(+,-,+,-)\ (2),\qquad
C_0=(+,-,-,+)\ (4).
$$
The counts follow from the first column's products with the other
three. In every ordinary column the sums on the three row groups
are $1,0,0$ since all four special dot products are 1.

Here $K=8$ attains equality in the row parity bound of the short
proof. Rows split into parity classes of sizes four and five.
Within each class products are $\pm2$, across classes zero, so any
two rows differ in at least four positions.

* Each ordinary column has a single negative in $A_0$. The three
  row counts of negatives total six and any two sum to at least four.
  Hence each row has a disjoint negative pair.
* Within $C_0$, the six pairwise distances total $6\cdot4=24$ by
  the two-plus two-minus split of each ordinary column. Thus every
  distance is four. The $B_0$ rows differ in all six ordinary columns.
  Each group therefore lies in a single parity class. Their sizes force
  $A_0,B_0$ together and $C_0$ separately.
* On ordinary coordinates the $C_0$ rows are orthogonal to the
  $A_0,B_0$ rows since the corresponding special products are also zero.
  The three $A_0$ rows sum to the all-ones vector there. Each $C_0$ row
  thus sums to zero and has opposite signs on each of the three pairs.
  Their ordinary row Gram is $8I-2J$ of rank three. So they span the
  entire space of pair differences. Each $B_0$ row is constant within
  each pair. The three constants must coincide since otherwise some
  ordinary product with an $A_0$ row has magnitude six.
* The three ordinary column pairs restricted to $C_0$ are therefore
  three opposite pairs of balanced signs. Representatives from different
  pairs are orthogonal since the $A_0,B_0$ contributions are $-1,2$
  and the total product is 1. This uses all three balanced patterns of
  length four up to sign.

Consequently up to permutations and row and column signs there is
just one representative, the explicit matrix $T$ in the checker.

## Recovering the state identity

After permutations write $S=\operatorname{diag}(\theta)T\operatorname{diag}(\epsilon)$
and transform $F$ by the same sign switches to $F'$. The two row
identities give
$$
\sum_j(T_{ij}-3\theta_i\epsilon_j)\sqrt{q_j}\,F'_{ij}=0.
$$
Hence $H$ is still the pairing with $F'$ if in $T\sqrt Q$ we replace
each $T_{ij}$ by $T_{ij}-u_i(T_{ij}-3\theta_i\epsilon_j)$.
Use the same dual inequality with $P^{-1}=L$, where the checker gives
$100L$ as integers and checks $0\prec L\prec5I/4$. Put
$$
a_i=\sum_j q_j T_{ij}(LT)_{ij},\qquad
b_i=3\sum_j q_j\epsilon_j(LT)_{ij}.
$$
Since $|T_{ij}-3\theta_i\epsilon_j|\le4$, the quadratic bound becomes
$$
H\le\frac{\operatorname{tr}L^{-1}+\sum_i a_i}{2}
-\sum_i u_i(a_i-\theta_i b_i)+10\sum_i u_i^2.
$$
Take $u_i=(a_i-\theta_i b_i)/20$. Each $a_i$ is positive by checking
the ten vertices of the capped simplex. We can bound the reduction
from below by $\sum_i(a_i-|b_i|)^2/40$.

To check the whole simplex, fix the column signs. At $q^0$ equal
to $1/12$ on special columns and $1/9$ on the rest, set
$t_i=(a_i(q^0)-|b_i(q^0)|)/2$ and $s_i=\operatorname{sign}(b_i(q^0))$
with positive sign at zero. Then
$$
(a_i-|b_i|)^2\ge
\begin{cases}
2t_i(a_i-|b_i|)-t_i^2,&t_i\ge0,\\
2t_i(a_i-s_i b_i)-t_i^2,&t_i<0.
\end{cases}
$$
This follows by completing the square and using $s_i b_i\le|b_i|$.
The right side is concave in $q$, so the resulting upper bound is
convex. Check the ten vertices with one zero and nine $1/9$ entries.
A global sign flip lets us fix $\epsilon_0=1$. All $512\cdot10$
rational comparisons give $H<8.878$. This completes the proof.
