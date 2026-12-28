# Every probability in two tens exceeds one fiftieth

**Theorem.** In any three-context GHZ realization with two positive
ten-event contexts, each event in those tens has probability
$$
p>\frac{2413}{120000}>\frac1{50}.
$$
The third context can have any size and any probabilities. The argument
works over either field in any dimension. In particular it strengthens
the $1/200$ bound of [Theorem 3.94a](../../exclusions/19-small-probabilities.md)
at $(10,10,11)$. It does not impose this floor on the eleven.

We prove a weighted sign-matrix inequality which may also apply to
other questions. If $S$ is any $9\times10$ matrix of signs and
$Q=\operatorname{diag}(q_1,\ldots,q_{10})$ with $0\le q_j\le1/9$ and
$\sum_j q_j=1$, then
$$
M=SQS^\top,\qquad
\operatorname{tr}(M-I)^2\ge28/27,\qquad
\operatorname{tr}\sqrt M < 1781/200 . \tag{1}
$$
In the middle expression the square is inside the trace.

## From signs to events

Write $g_i$ for the unit events and $p_i,q_j$ for probabilities in
the two tens $A,B$. Choose phases so the weighted vectors in each
context sum to the state $\psi$. Fix $x\in A$ and omit its row.
Use the [reflection](../../exclusions/14-pair-reflection.md)
$R=2P_C-I$ about the third context, and set $F_{ij}=g_i^*R g_j$
for $i\in A-\{x\},\,j\in B$. Let $S_{ij}=-1$ on contacts and $+1$
elsewhere. On a contact $g_i^*P_C g_j=0$ by triangle freedom, and on
a noncontact $g_i^* g_j=0$. Thus
$$
\sum_j S_{ij}\sqrt{q_j}\, F_{ij}
=g_i^*(2P_C+I)\psi=3\sqrt{p_i}.
$$
The operator norm of $F$ is at most one by orthonormality and unitarity.
Pairing it with $S\sqrt Q$ gives at most the sum of the singular values
of $S\sqrt Q$. Each probability is at most $1/9$ by the
[usual cap](../../exclusions/01-basic-bounds.md), so (1) gives
$$
3\sum_{i\ne x}\sqrt{p_i}\le\operatorname{tr}\sqrt M < 1781/200 .
$$
For $p_x\le1/9$ the smallest possible left side is
$8+\sqrt{1-9p_x}$. Indeed a concave sum attains its minimum on
the capped simplex at an extreme point, with eight entries at $1/9$
and one at $1/9-p_x$. Rearranging gives the theorem.

## Integral restrictions on the columns

Write $s_j$ for the nine-entry columns of $S$. For $i\ne j$ put
$$
k_{ij}=\frac{(s_i^\top s_j)^2-1}{8}\in\{0,1,3,6,10\},
\qquad K=\sum_{i<j} k_{ij},\quad d_i=\sum_{j\ne i} k_{ij}.
$$
We need only $K\ge8$, $K-d_i\ge3$, and the implication
$K-d_i=3\Rightarrow K\ge10$.

For the first bound, partition the nine rows by parity of the number
of negative entries. A pair within either class has inner product
$2\bmod 4$, since its Hamming distance is even and the row length is
ten. There are at least $\binom42+\binom52=16$ such unordered pairs.
Consequently
$$
900+16K =\operatorname{tr}((S^\top S)^2)
=\operatorname{tr}((SS^\top)^2)\ge900+2\cdot16\cdot4 .
$$

Now omit any one column $i$. Flip individual column signs to make
the number of negative entries even in every column, including the
omitted column. This preserves $k$ and $M$. The Gram $G$ of the
remaining nine columns has off-diagonal entries $1\bmod4$, and
$\det G$ must be a perfect square, since those columns form a square
integer matrix. If $K-d_i\le3$, starting with $8I+J$ (all-ones
matrix $J$), the only possible changes are at most three pairs
changed to $-3$, or one pair changed to $+5$. Here is the full
determinant calculation up to relabelling. The three-edge possibilities
follow by taking connected components, with a connected three-edge
graph a path, star or triangle.

| Changed pairs | Determinant |
|---|---:|
| None | 285212672 |
| Single $-3$ | 239075328 |
| Two disjoint $-3$ | 198180864 |
| Two-edge path | 201326592 |
| Three disjoint $-3$ | 162791424 |
| Two-edge path and separate edge | 163577856 |
| Three-edge path | 173015040 |
| Star with three edges | 171966464 |
| Triangle | 113246208 |
| Single $+5$ | 205520896 |

Only the last entry is square. Thus $K-d_i\ge3$. At equality the two
exceptional columns, say 1 and 2, differ in precisely two positions.
Let $h$ be the vector of the omitted column's inner products against
the nine retained columns. Then $|h_1-h_2|\le4$ and
$\|h\|^2=9+8d_i$. Since $G$ is invertible, the nine columns span, so
$h^\top G^{-1}h=9$. But $G-J$ has eigenvalue 4 on the difference of
coordinates 1 and 2, eigenvalue 12 on their sum and eigenvalue 8
elsewhere. It follows that
$$
9\le h^\top (G-J)^{-1}h
\le\frac{9+8d_i}{8}+\frac{(h_1-h_2)^2}{16}.
$$
This forces $d_i\ge7$, proving $K\ge10$ in the equality case.

## The weighted second moment

Set $\delta_i=1-9q_i$. These nonnegative shortfalls sum to one.
Expanding $\operatorname{tr}(M^2)=1+80\sum q_i^2+16\sum_{i<j}k_{ij}q_iq_j$
and using $\operatorname{tr}M=9$ gives
$$
\frac{81}{16}\operatorname{tr}((M-I)^2)
=5\sum_i\delta_i^2-\frac12
 +\sum_{i<j}k_{ij}(1-\delta_i)(1-\delta_j). \tag{2}
$$

If $K>10$, decrease the integral weights $k_{ij}$ one unit at a time
until their sum is 10, keeping $K-d_i\ge3$ throughout. This only
decreases the right side of (2). At each step at most two vertices
have $d_i=K-3$, since $\sum_i d_i=2K$. If there are two, their
mutual weight is at least $K-6>0$ by adding their degrees. Choose
a positive pair containing all such vertices. Its decrement preserves
the condition, proving the reduction. Use $K,d_i,k_{ij}$ for the
resulting weights, and $D$ for the following degree bound.
$$
(K,D)\in\{(8,4),(9,5),(10,7)\},\qquad d_i\le D.
$$

Put $m=\sum_i d_i\delta_i\le D$. Cauchy gives
$\sum_i\delta_i^2\ge m^2/(2KD)$ since $\sum d_i^2\le2KD$. Also
$\sum_{i<j}k_{ij}(\delta_i+\delta_j)^2\ge m^2/K$.
Consequently the right side of (2) is bounded below by
$$
\begin{aligned}
&K-\tfrac12-m+
 \tfrac12\sum_i(10-d_i)\delta_i^2+
 \tfrac12\sum_{i<j}k_{ij}(\delta_i+\delta_j)^2\\
&\qquad\ge K-\tfrac12-m+\frac{10+D}{4KD}m^2 .
\end{aligned}
$$
This quadratic is decreasing up to $D$. Its values at $D$ in the three
cases are $21/4,67/12,219/40$. The smallest yields
$\operatorname{tr}((M-I)^2)\ge28/27$.

## The nuclear norm

Let $a=47/50$, $b=7/5$. If the largest singular value of $S\sqrt Q$
is $t\ge b$, the nuclear norm is at most
$t+\sqrt{8(9-t^2)}$ by Cauchy. This decreases on $1\le t\le3$,
and at $b$ it is strictly below $1781/200$.

Otherwise all nine eigenvalues $u$ of $M$ lie in $[0,b^2]$. Use
$$
\sqrt u
=a+\frac{u-a^2}{2a}-\frac{(u-a^2)^2}{2a(a+\sqrt u)^2}
\le a+\frac{u-a^2}{2a}-\frac{(u-a^2)^2}{2a(a+b)^2}.
$$
Summing gives at most
$$
9a+\frac{9(1-a^2)}{2a}
-\frac{28/27+9(1-a^2)^2}{2a(a+b)^2}
=\frac{773428363}{86856705}<\frac{1781}{200}.
$$
This proves (1).

Run **python3 -B -S tt_high_floor.py** for the [exact checks](tt_high_floor.py)
of the ten determinants and all numerical comparisons. This argument
requires no support search, numerical optimization, maximality or
minimality assumption.
