# No two consecutive singleton steps out of a ten

**Theorem.** In any positive three-context GHZ realization with
$|A|=10$, suppose $x\in A$ sees only $c\in C$. Then $c$ sees at
least two events in $B$. The sizes of $B,C$, the probabilities,
dimension and field are unrestricted. This holds in any triangle-free
extension. It strengthens [Proposition 3.116b](../../exclusions/20-single-neighbour.md)
and gives a direct proof without individual probability estimates.

Write $f_i$ for the state-weighted vectors, summing to the unit state
$\psi$ in each context. Use real parts of Hermitian products. Suppose
$c$ sees only $w\in B$. Let $X=p_x$, $Y=p_c$, $W=p_w$. We have
$$
(f_x,f_c)=X,\qquad(f_c,f_w)=Y,\qquad (f_x,f_w)=0.
$$
The first two products are real by the state equations. In particular
$Y>X$ by Cauchy, since equality would imply $f_x=f_c$.

For $i\in A$ put
$$
V_i=2(P_B+P_C)f_i-f_i
$$
using the full context projections. Its squared norm is $p_i$ since
$P_B f_i\perp P_C f_i$ by triangle freedom. The $V_i$ sum to
$3\psi$ and $(V_i,\psi)=3p_i$. Also $(V_i,f_j)=(f_i,f_j)$ at every
contact from $i$ to $j$.

Let $L$ be the set of $k$ neighbors of $w$ in $A$, which is nonempty
and excludes $x$. Put
$$
U=3\psi-V_x,\qquad D=9\sum_{i\in L}V_i-kU .
$$
On the nine rows outside $x$, the coefficients
$9\mathbf1_{i\in L}-k$ sum to zero and their squared sum is
$9k(9-k)$. As $\|U\|^2=9-17X$, Cauchy gives
$$
\|D\|^2\le9k(9-k)\sum_{i\ne x}\|V_i-U/9\|^2
=8k(9-k)X.
$$

We have $P_C f_x=(X/Y)f_c$ and $P_B f_c=(Y/W)f_w$. Thus
$(V_x,f_w)=2X$ and $(V_x,f_c)=X$.
Summing $(V_i,f_w)$ over $L$ gives $W$ by the state equation.
Every $i\in L$ misses $c$, so
$(V_i,f_c)=2(Y/W)(f_i,f_w)$, summing to $2Y$. Hence
$$
(D,f_w)=(9-3k)W+2kX,\qquad (D,f_c)=(18-3k)Y+kX.
$$
Expanding one square now gives
$$
0\le \|D-4k f_c-(18-6k)f_w\|^2
=\|D\|^2-8k(9-k)X-8k^2(Y-X)<0,
$$
a contradiction.

## Degree consequence

Every event of a ten misses at least two events of either other
context. Otherwise all of its neighbors in the third context see
only the unique missed event. Merge those neighbors into one by
summing their orthogonal state-weighted vectors and taking the union
of their lists in the ten. This preserves triangle freedom because
all the merged events had the same singleton list. The resulting
two consecutive singleton steps contradict the theorem.

In particular at $(10,10,11)$ the mutual degrees of the tens are at
most eight, and the degrees from either ten into the eleven are
at most nine.
