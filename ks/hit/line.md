# A residual line permits a transversal through eight rows

Consider $k$ rows with $3\le k\le8$ in a union of four disjoint bases in dimension $d$.
Assume no transversal in pairwise contact hits all $k$ rows. Partition
the labels into a triple $A$ and the remaining $k-3$ labels $B$. We use the notation of the
[common-subspace argument](disjoint.md). In particular
$$
 I=T_A+E_A+\sum_{i\in A}D_i,\qquad S_i=E_A+D_i.
$$
Here $D_i$ consists of vertices with precisely the two labels
$A\setminus\{i\}$ within $A$, and $S_i$ of those with just $i$
within $A$. Memberships within $B$ are unrestricted in both definitions.
Write $U_A$ for the sum of the vertex projections outside the union of
$A$. Subtracting the three row resolutions from the four cover resolutions
and correcting for repeated vertices gives
$$
 U_A=2I+T_A-E_A.
$$

## A residual line is impossible in every dimension

**Proposition.** The rank $e_A$ of $E_A$ cannot be one. In particular
for a shortest obstruction, every triple has $e_A\ge2$ by the
[shortest-list replacement lemma](../nine.md).

Suppose $E_A$ is the projection onto a unit vector $u$. Call a vertex
active if it sees $u$. Any two active vertices from different $S_i$
are in contact, since their inner product comes entirely from their
projections onto the line of $u$. Thus the sets of $B$ labels on
active vertices of the three $S_i$ are disjoint across the three
groups. Write $b(v)$ for the number of $B$ labels of a vertex $v$.

Draw a vertex $y$ outside the union of $A$ with probability
$|\langle y,u\rangle|^2$. The probabilities sum to one since
$U_Au=u$. For each $i\in A$ there is an active vertex of $S_i$ in
contact with $y$, by expanding $u=S_i u$. Choose one with maximum
$b$ value $m_i(y)$. The three choices together with $y$ form a
transversal in pairwise contact. Their $B$ labels cannot repeat.
Consequently
$$
 b(y)+\sum_i m_i(y)\le k-4.                                      \tag{1}
$$

For each $i$, take the integer thresholds $l$ from one to the largest
$b$ value on the active vertices in $S_i$. There are at most $k-3$
thresholds in total by disjointness of the $B$ label sets. For each
threshold let $X$ project onto the active vertices in $S_i$ with
$b\ge l$, and put $q=\|Xu\|^2$. Expanding
$q=\langle Xu,U_Au\rangle$ involves only $y$ with $m_i(y)\ge l$,
since a nonzero term requires contact with some member of $X$.
Cauchy–Schwarz gives
$$
 q^2\le \langle Xu,U_A Xu\rangle\,\Pr[m_i(y)\ge l]
       =(2q-q^2)\Pr[m_i(y)\ge l].
$$
Here $Xu\perp T_A$ and $\|E_A Xu\|^2=q^2$.

Let $Q$ sum the $q$ values over all thresholds. The resolutions of
the rows in $B$ give $\mathbb E b(y)=k-3-Q$: each active vertex
inside the union of $A$ occurs in one of the $S_i$, and its squared
overlap with $u$ was counted once per $B$ label in $Q$.
Taking expectations in (1) now gives
$$
 1\le Q-\sum_{i,l}\Pr[m_i(y)\ge l]
 \le\sum_q\left(q-\frac q{2-q}\right)
 \le5(3-2\sqrt2)<1 ,
$$
since $q-q/(2-q)$ has its maximum on $[0,1]$ at $2-\sqrt2$.
This is the desired contradiction. $\square$
