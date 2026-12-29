# Reconstructing the nine rows behind the probability floor

**Claim.** Select any nine events $I$ in one positive context $A$ of a
three-context GHZ realization facing a ten $B$. For real or complex
vectors, in every dimension and for any third context,
$$
H=3\sum_{i\in I}\sqrt{p_i}<8.86188,
\qquad \sum_{i\in A\setminus I}p_i>\frac1{35}.
$$
This strengthens the omitted mass bound $2431/90000$ from
[the earlier proof](TT_HIGH_STRICT.md) to $1/35$.
It applies to a single event of a ten or the sum of any two events
of an eleven. In the latter case it gives no floor for either event alone.

This is an independent check of the finite part of [T1](../check31/reports/tens.md)
in [referee point 3](../check31/README.md). It retains the reflection,
variance and state identities and reconstructs actual sign columns
for each surviving Gram matrix.
It uses one rational function and fixed trial weights for the trace
bounds. Run **python3 -B -S audit_high_floor.py** for the [exact checks](audit_high_floor.py).
The default run reads no previous proof programs or files. Add
**--compare** to compare the pairs to the earlier catalogue.

## From the state to a weighted variance

Choose phases so that $\langle g_i,\psi\rangle=\sqrt{p_i}$ for the
unit events in $A$, and similarly with $q_j$ in $B$. Let $S$ be the
$9\times10$ matrix with $-1$ on contacts and $1$ elsewhere. A
triangle-free extension of the overlap graph is allowed. The
compression $F_{ij}=\langle g_i,(2P_C-I)g_j\rangle$ of the reflection
in the third span is a contraction. By the state sum and triangle
freedom,
$$
\sum_j F_{ij}\sqrt{q_j}=\sqrt{p_i},
\qquad \sum_j S_{ij}F_{ij}\sqrt{q_j}=3\sqrt{p_i}.
$$
Indeed, the reflection fixes the state. On contacts $P_C$ contributes
zero, while off contacts the overlap vanishes. We may take the real
part of $F$. Cauchy on each row gives $p_i\le1/9$ and by symmetry
$q_j\le1/9$. If the omitted mass $X\le1/9$, minimizing the concave
sum $H$ at fixed mass leaves eight entries $1/9$ and one $1/9-X$.
Thus $H\ge 8+\sqrt{1-9X}$, giving the second claim from the first.
For $X>1/9$ it is automatic.

Set $Q=\operatorname{diag}(q)$, $M=SQS^\top$. Pairing the contraction
with $S\sqrt Q$ gives $H\le\operatorname{tr}\sqrt M$. Flip columns of
$S$ to have an even number of minus signs, preserving $M$. The switched
column Gram has off-diagonal entries $1,-3,5,-7,9$. Assign them
weights $k_{ij}=(b_{ij}^2-1)/8$, respectively $0,1,3,6,10$. Write
$K=\sum_{i<j}k_{ij}$, $d_i=\sum_{j\ne i} k_{ij}$, $c=K-\max_i d_i$,
$x_j=1-9q_j\ge0$, $\sum x_j=1$, and $m=\sum d_j x_j$.
Expansion gives
$$
D=\frac{81}{16}\operatorname{tr}((M-I)^2)
=K-\tfrac12-m+5\sum x_j^2+\sum_{i<j}k_{ij}x_ix_j.
$$

If $D\ge8.05$ we are done. For a singular value $t\ge b=1.48$ of
$S\sqrt Q$, Cauchy gives $H\le t+\sqrt{8(9-t^2)}$, decreasing on this
interval and below the target at $b$. Otherwise apply
$$
\sqrt u\le a+\frac{u-a^2}{2a}-\frac{(u-a^2)^2}{2a(a+b)^2},
\qquad a=.923,
$$
to the nine eigenvalues of $M$. This follows by replacing $b$
by $\sqrt u$ for equality. Use $\sum u=9$ and
$\sum (u-a^2)^2=16D/81+9(1-a^2)^2$.

Now suppose $c\ge7$. For $12\le K\le15$ use
$d=K-7\ge\max d_i$. Also consider $K=11,c\ge8$ with $d=3$.
Rewriting the quadratic terms of $D$ gives
$$
\tfrac12\sum(10-d_i)x_i^2+\tfrac12\sum_{i<j}k_{ij}(x_i+x_j)^2
\ge \frac{10+d}{4Kd}m^2.
$$
This is Cauchy using $\sum d_i^2\le2Kd$ for the first term. The
resulting bound on $D$ decreases on $[0,d]$ and is at least $8.05$
at $d$. For arbitrary $K,u$, dropping the cross terms in $D$ and
completing squares gives
$$
D\ge u-\tfrac12-\tfrac1{20}\sum_i(u-K+d_i)_+^2 .
$$
For $K\ge16$ take $u=10$. The integers $t_i=(10-K+d_i)_+$ are
at most three and at most $2K/(K-9)<5$ of them are positive.
With at most three positive the sum of squares is at most 27.
With four positive, $\sum t_i\le40-2K\le8$, giving
$\sum t_i^2\le3\sum t_i\le24$. Either way $D\ge8.15$.
Thus for $c=7$ we need only $K\le11$, $\max d_i\le4$.
For $c\ge8$ we need only $K\le10$, giving $c=8$ and
$\max d_i\le2$ since $\max d_i\ge K/5$.

## Direct reconstruction

1. Set aside a column of maximum $d_i$. Its nine surviving columns
   have Gram $G$ with total weight $c\le8$, so only weights $0,1,3,6$
   occur. Generate all possible nine degrees by partitions of $2c$.
   Use nonincreasing degree order and fill the upper triangle row by
   row, meeting the prescribed degrees. Within a group of later
   columns tied in degree and in all earlier rows of weights, sort
   the next weights in nondecreasing order. Permuting these columns
   and the matching rows never changes an earlier choice. Additional
   relabelling before removing duplicates is only a permutation.
2. Flip **rows** to make the first column all $+1$. The number of
   flips is even, preserving even column parity. Sort the rows
   lexicographically. Build the first nine columns one sign at a
   time. Equal row prefixes must receive signs in sorted order.
   With $r$ rows left in a column, each required residual dot product
   against an earlier column has magnitude at most $r$. At zero rows
   left all products are exact. No rank or determinant test is needed.
3. For each such square try the $2^8$ possible final columns of even
   parity. Let $h$ give the nine dot products against the square.
   Where swapping two positions fixes $G$, sort the corresponding
   entries of $h$. This loses no realization since the square was
   reconstructed in **every** labelling compatible with $G$, up to
   row signs and row order. Require that the last column has maximum
   weighted degree and apply the preceding bounds on $K$ when
   $c\ge7$.

| $c$ | Bases $G$ tested | Sign squares | Pairs $(G,h)$ | Ordinary bound | Shifted pairs | Shifted sign matrices |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| 2 | 2 | 0 | 0 | 0 | 0 | 0 |
| 3 | 6 | 30 | 15 | 12 | 3 | 42 |
| 4 | 13 | 92 | 307 | 261 | 5 | 72 |
| 5 | 32 | 44 | 718 | 283 | 0 | 0 |
| 6 | 87 | 768 | 3753 | 475 | 0 | 0 |
| 7 | 174 | 259 | 112 | 42 | 0 | 0 |
| 8 | 11 | 6 | 0 | 0 | 0 | 0 |

Pairs outside the last two bounds are discharged by the square
completion with some integer $7\le u\le14$. The optional comparison
finds every reconstructed pair for $3\le c\le6$ in the earlier list
of [invertible deletions](tt_high_minor.py) with the extra-weight
restriction disabled. Its four lists of $15$, $320$, $718$ and $3800$ pairs include $0$, $13$, $0$ and $47$
additional pairs respectively. This is consistent with the earlier
necessary tests allowing some unrealizable pairs. The independent
reconstruction also covers singular deletions.

## Rational bounds

Write $T$ for a reconstructed $9\times10$ sign matrix, so physically
$S=\operatorname{diag}(\theta)T\operatorname{diag}(\epsilon)$.
Transform $F$ by the same sign switches to $F'$. For every $L\succ0$
and real $Z$,
$$
2\langle F',Z\rangle\le\operatorname{tr} L^{-1}
+\operatorname{tr}(Z^\top LZ)
$$
by expanding $\|L^{-1/2}F'-L^{1/2}Z\|_F^2\ge0$ and using
$F'F'^\top\preceq I$. For trial weights $w$ set
$$
M_0=T\operatorname{diag}(w)T^\top/\sum w_j,\quad
A=I+10M_0+5M_0^2,\quad B=5I+10M_0+M_0^2,\quad L=A^{-1}B.
$$
These are commuting symmetric matrices and $A,B,L$ are positive
definite. Their names are local to this calculation.

**Ordinary bound.** Take $Z=T\sqrt Q$, so the pairing is $H$.
The right side is affine in $q$, maximized at one of the ten vertices
with nine probabilities $1/9$ and one zero. It depends only on
$T^\top T$ since any two realizations with the same Gram differ by
a left orthogonal transformation. Thus check one per $(G,h)$.
Try $w_i=\max(8,80-a(d_i-b)_+)$ for
$(a,b)=(4,2),(9,2),(9,3)$, then the table
$(20,20,20,20,19,18,17,9,7)$ indexed by $\min(d_i,8)$ starting at
zero. All ordinary successes give $H<8.861813$.

**Shifted bound.** For the eight remaining pairs check **every**
reconstructed sign matrix with that pair. The positive rational
$\lambda$ in the following table is checked via
$\lambda A-B\succ0$, hence $L\prec\lambda I$. Use the first matching
line.

| Case | $w_i$ | $\lambda$ |
|---|---|---:|
| $c=3$ | $\max(8,80-4(d_i-2)_+)$ | $9/5$ |
| Four positions of degree 4 | 39 at degree 4, otherwise 50 | $121/100$ |
| Maximum degree 5 | 18 at degree 5, otherwise 20 | $3/2$ |
| Minimum degree 0 | 4 at degree 4, otherwise 5 | $3/2$ |
| Remaining pair | 4 at degree 4, otherwise 5 | $5/4$ |

Set $r_{ij}=T_{ij}-3\theta_i\epsilon_j$ and
$Z_{ij}=(T_{ij}-u_i r_{ij})\sqrt{q_j}$. For a concrete trial scalar
take
$$
u_i=\operatorname{round}_{10^{-5}}
\left(\frac{\sum_j w_j r_{ij}(LT)_{ij}}{b_i}\right),
\quad b_i=\begin{cases}
  (17/10)\sum_j w_j r_{ij}^2 &\text{second line of the table},\\
  22\sum_j w_j &\text{otherwise}.
\end{cases}
$$
Round to the nearest multiple, with ties towards $+\infty$.
The second state identity minus three times the first shows that
the pairing is unchanged. Expanding the quadratic term and majorizing
only its last square gives
$$
2H\le \operatorname{tr} L^{-1}
+\sum_{i,j}q_j\left(T_{ij}(LT)_{ij}
 -2u_i r_{ij}(LT)_{ij}+\lambda u_i^2 r_{ij}^2\right).
$$
Again use the ten vertices. Fix $\epsilon_1=1$ by simultaneous global
sign reversal, try all $2^9$ other column signs, and maximize separately
over the two choices of $\theta_i$ in each row. This gives
$H<8.861784$, finishing the proof. All comparisons are rational.
