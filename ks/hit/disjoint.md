# Six blockers in dimension ten cannot split into two disjoint unions

**Proposition.** Suppose six contained bases are a shortest list with
no transversal hitting them all, in a union of four disjoint bases in
dimension $d\le10$. If the first three rows have a common ray, and the
last three have a common ray, then **the two unions intersect**.

This part is analytic. Together with [the complementary pair
theorem](complement/triple10.md), it forces a crossing between the two
triples even when chosen to have nonorthogonal common rays.
The argument uses the ordinary trace on complex ray spaces.

## Consequences of two disjoint unions

Call the two triples of rows $A,B$. Suppose their unions are disjoint.
Use letters also for projections onto the indicated orthogonal sets.
Within $A$ write $T_A$ for the triple intersection, $D_i$ for the
rays in the two rows other than $i$ and absent from row $i$, and $S_i$
for the rays used only in row $i$. As in [the dimension-nine
proof](../nine.md), we have the orthogonal decomposition
$$
 I=T_A+E_A+D_1+D_2+D_3,\qquad S_i=E_A+D_i .
$$
Here $E_A$ has rank $e_A\ge1$ by the shortest-list replacement lemma.
Write $t_A$ for the rank of $T_A$, and use analogous notation for $B$.

The projector sum of the distinct vertices in $A$ is $2I-T_A+E_A$.
Hence the vertices outside both unions have sum
$T_A+T_B-E_A-E_B\succeq0$. On a unit vector of $E_A$ the contribution
from $T_A$ vanishes, forcing $E_A\preceq T_B$ and $E_A\perp E_B$.
Likewise $E_B\preceq T_A$.

No ray of the four covers lies in $E_A$. Such a ray would be in
the span of each $S_i$ and of $T_B$. These four disjoint orthogonal
sets account for all four units of squared overlap with the covers,
so every transversal through the ray would hit all four sets, hence
all six rows. A transversal through it exists by the elementary
[root argument](README.md#existence-of-a-transversal-through-the-root).
Consequently all three $D_i$ are nonempty, since otherwise $S_i=E_A$.
On both sides we have
$$
 e_A+t_A\le d-3,\qquad e_A<t_B,
$$
the strict inequality following because $T_B$ contains actual rays.

## A trace in the common subspace

Choose sides with $e=e_A\le e_B$. If $e\ge2$ then $e\le3$,
since $e<t_B\le7-e_B$. Choose a unit ray $y$ of $T_B$ maximizing
$q=\|E_A y\|^2$. The inclusion $E_A\preceq T_B$ gives
$q\ge e/t_B$, in particular $q>0$.
Let $R_i$ project onto the members of $S_i$ in contact with $y$.
Then $R_i y=S_i y$. No mutual contact triangle can occur among
these three sets, since it would complete $y$ to a transversal
hitting all six rows. Thus
$$
 0=\operatorname{tr}(R_1R_2R_3)=\operatorname{tr}(C_1C_2C_3),
 \qquad C_i=E_A R_i E_A\big|_{\operatorname{ran} E_A}.            \tag{1}
$$
Indeed, the cross inner products of rays from different $S_i$ are
unchanged when projected onto $E_A$, since the three residual
subspaces $D_i$ are mutually orthogonal.

Let $w=E_A y/\sqrt q$, $W=P_w$, and write
$x_i=\|D_i y\|^2/q$. On the $e$-dimensional space,
$$
 I\succeq C_i\succeq a_i W,\qquad a_i=\frac1{1+x_i}.
$$
For the second inequality, project onto the line of $R_i y$,
which has squared norm $q(1+x_i)$, and compress to $E_A$.
If $e=1$ the three positive numbers contradict (1). Otherwise
$t_B\le5$, so $q\ge2/5$ and
$$
 x_1+x_2+x_3\le(1-q)/q\le3/2.                              \tag{2}
$$

## A three-factor inequality

Put $Y_i=C_i-a_i W$ and $b_i=1-a_i$. We have
$0\preceq Y_i\preceq I-a_iW$. Hence
$$
 \|(I-W)Y_iw\|\le\sqrt{b_i}/2 .
$$
Indeed write $Y_i=(I-a_iW)^{1/2}Z_i(I-a_iW)^{1/2}$ with
$0\preceq Z_i\preceq I$, using the inverse on the support. The
squared off-diagonal norm of $Z_iw$ is at most $t-t^2\le1/4$
where $t=\langle w,Z_iw\rangle$. Consequently
$$
 \operatorname{Re}\operatorname{tr}(W Y_j Y_k)
 \ge-\sqrt{b_j b_k}/4\ge-(b_j+b_k)/8 .
$$

For any three positive contractions in dimension at most three,
$\operatorname{Re}\operatorname{tr}(Y_1Y_2Y_3)\ge-1/8$.
By writing each contraction as a convex combination of projections
it suffices to check projections $P,Q,R$. The operator
$H=(PQ+QP)/2=((P+Q)^2-(P+Q))/2$ has eigenvalues at least $-1/8$.
Its quadratic form is nonnegative on both the range and the kernel
of $P$. The number of negative eigenvalues is therefore at most
$\min(\operatorname{rank}P,e-\operatorname{rank}P)\le1$.
This gives the claim by tracing $H$ against $R$.

Expand the last trace of (1). Terms with two $W$'s are nonnegative.
Writing $p=a_1a_2a_3$ and $b=b_1b_2b_3$ gives
$$
 \operatorname{Re}\operatorname{tr}(C_1C_2C_3)
 \ge p-\tfrac18\sum_{i\ne j} a_i b_j-\tfrac18
 =\tfrac14(5p+b)-\tfrac38 .
$$
This is strictly positive. To check $5p+b>3/2$, multiply by
$2\prod_i(1+x_i)$. Equivalently we need
$$
 3\sum_i x_i+3\sum_{i<j}x_i x_j+x_1x_2x_3<7.
$$
By (2) the left side is at most $9/2+9/4+1/8=55/8$.
This contradicts (1). $\square$
