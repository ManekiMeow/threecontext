# A contact of degree seven between two light events

**Theorem.** Take any two tens $A,B$ of a positive three-context GHZ
realization in any dimension over either field. The third context
has arbitrary size. Let $x\in A$, $y\in B$ have probabilities at
most $1/25$ each, and suppose $y$ sees exactly seven events in $A$,
one of them $x$. Then
$$
\boxed{9p_x>\frac{282}{1000}+\frac94\operatorname{Re}(f_x^*f_y).}
$$
Here $f_i$ are the state-weighted vectors, so this is a linear cut.
It applies in any triangle-free extension, even if the marked contact
itself has zero overlap. In particular a nonnegative product forces
$p_x>47/1500$. The signed term is necessary in the argument.

## Shifting the marked column

Use the [reflection argument](TT_LEAF_REVERSE.md), now **without**
a singleton assumption. Set $\xi=9p_x$, $t=9p_y$,
$h=9\operatorname{Re}(f_x^*f_y)$. Both $\xi,t$ are in
$[9/35,9/25]$ by [the nine-row floor](AUDIT_HIGH_FLOOR.md).
Use the nine rows $I=A-\{x\}$, split into the six $S$ seeing $y$
and the three $R$ missing it. Write $D=B-\{y\}$.
Phase unit events $g_i$ by $f_i=\sqrt{p_i}g_i$. For the projection
$P$ onto the third span let
$$
F_{ij}=\operatorname{Re}(g_i^*(2P-I_{\rm op})g_j),\quad
\sigma_{ij}=1-2\mathbf1_{i\sim j},\quad
u_i=3\sqrt{p_i}\quad(i\in I,j\in B).
$$
The reflection compression $F$ is a contraction. On contacts the
projected product vanishes, and on noncontacts the direct product
vanishes. Thus by summing against the state,
$$
\sum_j\sigma_{ij}\sqrt{p_j}F_{ij}=u_i,\qquad
\sqrt t\sum_{i\in S}u_i F_{iy}=h-t,\qquad
\sqrt t\sum_{i\in R}u_i F_{iy}=2t .
$$

Choose row signs $\theta_i$ giving even negative counts in the rows
of $Y_{ij}=\theta_i\sigma_{ij}$ for $j\in D$. Put
$Q=\operatorname{diag}(p_j:j\in D)$ and
$$
v_i=\theta_i(\sigma_{iy}/3+k_i u_i),\quad
k_i=\begin{cases}3/20&i\in S,\\1/5&i\in R,\end{cases}
\quad Z=[Y\sqrt Q,\sqrt t\,v],\qquad M=YQY^\top .
$$
With $y$ last, the Frobenius pairing of $\operatorname{diag}(\theta)F$
with $Z$ is $H+3h/20+t/4$ where $H=\sum_{i\in I}u_i$.
For any real positive definite $L$, Cauchy and contraction give
$$
2(H+3h/20+t/4)\le
\operatorname{tr}L^{-1}+\operatorname{tr}(LM)+t v^\top L v. \tag{1}
$$

The caps and $\sum_{i\in I} u_i^2=9-\xi$ give
$$
H\ge8+\sqrt{1-\xi}\ge9.016-0.60\xi
$$
by concentrating the deficit in one entry and then checking the
endpoints by concavity. Thus $\sum(1-u_i)\le1/5$. Convexity of
$\|v\|^2$ in these deficits gives its maximum over their simplex
at zero or when one is $1/5$. The largest increase is on $S$, so
$$
\|v\|^2\le U=6(11/60)^2+3(8/15)^2+
(11/60+3/100)^2-(11/60)^2=1.0669 .
$$
We will obtain $H+3h/20<8.846$, giving
$\xi>17/60+h/4$ and hence the claim.

## Variance at least four

Write $G=YY^\top$, $G'=Y^\top Y$ and
$$
K=\sum_{i<j}(G_{ij}^2-1)/8
 =\sum_{i<j}((G'_{ij})^2-1)/8.
$$
Both sides count squared entries off the diagonal, with only
nonnegative integer contributions. Suppose $K\ge4$. For
$w=.806$, choose $L$ with eigenvalues $1/\max(w,\sqrt\lambda)$
in an eigenbasis of $M$. The right side of (1) is then at most
$2\sum f_w(\lambda)+tU/w$ where
$$
f_w(z)=\begin{cases}(z+w^2)/(2w)&z\le w^2,\\
\sqrt z&z\ge w^2.\end{cases}
$$
Write $d_j=1-9p_j$ for $j\in D$, so $\sum d_j=t$.
Expanding the trace gives $\operatorname{tr}M=9-t$ and
$$
81\operatorname{tr}M^2=(9-t)^2+80(9-2t)+16W,\quad
W=5\sum_j d_j^2+\sum_{i<j}\frac{(G'_{ij})^2-1}{8}(1-d_i)(1-d_j).
$$
Take the pair minimizing $(1-d_i)(1-d_j)$ and write $s=d_i+d_j$.
Then $W\ge5(d_i^2+d_j^2)+4(1-d_i)(1-d_j)\ge
4(1-s)+7s^2/2\ge4(1-t)+7t^2/2$. Denote the resulting lower
bound on $\operatorname{tr}M^2$ by $m_2(t)$.

Set $a=.958$, $b=1.448$. If any eigenvalue is at least $b^2$,
concavity of $f_w$ bounds the sum by
$b+\sqrt{8(9-t-b^2)}$, by reducing that eigenvalue to $b^2$ and
equalizing the others, whose resulting mean exceeds $w^2$.
Otherwise for $0\le z\le b^2$ use
$$
f_w(z)\le a+(z-a^2)/(2a)-(z-a^2)^2/(2a(a+b)^2).
$$
For $z\ge w^2$ replacing $b$ by $\sqrt z$ gives equality.
Below $w^2$ use concavity of the difference and
$w<a-a^3/(a+b)^2$ at zero. Thus in this case the sum is at most
$$
9a+\frac{9-t-9a^2}{2a}
-\frac{m_2(t)-2a^2(9-t)+9a^4}{2a(a+b)^2}.
$$
Each bound is strictly below $8.846+(1/4-U/(2w))t$ on the
given interval. The [checker](marked_seven.py) verifies the two
quadratics exactly after checking signs before squaring.

## The exceptional Gram

Suppose $K\le3$. Even row parity allows just $1,-3,5$ off the
diagonal of $G$. One $5$ uses all three units. Otherwise the pairs
with $-3$ form a simple graph with at most three edges. The determinant
of $G$ is square. The values of $\det G/2^{16}$ below leave only
the single $5$.

| Pairs with value $-3$ | Quotient |
|---|---:|
| Empty, one edge | 4352, 3648 |
| Two disjoint, two adjacent | 3024, 3072 |
| Triangle, matching of three | 1728, 2484 |
| Two adjacent plus isolated edge, path of three, star | 2496, 2640, 2624 |
| Single $5$ instead | 3136 |

Order the exceptional pair first. Use the matrix
$$
1000L=\begin{pmatrix}
1370 I_2-270J_2&-30J_{2,7}\\
-30J_{7,2}&1050 I_7-28J_7
\end{pmatrix},
$$
where $J$ denotes all ones. It is positive definite. The subtracted
block matrix is positive semidefinite, so
$v^\top L v\le1.05U+.32\cdot2(8/15)^2$.
For each column $z$ of $Y$, $z^\top G^{-1}z=1$. Let $d,e$ be the
sums on the two parts, choosing the overall sign so $d\ge0$.
On vectors constant on each part, in the normalized indicator basis,
$G$ has matrix $\bigl(\begin{smallmatrix}14&\sqrt{14}\\
\sqrt{14}&15\end{smallmatrix}\bigr)$. On differences within the
parts the eigenvalues are four and eight. Thus
$$
1=\frac{2-d^2/2}{4}+\frac{7-e^2/7}{8}
+\frac{15d^2/2-2de+2e^2}{196}.
$$
The only possibilities are $(0,\pm7),(2,1)$. Substitution gives
$z^\top L z/9\ge1453/1500$. It follows that
$\operatorname{tr}(LM)\le\operatorname{tr}(LG)/9-1453t/1500$.
With these bounds the right side of (1) is strictly below
$2(8.846+t/4)$ at both endpoints, hence throughout.

Run `python3 -B -S marked_seven.py` for the
[integer and rational checks](marked_seven.py). All decimals are exact.
