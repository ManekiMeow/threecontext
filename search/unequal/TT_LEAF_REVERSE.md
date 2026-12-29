# A singleton between tens has reverse degree at most four at 31

**Theorem.** In any positive $(10,10,11)$ three-context GHZ realization,
let $x$ of one ten see only $b$ of the other ten. Then $b$ sees **at
most four** events of the first ten. The field can be real or complex,
and the dimension is unrestricted. The theorem holds in the actual
support and in every triangle-free extension retaining the singleton.

The key is a bound involving only the two tens. Each has probabilities
$p_i$, and we put $\xi=9p_x$, $t=9p_b$.

**Reflection bound for arbitrary third size.** At reverse degree five
it is impossible to have both
$$
\xi\le 0.27,\qquad t+4\xi\le 1.675. \tag{1}
$$
This part uses no bound on the number of events in the third context.
All decimals in the proof denote exact rationals.

## Reduction to (1) at 31

By the [previous singleton test](TT_LEAF.md), only reverse degree five
remains, and in this case $\xi<0.27$ and $b$ sees exactly three events
of the eleven. Thus we can reuse its $h=8$ test with two changes.

* Replace the contrary assumption $\xi\ge0.27$ by $\xi\le0.27$,
  and use $\xi\ge0.2431$ by [the strict reflection floor](TT_HIGH_STRICT.md).
* Impose $t+4\xi\ge1.675$. In the notation of the checker the diagonal
  entries of the fixed Gram at $x,b$ are $\xi,t$ multiplied by
  a common integer scale.

The [additional certificate](tt_leaf_reverse.json.gz) gives the strict
contradiction $c+180\sum_j|r_j|<0$ by the same verification as before.
This establishes (1), so it remains to prove the reflection bound.

## A shifted column

Return to an arbitrary third size. Use $I$ for the nine rows besides $x$,
$S\subset I$ for the four seeing $b$, $R=I\setminus S$ for the other five,
and $D$ for the nine columns besides $b$. We have
$$
0<t<T=0.704,\qquad \xi\le X(t)=\min(0.27,(1.675-t)/4)
$$
by (1) and the strict floor $\xi>0.2431$.

Phase the unit events $g_i$ towards the unit state, writing
$\psi=\sum_i\sqrt{p_i}g_i$ in each context. Write $P$ for the third
context projection. Form the nine by ten real matrix
$$
F_{ij}=\operatorname{Re}(g_i^*(2P-I_{\rm op})g_j)
$$
for $i\in I$ and all ten columns $j$. It is a contraction by unitarity
of the reflection, orthonormality on each side and restriction to real
inputs. Use signs $\sigma_{ij}=-1$ on contacts and $+1$ elsewhere.
On contacts the projected product vanishes. On noncontacts the direct
product vanishes. Thus
$$
\sum_j\sigma_{ij}\sqrt{p_j}F_{ij}=3\sqrt{p_i}=:u_i.
$$
This follows by summing the products with $2P+I_{\rm op}$ against
the state. Also, the direct product at $(x,b)$ equals
$\sqrt{p_x/p_b}$ since $x$ sees only $b$. The direct overlaps of
$b$ are confined to $\{x\}\cup S$, whereas the products via $P$
are confined to $R$. Summing each against the state gives
$$
\sqrt t\sum_{i\in S}u_i F_{ib}=\xi-t,\qquad
\sqrt t\sum_{i\in R}u_i F_{ib}=2t. \tag{2}
$$

Choose row signs $\theta_i$ so that
$Y_{ij}=\theta_i\sigma_{ij}$ for $j\in D$ has an even number of minus
signs in each row. Write $\Theta=\operatorname{diag}(\theta)$,
$Q=\operatorname{diag}(p_j:j\in D)$. Take $k_i=1/5$ on $S$,
$k_i=-1/40$ on $R$, and set
$$
h_i=\theta_i(\sigma_{ib}/3+k_i u_i),\qquad
Z=[Y\sqrt Q,\sqrt t\,h],\qquad M=YQY^\top .
$$
With $b$ last, (2) gives the Frobenius pairing
$$
\langle \Theta F,Z\rangle=\sum_{i\in I}u_i+\xi/5-t/4.
$$
Here $0\le u_i\le1$ and $\sum u_i^2=9-\xi$. By concavity of
the square root the sum of the $u_i$ is at least $8+\sqrt{1-\xi}$,
attained by concentrating the deficit. In particular
$$
\sum_i(1-u_i)\le0.54\xi\le \eta=0.1458.
$$
For any positive definite real symmetric $L$ we conclude
$$
2B(t):=2(9-0.34 X(t)-t/4)
\ \le\ \operatorname{tr}L^{-1}+\operatorname{tr}(LM)+t h^\top Lh. \tag{3}
$$
Indeed expand $\|L^{1/2}Z-L^{-1/2}\Theta F\|_F^2\ge0$ and use
$\Theta FF^\top\Theta\preceq I_{\rm op}$.

An upper bound for $h^\top Lh$ need only consider a simplex in the
nine variables $1-u_i$, of total at most $\eta$. By convexity one
can take all variables zero or a single variable equal to $\eta$.
In particular, writing $H_S=-2/15$, $H_R=37/120$,
$$
\|h\|^2\le U=4H_S^2+5H_R^2+
\max_{g=S,R}\big((H_g-k_g\eta)^2-H_g^2\big).
$$
Here $k_S=1/5,k_R=-1/40$ and both changes are positive.

## Large variance

Let $G=YY^\top$, $G'=Y^\top Y$, and set
$$
K=\sum_{i<j}\frac{G_{ij}^2-1}{8}=\sum_{i<j}\frac{(G'_{ij})^2-1}{8}.
$$
The equality holds since the sums of squared entries agree and all
diagonals are nine. Every summand is a nonnegative integer.
Assume $K\ge8$.

Set $w=0.79$. Choose $L$ diagonal in an eigenbasis of $M$ with
eigenvalues $1/\max(w,\sqrt\lambda)$ at eigenvalues $\lambda$ of $M$.
Then (3) implies
$$
B(t)-tU/(2w)\ \le\ \sum_{i=1}^9 f_w(\lambda_i),\qquad
f_w(z)=\begin{cases}(z+w^2)/(2w)&0\le z\le w^2,\\
\sqrt z& z\ge w^2.\end{cases} \tag{4}
$$
The trace of $M$ is $9-t$. To bound its second moment let
$\delta_j=1-9p_j$ on $D$, so $\delta_j\ge0$ and $\sum\delta_j=t$.
Put $k_{ij}'=((G'_{ij})^2-1)/8$. Expanding gives
$$
81\operatorname{tr}M^2=(9-t)^2+80(9-2t)+16W,\qquad
W=5\sum_j\delta_j^2+\sum_{i<j}k_{ij}'(1-\delta_i)(1-\delta_j).
$$
Take a pair with least product and denote its deficits by $x,y$,
$s=x+y$. We obtain
$$
W\ge5(x^2+y^2)+8(1-x)(1-y)\ge8(1-s)+4.5s^2\ge8(1-t)+4.5t^2
$$
since $s\le t\le T<8/9$. Write $m_2(t)$ for the resulting lower
bound on $\operatorname{tr}M^2$.

Put $a=0.933$, $b_0=1.46$. If any eigenvalue is at least $b_0^2$,
concavity of $f_w$ bounds the right side of (4) by
$b_0+\sqrt{8(9-t-b_0^2)}$. Indeed one may move the largest eigenvalue
down to $b_0^2$ and equalize the other eight, whose resulting common
value exceeds $w^2$. Otherwise use
$$
f_w(z)\le a+\frac{z-a^2}{2a}
-\frac{(z-a^2)^2}{2a(a+b_0)^2},\qquad 0\le z\le b_0^2.
$$
For $z\ge w^2$ replace $b_0$ by $\sqrt z$ to obtain equality. On the
remaining interval the right side is concave, the left side affine,
and the endpoint zero works since $w<a-a^3/(a+b_0)^2$.
Thus another upper bound in this second case is
$$
9a+\frac{9-t-9a^2}{2a}
-\frac{m_2(t)-2a^2(9-t)+9a^4}{2a(a+b_0)^2}.
$$
Both respective upper bounds fall strictly below the left side of
(4) throughout $0\le t\le T$. The checker verifies these scalar
comparisons as quadratics on the two intervals cut at $0.595$,
squaring the first comparison after checking signs.

## Small variance

For $K\le7$ the parity normalization gives
$G_{ij}\in\{1,-3,5,-7\}$ off the diagonal, of weights $0,1,3,6$.
The value nine would already cost ten. Use the small Gram generation
of [the minor argument](TT_HIGH_MINOR.md). Starting with diagonal
nine and off-diagonal ones, add one positive weight at a time,
allowing two new indices at each step. Relabel indices to discard
duplicates. This covers every Gram up to simultaneous permutation,
since any positive weight can be removed to reach the previous step.

Discard indefinite matrices. In full rank the determinant must be
square, and each column $v$ of $Y$ satisfies $v^\top G^{-1}v=1$.
In lower rank require only $v\in\operatorname{range}(G)$. Test these
conditions on sign vectors up to overall sign. Fewer possible columns
than the rank excludes the Gram. The counts are

| $K$ | Grams | Retained | Requiring signs in the bound on $h$ |
| ---: | ---: | ---: | ---: |
| 0–2 | 4 | 0 | 0 |
| 3 | 6 | 1 | 1 |
| 4 | 13 | 4 | 2 |
| 5 | 32 | 4 | 0 |
| 6 | 87 | 21 | 0 |
| 7 | 222 | 44 | 0 |

For each retained Gram, the data give a symmetric $L$ in millionths.
Check positive definiteness and compute
$$
d=\min_{v\text{ retained}}v^\top Lv,\qquad
\operatorname{tr}(LM)\le(\operatorname{tr}(LG)-td)/9
$$
by the column deficit sum. For 71 Grams the data also give
$\omega>0$ in ten-thousandths. Check $L\prec I_{\rm op}/\omega$
and take $V=U/\omega$ as an upper bound on $h^\top Lh$.
For the three exceptional Grams take the exact maximum $V$ over
the simplex vertices above, all choices of the four positions $S$
and all row signs up to overall sign. No relation between these
signs and the matrix $Y$ is required.

In each case
$$
\operatorname{tr}L^{-1}+(\operatorname{tr}(LG)-td)/9+tV<2B(t)
$$
at $0,0.595,T$, hence everywhere by piecewise affinity. This
contradicts (3) and finishes the proof.

Run **python3 -B -S tt_leaf_reverse.py** in this directory. The
[checker](tt_leaf_reverse.py) uses the standard library, the pinned
pair model imported by [tt_leaf.py](tt_leaf.py) and the small Gram
routines in [tt_high_minor.py](tt_high_minor.py). Its arithmetic
uses only integers and rational numbers.
