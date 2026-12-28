# Degree and determinant restrictions at 46 contacts

**Theorem.** Suppose the contact matrix $H$ between two positive tens in a three-context GHZ realization has exactly 46 ones, including possible contacts added in a triangle-free extension. Then every mutual degree lies between three and seven. Across the two tens at most four events have degree three. Counting these events by $n_3$, one has the following determinant bounds.

| $n_3$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Lower bound on $\lvert\det(J-H)\rvert$ | 277 | 285 | 295 | 304 | 314 |

The third context has arbitrary size and weights. Both fields and all dimensions are allowed. The result restricts the endpoint of the [46-edge upper bound](TT_CENTERED.md) but does not exclude it.

## Coupling opposite probabilities

Continue with the centered determinant proof, including its notation and equations (1)–(4). The weighted mass satisfies $81M\ge46-8-8=30$. Use the enlarged rectangle $[.37,.50]\times[0,.17]$. The quantities $a,Q$ are still positive throughout, with $Q$ smallest at $(.37,.17)$. We now have $\sum k=92$ summed over the twenty roots.

Let $w_+=\max(0,w)$ and fix $t=.1074$. For each root put
$$
 U=(10-k)(p-t)_+-\big(1-z-(10-k)t\big)_+ .
$$
Then $\sum U\ge0$. Indeed the second term is
$$
 \left(\sum_{\rm missed}(p_j-t)\right)_+
 \ \le\ \sum_{\rm missed}(p_j-t)_+ .
$$
Each $j$ occurs on the right exactly $10-k_j$ times as the root runs over the opposite context. This charges a large total probability among the missed events against the number of times high-probability events can be missed.

Set $c(k)=.150$ for $k\le2$, $.032$ for $k=3$ and zero otherwise. The new form of (3) is
$$
 -\tfrac12\log(10p)+g p(z-m)^2
 \ge A(p-.1)+B p(z-m)+C(z-kp)+D(k-4.6)+\gamma+jU+c(k)
$$
with $g,j\ge0$. The coefficient $D$ is unrestricted since the contact count is fixed. In (4) replace $320$ in $\ell$ by $276$, equivalent to adding $\log(320/276)$ to $W$. As before the new $W$ is positive on each rectangle. Summing therefore gives
$$
 \boxed{|\det(J-H)|>276\,\exp\left(\sum c(k)\right).}
$$
This integer is at most 320 by the [order-eleven bound](ORDER_ELEVEN.md). Even the first six terms of the exponential series now exclude a single degree at most two and exclude five degrees of three. They also give the table.

## Exact verification

Run `python3 -B -S tt_centered46.py` for the [checker](tt_centered46.py) and [certificate](tt_centered46.json). The leaves now record $A,B,C,D,g,\gamma,j$ with the same denominator $10^7$. A null subtree would only be allowed if $V<0$ throughout. Optional `--generate` uses NumPy and SciPy.

The [previous verification](TT_CENTERED.md#exact-verification) applies with two changes in its single-root test.

1. For $(p-t)_+$ prove the inequality separately with $0$ and $p-t$ substituted, both times on the entire probability interval. For the latter, subtract $j(10-k)$ from $T(z)$ and add $j(10-k)t$ to the constant after moving the extra terms to the left.
2. In both tests include $-c(k)+j(1-(10-k)t-z)_+$ on the left. Split the $z$ interval at $1-(10-k)t$ if interior, so the added expression is affine and the second derivative estimate is unchanged.

This checks 44 coefficient sets on 2,278 intervals of neighbor mass across the degrees and branches.

## A binary matrix with two ones in a row

**Corollary.** At 46 contacts the mutual degrees all lie between three and seven. In fact every binary $10\times10$ matrix $X$ with a row containing exactly two ones satisfies $|\det X|\le276$. Apply this to $X=J-H$ and its transpose, using the determinant floor 277 above and the [degree cap eight](NO_CONSECUTIVE.md).

Suppose $|\det X|\ge277$. Put the two ones first in the first row, and write $a,b,B$ for the remaining nine rows of the first column, second column and other eight columns. Column subtraction and expansion give
$$
 |\det X|=|\det[B,\ a-b]|.
$$
Adjoin a border as follows, with $\mathbf1$ denoting a column of ones of the appropriate length:
$$
 W=\begin{pmatrix}1&\mathbf1^\top\\\mathbf1&J-2B\end{pmatrix},
 \qquad y=\binom0{a-b},\qquad
 |\det[W,\ y]|=256|\det X|.
$$
Indeed subtract the top row from each other row. Write $G=W^\top W$, $v=W^\top y$. Thus
$$
 277^2\le(\det X)^2
 =\frac{\det G}{256^2}\left(\|y\|^2-v^\top G^{-1}v\right).
 \tag{5}
$$

Group the nine sign columns by parity of negative count into classes of sizes $m\le n$. As in the [parity block estimate](TT_SIGN_UPPER.md#parity-blocks), a principal determinant of size $j$ within one class is at most $b_j=(8+2j)8^{j-1}$, with $b_0=1$. Hence $\det G/256^2\le b_m b_n/256^2$, which for $m=0,1,2,3,4$ gives respectively
$$
 6656,\quad7680,\quad8448,\quad8960,\quad9216 .
$$
Since $\|y\|^2\le9$ is integral, (5) forces $m=3$ or $4$ and $\|y\|^2=9$. Thus the nine lower entries of $y$ are signs and every entry of $v$ is odd.

A nonzero inner product between classes has magnitude at least four and cuts the product bound $b_m b_n$ by a factor at most $1-16/100=.84$. Indeed in the block determinant formula whiten the two diagonal blocks. The norm of the whitened mixed block is at least the absolute correlation of the two indicated columns, hence at least $.4$. Within one class of size $j$, an inner product of magnitude at least six gives determinant at most $64 b_{j-2}$ by isolating those two indices, a factor at most $.8$ of $b_j$ for $3\le j\le6$. Either loss contradicts (5).

Thus $G$ is block diagonal, with entries $\pm2$ off the diagonal in each block. On a block of size $j$ the operator norm is at most $8+2j$ by row sums. Therefore
$$
 v^\top G^{-1}v\ge\frac{m}{8+2m}+\frac{n}{8+2n}.
$$
For $m=3$ this gives $(\det X)^2\le76032<277^2$. For $m=4,n=5$ we get $(\det X)^2\le78080$. An entry of $v$ of magnitude at least three would increase the loss by at least $8/18$, impossible. Switch column signs so that $v=\mathbf1$.

If a block of size $j=4$ or $5$ contains a triangle whose three signs have negative product, its three-by-three principal matrix is sign-equivalent to $12I-2J$, of determinant 864 and norm 12. Each remaining index loses at least one on the diagonal of the Schur complement, since its three links have squared norm 12. The block determinant is at most $864\cdot9^{j-3}=(243/256)b_j$, again impossible in (5).

Each block therefore has form $8I+2ss^\top$ for a sign vector $s$ by taking signs from one fixed index. Its determinant is $b_j$ and its contribution to the loss is
$$
 \frac j8-\frac{(\sum_i s_i)^2}{8(j+4)} .
$$
If the signs vary this exceeds the uniform-sign minimum by at least $(j-1)/(2(j+4))\ge3/16$, giving $(\det X)^2\le76352<277^2$. Both blocks must consequently attain their minima. Then (5) gives $(\det X)^2=78080$, strictly between $279^2$ and $280^2$. This proves the corollary.
