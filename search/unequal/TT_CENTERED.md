# At most 46 contacts between two tens

**Theorem.** Two positive ten-event contexts in a three-context GHZ realization have at most 46 contacts between them, even in a triangle-free extension. The third context has arbitrary size and weights. Both fields and all dimensions are allowed.

Here is a short proof independent of the [previous 47-edge argument](UPPER_47.md). The key point is that if there were 47 or more edges, the **complement** of the contact matrix would have determinant larger in absolute value than every binary matrix of its order. Centering at the state gives a nine-dimensional estimate on this determinant. Two scalar parameters suffice for the remaining probability calculation.

## A centered determinant bound

Write $A,B$ for the two isometries of unit event columns, $C$ for the third context projection, $\psi$ for the unit state, and
$u=A^*\psi=\sqrt p$, $v=B^*\psi=\sqrt q$ after choosing phases. Thus $Au=Bv=C\psi=\psi$. Write $H$ for the binary contact matrix,
$J$ for the all-ones matrix, and
$$
Y=\operatorname{diag}(u)H\operatorname{diag}(v),\qquad
M=u^\top Yv,\qquad F=A^*(2C-I)B.
$$
The contraction $F$ sends $v$ to $u$ and $F^*u=v$. On contacts $F_{ij}=-(A^*B)_{ij}$ by triangle freedom, and elsewhere $(A^*B)_{ij}=0$. This gives $\operatorname{tr}(Y^*F)=-1$.

Use real orthonormal coordinates starting with $u,v$ and write
$$
Y=\begin{pmatrix}M& y^\top\\ x&L\end{pmatrix},
\qquad F=\begin{pmatrix}1&0\\0&F_0\end{pmatrix},
\qquad V=\|x\|^2+\|y\|^2 .
$$
For the nine singular values $s_i$ of $L$, contraction duality and $\|Y\|_F^2=M$ give
$$
\sum_i s_i\ge1+M,\qquad \sum_i s_i^2=M-M^2-V.
$$
Define
$$
8h^2=9(M-M^2-V)-(1+M)^2,\quad h\ge0,\qquad
a=\frac{1+M-8h}{9},\quad b=\frac{1+M+h}{9}.
$$
Cauchy gives $h$ real. Equivalently
$$
 V=V(M,h)=(-10M^2+7M-1-8h^2)/9.
$$

Suppose $H$ has at least 47 entries equal to one. Each row or column has degree at most eight by the [two missed events bound](NO_CONSECUTIVE.md). Each probability is at most $1/9$ by the sector inequality below. Thus $\delta_i=1-9p_i$ and $\epsilon_j=1-9q_j$ are nonnegative and sum to one on each side. Expanding
$$
81M=\sum_{ij}H_{ij}(1-\delta_i)(1-\epsilon_j)\ge47-8-8=31
$$
and using $V\ge0$ puts $(M,h)$ in the rectangle $[.38,.50]\times[0,.17]$. Throughout it $a>0$.

We have $\min s_i\ge a$ and $\prod_i s_i\ge a b^8$. To see this, first rescale the $s_i$ downward together until their sum is $1+M=a+8b$, keeping their sum of squares at most $a^2+8b^2$. The lower bound on each follows by Cauchy on the other eight. If $a=b$ equality is forced after rescaling. Otherwise interpolate $\log t$ by a quadratic at $a$ and doubly at $b$ (value and first derivative). The quadratic has negative leading coefficient by strict concavity and lies below $\log t$ for $t\ge a$ by the interpolation remainder, whose sign is that of $(t-a)(t-b)^2$ since $(\log t)'''>0$. Sum the quadratic over the nine values and compare with its sum at $a,b,\ldots,b$ to get the product bound.

Now $uv^\top-Y$ is the weighted matrix of $J-H$. Taking its Schur complement at $-L$ gives
$$
|\det(J-H)| =
\frac{|\det L|\,|1-M+y^\top L^{-1}x|}{\sqrt{\prod_i p_i\prod_j q_j}}
\ge
\frac{(a(1-M)-V/2)b^8}{\sqrt{\prod_i p_i\prod_j q_j}}.
$$
Indeed $|y^\top L^{-1}x|\le V/(2a)$ and
$$
 Q=18(a(1-M)-V/2)=3-7M+8(M+h)^2-16h
$$
is strictly positive on the whole rectangle. It decreases with $h$ and at $h=.17$ its minimum occurs at $M=.38$.

By the [order-eleven bound](ORDER_ELEVEN.md), $|\det(J-H)|\le320$. The reduction is to border $J-2(J-H)$ with a first row and column of ones, then subtract the first row from the others. We will contradict this by proving
$$
 \ell(M,h)+P>0,\quad
 \ell(M,h)=\log\frac{10^{10} Q(1+M+h)^8}{18\cdot9^8\cdot320},
 \quad P=-\tfrac12\sum_{\rm roots}\log(10p).
 \tag{1}
$$

## Summing a scalar inequality over the twenty events

Here a root is one of the twenty events. Reuse $p$ for its probability on either side. Let $k$ count its neighbors in the opposite ten and $z$ be their total probability. We use only
$$
 1\le k\le8,\qquad (k-1)/9\le z\le k/9,\qquad
 0<p\le f(z)=\frac{z(1-z)}{1+3z}.
 \tag{2}
$$
In fact the state splits orthogonally into the sums of state-weighted neighbors in the two opposite contexts and the remaining component, by triangle freedom. Each has inner product with the root of absolute value $\sqrt p$. The first has squared norm $z$, while the reciprocals of the other two squared norms sum to at least $4/(1-z)$. Bessel gives $p\le f(z)\le1/9$, proving all of (2) using the degree bound and the caps on neighbors and nonneighbors.

Double counting and the definitions of $x,y$ give
$$
\sum p=2,\quad
\sum pz=2M,\quad
\sum(z-kp)=0,\quad
\sum k\ge94,\quad
\sum p(z-M)^2=V.
$$
Indeed $x$ is $Yv-Mu$ in the perpendicular coordinates, and likewise $y$ comes from $Y^\top u-Mv$.

Divide the rectangle into smaller rectangles. On each, with $m$ the midpoint of the $M$ interval, use six rational coefficients $A,B,C,D,g,\gamma$, with $D,g\ge0$, such that throughout (2)
$$
 -\tfrac12\log(10p)+g p(z-m)^2
 \ge A(p-.1)+B p(z-m)+C(z-kp)+D(k-4.7)+\gamma .
 \tag{3}
$$
Summing gives (1) whenever on the smaller rectangle
$$
 W=\ell(M,h)+2B(M-m)-g[V(M,h)+2(M-m)^2]+20\gamma>0 .
 \tag{4}
$$
The [certificate](tt_centered.json) records ten such coefficient lists as integers divided by $10^7$. A pair of lists or subtrees means bisect the longer side, $M$ first on a tie, taking the lower half first.

## Exact verification

Run the [checker](tt_centered.py) with `python3 -B -S tt_centered.py`. It proves (3) on 159 intervals of $z$ over all degrees and coefficient lists, and gives $W>.001$ in (4). It uses the elementary fact that an upper bound $K$ on the second derivative on an interval of length $w$ gives a lower bound of the smaller endpoint value minus $\max(0,K)w^2/8$, by subtracting a quadratic. Apply this successively in the two coordinates for (4).

* **One root.** On each $z$ interval $[l,r]$ put
  $T(z)=g(z-m)^2-A-B(z-m)+Ck$.
  For any fixed $\lambda\ge0$ with $T+\lambda>0$, the left side of (3) less its first four terms on the right is bounded below by
  $$
  \tfrac12[1+\log((T(z)+\lambda)/5)]+A/10-Cz-D(k-4.7)-\lambda f(z).
  $$
  Indeed add $\lambda(p-f(z))\le0$ and minimize over $p>0$. Choose $\lambda=\max(0,1/(2f(z_0))-T(z_0))$ at the interval midpoint $z_0$. With $t=\min(T(l),T(r))+\lambda-g(r-l)^2/4>0$ the displayed second derivative is at most $g/t+8\lambda/(1+3l)^3$, since $T+\lambda\ge t$. Bisect if $t\le0$ or the endpoint test does not yet reach $\gamma$.
* **Two coordinates.** On $[l,r]\times[s,u]$ let $Q_-,Q_+$ be the minimum and maximum of $Q$, using monotonicity in $h$ and a convex quadratic in $M$. Then
  $$
  W_{MM}\le16/Q_- -16g/9,\quad
  W_{hh}\le16g/9-\frac{16(Q_++2(5-9r))}{Q_+^2}-\frac8{(1+r+u)^2}.
  $$
  For the latter use $Q=8(1-M-h)^2+9M-5$ and $5-9r>0$.
* **Logarithms.** Reduce positive rational arguments to $2^k x$ with $1\le x\le2$. The code sums 13 positive terms of $2\operatorname{atanh}((x-1)/(x+1))$ rounding downward in fixed point. It checks an enclosure for $\log2$ using the same series with geometric tail, selecting the endpoint according to the sign of $k$.

Optional `--generate` uses NumPy and SciPy to propose coefficients. The exact proof requires only the standard library.
