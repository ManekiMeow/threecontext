# Additional bounds for complementary triples

Use the notation of [the sign bound](sign3.md), with $q>0$.
These estimates apply in every dimension.

## One active projected ray along the common vector

Suppose one of the active projected lines is $\mathbb Cw$, say in the
first family. Then $x_2+x_3\ge8$. In particular the other two double
groups must both be nonempty and $9q+\|T_Ay\|^2\le1$.

Indeed in each of families $j=2,3$ let $U_j$ span the projected lines
having nonzero inner product with $w$. The forbidden triangle implies
$U_2\perp U_3$. Thus $c_j=\|P_{U_j}w\|^2>0$ satisfy $c_2+c_3\le1$.

Write $R_jy/\sqrt q$ as the sum of its parts on the two orthogonal sets
of rays according as their projections see $w$ or miss it. In
$E_A\oplus\operatorname{span}D_j$ write these parts as
$a+a'$ and $b+b'$ respectively, primes denoting the $D_j$ components.
Then $a\in U_j$, $a+b=w$, $b\perp w$. Hence
$1=|\langle a,w\rangle|^2\le c_j\|a\|^2$.
Orthogonality gives
$$
 \operatorname{Re}\langle a',b'\rangle=-\operatorname{Re}\langle a,b\rangle
 =\|a\|^2-1 .
$$
Thus $x_j=\|a'+b'\|^2\ge4(1/c_j-1)$. Summing gives the claim.

This argument also gives a short alternative end to the
[common-plane proof](plane.md) after forcing one family to span a line.

## A bound involving the crossing rays

Let $G$ denote the crossing rays and put
$h_i=\sum_{z\in G\cap S_i}\|E_A z\|^2$. Every such ray misses $y$, so
$r_i=\operatorname{tr}C_i\le e_A-h_i$. In the sign proof with
$\alpha=2$ one may bound the squared Hilbert-Schmidt norm by
$\min(r_j,r_k)$, using that the two remaining factors on either side
are contractions. Multiplying the three bounds and taking cube roots
gives
$$
 1+2/u\le u\,(r_1r_2r_3)^{1/6}
 \le u\sqrt{e_A-(h_1+h_2+h_3)/3}.
$$
Here $u=\sum t_i/3$ and the left side uses convexity of
$\log(1+2/t)$. Since every crossing in $D_i$ or $T_A$ misses $E_A$,
$\sum_i h_i=\operatorname{tr}(E_A R)$ for the sum $R$ of crossing
projections. Consequently $\sum h_i\ge e_A-\operatorname{tr}(E_A T_B)$
by the positive omitted-vertex sum.

## Keeping the trace defect

For $e=e_A\ge4$ the sign inequality has the stronger consequence
$$
 e u^4-4u^3+3u^2-4u-4\ge0 .
$$
For instance, $q<(1-\|T_Ay\|^2)/2$ when $e=4$ and
$q<3(1-\|T_Ay\|^2)/5$ when $e=5$.

Indeed with $a=1/t_i$ and $z=\langle w,C_iw\rangle\ge a$ we have
$\operatorname{tr}(C_i(I-C_i))\ge a(1-z)$. Taking $\alpha=2$ in
the sign inequality gives
$$
 t_j t_k\ge \frac{(1+2z)^2}{e-4a(1-z)}
 \ge\frac{(t_i+2)^2}{e t_i^2-4t_i+4}.
$$
The second step holds by monotonicity in $z$, since
$e-5a+2az\ge0$.

The function $f(t)=(t+2)/(t\sqrt{e t^2-4t+4})$ is strictly decreasing
and log-convex for $t\ge1$. In fact
$$
 (\log f)''=\frac1{t^2}-\frac1{(t+2)^2}
 +\frac{(et-2)^2-4(e-1)}{(e t^2-4t+4)^2}.
$$
The final term is nonnegative for $t\ge2$. For $1\le t\le2$, use
$e t^2-4t+4\ge et$ and $4(e-1)/e^2\le3/4$. The negative contribution
is at most $3/(4t^2)$ and is absorbed by the first two terms.
Multiplying the three bounds yields $1\ge\prod f(t_i)\ge f(u)^3$.
Squaring and clearing denominators gives the displayed polynomial.
For the two examples substitute $u=4/3$ at $e=4$ and $u=11/9$ at
$e=5$, which both give $f(u)>1$.

## A linear inequality at a triply used ray

In the six-row setting take $y\in T_B$ and let $s$ count the contacts
of $y$ with singly used vertices. Write $h,p$ for its squared overlap
mass on doubly and triply used contacts, respectively. Then
$$
 s+30h+25p\ge25.
$$
Indeed $h=\sum_i\|D_i y\|^2$, $p=\|T_Ay\|^2$ and $q=1-h-p$.
No crossing can see $y$. If $q=0$ the result follows. Otherwise
$\sum_i r_i\le s$ and the crossing-ray estimate gives
$$
 s\ge 3v^2(1+2v)^2,\qquad v=1/u=3q/(1-p+2q).
$$
For $0\le v\le1$ the right side is at least $30v/(3-2v)-5$.
To check, multiply the difference by $3-2v$ and substitute
$v=t/(2+2t)$ or $v=(1+2t)/(2+2t)$. After multiplying by $4(1+t)^5$,
the coefficient lists in ascending order are
$(60,220,289,162,40,4)$ and $(4,0,2,43,48,8)$, both nonnegative
for $t\ge0$. This gives $(1-p)s\ge30q-5(1-p)$ and proves the claim.
