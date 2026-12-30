# The projection onto a common three-space

Use the notation of the [common-plane bound](plane.md) and now
suppose $e_A=3$. For every actual ray $y\in T_B$ we have
$$
 3\|E_A y\|^2+\|T_A y\|^2\le1,
$$
strictly when $q=\|E_A y\|^2>0$. The unions may intersect. See also the
[bounds in larger residual dimensions](oblique.md).

## A sign identity

Assume $q>0$ and use the same $w,W,C_i,x_i$. Put $t_i=1+x_i$.
Take a permutation $i,j,k$ of the families. Let $r,s$ range over the
projections onto $E_A$ of the active rays of $S_j,S_k$, respectively,
keeping their lengths. If $r,s$ are in contact, every active ray of
$S_i$ must miss at least one of them by the forbidden triangle.
Therefore either $\langle r,s\rangle=0$ or $\langle r,C_i s\rangle=0$.
In particular for **any real** $\alpha$,
$$
 |\langle r,(I+\alpha C_i)s\rangle|
 =|\langle r,(I-\alpha C_i)s\rangle|.
$$
Expanding $y$ on the two active families and projecting onto $E_A$
gives $w=\sum_r u_r r=\sum_s v_s s$ with
$\sum|u_r|^2=t_j$ and $\sum|v_s|^2=t_k$. Indeed the first coefficient
list is that of $R_j y/\sqrt q$, and likewise for the second.
By Cauchy and the sign identity,
$$
 \begin{aligned}
 (1+\alpha\langle w,C_iw\rangle)^2
 &\le t_j t_k\sum_{r,s}|\langle r,(I-\alpha C_i)s\rangle|^2\\
 &=t_j t_k\|C_j^{1/2}(I-\alpha C_i)C_k^{1/2}\|_{\rm HS}^2
 \le t_j t_k\|I-\alpha C_i\|_{\rm HS}^2 .
 \end{aligned}                                                    \tag{1}
$$
This argument works in every dimension.

## A quick bound in every dimension

Set $\alpha=2$ in (1). Since $I-2C_i$ is a contraction,
$$
 1+2/t_i\le\sqrt{e_A t_j t_k}.
$$
Summing the three bounds and using the arithmetic-geometric mean
inequality on the right, and convexity of the reciprocal on the left,
gives
$$
 \sqrt{e_A}\,u\ge 1+2/u,
 \qquad u=\frac13\sum_i t_i,
 \qquad q=\frac{1-\|T_Ay\|^2}{3u-2}.
$$
This suffices for the [disjoint-union case](disjoint.md). When
$e_A\le e_B$ and $2\le e_A\le3$, use $u\le3/2$ at $e_A=2$, and
$u\le10/9$ at $e_A=3$ since $t_B\le4$ and $q\ge3/4$.
Both contradict the displayed bound.

## The three-dimensional estimate

Suppose $\sum t_i\le5$. We may enlarge the $t_i$ to give equality,
since (1) and $C_i\succeq W/t_i$ are preserved. Choose $i$ with largest
$t_i=t$, so $5/3\le t\le3$. Write
$$
 a=1/t,\quad c=(5-t)^2/4,\quad A=C_i/\|C_i\|,\quad
 z=\langle w,Aw\rangle,\quad T=\operatorname{tr}A,\quad
 S=\operatorname{tr}(A^2).
$$
We have $A\succeq aW$ and $t_jt_k\le c$. Since the scalar in (1)
is arbitrary, we get $(1+\alpha z)^2\le c(3-2\alpha T+\alpha^2S)$
for every $\alpha$. The discriminant gives
$$
 F=(1-3c)S+2Tz+3z^2+cT^2\le0.                                 \tag{2}
$$

For $T\ge1+a$ use the trace defect
$$
 T-S=\operatorname{tr}(A(I-A))\ge a(1-z)
$$
by $A\succeq aW$. Substituting $S=T-a(1-z)$ gives a lower
bound on $F$. It is increasing in $T$ and $z$ on $T\ge1+a,z\ge a$.
Indeed its partial derivatives are at least
$1+2a-c(1-2a)$ and $2+(7-3c)a$, respectively, both positive
since $1/3\le a\le3/5$ and $1\le c\le25/9$.
Thus it suffices to check $T=1+a,z=a,S=1+a^2$ in this region.

For $1\le T\le1+a$ put $r=T-1$. The top eigenvalue of $A$ is one,
so $S\le1+r^2$ and $z\ge1-(t-1)r$. For the latter, every positive
eigenvalue $v$ equals one or is at most $r$, hence
$v+r/v\ge1+r$. Average on $w$, using that $w$ belongs to the range
of $A$ with $\langle w,A^+w\rangle\le t$ by $A\succeq aW$.
With $b=t-1$ these substitutions give
$$
 F\ge6-2c+(2+2c-8b)r+(1-2c-2b+3b^2)r^2.
$$
The minimum on $[0,a]$ is at an endpoint. Indeed the derivative at
$r=a$ multiplied by $t$ is $4-2c+(2c-10)b-2b^2<0$, using $b\ge2/3$.

At zero the result is positive since $c<3$. At $r=a$ we recover
the endpoint of the first region. Positivity here amounts to
$$
 \frac{1+2a+6a^2}{2(1-a+a^2)}>c .
$$
Substitution gives $t^4-11t^3+34t^2-39t+13<0$. With $v=t-2$
this reads $v^4-3v^3-8v^2-3v-1<0$. It is immediate for $0\le v\le1$.
For $-1/3\le v\le0$ the expression is at most $-6v^2-3v-1<0$.

This contradicts (2). Thus $\sum x_i>2$ and
$1-\|T_Ay\|^2=q(1+\sum x_i)>3q$ as asserted.
