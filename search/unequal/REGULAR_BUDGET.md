# A four-regular pair has at most five exceptional codegrees per side

In the [four-regular setting](FOUR_REGULAR.md) let $D$ be the common
number of unordered exceptional pairs (codegree zero or three) per
side. Probabilities are arbitrary, as are the size of the third
context and the dimension. The following analytic argument first gives
$$
D\le7.
$$

## Counts around one vertex

As before write $d_i$ for the number of exceptional partners of a
vertex $i$. For a row $i$, split the columns into the four in its
list $U$ and the remaining six. If $a,b$ count its partners of
codegree zero and three, then $d_i=a+b$ and the numbers of partners
of codegree two and one are $3+a-2b$ and $6-2a+b$ respectively, by
the sum twelve of all nine codegrees.

For a row $j$ put $h_j=|N(j)\cap U|$, including $h_i=4$. Thus the
sum of column codegrees within $U$ and across the split respectively
are
$$
\sum_j\binom{h_j}2=9+d_i,\qquad
\sum_j h_j(4-h_j)=30-2d_i.
$$
Among six pairs within $U$, at least $d_i-3$ must have codegree three.
Among 24 across the split at least $2d_i-6$ must have codegree zero.
They are disjoint families. Using either orientation gives
$$
d_i\le3+\lfloor D/3\rfloor,\qquad
\sum_i p_i d_i\ge (2D-3-\lfloor D/3\rfloor)/9
$$
on either side, since $\sum_i(1-9p_i)=1$ with nonnegative terms.

## Spectral budget

On either side $M=3I+G-J/2$ has eigenvalue one on the constants,
diagonal $5/2$ and squared-matrix diagonal $17/2+2d_i$.
The remaining nine eigenvalues thus sum to 24 and have squares
summing to $84+4D$. Their mean is $8/3$. Any one of them satisfies
$$
\lambda\le 8/3+\sqrt{8(20+4D)/9}
$$
by Cauchy applied to the other eight centered values.

Suppose $D\ge8$. Put $u=(3077+43(D-8))/1000$. Then $\sqrt\lambda\le u$.
Indeed $u^2-8/3$ at $D=8$ is positive with square greater than
$8(20+4D)/9$, and this square has derivative
$4u(u^2-8/3)(43/1000)>32/9$ throughout.

Take the side with $\sum_i p_i(\sqrt M)_{ii}\ge3/2$, which exists by
the reflection inequality. Assign to each nonconstant unit eigenvector
$v$ its weight $\sum_i p_i |v_i|^2$ in an orthonormal eigenbasis.
The constant vector had weight $1/10$, so the remaining weights,
multiplied by ten, have total nine. In these weights the sums of
$\sqrt\lambda,\lambda,\lambda^2$ are respectively at least 14,
exactly 24, and at least $84+20(2D-3-\lfloor D/3\rfloor)/9$.

Put $r=7/5$. Sum the scalar inequality
$$
(\lambda-r^2)^2\le (u+r)^2(\lambda-2r\sqrt\lambda+r^2)
$$
in those weights. It requires
$$
84+20(2D-3-\lfloor D/3\rfloor)/9-48r^2+9r^4
\le (24-28r+9r^2)(u+r)^2.
$$
At $D=8$ the left exceeds the right by more than $3/100$.
At every integer step the left increases by at least $20/9$,
whereas for $8\le D\le45$ the derivative of the right is
$2(24-28r+9r^2)(u+r)(43/1000)<2$. This proves the upper bound.

## Excluding six and seven by exceptional-pair vectors

We now sharpen the result to $D\le5$. Suppose $D=6$ or $7$. If
$d_i=5$, then $a=3,b=2$ by the formulas for the other codegrees.
Write $V$ for the six columns outside the list of $i$. Each of its
three codegree-zero partners omits a pair of $V$, while each of
its two codegree-three partners uses a singleton of $V$. These five
subsets have eight memberships in six columns, hence at least two
pairwise intersections counted with multiplicity. No two omitted
pairs coincide, so at least two distinct pairs intersect. Each
intersection gives an exceptional pair outside $i$. Two intersecting
omission pairs give codegree three, an omission and a singleton give
codegree zero, and equal singletons give codegree three since the two
lists are distinct and each takes three of the four neighbors of $i$.
Thus $D\ge7$. In particular $d_i\le D-2$ throughout.

Take the same side as in the spectral budget. Write the probability
vector as a convex combination of vectors uniform on nine entries,
with coefficients $1-9p_i$. Thus for some omitted index $i$,
$$
\sum_{j\ne i}(\sqrt M)_{jj}\ge27/2.
$$
Take $r=3/2$ and $u=299/100$ for $D=6$ or $u=304/100$ for $D=7$.
The eigenvalue bound gives $\sqrt\lambda\le u$. Define
$$
g(x)=\frac{x+r^2-(x-r^2)^2/(u+r)^2}{2r}-\sqrt x,
\qquad K=g(M)-g(1)J/10.
$$
Then $K$ is positive semidefinite by the same scalar inequality as
above, with the contribution on the constants removed. For $0<t\le1$
the tangent at $t^2$ is a global lower bound on $[0,u^2]$, since
$$
g(x)-g(t^2)-g'(t^2)(x-t^2)
=\tfrac12(\sqrt x-t)^2
\left(1/t-\frac{(\sqrt x+t)^2}{r(u+r)^2}\right)\ge0.
$$
Both choices of $u$ give $g(1)>57/1000$ by substitution.

The sum of the nine remaining diagonals of $K$ is at most
$$
\frac9{10}\left[
\frac{24+9r^2-\big(84+20(2D-d_i)/9-48r^2+9r^4\big)/(u+r)^2}{2r}
-14\right].
$$
Indeed on deleting row $i$ the first two moments on the nonconstant
space sum to $9\cdot24/10$ and $9\cdot84/10+2(2D-d_i)$ respectively.
For $d_i=D-2$ the trace bound is less than $90/1000$ in both cases.
For $d_i\le D-3$ it is less than $57/1000$.

Each exceptional pair $jk$ outside $i$ gives
$w=(e_j\pm e_k)/\sqrt2$ with $w^TMw=1$ by choosing the sign opposite
to $M_{jk}$. The tangent at one gives
$w^TKw\ge4g(1)/5$, since the mass on the constants is at most
$1/5$. For codegree three this improves to $g(1)$ as the signs are
opposite.

There are at least two exceptional pairs outside $i$. If two are
disjoint their vectors are orthonormal, yielding a trace of at least
$8g(1)/5>90/1000$. If two are adjacent and their other endpoints also
form an exceptional pair then $d_i\le D-3$. The triangle must include
a codegree-three pair, since three disjoint four-subsets cannot fit
among ten columns. Its vector alone exceeds the available trace.

Otherwise take the two vectors with positive coefficient at their
common vertex. Then $w_1^TMw_2\le(5/2-3+1/2)/2=0$ since the two
other vertices form an ordinary pair. Consequently
$w=(w_1+w_2)/\sqrt3$ is a unit vector with $w^TMw\le2/3$ and mass at
most $4/15$ on the constants. The tangent at $16/25$ has negative
slope and gives for either choice of $u$
$$
w^TKw\ge g(16/25)+(2/3-16/25)g'(16/25)-4g(1)/15>98/1000,
$$
again impossible. This excludes six and seven.
