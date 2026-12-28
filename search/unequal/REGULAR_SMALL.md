# The small eigenvalues of exceptional pairs

In the [four-regular setting](REGULAR_BUDGET.md) the common number
$D$ of exceptional pairs per side is **at most four**. No probability,
dimension or third-context restrictions are needed beyond positivity.
We also exclude an extremal local pattern for four.

## The omitted index

Keep the side and omitted index $i$ from the spectral budget, so
$\sum_{j\ne i}(\sqrt M)_{jj}\ge27/2$. Write $d=d_i$. For admissible
$r,u$ as in that proof let
$$
B=\frac9{10}\left[
\frac{24+9r^2-\big(84+20(2D-d)/9-48r^2+9r^4\big)/(u+r)^2}{2r}
-14\right].
$$
Then $\sum_{j\ne i}K_{jj}\le B$ for $K=g(M)-g(1)J/10$ with
$g(x)=(x+r^2-(x-r^2)^2/(u+r)^2)/(2r)-\sqrt x$.

First let $D=5$ and $d\le2$. Take $u=2.94$ by the eigenvalue
bound and $r=3/2$. Thus $B<.077$ and $g(1)>.056$. There are at
least three exceptional pairs outside $i$. Two disjoint ones exceed
the trace bound, as do two adjacent ones with ordinary outer pair,
by the same vector calculations as before (the latter lower bound
is above $.097$). If there is a triangle of exceptional pairs, the
three off-diagonal entries $\pm3/2$ of the principal submatrix have
positive product. Otherwise one can sign the coordinates to make
them all negative, contradicting positive semidefiniteness. After
signing to make them positive the principal submatrix has eigenvalue
one twice. Two orthonormal vectors on these three vertices of
Rayleigh quotient one give a trace contribution at least
$(2-3/10)g(1)$ by the tangent at one, again too much.

## A small-eigenvalue test

Let $\lambda_1\le\cdots\le\lambda_9$ be the eigenvalues on the
orthogonal complement of the constants. For $n=0,1$ consider
$$
\lambda_1\le l<1,\qquad \lambda_2\le1\ \text{if } n=1.
$$
The following rows are impossible. All decimals are rational bounds.

| $D$ | $d$ | $l$ | $n$ | $r$ | $u$ | $B$ below | Required trace above |
|---:|---:|---:|---:|---:|---:|---:|---:|
|5|3|$1/3$|0|1.45|2.899|.0904|.0908|
|5|3|.61|1|1.5|2.891|.0975|.1007|
|5|4|.16|0|1.5|2.890|.1318|.1393|
|5|4|.34|1|1.5|2.876|.1284|.1349|
|4|4|.05|0|1.5|2.824|.1864|.2022|

For verification, $z=(24-u^2-l-n)/(7-n)$ lies strictly between
one and $u^2$, and
$$
u^4+l^2+n+(7-n)z^2>84+4D.
$$
Thus $\lambda_9<u^2$, since otherwise expanding the sum of squares
about the entries $l$, $n$ copies of one, $7-n$ copies of $z$ and
$u^2$ gives a nonnegative linear correction by the fixed sum 24.

The spectral weights of $e_i$ on the nine eigenvalues have total
$.9$, mean $8/3$ and unnormalized variance $2+2d$. Their total
weight on the eigenvalues at most $x\le1$ is at most
$$
1-c(x)=\left(10/9+(8/3-x)^2/(2+2d)\right)^{-1}
$$
by the one-sided variance bound (or split about the two means).
Since $g$ decreases up to one by its negative tangent slopes there,
the required trace of $K$ outside $i$ is at least
$$
c(l)g(l)+n(1+c(1)-c(l))g(1).
$$
Indeed when $n=1$, the first eigenvector has mass at least $c(l)$
outside $i$, and the first two together have mass at least $1+c(1)$
there. The last column follows by substitution, bounding $\sqrt l$
above respectively by $.57736,.782,.4,.584,.224$.

## Localizing a small eigenvalue for five exceptional pairs

Only $d=3,4$ remain for $D=5$. On the exceptional partners of $i$
change coordinate signs to make their entries against $i$ all
$3/2$. Write $L$ for the sum of the signed off-diagonal entries
on these partners, counting each pair once.

* For $d=4$, $L\le4$ since at most one exceptional pair remains.
  If $L\le3$, use the vector with coordinate 5 at $i$ and $-2$ at
  the four partners, zero elsewhere. Its Rayleigh quotient is at
  most $6.5/41<.16$. Otherwise $L=4$. Take 11 and $-4$, giving
  $(302.5+160-528+128)/185<.34$.
  In this case the two partners with mutual entry $3/2$ have
  identical other entries on the five positions. Their difference
  is a second direction of quotient one with zero cross term.
* For $d=3$, $L\le7/2$. If $L\le3/2$, take the vector $v$ with
  2 at $i$ and $-1$ at the three partners. It has squared norm
  seven and $v^TMv\le5/2$. Each of the six outside coordinates of
  $Mv$ is a half-integer of modulus at least $1/2$. If
  $M-I/3$ were positive semidefinite, its square would be bounded
  above by $9(M-I/3)$ with strict inequality on every positive
  eigenspace, since $\lambda_9<9$ by the spectral budget.
  But then $\|(M-I/3)v\|^2<9(5/2-7/3)=3/2$, impossible.
* If $d=3$ and $L>3/2$, at least one internal entry is $3/2$.
  With just one such entry the others are $1/2$. The difference of
  its endpoints gives a quotient-one direction. On the span of
  $e_i$ and the normalized sum of all partners the matrix is
  $\left(\begin{smallmatrix}5/2&3\sqrt3/2\\3\sqrt3/2&25/6\end{smallmatrix}\right)$,
  with smaller eigenvalue below $.61$, orthogonal in both products
  to that direction. With two such entries the difference of $i$
  and their common endpoint gives the quotient-one direction. Use
  entries $1,1,-1,-1$ with the two positive ones at these same
  positions, giving quotient at most $.5$ and zero cross term.

Any indicated subspace of quotients at most one projects injectively
off the constants since these vectors omit at least one coordinate.
Projection can only lower such a quotient, as the constants have
eigenvalue one. Thus the small-eigenvalue test covers all these cases
and proves $D\le4$.

## If there are four, the omitted vertex has at most three

Suppose $D=d=4$. All pairs outside $i$ are ordinary. The formulas
for partner counts in the spectral budget force either three
codegree-zero partners and one codegree-three partner, or two of
each. In the first case three omitted pairs and a singleton among
the six outside columns require an intersection and hence another
exceptional pair, impossible. In the second case the two omitted
pairs and two singletons partition the six outside columns by the
same argument.

Write $Z_1,Z_2$ for the partners disjoint from $i$ and $T_1,T_2$
for those sharing three neighbors. Label the four neighbors of $i$
as $a,b,c,d'$ so that the $T$ rows omit $a,b$ respectively.
These omissions are distinct since the pair $T_1,T_2$ is ordinary.
There is one row $P$ sharing two neighbors of $i$, and four rows $S$
sharing one.

Columns $a,b$ still need two incidences each in $P,S$. Each
$S$ using $a$ or $b$ must also use the corresponding outside
singleton, or it misses the corresponding $T$ row. Each singleton
already occurs at both $Z$ rows and one $T$, leaving only one use.
Thus $P$ uses both $a,b$ and none of the singletons. Write $S_a,S_b$
for the two rows using these columns and their respective singletons.
Write $S_c,S_{d'}$ for the others, using $c,d'$ respectively.

The last two outside entries of $P$ are one per omission pair, as
using a whole omission pair would miss a $Z$. Likewise $S_a,S_b$
use one per pair besides their singleton, since otherwise they meet
one $Z$ in three columns. The three outside entries of each of
$S_c,S_{d'}$ lie in the union of the omission pairs.

Let
$$
v=5e_i+2(e_{Z_1}+e_{Z_2})-2(e_{T_1}+e_{T_2}),
\qquad w=e_P+e_{S_a}+e_{S_b}.
$$
The partner signs give $v^TMv=6.5$. The entries of $Mv$ on
$P,S_a,S_b$ are $2.5,1.5,1.5$ respectively by the preceding
intersections. Of these three rows at most one pair has codegree
two. Indeed $S_a,S_b$ each have just one further codegree-two
partner after the two $Z$ rows, and $P$ has two after $i$.
The rows $S_c,S_{d'}$ each have two after their one $Z$ partner,
and they share two columns with each other. Thus among the five
rows there are four codegree-two pairs in all and three of them
involve $S_c$ or $S_{d'}$. Hence $w^TMw\le6.5$, giving
$$
\frac{(v-w)^TM(v-w)}{\|v-w\|^2}\le2/44<.05.
$$
This contradicts the last row of the small-eigenvalue test.
