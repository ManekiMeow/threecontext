# An obstruction from cycling three of the four covers

Let $F$ be a simple $k$-regular graph on $n$ labels. There are four
covers numbered $0,1,2,3$, with contact between vertices in different
covers exactly when their labels are adjacent in $F$. Suppose that
every allowed contact has **positive** pair moment. Require the rank
and repeat identities of the [rank-constrained question](README.md).

**Theorem.** On each of the six sixth-power graphs below, no such
table is invariant under the single permutation cycling the last
three covers, fixing the first pointwise. The pair probabilities
can vary. The same holds for the large signed unital graphs when
$3\nmid n$, and for all large signed unital graphs if the pair
probabilities are flat.

There is no assumption of label symmetry. The rank test is nonconvex,
so averaging an arbitrary feasible table cannot justify the invariance
hypothesis.

## A local partition

Write $y_i$ for label $y$ in cover $i$. Use vertex endpoints $y_0,w_0$
and normalize the nonzero middle vectors to length one. By invariance
of the Gram matrix the three-cycle acts orthogonally on their span.
Its cube is the identity. In real dimension at most two it is the
identity or a rotation by $120$ or $-120$ degrees. Thus for any common
neighbour $a$ of $y,w$ the two normalized middle vectors for $a_1,a_2$
have correlation $\alpha(y,w)$ equal to $1$ or $-1/2$, independent
of $a$. Set $\alpha(y,y)=1$ as required by the repeat identities.
Every label pair below has a common neighbour.

Now use $a_1,a_2$ as endpoints. The middle vectors at $y_0$ for
$y\in N(a)$ have lengths
$$
 b_{ay}=p_{a_1,y_0}=p_{a_2,y_0}.
$$
Their normalized correlations are the same $\alpha(y,w)$ by cyclic
symmetry. The matrix $b$ is doubly stochastic, supported on $F$.
The sum of these vectors is zero, by the cover relation and
$p_{a_1,a_2}=0$. Distinct unit directions have mutual inner products
$-1/2$. There must be exactly three directions and the total length
on each is $1/3$. Indeed four such directions give a negative squared
norm for their sum, and one or two cannot have a positive dependence.

Consequently $y\sim w$ defined by $\alpha(y,w)=1$ is a symmetric,
reflexive relation which partitions **each neighbourhood** into
three classes of $b$-weight $1/3$. Global transitivity needs an argument.

## From local partitions to global classes, with arbitrary positive weights

Let $E_z=\{u:u\sim z\}$. Assume that for each distinct pair $y,z$
there are at most $m$ labels $u$ such that $y,z,u$ have no common
neighbour. If $|E_z|>3m$ then $E_z$ is a whole equivalence class,
with no relation to the outside. Indeed, for any $y,w$ choose
$u\in E_z$ sharing a common neighbour with each of the pairs
$(z,y),(z,w),(y,w)$. The local partitions give
$u\sim y\iff z\sim y$ and $u\sim w\iff z\sim w$.
Inside the third neighbourhood, if $z\sim y$ we get
$y\sim w\iff z\sim w$, as required.

Consider any nonempty union $S$ of connected components of the
relation, in particular the set remaining after removing any whole
classes already found. In $N(a)$ let $r_a$ be the number of local
classes belonging to $S$, and $s_a=|S\cap N(a)|$. Then
$$
 \sum_a r_a=3\sum_a\sum_{y\in S} b_{ay}=3|S|,\qquad
 \sum_a s_a=k|S|.
$$
The sum of squares of the cardinalities of those local classes is at
least $s_a^2/r_a$ (zero when $r_a=0$). Counting their ordered pairs
and applying Cauchy gives
$$
 \sum_{y\in S}\sum_{w\in E_y}|N(y)\cap N(w)|
 \ \ge\ \sum_{a:r_a>0}\frac{s_a^2}{r_a}
 \ \ge\ \frac{k^2|S|}{3}.                                      \tag{1}
$$
This uses the weights only through their total on the local classes.
Some $y\in S$ therefore has inner sum at least $k^2/3$.

If the maximum codegree of distinct labels is $D$, this gives
$$
 |E_y|\ge L=1+\left\lceil\frac{k^2/3-k}{D}\right\rceil .
$$
Whenever $L>3m$, remove that entire class and repeat on the remainder.
When also $4L>n$ there can be only three classes globally. Every
neighbourhood meets all three, so summing the weight on any one
class gives its cardinality $n/3$ by column stochasticity.

## Applications

For the sixth-power graphs $n=p$ and vertices differ by a nonzero
sixth power modulo $p$ on each edge. The [finite check](cycle.py)
reduces pairs to six offsets $d$ by translation and multiplication.
If $H$ is the set of sixth powers and $T=H\cap(d+H)$, the exceptional
labels are exactly those outside $T+H$.

| $p$ | $k$ | $D$ | $L$ | $m$ |
|---:|---:|---:|---:|---:|
| 1801 | 300 | 60 | 496 | 99 |
| 1933 | 322 | 66 | 520 | 86 |
| 2089 | 348 | 72 | 557 | 71 |
| 2281 | 380 | 74 | 647 | 81 |
| 2341 | 390 | 78 | 646 | 70 |
| 3457 | 576 | 108 | 1020 | 77 |

Both strict inequalities hold throughout and no $p$ is divisible by three.

For the [unital family](../shared/unital.md) write $\lambda=q^2s$
as there. All pairs have at least $\lambda$ common neighbours.
Replace the estimate using maximum codegree after (1) by the following.
All but $O(n/q)$ labels $w$ have secants disjoint from that of $y$,
and those codegrees are $(q+1)^2s=(1+O(1/q)) k^2/n$. Of the exceptions,
all except the $4s$ labels on the same secant have codegree $O(\lambda)$.
The last $4s$ have codegree at most $k$. Thus $|E_y|\ge n/3-O(n/q)$.

For any $y,z$ take $t=|N(y)\cap N(z)|/k\ge\lambda/k$ and apply (6)
of the unital proof to $1_{N(z)}-t$ on $N(y)$. For every exceptional
$u$ on a secant different from that of $y$, the summand in (6) is
$t^2|S^*_{yu}|\ge\lambda t^2$. The squared norm is at most $kt$.
Adding the $4s$ labels on the same secant gives
$m=O(k/(t\sqrt q))+4s=O(n/\sqrt q)$. This proves both inequalities
for large $q$, so the three classes and $3\mid n$ are necessary.

Finally, if the probabilities are flat then every neighbourhood
has exactly $k/3$ members of each class. Fix a class and let $f_L$
count its labels on secant $L$. Average the neighbourhood count over
all sign assignments of a fixed secant. Each label on another
intersecting secant is seen half the time, so $Tf=(2k/3)\mathbf1$
for the secant intersection matrix $T=B^TB-(q+1)I$, with $B$ the
point-secant incidence matrix. Since $BB^T=(q^2-1)I+J$, the possible
eigenvalues of $T$ are $(q+1)(q^2-1), q^2-q-2,-(q+1)$, all nonzero
for $q>2$. Thus $f$ is constant with value $4s/3$, impossible since
$4s$ is a power of two.
