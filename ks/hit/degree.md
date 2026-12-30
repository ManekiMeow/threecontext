# How many neighbours does a failed extension require?

**Theorem (computer-assisted).** Let $G$ prescribe orthogonality on
four disjoint cliques of size $d$ and fix a vertex $x$. Let $m$ count
its allowed neighbours, meaning vertices $v\ne x$ with $xv\notin G$.
Suppose no transversal through $x$ avoiding all prescribed edges
meets $k$ specified further $d$-cliques missing $x$. For every
representation by rank-$r$ projections in dimension $D$ respecting
these edges, write $\delta=D/r-d$. Then

| Extra cliques $k$ | Bound on $\delta$ | Minimum $m$ if $D=dr$ |
|---:|---:|---:|
| 1 | $\delta>(87-4m)/364$ | 24 |
| 2 | $\delta>(281-16m)/1469$ | 19 |
| 3 | $\delta>(233-16m)/1526$ | 15 |
| 4 | $\delta>(89-8m)/879$ | 12 |

These bounds apply in every dimension. For the first two rows, the
last column uses the additional counting arguments below. They give
$\delta>1/2308$ at $k=1,m\le23$ and $\delta>1/1697$ at $k=2,m\le18$.

For example, if in a union
of four bases a ray sees 14 or fewer rays across the other three,
it can be included in a transversal meeting **any three** further
bases. For a graph that forbids such an extension at this degree,
$D/r>d+1/170$ even if extra orthogonalities are allowed. The
[short-support result](../hit4/README.md) already guarantees those
three hits for rays by the pigeonhole principle. The present theorem
extends the degree bound to arbitrary rank and gives an explicit
penalty in dimension away from complete measurements.

In an obstruction given by a list of cliques, take $k$ to be the
number of listed cliques **missing** $x$. A transversal through it
automatically hits the others. Thus a repeated vertex may have a
large degree requirement even when the list is long.

## Eliminating the ambient dimension from the trace estimate

Use the [full-row construction](hidden.md). Put $s=D-dr$.
Let $W$ project onto the intersection of the root range with the
spans of the other three covers and the $k$ further cliques. Put
$q=\operatorname{rank}W\ge r-(3+k)s$. For now suppose $q>0$.
Retain exactly those vertices of the three other covers with
$WP_v\ne0$. Let $n$ count them. Thus $n\le m$ and with the trace
$\tau=\operatorname{tr}/q$ we have
$$
 N=\sum_{v\ \mathrm{retained}}\tau(P_v)=nr/q,\qquad
 g=s/q .
$$

As before, group vertices by their cover and their memberships in
the $k$ cliques. Retained and unretained groups are separate.
Unretained vertices of multiple memberships are grouped by their
exact set of memberships alone. All grouped sums are projections.
For $k=4$ two different groups of unretained vertices with multiple
memberships may have disjoint masks. In that case the verifier
allows them to be in contact.
For every additional clique let $J$ be the identity minus the sum of
its **full** groups. This unused projection satisfies $\tau(J)=g$.
For any sum $B$ of the retained groups of one cover or one additional
clique we have
$$
 \tau(BJ)\le g .
$$
Indeed $0\preceq JBJ\preceq J$. This is where the proof accounts
for all the unretained vertices without using their individual ranks.

The key change to the earlier test is to require every trace word
to contain $W$ or a retained group projection. Then
$$
 |\tau(X_1\cdots X_\ell)|\le \max(1,N),
$$
by starting at this factor and bounding the operator norm of the
others by one. This can be much smaller than $D/q$.

Use exactly the same cover and clique identities at $W$, triangle
zeros, reflection bound for neighbours carrying all $k$ labels, and
nonnegativity of four-letter words with equal opposite letters as in
[the earlier test](hidden.md). Keep the same exterior projections
$Q,R$ in the Gram matrices $\operatorname{Re}\tau(QX_iRX_j)$.
If either exterior projection is a linear combination of retained
groups and $W$, keep the full set of middle letters. Otherwise
restrict the middle letters to $W$ and the retained groups. For
$k=4$ shrink the full list further to $I,W$ and the retained groups
unless one exterior projection is $W$ or $I$. Each matrix remains a
principal submatrix of a Gram matrix. The verifier
checks the required occurrence in every word. Average over cover and
clique permutations as before.

## Integer certificate and dimension bound

The four tests prove
$$
 2(N+a g)>t,\qquad
 (k,t,a)=(1,87/2,4),\ (2,281/8,4),\ (3,233/8,8),\ (4,89/4,32).
$$
Add the contrary inequality to the system. Every moment and the
additional scalar $g$ then have absolute value at most $\lceil t/2\rceil$.
The [checker](hidden.py) uses the same integer sum of squares with a
worst-case bound for all residual coefficients. Run
`python3 -I ks/hit/hidden.py` from the repository root.
These four tests use `degree1.xz` through `degree4.xz`.

For convenience the stored witnesses use $\lfloor t\rfloor$
in the last row $\lfloor t\rfloor-2N-2ag\ge0$. Raising the constant
to $t$ changes only the coefficient of $\tau(W)=1$. If $b$ is the
upper bound using the rounded constant and the final moment limit
$\lceil t/2\rceil$ (raised from 11 to 12 in the fourth test),
$\lambda$ the multiplier of that row and $e=2,8,8,4$ respectively,
the verifier checks $eb+\lambda<0$ exactly.

Combining the strict inequality with $n\le m$ and the lower bound on
$q$ yields
$$
 2mr+2a s>tq\ge t(r-(3+k)s)
 \quad\Longrightarrow\quad
 \boxed{\delta>\frac{t-2m}{2a+(3+k)t}}.
$$
If $q=0$ then $\delta\ge1/(3+k)$, already strictly greater than
the right-hand side. This proves the four linear estimates.

## An extra neighbour for one clique

We first raise the bound to **23** for $k=1$, before treating the next integer below.
In fact if $m\le22$ we have $\delta>3/1484$.
When $q=0$ this follows from $\delta\ge1/4$. When $n\le21$
the first degree estimate with $n$ in place of $m$ gives at least
$\delta>3/364$. This leaves $n=m=22$.

One of the three other covers contains at least eight retained
vertices. Designate it as the first cover and average only over
the two remaining covers. The normalized trace of the retained
projection in this first cover is at least $8r/q\ge8$.
With this extra inequality the test **degree8** proves
$16(N+4g)>355$ using a residual bound of $23$.
Consequently
$$
 352r+64s>355q\ge355(r-4s),
$$
which gives the claim.

## Two cliques with only eighteen neighbours

For $k=2$ the minimum $m$ at $D=dr$ improves to **19**.
In fact $m\le18$ implies $\delta>1/1697$.
It suffices to treat $q>0$ and $n=m=18$. If $q=0$ then
$\delta\ge1/5$, and for $n\le17$ the symmetric two-clique
estimate with $n$ in place of $m$ gives $\delta>9/1469$.

Suppose $18(N+4g)\le325$. A retained vertex is called exclusive
if it belongs to exactly one of the two cliques. Use the same
trace model with three additional tests.

* **exclusive** fixes the first label while averaging over all
  covers. It excludes normalized trace at least five for the sum
  of all retained projections carrying just this label. Hence each
  clique has at most four exclusive vertices.
* **seven** fixes the first of the three other covers while
  averaging over the two labels. It excludes retained trace at
  least seven in that cover. Thus each cover has at most six
  retained vertices, hence exactly six since $n=18$.
* **even** takes the same symmetries with the normalized retained
  trace of the first cover now fixed to $N/3$. It excludes
  normalized trace at least four on vertices carrying zero
  or two labels in that cover.

Here each retained vertex contributes $r/q\ge1$ to the normalized
trace. The covers therefore contain at least three exclusive
vertices each, giving at least nine and contradicting the upper
bound of eight.

The three integer checks use a moment bound of 19. They replace
$36$ by $36+1/9$ in the penultimate inequality
$36-2N-8g\ge0$, by adjusting its root coefficient as above.
We conclude
$$
 324r+72s>325q\ge325(r-5s),
$$
giving the stated gap.

## One clique with twenty-three neighbours

The minimum $m$ at $D=dr$ improves further to **24** for $k=1$.
If $m\le23$ then $\delta>1/2308$. As before the cases $q=0$ and
$n\le22$ already follow from the previous estimates, which only
need the retained count. Thus suppose $n=m=23$.

For the three other covers let $A_i$ be the retained vertices in
the additional clique, $B_i$ the remaining retained vertices,
$n_i=|A_i|+|B_i|$, $c_i=|A_i|$, and $c=\sum_i c_i$.
Suppose
$$
 24(N+4g)\le553 .
$$
Six integer certificates use the same moment model. In each, raise
$46$ to $46+1/12$ in $46-2N-8g\ge0$. This is the penultimate
inequality for the named tests and the last inequality for the three
numerical tests. Use the moment bound 24.

* **nine** fixes the first cover and excludes retained normalized
  trace at least nine there. Since $r/q\ge1$ this gives
  $n_i\le8$ for all $i$. Relabel so $(n_1,n_2,n_3)=(7,8,8)$.
* The remaining tests do not average over covers. **four** and
  **five** fix the retained traces in the first two covers to
  $7N/23,8N/23$. They exclude $\tau(A_1)\ge4$ and
  $\tau(A_3)\ge5$, respectively, using sets for projection sums.
  Thus $c_1\le3$ and $c_2,c_3\le4$ by exchange of the last covers.
* If $c\ge10$, then up to that exchange the only possibilities for
  $(c_1,c_2,c_3)$ are **334**, **344**, **244**. The three
  corresponding tests exclude these counts. Each fixes the six
  normalized traces to the group sizes times $N/23=r/q$.

It remains to exclude $c\le9$. Consider matrices with real inner
product $\langle X,Y\rangle=\operatorname{Re}\tau(X^*Y)$.
Put $v_z=P_zW$ and $X_i=\sum_{y\in A_i}v_y$, so $W=\sum_i X_i$.
For $y\in A_k$ let $T_y$ be the projection sum of retained vertices
in the two remaining covers seeing $y$. They are mutually orthogonal
by the forbidden transversal, and all are outside the additional
clique. As in the reflection argument, expanding $W$ in both covers
gives
$$
 \|(2T_y-I)W-3v_y\|^2=1-9\|v_y\|^2 .
$$
The sum of $\|v_y\|^2$ over the retained clique vertices is one.
Thus $c=9$, with equality throughout and $2T_yW=W+3v_y$ for all
such $y$.

For $z\in B_j$, let $d_{zi}$ count the vertices of $A_i$ seeing $z$.
Multiplying the equality at $y$ by $P_z$ gives $P_zv_y=v_z/3$ when
they see one another. Otherwise $P_zv_y=0$. Since $v_z\ne0$, summing
over $y$ gives $d_{zi}+d_{zk}=3$ for the other two labels $i,k$.
In particular $d_{zi}d_{zk}\le2$.

Sum $2T_yW=W+3v_y$ over $y\in A_k$ and take the inner product with
$X_i$. The terms from $B_i$ vanish, and
$\langle X_i,v_z\rangle=d_{zi}\|v_z\|^2/3$ for $z\in B_j$.
Consequently
$$
 \frac{c_i c_k}{9}
 =\frac23\sum_{z\in B_j}d_{zi}d_{zk}\|v_z\|^2
 \le\frac43\left(1-\frac{c_j}{9}\right).
$$
But two counts $c_i,c_k$ must each be at least three since all
counts are at most four and they sum to nine. Those counts violate
$c_i c_k\le 4(c_i+c_k)/3$, a contradiction.

We conclude $552r+96s>553q\ge553(r-4s)$, giving the stated gap.

## All-dimensional nine-contact consequence

The argument for $c=9$ also shows, without any bound on $m$, that
the nine retained clique vertices must all belong to **one** cover.
Suppose at least two counts are positive. Choose the largest two
$c_i\ge c_k>0$. If $c_k\ge3$, the inequality
$c_i c_k\le 4(c_i+c_k)/3$ fails. If $c_k=2$, then $c_i\ge5$
and it fails again. If $c_k=1$, then $c_i\ge7$. Here
$d_{zk}\in\{0,1\}$, so $d_{zi}d_{zk}=2d_{zk}$.
Moreover
$$
 \sum_{z\in B_j}d_{zk}\|v_z\|^2
 =3\langle X_k,W-X_j\rangle=1/3 .
$$
The equality in the counting argument gives $c_i/9=4/9$,
a contradiction. This proves concentration in one cover. That
cover has no other retained vertices, as $W$ lies in the span
of these nine.

In particular when $D=dr$ and $x$ already lies in any transversal
of **actual** nonzero products, a failed extension to one further
clique needs at least ten neighbours of $x$ in that clique, in any
dimension and at any common rank.

## A gap in dimension thirteen for one prescribed clique

With one additional clique, the bound in every dimension and at every
common rank improves to
$$
 \frac Dr>d+\frac{157-12d}{640} .
$$
For $d=13$ this gives a gap of $1/640$.

Assume $q>0$ as in the [full-row argument](hidden.md) and use $W$ and $\tau$ from
there. As above let $c$ count the retained clique vertices. The
reflection estimate implies $c\ge9$.

When $c\ge10$, the normalized trace of the retained clique projection
is $cr/q\ge10$. The integer certificate [**one13**](check.py) then implies
$D/q>157/12$. Namely, replace 13 by $13+1/12$ on the right hand side
of the dimension constraint. The same integer combination has upper
bound, multiplied by 12,
$$
 12(-29294101905982278932 +14\cdot9423569153345)
 +335764091110981894144<0.
$$
Here 14 bounds the moments and the last summand is the multiplier on
the dimension constraint. Equivalently, if the checker returns
$A,E$ and the inequality multipliers are $z$, check
$12(A+14E)+z_{-2}<0$, indexing backwards from the last element.

When $c=9$, the concentration argument shows all retained vertices
in one cover belong to that clique. Thus no three retained vertices
in pairwise contact exist. Every retained vertex now satisfies
the same $1/3$ overlap bound by reflection, so each other cover
has at least nine retained vertices and $n\ge27$. Let $F$ sum the
retained projections and write $h=\operatorname{tr}(F^2)$.
The absence of contact triangles gives
$\operatorname{tr}(F^3)=3h-2nr$, by expansion. Hence
$h^2\le nr(3h-2nr)$, so $h\le2nr$ and
$D\ge(nr)^2/h\ge27r/2$. Again $D/q>157/12$.

Finally $q\ge r-4(D-dr)$ gives $12D>157(r-4(D-dr))$,
also true if $q=0$. Rearranging gives the stated result.
