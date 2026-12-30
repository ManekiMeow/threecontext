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
| 1 | $\delta>(87-4m)/364$ | 22 |
| 2 | $\delta>(281-16m)/1469$ | 18 |
| 3 | $\delta>(233-16m)/1526$ | 15 |

These bounds apply in every dimension. For example, if in a union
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
restrict the middle letters to $W$ and the retained groups. Each
matrix remains a principal submatrix of a Gram matrix. The verifier
checks the required occurrence in every word. Average over cover and
clique permutations as before.

## Integer certificate and dimension bound

The three tests prove
$$
 2(N+a g)>t,\qquad
 (k,t,a)=(1,87/2,4),\ (2,281/8,4),\ (3,233/8,8).
$$
Add the contrary inequality to the system. Every moment and the
additional scalar $g$ then have absolute value at most $\lceil t/2\rceil$.
The [checker](hidden.py) uses the same integer sum of squares with a
worst-case bound for all residual coefficients. Run
`python3 -I ks/hit/hidden.py` from the repository root.
The inputs are `degree1.xz`, `degree2.xz` and `degree3.xz`.

For convenience the stored witnesses use $\lfloor t\rfloor$
in the last row $\lfloor t\rfloor-2N-2ag\ge0$. Raising the constant
to $t$ changes only the coefficient of $\tau(W)=1$, while
$\lceil t/2\rceil$ stays the same. If $b$ is the upper bound with
the rounded constant, $\lambda$ the multiplier of that row, and
$e=2,8,8$ respectively, the verifier checks $eb+\lambda<0$ exactly.

Combining the strict inequality with $n\le m$ and the lower bound on
$q$ yields
$$
 2mr+2a s>tq\ge t(r-(3+k)s)
 \quad\Longrightarrow\quad
 \boxed{\delta>\frac{t-2m}{2a+(3+k)t}}.
$$
If $q=0$ then $\delta\ge1/(3+k)$, already strictly greater than
the right-hand side. This proves the theorem.
