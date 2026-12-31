# A shared matrix inequality for both routes

Let $G$ prescribe orthogonality on four disjoint covers of size $d$.
Write $x\sim y$ for an allowed contact between distinct vertices.
A colouring is a set of four pairwise contacting vertices meeting
every $d$-clique. In a realization there may be additional
orthogonalities. Each $P_v$ is an orthogonal projection of rank $r$
in dimension $D$. Write $\tau=\operatorname{tr}/r$.

## A pair and all the bases it still needs to hit

Fix $x\sim z$. Let $N$ be their common contact set, split into $C$
and $F$ by the two remaining covers. Let $\mathcal B$ be the set of
$d$-cliques missing both endpoints, including those two covers. Choose
any probability vector $p$ on $\mathcal B$. Put
$$
 w_y=\sum_{B\ni y}p_B,\qquad
 \lambda(p)=\max_{S}\sum_{y\in S} w_y ,
$$
where $S$ ranges over the empty set, singletons in $N$ and contacting
pairs in $C\times F$. This is the maximum probability of hitting a
random row with a compatible selection from $N$. It is at most one
because no such selection hits a row twice.

**The pair extends to a colouring iff $\lambda(p)=1$ for every $p$.**
In fact it suffices to test one distribution positive on every row.
Hitting both remaining covers requires a pair, and all other bases
either contain an endpoint or are among the rows. On Route A the
uniform distribution on the two remaining covers gives $\lambda\le1/2$.
On Route B every pair still admits $\lambda<1$. Minimizing $\lambda$
is a linear program whose constraints involve at most two vertices
at a time.

## From the graph to shared projector products

For every representation, including $D>dr$, one has
$$
 A_{xz}=\sum_{y\in N} w_yP_y,\qquad
 0\preceq A_{xz}\preceq\lambda(p)I.                         \tag{1}
$$
Indeed, for $0<t<\lambda$ take the vertices of $C$ with $w_y>t$
and those of $F$ with $w_y>\lambda-t$. These form an orthogonal
clique since a cross contact would violate the definition of
$\lambda$. Integrating its projection sum gives (1). When $\lambda=0$
the sum is zero.

In the notation of the [path matrices](dimension_paths.md), (1)
implies the following simultaneous inequalities for **every** root
projection $Q$, with the same self-adjoint middle factors $W_i$ in each block.
$$
 \boxed{\quad
 \sum_{y\in N}w_y M_{Q,P_y}\preceq \lambda(p) M_{Q,I},\qquad
 M_{Q,R}[i,j]=\operatorname{Re}\tau(QW_i R W_j).
 \quad}                                                     \tag{2}
$$
Take the quadratic form on any real linear combination $W$ of the
$W_i$ and use $\tau(QW(\lambda I-A_{xz})W)\ge0$. This is a weighted
combination of clique constraints already available in the full
relaxation. Its use is to select and combine those constraints without
distinguishing the two routes.

There is a second relation with completely fixed endpoints. With
$R_B=I-\sum_{y\in B}P_y$, completeness with the unused space included
gives
$$
 P_x A_{xz} P_z=P_xP_z-\sum_B p_B P_x R_B P_z .             \tag{3}
$$
Every term outside $N$ vanishes between $P_x$ and $P_z$. At $D=dr$
all $R_B$ vanish. The same trace of a word in (2) and (3), including
its cyclic rotations and its reversal after taking real parts, must be given the same
value at every root. In particular roots $Q$ other than $P_x,P_z$
are relevant.

For example, set $m=|\mathcal B|$ and take $p$ uniform. If the pair
does not extend, (1) gives the integer gap
$$
 \sum_{B\in\mathcal B}\left(I-\sum_{y\in B\cap N} P_y\right)
 \succeq I .
$$
At $D=dr$ this operator has zero compression **between** $P_x$ and
$P_z$ by (3). There is no contradiction for a single pair. An
off-diagonal matrix element of a positive definite operator can vanish.

## Quantitative consequence

Put $s=\|P_xP_z\|$ and $\delta=D/r-d$. At $\delta=0$, (1) and (3)
give
$$
 s\le \frac{\lambda}{2-\lambda}.
$$
Indeed choose unit vectors $u,v$ in the two endpoint ranges with
$\langle u,v\rangle=s$. Since $\|2A_{xz}-\lambda I\|\le\lambda$,
we have $(2-\lambda)s\le\lambda$. For the uniform distribution on
two covers and $k$ further blocking rows this recovers the
[common-neighbour bound](pair_cover.md) $(k+1)/(k+3)$.
Optimizing the row weights can discard irrelevant rows.

Here is a version allowing unused dimensions. Set
$a=\lambda/(2-\lambda)$, $p_{xz}=\tau(P_xP_z)$ and
$e(v,B)=\tau(P_vR_B)$. Then
$$
 \boxed{\quad p_{xz}\le a^2+
 \frac{2}{(2-\lambda)^2}
 \sum_B p_B\big(e(x,B)+e(z,B)\big)
 \le a^2+\frac{4\delta}{(2-\lambda)^2}.\quad}              \tag{4}
$$
Apply (3) to each principal pair $u_i,v_i$ between the two ranges.
Its singular value $s_i\in[0,1]$ satisfies
$$
 (2-\lambda)s_i-\lambda
 \le \sum_B p_B(\|R_Bu_i\|^2+\|R_Bv_i\|^2).
$$
Use $s_i^2-a^2\le(1+a)(s_i-a)$ for $s_i\ge a$.
For $s_i<a$ the desired bound on $s_i^2-a^2$ follows from
nonnegativity of the error. Sum over the orthonormal principal pairs
and divide by $r$. Finally $0\le e(v,B)\le\tau(R_B)=\delta$.

## What optimizing the weights changes

The [exact check](shared_paths.py) computes $\min_p\lambda(p)$ at
every contacting group pair of the two [Route B examples](route_b_examples.py).
The size-16 graph uses two orthogonal clones per group. Combine their
projections to give rank $2r$ on the eight-group covers. The choice
of a clone does not affect hits because each full row contains both
clones or neither.

| Cover size | Pairs at 0 | At 1/2 | At 4/7 | At 2/3 | At 3/4 |
|---|---:|---:|---:|---:|---:|
| 8 | 26 | 128 | 0 | 60 | 2 |
| 16 | 0 | 136 | 2 | 45 | 32 |

For pairs 021 with 330 or 331 in the second graph, the best uniform
distribution on **any subset** of the rows gives $2/3$. Reweighting
gives $4/7$, improving the overlap cap from $1/2$ to $2/5$.
For each upper certificate the checker finds a multiset of rows
with the claimed maximum hit rate. For the matching lower certificate
it finds a multiset of compatible selections that hits every row
at least that often. Averaging over any distribution on the rows
then gives the lower bound.

At exact cover dimension and for a fixed group $x$, summing normalized
squared overlaps with a full row missing $x$ must give one. This uses
the group rank for normalization. The smallest sum of the squared
caps over such choices is zero in the first graph and $2/9$ in the
second. Thus the same test rules out equality on both examples.
The [exact rank bounds](orthogonal_rank.md) give more information
on the amount of unused space.

## The all-dimensions question

**The proposed implication fails on both routes.** Feasibility of the
[shared path relaxation](dimension_paths.md) at $D/r=d$, even imposing
every full basis identity through degree four and allowing every clique
remainder at both endpoints, need not give an allowed pair with
$\min_p\lambda(p)=1$.

The [Hermitian unital example](shared/unital.md) has minimum score
$1/2$ at every contact. A [six-sector construction](shared/route_b_lift.md)
gives contacting transversals, all missing the same full basis, with
minimum scores at most $2/3$. Every allowed contact has positive
second moment in both examples. These are formal moment tables.
The [dimension-64 and dimension-192 examples](four64/README.md) answer the question for genuine rays. See the [scope and exact
checks](shared/README.md) for what survives adding repeated-vertex
identities of rays.

A [cycle cancellation example](cycle_cancellation.md) rules out one
shortcut. Even with three labels fixed, summing over the last label
can give zero for every choice and every order in a colourable
realization. The separate middle labels and the positive semidefinite
conditions on them carry information that these sums lose.
