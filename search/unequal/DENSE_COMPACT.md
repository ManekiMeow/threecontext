# Compact reflected flows between two tens

[The compact test](dense_compact.py) uses a degree multiset for each
side of a pair of positive tens. It works in any dimension, over either
field, with arbitrary probabilities and arbitrary third context size.
It also works for triangle-free extensions. Equal neighbor lists on one
side are impossible by [merger](TT_29.md).

The main simplification is to sample one neighbor of a given degree
at a time. This keeps the column's full list of neighbor degrees, but
avoids enumerating all ways those neighbors can share contacts with a
root. All sampling below means exact finite averages.

## Reflection and weights

Orient the two tens as $X,Y$, with third context $C$. Use both
orientations. Let $P_d,Q_e$ count vertices of degrees $d,e$ in $X,Y$.
Use the [reflected flows](EDGE_28.md)
$$
w_x=9p_x,\qquad
g_{xy}=\Re\langle y,(2\Pi_C-I)x\rangle\sqrt{p_y/p_x}
$$
for unit event vectors rephased to have positive state amplitudes.
Reflection fixes the state. On an incidence the projected inner
product vanishes by triangle freedom. Consequently
$$
\sum_y g_{xy}=1,\qquad \sum_{y\sim x}g_{xy}=-1,\qquad
w_x g_{xy}=w_y g_{yx}.
$$
For any $T\subseteq Y$ the contraction bound is
$$
\sum_x w_x\Big(\sum_{y\in T}g_{xy}\Big)^2\le\sum_{y\in T}w_y .
\tag{1}
$$
This is Bessel's inequality applied to the reflection of
$\sum_{y\in T}\sqrt{w_y}\,y$, taking real parts.

The weights on a side sum to nine and are at most one. For each
degree $d$, bound their sum at that degree by $P_d$ times the
following cap:
$$
\frac9{25}\ (d=1),\qquad \frac{19881}{23425}\ (d=2),\qquad
1\ (d=3,4),\qquad \frac{(d-1)(10-d)}{3(d+2)}\ (d\ge5).
$$
Use the [leaf bound](../audit30/input/inputs.md) and
[simplex inequality](SIMPLEX.md) for the first two. For neighbor
weight $a_x=\sum_{y\sim x}w_y$, the sector bound gives
$$
w_x\le F(a_x),\qquad F(a)=\frac{a(9-a)}{9+3a}.
$$
Indeed the weighted state components on the two neighbor lists of
$x$ and the remaining component are mutually orthogonal. Their
products with $x$ are $\sqrt{p_x},\sqrt{p_x},-\sqrt{p_x}$.
In units of $w$ their masses are $a_x,b,9-a_x-b$. Hence
$1/w_x\ge1/a_x+1/b+1/(9-a_x-b)\ge 1/a_x+4/(9-a_x)$.
Now $a_x\ge d-1$ and $F$ decreases past three, proving the last cap.
The test also sums the following tangents to the concave $F$ at
$z/2$ over roots of degree $d$, for $z=2d-2,2d-1,2d$:
$$
3(6+z)^2 w_x\le12z^2+(108-12z-z^2)a_x .
$$
The totals of $a_x$ are taken from the reverse orientation.

## Root and column classes

Label a root $x$ by its degree $d$ and, at level one,
$h=\sum_{y\sim x}(5-\deg y)$. Level zero omits $h$. Keep all possible
multisets of $d$ opposite degrees compatible with the label and
available counts $Q$. For a fixed label set $n=\sum_x w_x$.
Among rows $v\ne x$, group $i=(s,f)$ records the common-neighbor
count $s$ with $x$ and degree $f$ of $v$. Thus
$$
\max(0,d+f-10)\le s\le\min(d,f)-[d=f].
$$
Write $M_i=\sum_x w_x |i(x)|$, so
$\sum_{i:f_i=f}M_i=(P_f-[d=f])n$.

For ordered pairs $(x,y)$ with this root label a column class $c$
records the incidence $\eta=[x\sim y]$, degree $e$ of $y$, and
the full multiset $t$ of degrees of its neighbors. Its multiplicities
$t_f$ satisfy $t_f\le P_f$, $t_d\ge\eta$ and
$P_d-t_d\ge1-\eta$. Require some compatible root multiset to allow
the analogous incidence or nonincidence with a degree-$e$ column.

For each class use three moments
$$
(u_c,z_c,b_c)=\sum_{(x,y)\in c} w_x(1,g_{xy},g_{xy}^2).
$$
Their matrix with rows $(u_c,z_c),(z_c,b_c)$ is positive semidefinite.
Counting and the flux identities give
$$
\sum_{c:\deg y=e}u_c=Q_e n,\quad \sum_c\eta u_c=dn,\quad
\sum_c z_c=n,\quad \sum_c\eta z_c=-n.
$$
Level one also imposes $\sum_c (5-e)\eta u_c=hn$.
Over all root labels, the total of $\eta u_c$ for columns of degree
$e$ is the sum of their neighbor weights, at most $eQ_e$.

## Sampling one neighbor

For each degree $f$ put $m_f=t_f-\eta[f=d]$. If $m_f>0$,
sample $v$ uniformly among those $m_f$ neighbors of $y$ other
than $x$ of degree $f$. Denote the probability that $v$ lies in
group $i=(s,f)$ by $q_i(x,y)$. This requires
$s\ge\eta$ and $f-s\ge1-\eta$. Use the three moments
$$
(j_{ci},k_{ci},l_{ci})=
\sum_{(x,y)\in c} w_x q_i(x,y)(1,g_{xy},g_{xy}^2).
$$
Again the two-by-two matrix is positive semidefinite. For **each**
represented $f$, summing over its groups recovers $(u_c,z_c,b_c)$.
Since $m_f q_i(x,y)$ counts the actual group members adjacent to
$y$, each group satisfies
$$
\sum_c m_f j_{ci}=f M_i,\qquad
\sum_c\eta m_f j_{ci}=s M_i.
$$
Omit terms for absent degrees. Set
$$
Z_i=\sum_c m_f k_{ci},\qquad
E_i=\sum_x w_x\sum_{v\in i(x)}
  \Big(\sum_{y\sim v}g_{xy}\Big)^2.
$$
The first expression is the corresponding sum of first powers.
Cauchy gives $Z_i^2\le M_i E_i$ with both diagonals nonnegative.

For each endpoint label on $Y$, (1) on singletons bounds the total
$b_c$ ending at that label by its weight in the reverse orientation.
For each degree $f$ on $X$, apply (1) to the neighbor lists of its
vertices. Sum $E_i$ with $f_i=f$ over root labels and add $n$ from
each degree-$f$ root label, since the incident flux of the root is
$-1$. The result is at most the total neighbor weight of degree-$f$
vertices, again known from the reverse orientation.

Finally, match both orientations by the endpoint labels and incidence.
Match the total of $z_c$ and the total of
$$
\sum_i (s_i-\eta)m_{f_i} k_{ci}.
$$
Indeed the latter weights each pair's flux by the number of simple
three-step paths between its endpoints. For each $v\sim y$ other
than $x$ the intermediate column can be any of the $s_i$ common
neighbors of $x,v$ except $y$ itself on incidence. Reversal preserves
both this count and the flux.

The [integer residual test](TT_30.md) still uses coordinate bound 100.
In particular $n\le9$, $M_i,u_c\le90$, $b_c\le9$ and $E_i\le90$
by (1). The sampled moments have $j_{ci}\le u_c$, $l_{ci}\le b_c$
because the sampling probabilities are at most one. All off-diagonal
bounds follow from the corresponding two-by-two matrices.
