# A linear dimension bound from common neighbours

Here is a short way to recover the **exact integer minima** of both
[Route B examples](route_b_examples.py). It uses pair overlaps, three
linear inequalities and a handful of nonnegative integer multipliers.
All cliques below are in the prescribed orthogonality graph $G$.
$H$ is its complement. Extra orthogonalities are allowed.

Assign each vertex a rank-$r$ projection $P_x$ in dimension $D$.
Put $\tau=\operatorname{tr}/r$, $\delta=D/r-d$ and
$p_{xy}=\tau(P_xP_y)\ge0$. Use $d$ for the size of the cover cliques.
Set $p_{xx}=1$ and $p_{xy}=0$ on $G$. For sets write $p(A,B)$ for
the sum over ordered pairs in $A\times B$. For a clique $B$ put
$P_B=\sum_{y\in B}P_y$, $R_B=I-P_B$ and
$$
 e(A,B)=\sum_{x\in A}\tau(P_xR_B)=|A|-p(A,B).
$$
The first two inequalities follow immediately from projections.

* **b.** $p(x,A)\le1$ for every clique $A$.
* **d.** $e(A,B)\le\delta$ for every clique $A$ and $d$-clique $B$.
  Indeed $\tau(P_A R_B)\le\tau(R_B)$. Smaller cliques $A$ matter,
  even when they are not contained in any $d$-clique.

## The third inequality

Choose a vertex $x$, a clique $Y$ missing $x$, and two cliques $B,C$
disjoint from $S=\{x\}\cup Y$. Put
$$
 N=N_H(x)\cap\bigcup_{y\in Y}N_H(y).
$$
Suppose $N\cap B$ and $N\cap C$ are disjoint and their union is a
clique. Then

$$
 \boxed{\quad \textbf{p.}\qquad
 9p(x,Y)\le 1+4\big(e(S,B)+e(S,C)\big).\quad}
$$

In particular two complete expansions force $p(x,Y)\le1/9$.
This bounds the **sum** over $Y$, which can be stronger than bounding
each pair separately. It also accounts for the unused dimensions
in incomplete orthogonal representations.

To prove it, take an orthonormal eigenbasis $u_i$ of $P_xP_YP_x$
on the range of $P_x$. Write $s_i=\|P_Yu_i\|$. For $s_i>0$ the vectors
$v_i=P_Yu_i/s_i$ are orthonormal and $\langle u_i,v_i\rangle=s_i$.
Between these two spaces $P_B+P_C$ can be replaced by the projection
$A$ onto the indicated common neighbours. All other terms vanish.
Thus for a positive $s=s_i$ with $u=u_i,v=v_i$,
$$
 2s=\operatorname{Re}\langle u,(A+R_B+R_C)v\rangle
 \le\frac{1+s}{2}+
 \frac12\sum_{R=R_B,R_C}\left(\|Ru\|^2+\|Rv\|^2\right).
$$
Here $2A-I$ has norm one. The error sum dominates $3s-1$ and hence
$(9s^2-1)/4$ for $0\le s\le1$. For $s=0$ the last lower bound is
negative, so no $v$ is needed. Sum and divide by $r$. The sum of
$s_i^2/r$ is $p(x,Y)$, and orthonormality bounds the errors by
the stated deficits.

## Recovering the two dimensions

Use 32 groups of vertices as in [the exact rank proof](route_b_exact.py).
The groups have one vertex in the first graph and two mutually
orthogonal clones in the second. Summing the projections in each group
replaces rank $r$ by $q=r$ or $2r$, respectively. Both grouped problems
have $d=8$ and $\delta=D/q-8$.

| Graph | Inequalities used | Result of addition | Lower bound on $D/r$ | Minimum for rays |
|---|---:|---|---:|---:|
| First | 26 | $42\delta\ge44$ | $190/21$ | 10 |
| Second | 20 | $33\delta\ge30$ | $196/11$ | 18 |

The [explicit assignments](route_b_rank.py) give the matching integer
upper bounds. The [coupled projection proof](orthogonal_rank.md) gives
stronger bounds when $r$ is allowed to grow.

The [certificate](pair_cover.json) gives one row per inequality,
starting with its positive multiplier, then its letter and arguments
in the order above. For **p** the arguments are $x,Y,B,C$.
After moving all pair terms to the left, the checker verifies that
their coefficients are nonnegative. They can therefore be dropped.
Reproduce with only the Python standard library.

~~~sh
python3 ks/pair_cover.py
~~~

[The optional search](pair_cover_search.py) enumerates eligible rows
and uses a linear program to find multipliers. Its numerical objective
is not used in verification.

## A general overlap cap with further bases

For four complete covers, let $x,y$ be in different covers. Suppose
no transversal containing them hits a given list of contained bases.
Let $k$ count the bases in the list missing both. Then
$$
 \boxed{\quad |\langle x,y\rangle|\le\frac{k+1}{k+3}.\quad}
$$
This gives $1/3,1/2,3/5,2/3$ for $k=0,1,2,3$. For higher rank it
bounds $\|P_xP_y\|$. The [exclusive-vertex count](pair_labels.md)
improves this for every $k\ge2$, beginning with $7/13$ and $7/11$.

Indeed use the two remaining covers and the $k$ bases as expansions
between unit vectors $u,v$ in the two ranges. Only common neighbours
matter. A common neighbour in the first remaining cover that belongs to
$m$ of the $k$ bases is counted once in each class $0,\ldots,m$.
In the second remaining cover use classes $k-m,\ldots,k$.
Each class is orthogonal. A cross pair sharing a class has membership
counts summing to at least $k$. Either it shares a basis or a contact
would complete the forbidden transversal. Thus the sum of the $k+1$
class projections, divided by $k+1$, is a positive contraction $T$.
All multiplicities agree with the expansions, so
$$
 \langle u,Tv\rangle=\frac{k+2}{k+1}\langle u,v\rangle.
$$
Now $2T-I$ is a contraction. This proves the bound.

More generally, weight any cliques disjoint from $x,y$ by nonnegative
numbers summing to one. Restrict their weighted projector sum to
common neighbours by deleting the other summands. If this positive
operator has norm at most $b\le1$, complete expansions give
$\|P_xP_y\|\le b/(2-b)$ by the same calculation, with zero immediate
when $b=0$. One may use the [weighted theta bound](dimension_bounds.md)
on the common neighbourhood. For incomplete expansions and singleton
endpoints, the preceding proof gives
$$
 p_{xy}\le\left(\frac b{2-b}\right)^2+
 \frac{2}{(2-b)^2}\sum_B\lambda_B e(\{x,y\},B).
$$
Indeed $(2-b)s-b$ is at most the weighted error sum in the proof
of **p**. Multiply the positive part by $2/(2-b)^2$ to dominate
$s^2-(b/(2-b))^2$. The same statement with $y$ replaced by a clique
$Y$ holds if the norm bound uses the union of its neighbour sets
as in **p**.
