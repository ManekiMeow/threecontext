# No two disjoint two-edge paths from a ten to an eleven

In the setting of [the four-low bound](FIVEANY.md), take the target
column side to have size eleven. Four rows of a ten cannot have column
neighbourhoods $12,23,45,56$. Here each two-digit string specifies a
pair of column indices. This statement concerns any triangle-free extension,
over the real or complex numbers and in every dimension.

**Proof.** Apply [Theorem 3.93ae's test](../../exclusions/57-two-paths.md)
with the following changes. The other six rows all have degree at least
three by the four-low bound. There are five unlisted columns and their
deficit in units $1-9p$ is at most two. If the marked remaining row sees
the subset $M$ of the six listed columns, the sum $z$ over its unlisted
neighbours therefore satisfies
$$
\max(0,1-|M|)\le |z|^2\le5,\qquad
|z|^2+\sum_{j\in U}t_j\le9
$$
in the notation and scaling of that proof. The column version of the
forest inequality now has five remaining columns. For $R$ their sum,
$8[PR,\Pi_{\rm row}R]\le 4|R|^2$ expands to
$$
12\sum_{j\in U}t_j-4|\psi|^2
-8\sum_{i\ne j\in U}[P_i,T_j]\ge0 .
$$
No other condition changes. In particular the row side is still a ten
and the 21 masks, symmetry group, projection identities and 44 positive
semidefinite blocks are unchanged. [The checker](two11.py) inherits the
original model, replacing its local conditions as just specified.
[The certificate](two11.json.gz) has strictly negative constant plus ten
times its absolute residual sum, verified by integer arithmetic.

## The four-low configurations

Consequently **four low rows of a ten towards an eleven must have at
least seven distinct neighbours**. Their pairs, drawn as edges between
columns, are either four disjoint edges or one two-edge path and two
disjoint edges. Here is the rest of the argument, including a possible
triangle that needs care when the target is no longer a ten.

The singleton bound and the simplex bound exclude a singleton among four
low rows. The pairs are distinct by merging, since $3Q<1/3$. A three-edge
star and a three-edge path are impossible by
[Theorem 3.93t](../../exclusions/42-degree-two-star.md) and
[Theorem 3.93u](../../exclusions/43-degree-two-path.md), both of which
only need the source ten. It remains to exclude a triangle together with
a fourth low row.

Suppose three of the pairs form a triangle. No other row can touch its
three columns. Indeed, if one did, its contacts among the three columns
have mask $1,3$ or $7$ up to relabelling. For each mask,
[triangle.py](triangle.py) checks an [integer certificate](triangle.json.gz)
using the same Gram and forest inequality as [above](FIVEANY.md), on
four rows and three columns, with row equations only for the triangle.
All three tests give strict contradictions.

Hence the sum $X$ of the three triangle row vectors equals the sum of
the three column vectors. Each has inner product with the other equal to
its squared norm by the state equations on both sides. Write $Y=\psi-X$
and let $P$ project to the third context, $T$ to the column context. For
either group of $k=3,7$ rows with sum $Z=X,Y$ respectively, $TZ=Z$. Thus
Cauchy gives
$$
k\|Z\|^2\ge\|2(P+T)Z-Z\|^2
=\|Z\|^2+8\|PZ\|^2\ge\|Z\|^2+8\|Z\|^4 .
$$
The two upper bounds $(k-1)/8$ on the masses sum to one, so equality
holds throughout. In each group the reflected vectors
$2(P+T)f_i-f_i$ coincide by equality in Cauchy. Their squared norms are
$p_i$, giving probabilities $1/12$ on the triangle and $3/28$ on every
other row. Since $3/28>Q$, there is no fourth low row. This part of the
argument works for every target size. It leaves an isolated
triangle for the analysis below.

Every component with three or more edges contains a connected three-edge
subgraph, so all components among four low rows have at most two edges.
The first result in this note excludes the final configuration of two
disjoint two-edge paths.

## A triangle alone requires at least twelve events on the third side

In fact the preceding argument excludes a triangle by itself whenever
the third context $B$ has size at most eleven, including $(10,10,11)$.
Equality for $X$ also gives $\Pi_B X=\psi/4$. Thus every positive
$b\in B$ has $(f_b,X)=p_b/4>0$ and must meet both a triangle row and
a triangle column. Among the three rows and three columns, the only
row-column noncontacts form a perfect matching. Triangle freedom therefore
forces $b$ to meet exactly one row and its matched column.

The three classes of $B$ obtained this way each have mass $1/3$. Indeed,
the sum of $(f_b,X)=p_b/4$ over one class is the state product with
its unique triangle row, namely $1/12$. Each class needs at least three
events. If a class had exactly three, all three probabilities would be
$1/9$. Such a $b$ must have row-neighbourhood mass $1/3$. To see this,
let $u,v$ be the row and column neighbourhood masses. The corresponding
sums and the residual in the state are mutually orthogonal and pair with
$f_b$ to $p_b,p_b,-p_b$. Bessel gives
$$
9=1/p_b\ge1/u+1/v+1/(1-u-v)\ge9,
$$
so equality forces $u=v=1/3$. Yet $u=1/12+k(3/28)$ for some integer
$k$ by the row probabilities above. Equality would need $k=7/3$.
Each class thus contains at least four positive events.
