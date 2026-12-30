# Transversals through one ray hitting one or two more bases

**Theorem (computer-assisted).** Consider four disjoint orthonormal bases.
A transversal selects one ray per cover with all six inner products nonzero.
Fix a ray $w$. A transversal through $w$ can hit

* any one further contained basis if $d\le13$,
* any two further contained bases simultaneously if $d\le8$.

There is also a graph-only quantitative version. Let $G$ prescribe
orthogonalities on four disjoint cliques of size $d$. A transversal
now need only avoid prescribed orthogonalities. Suppose no transversal
through a given vertex hits all of $k$ specified $d$-cliques missing it.
Assign rank-$r$ projections in dimension $D$ respecting $G$. Then
$$
 \boxed{\quad D/r>d+\frac{t-d}{1+(3+k)t}\quad}
 \qquad
 \begin{array}{ll}
 k=1,& t=25/2,\\
 k=2,& t=81/10 .
 \end{array}
$$
This gives a strict gap for $d\le12$ with one clique and for
$d\le8$ with two. The hypothesis only needs to hold at **one** root.
For instance at $d=8$ a failure with two cliques forces $D/r>8+1/415$.
The bound permits additional zeros.

## What an obstruction in dimension nine must look like

Return to rays. Suppose no transversal through $w$ hits two contained
bases. Denote their positive parts at $w$ by $S,T$, i.e. retain just
rays seeing $w$. Write $N$ for all rays seeing $w$ in the other three
covers. Then
$$
 16\le |N|\le20,\qquad
 10\le |S\cup T|\le11,\qquad 1\le |S\cap T|\le4.
$$
If the union has size 11 then the intersection has size exactly two.
In **each** of the other three covers $A$,
$$
 5\le |N\cap A|\le7,\qquad
 |S\cap T\cap A|\le2,\qquad
 2\le |(S\mathbin{\triangle}T)\cap A|\le3 .
$$
Here $\triangle$ is symmetric difference. For instance a ray seeing
only four members of one other basis can always hit any two further
bases in dimension nine. In a minimal obstruction with four blockers,
a ray shared by two has to pass all these tests for the other two.
In particular those other two must intersect as well.

## The projection model

For the rank version set $\delta=D/r-d\ge0$. At the root take the
subspace of its range orthogonal to the unused ranges of the three
other covers and the $k$ specified cliques. Each unused range has
dimension $\delta r$, since a clique has $d$ mutually orthogonal
rank-$r$ projections. Write $W$ for projection onto the subspace and
$q=\operatorname{rank} W\ge r(1-(3+k)\delta)$. If $\delta\ge1/(3+k)$
the claimed bound already holds. Otherwise use $\tau=\operatorname{tr}/q$.
In the ray setting $W=P_w$, $q=1$.

Retain only vertices $y$ in the other three covers with $P_y W\ne0$.
Group them by cover $i$ and by the set $M$ of specified cliques
containing them. Write $P_{i,M}$ for the sum of the projections in
the group, allowing the zero projection. Rows are the three cover
sums and the $k$ membership sums. Each row $B$ is a projection with
$BW=W$. In the membership sums the omitted vertices in the root cover
are automatically orthogonal to $W$.

Two distinct groups in the same cover, or sharing a membership bit,
are orthogonal. The trace of three group projections is zero whenever
they come from different covers and their membership sets together
contain all $k$ bits. Expand this trace over the original vertices.
A summand with all three pair contacts would give a transversal
through the root hitting every required clique.

There is one more constraint on a group $P$ with all bits set.
$$
 \tau(P)\ge9\tau(WP).
$$
Indeed, for each individual $y$ in it and unit vector $u$ in the
range of $W$, put $s=\|P_yu\|$. If $s>0$ let $v=P_yu/s$.
The common neighbours of the root and $y$ in the two remaining
covers form an orthogonal family, since a contact between them
would complete a forbidden transversal. Use their summed projection
$R$. We have $\langle u,Rv\rangle=2s$ by expanding $u$ in each
cover. It suffices that $u$ is perpendicular to both unused ranges.
Now $\langle u,(I-R)v\rangle=-s$. Cauchy–Schwarz on the projection
and its complement gives $3s\le1$. Thus
$\operatorname{tr}(WP_y)\le r/9$ by the rank of $P_y$. Sum over $y$.

## Moment certificates

Use the real traces of cyclic products of up to four projections,
as in [the coupled path bound](../dimension_paths.md). Reverse words
freely, remove identities and adjacent repeats including at the join,
and impose the zeros above. The empty word is $\tau(I)=D/q$ and
$\tau(W)=1$. Average over permutations of the covers other than
the root cover, fixing the distinguished one for the individual
cover tests. Average also over permutations of the $k$ membership bits.
Only moments are averaged. There is no symmetry assumption on the rays.

The checker uses the equalities $\tau(W(I-B)XY)=0$ for the rows $B$,
with $X,Y$ any group projections, $I$ or $W$. It also uses the
projections $I-B$ and $B-W$. With $Q,R$ chosen among any of these
projections, $I,W$ or the groups, the matrix
$$
 M_{X,Y}=\operatorname{Re}\tau(QXRY)
$$
is positive semidefinite by the Hilbert–Schmidt Gram representation
of $QXR$. In addition $\tau(QPRP)\ge0$ for any three projections.

In [check.py](check.py), each case tests the impossibility of the
listed extra inequalities. Let $u,c,n$ denote the normalized traces
of the union, the intersection and all retained groups respectively.
For an individual cover $a$ counts all retained groups, $b$ the
intersection and $x$ the exclusive members. All these traces reduce
to counts for rays.

| Test | $k$ | Upper bound on $D/q$ | Other assumptions being excluded |
|---|---:|---:|---|
| one25 | 1 | $25/2$ | — |
| one13 | 1 | 13 | $u\ge10$ |
| two81 | 2 | $81/10$ | — |
| small, large | 2 | 9 | $u\le9$ or $u\ge12$ |
| shared | 2 | 9 | $c\ge5$ |
| low, high | 2 | 9 | $u\ge11$ with $c\le1$ or $c\ge3$ |
| minste, maxste | 2 | 9 | $n\le15$ or $n\ge21$ |
| minpart, maxpart | 2 | 9 | $a\le4$ or $a\ge8$ |
| cap | 2 | 9 | $b\ge3$ |
| minxor, maxxor | 2 | 9 | $x\le1$ or $x\ge4$ |

In the two nonintegral cases the code also includes the ceiling of
the bound, used to control rounding. For each certificate take an
integer combination of the equalities, a nonnegative integer combination
of the inequalities, and a sum of squares $v^TMv$. The result must be
nonnegative. The checker expands it as $A\tau(W)+\sum_i c_i z_i$.
Every moment has absolute value at most $D/q$ by operator norm.
With the integer upper bound $d_0$ it verifies $A+d_0\sum_i|c_i|<0$.

Thus $D/q>t$ in the rank cases. Substituting the lower bound on $q$
and rearranging proves the boxed inequality. For rays in dimension
thirteen, the remaining case $u\le9$ follows from the
[analytic equality argument](../one_more.md) when the positive
part uses two or more covers. A positive part entirely in one cover
is hit by any transversal through the root. Such a transversal exists
since otherwise its neighbourhood would give a three-context paradox
in dimension below twenty. This also handles a required basis already
containing the root. In dimension nine, $u\ge10$ and the three bounds
$x\le3$ imply $c\ge1$. The rest follows by integrality.

Run from the repository root with Python 3 and assertions enabled.

~~~sh
python3 -I ks/hit/check.py
~~~

The three columns give the test, $A$ and the upper bound on the error.
[build.py](build.py) is an optional numerical search. It checks each
rounded result before saving and requires a fresh directory as indicated
in the script.
