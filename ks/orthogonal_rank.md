# Orthogonal rank of four-cover graphs

We use $G$ for prescribed orthogonality and $H=\overline G$ for allowed
nonorthogonality. Each of four disjoint covers is a $d$-clique of $G$.
Write $\xi(G)$ for the least dimension $D$ of a representation by complex
unit vectors that are orthogonal on every edge of $G$. Nonadjacent labels
may coincide or be orthogonal. The corresponding real rank is $\xi_\mathbb R(G)$.

**Why the rank matters.** We always have $D\ge d$. Equality makes *every*
$d$-clique an orthonormal basis. If the prescribed graph has no independent
transversal meeting all these cliques, any representation with $D=d$ gives
a KS set. Indeed a colouring on the resulting rays would pull back to one
on the labels. This handles both the absence of transversals (Route A) and
the existence of a missed basis for each transversal (Route B). Conversely,
the full orthogonality graph of a four-cover KS set would attain $D=d$.
Thus a universal strict inequality for these uncolourable graphs would settle
the question. This note proves strict inequalities for particular families.

The [general dimension bounds](dimension_bounds.md) compare the KS upper
bound with neighbourhood, span and trace lower bounds. They give 45 and
155 for the two obstructed prime-field examples and recover the two
integer Route B minima using short identities.

## A trace bound for both routes

Allow each vertex $v$ a rank-$r$ orthogonal projection $P_v$ in dimension $D$,
with $P_vP_u=0$ on $G$-edges. Equivalently replace each vertex of $H$ by
$r$ independent clones, with all possible edges between groups originally
adjacent in $H$. Choosing orthonormal bases for the projected subspaces proves
the equivalence in one direction. Taking spans proves the other. The
infimum of $D/r$ over such representations is the projective rank.

For nonnegative weights $w_v$ of positive sum, put
$x_{uv}=\operatorname{tr}(P_uP_v)/r$. By trace Cauchy–Schwarz on
$\sum_v w_v P_v$,

$$
\frac{D}{r}\ \ge\frac{(\sum_v w_v)^2}
{\sum_v w_v^2+2\sum_{uv\in E(H)} w_u w_v x_{uv}}.
$$

Here edges are unordered. For every $v$ and every independent set $C$
of $H[N_H(v)]$, we have $\sum_{u\in C}x_{vu}\le1$, since the projections
on $C$ sum to a projection. Maximizing the denominator subject to these
linear inequalities and nonnegativity gives a lower bound computable by LP.

For example, if every $H$-neighbourhood is perfect, the projective rank is
$\chi_f(G)$. Take optimal dual fractional colouring weights $w$ of $G$.
They sum to $\chi_f(G)$ and have sum at most one on every clique of $H$.
On a perfect neighbourhood the vector $(x_{vu})_u$ is a convex combination
of incidence vectors of cliques of the neighbourhood, by the stable-set
polytope theorem on its complement. For each such clique $C$, the set
$C\cup\{v\}$ is a clique of $H$. Thus $\sum_{u\in N_H(v)} w_u x_{vu}\le1-w_v$.
The denominator is at most $\sum_v w_v$. Conversely an integral multiple
of a rational fractional colouring gives subspaces spanned by disjoint
coordinate sets on adjacent vertices, attaining that ratio.

For any four-cover graph as above with no colouring, $\chi_f(G)>d$.
Otherwise a fractional colouring of total weight $d$ covers each vertex of
every $d$-clique to weight at least one. Each positive-weight independent set
must therefore meet every such clique, providing a colouring. This argument
alone does not turn $\chi_f(G)>d$ into a rank gap for arbitrary neighbourhoods.

## Even one perfect neighbourhood can force a strict gap

Suppose the graph admits no colouring. Let $W$ be any nonempty subset
of a clique of $G$ such that $H[N_H(w)]$ is perfect for each $w\in W$.
For each such $w$ give the $d$-cliques $C$ of $G$ nonnegative weights
$c_{w,C}$ so that **each maximal clique of $H$ containing $w$ misses
cliques of total weight at least one**. Such weights always exist.
A clique of $H$ with fewer than four vertices misses a cover, and a
four-clique must miss some $d$-clique by uncolourability. Unit weights
therefore suffice, and a linear program can reduce them. Then

$$
 \frac{D}{r}\ \ge\ d+\frac{|W|}{\sum_C\max_{w\in W} c_{w,C}}.
$$

In fact the perfect-neighbourhood argument above supplies a random
clique through $w$ with inclusion probabilities $x_{wu}$, including
$x_{ww}=1$ and zero probabilities outside the closed neighbourhood.
It need not be maximal, which can only increase the weight of the
cliques missed. The probability of missing $C$ is

$$
 1-\sum_{u\in C}x_{wu}
 =\frac1r\operatorname{tr}(P_w R_C),\qquad
 R_C=I-\sum_{u\in C}P_u .
$$

Indeed $C$ can be hit at most once. The expected weight missed is
at least one. Sum over $w\in W$ and use $\sum_{w\in W} P_w\preceq I$
and $\operatorname{tr}R_C=D-dr$. This proves the bound.

For instance, on Route A the three covers other than the one containing
$w$ suffice as unit-weight cliques for $W=\{w\}$. This gives
$D/r\ge d+1/3$. In either route a true $d$-dimensional KS example must
have an imperfect neighbourhood at **every** vertex. Equivalently
each tripartite neighbourhood must contain an induced odd cycle of
length at least five, by the strong perfect graph theorem. An odd
antihole on at least nine vertices needs more than three colours, and
so does the seven-vertex antihole. A five-vertex antihole is a five-cycle.

### Deleting vertices to obtain a perfect neighbourhood

More generally delete $U\subseteq N_H(w)$ so that the remaining
neighbourhood is perfect. Fix any nonnegative weights $c_C$ whose
missed total is at least one for each maximal clique through $w$ in
the reduced graph. The same calculation gives

$$
 1\le (D/r-d)\sum_C c_C+\sum_{u\in U} x_{wu}\sum_{C\ni u} c_C.
$$

Indeed the mass missing from $C$ now increases by precisely
$\sum_{u\in U\cap C}x_{wu}$. This gives linear constraints on
the overlap variables even when the neighbourhood itself is imperfect.

On Route A it suffices to make the remaining neighbourhood bipartite.
A random clique through $w$ then contains at most two other vertices,
so it misses at least one of the three other covers. Consequently for
$D=dr$ every set $U$ meeting all odd cycles in the neighbourhood obeys

$$
   \sum_{u\in U} x_{wu}\ge1 .
$$

For rays, Lemma 5.9 gives $x_{wu}\le1/9$, so such a set needs **at
least nine vertices**. If $U$ itself is orthogonal, equality must hold
in Bessel's inequality and $w$ lies in its span. In particular every
actual neighbour $u$ lies on an induced odd cycle using no other
vertex of its part. Delete all the other neighbours in that part.
The deleted weight is $1-x_{wu}<1$, so an odd cycle remains. It must
use $u$ since the other two parts are bipartite. Take a shortest one.

## Route A examples

Let $H$ be the Shrikhande graph on $\mathbb Z_4^2$ of
[§5.9](../RESULTS.md#59-route-a-exact-rejection-of-combinatorial-candidates-dimensions-19-and-20).
Each neighbourhood is a six-cycle and has two independent colour classes.
Taking $w=1$ gives $D/r\ge16^2/(16+32)=16/3$. In fact, for every
$r\ge1$ the minimum real and complex dimensions of the cloned graph are

$$
D_{\min}=\lceil16r/3\rceil .
$$

For three copies, use all sixteen translates of the triangle
$\{00,01,11\}$. Every vertex occurs three times. For one or two copies
use the respective lines below, with one coordinate per group separated
by a vertical bar. Each group is a clique of $H$.

```text
00 01 11 | 02 03 13 | 10 20 21 | 12 22 23 | 30 31 | 32 33
00 01 11 | 00 01 11 | 02 03 13 | 02 12 13 | 03 10 | 10 20 21 | 12 22 23 | 20 30 31 | 21 31 32 | 22 32 33 | 23 30 33
```

Combining these constructions proves the upper bound. In particular
the original graph needs dimension 6, and the fivefold example with
four covers of size 20 needs dimension 27.

## Route B examples

**Theorem (integer certificates).** Start from either of the
[two 32-group patterns](../RESULTS.md#route-b-graphs-with-every-transversal-blocked)
and use $r$ independent clones per group in $H$. This gives four covers
of size $8r$ in $G$. For every positive integer $r$ the minimum real
and complex dimensions are as follows.

| Pattern | Minimum dimension | Projective rank of the 32-group graph | Instance in §5.4 |
|---|---:|---:|---|
| First | $\lceil28r/3\rceil$ | $28/3$ | $r=1$, cover size 8, minimum 10 |
| Second | $9r$ | $9$ | $r=2$, cover size 16, minimum 18 |

In particular the dimension gap persists even at arbitrary common
projection rank. The projective ranks here equal the fractional
chromatic numbers. The proof does not assume this equality for other
graphs.

### Lower bounds from projections onto the remaining space

Let the $P_v$ be complex projections of rank $r$ in dimension $D$ with
$P_uP_v=0$ on $G$-edges. Use one of the following positive projections
$R$ in each test.

* $I$ for the global test.
* $P_x$ for the test at a group $x$.
* $I-\sum_{x\in C}P_x$ for a clique $C$ of eight groups in $G$.

The third choice projects onto the space left over by the clique. It can
be used even for $D>8r$, when the clique need not be a basis. For a list
$W$ consisting of $I$ and selected projections, form

$$
   M_R(i,j)=\frac1r\operatorname{Re}\operatorname{tr}(W_i R W_j).
$$

This is a real positive semidefinite Gram matrix for the operators
$RW_j$. Include all projections in the global test, the neighbours
of $x$ in $H$ for the second type, and all groups outside $C$ for the
third. In each list the group names are sorted lexicographically
after $I$.

Each saved block consists of a selector for $R$, an integer matrix $V$
and a symmetric positive definite integer matrix $Z$. Its contribution

$$
   \operatorname{tr}(Z V M_R V^T)
$$

is nonnegative. Upon expansion, each term contains at most three
projectors. For these lengths the real trace is invariant under every
permutation, by cyclic symmetry and reversal. Repeats collapse and
any orthogonal pair makes the term zero. The only possible unknowns
are the pair and triangle moments shared by **all** blocks.
The empty word contributes $D/r$ and each singleton contributes one.

The [integer checker](route_b_exact.py) verifies positive definiteness by
fraction-free elimination and finds **zero coefficient for every pair
and triangle**. The resulting exact identities for the total sum are

| Pattern | Blocks | Sum of all contributions |
|---|---:|---:|
| [First](route_b_exact8.json) | 37 | $10^6(3D/r-28)$ |
| [Second](route_b_exact16.json) | 43 | $2\cdot10^6(3D/r-27)$ |

Their nonnegativity proves both lower bounds over the complex numbers.

### Matching real constructions

A list of cliques of $H$ in which each vertex occurs $r$ times gives
a representation with one orthogonal coordinate per clique. Assign
the $r$ occurrences of a group to its $r$ clones. The first graph
has such lists of lengths 10, 19 and 28 for one, two and three
copies. Write $r=3k+t$ with $0\le t<3$ and concatenate $k$ lists
of length 28 with the appropriate remainder. The second graph has
a length-nine list for one copy, which can be repeated $r$ times.
The [checker](route_b_exact.py) verifies all four lists. These
constructions use repeated or additionally orthogonal rays, as
permitted for ordinary orthogonal rank. ∎

### Reproduction and search

Run from the repository root with standard Python and assertions enabled.

```sh
python ks/route_b_examples.py
python ks/route_b_exact.py
```

The optional [search](route_b_exact_search.py) uses the fact that a
positive semidefinite certificate attaining equality must vanish on the
colouring vectors of every optimal fractional colouring. A colour class
$T$ contributes the indicator vector of $T$, prefixed by one, whenever
the chosen projection $R$ acts as the identity on that coordinate.
The rows of $V$ are chosen orthogonal to these vectors. A semidefinite
program then seeks positive definite $Z$ on the resulting subspaces.
For the first graph a preliminary solve identifies additional null
directions. The search rounds the free entries, solves the pivot
equations in exact arithmetic and runs the integer checks. Only the
final integer data enter the proof. To search again pass a fresh
directory to `python ks/route_b_exact_search.py`.

An earlier [shorter check](route_b_rank.py) uses only $R=I$ and $R=P_x$,
allows bounded errors in the moment coefficients, and already gives
the stated minima for the two individual graphs of §5.4. The sharper
calculation above gives the formula at every rank.
