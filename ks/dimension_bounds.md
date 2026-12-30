# Comparing quantum dimension with the dimension of a KS proof

A graph can require more dimensions than its proposed bases allow.
For the examples in [§§5.4 and 5.8–5.9](../RESULTS.md), all lower bounds
below hold over the complex numbers with additional orthogonalities and
repeated nonadjacent labels allowed.

| Graph | Dimension required by the four covers | Quantum lower bound here | Known minimum |
|---|---:|---:|---:|
| Shrikhande | 4 | 6 | 6 |
| Historical SAT skeleton | 6 | 8 | 8 |
| First Route B graph | 8 | 10 | 10 |
| Second Route B graph | 16 | 18 | 18 |
| [Obstructed size-41 pattern](unrealizable_p41.json) | 41 | **45** | Unknown |
| [Obstructed size-137 pattern](unrealizable_p137.json) | 137 | **155** | Unknown |

The last row concerns this specific pattern, distinct from the size-137
graph in the candidate list. The [sharp calculations](orthogonal_rank.md)
give more information at arbitrary multiplicity for the two Route B
examples. One weighted neighbourhood bound recovers their integer minima and
gives the two larger lower bounds. The size-97 example shows why the
same method alone cannot settle every case. The [coupled path
bound](dimension_paths.md) handles that example and gives a lower
bound of **113** in place of its 97-dimensional target.

## Upper bounds for KS dimension

Let $G$ prescribe orthogonality and $H=\overline G$ allow nonorthogonality.
A KS colouring is a set of pairwise nonorthogonal rays meeting every contained
basis. Let $\omega$ denote clique number and $\xi$ complex orthogonal rank.

**Full orthogonality graph.** If the exact graph is $G$, the
dimension $d$ of a KS realization must obey
$$
 \xi(G)\le d\le U(G):=
 \min_{S\text{ independent in }G}\omega(G-S)
 \le\omega(G)\le\xi(G).
$$
Indeed, for each independent $S$ some entire basis must avoid it.
In particular, every inequality must be equality. The number $U(G)$ detects
whether a single independent set hits all maximum cliques. It can only be
$\omega(G)$ or $\omega(G)-1$, since an independent set removes at most one
vertex of a clique.

**Four given covers.** When the four disjoint covers are specified and have
size $m$, any KS realization using them as complete bases requires $d=m=n/4$.
If there is no independent set hitting every prescribed $m$-clique,
then $U(G)\ge m$. A realization at dimension $m$ would be KS even if
further orthogonalities appeared, since every colouring pulls back to
one of the prescribed graph. Thus the difficult side is $\xi(G)>m$.
The higher-dimensional coordinate assignments in the table do not
make the proposed cliques complete measurements.

**A graph-only gap for small or sparse covers.** Assume that no
independent set hits every prescribed $m$-clique. For a vertex $u$
write $s_i(u)$ for its degree in $H$ towards another cover $i$.
The [exclusion through nine](nine.md) and [joint test](four_five.md) give
$$
 \boxed{\xi_{\mathbb C}(G)\ge m+1}
 \quad\text{if }m\le9,\quad\min_{u,i}s_i(u)\le2,\quad
 \text{or }\min_{u,i\ne j}(s_i(u)+s_j(u))\le9 .
$$
Here and below the three conditions are alternatives. Indeed, any
assignment in dimension $m$ would be an uncolourable union of four
bases. Repeated rays between covers would give a colouring by
[§5.1](../RESULTS.md), and extra orthogonalities can only decrease the
actual supports. Thus each condition gives a contradiction.
For $m\le11$ even a single allowed support of size at most three gives
a gap by the [short-chain certificates](support11/README.md).
In every dimension a vertex with at most three allowed contacts in one
cover and at most seven in another gives a gap by the
[second short support argument](three_chain.md).
In the other direction, the [two-thirds upper bound](two_thirds.md)
requires some *actual* support below $2m/3$. Additional zeros matter
for this latter test.

For rank-$r$ projections replace $m,s_i$ in the test and the lower
bound by $rm,rs_i$. Resolve each projection into $r$ rays. A colouring
would select at most one copy per vertex and hit the lift of every
prescribed $m$-clique, which is impossible.

For any K₄-free allowed graph on four parts of size $m\le20$,
[the perturbed triangle count](projective_gap.md) gives $D/r>m+1/200$.
This separates the infimum over all ranks from the cover size.

For a vertex through which no transversal hits $k$ specified
$m$-cliques missing the vertex, [grouped projection products](hit/hidden.md)
and [the one-row refinement](hit/degree.md) give
$$
 D/r>m+\begin{cases}
 (157-12m)/640 & k=1,\quad m\le13,\\
 (83-8m)/447 & k=2,\quad m\le10,\\
 (15-2m)/98 & k=3,\quad m\le7.
 \end{cases}
$$
In every dimension the [degree bounds](hit/degree.md) give strict
gaps at fewer than 24, 19, 16 or 12 allowed neighbours for
$k=1,2,3,4$ respectively.

**Partial data without specified covers.** Additional orthogonalities can
increase $U(G)$, so it is unsafe to use this number as an upper bound
for an arbitrary completion. A different bound survives all completions.
For any two cliques $A,B$ of the prescribed graph, the rays outside
$A\cup B$ must span the KS space. Hence
$$
 d\le n-\max_{A,B}|A\cup B|.
$$
The maximum is the largest induced bipartite order of $H$.

To prove this, take a unit state perpendicular to every outside ray if
possible. Complete the two orthogonal sets to bases. Couple their Born
distributions on nonorthogonal pairs by the weighted Hall argument of
[§5.1](../RESULTS.md). Shared rays pair with themselves. Discard the
filler outcomes and count repeated selections only once. Every actual
basis has its entire Born mass on $A\cup B$, so the expected number
of selected rays in it is one, with at most one possible. The finitely
many bases are therefore hit simultaneously almost surely. This would
be a colouring.

An [elementary linear alternative](pair_cover.md) recovers both
integer minima on Route B by adding 26 or 20 inequalities. It uses
the unused dimensions of incomplete cliques to control pair overlaps.

## A lower bound from weighted neighbourhoods

Use rank-$r$ projections $P_u$ in dimension $D$ and write $t=D/r$,
$\tau=\operatorname{tr}/r$. The case $r=1$ gives the ordinary quantum
dimension. Higher rank also describes $r$ mutually orthogonal clones of
each vertex with all prescribed cross-group orthogonalities retained.
For a clique $C$ put $S_C=\sum_{v\in C}P_v$ and $R_C=I-S_C$.

Choose any clique $W$ and any finite weighted family of cliques $C$,
with nonnegative weights $\lambda_C$ summing to one. Write
$a_v=\sum_{C\ni v}\lambda_C$. For each $u\in W$ let $b_u$ bound
the weighted score $\sum_v a_v\|P_v\psi\|^2$ for every unit vector
$\psi\in\operatorname{ran}P_u$. A graph-only choice is
$a_u+\vartheta(G[N_H(u)],a)$, using weighted Lovász theta.
Then
$$
 \boxed{\displaystyle t\ge
 \sum_C\lambda_C |C|+\sum_{u\in W}(1-b_u).}
$$

Indeed $1-b_u\le\sum_C\lambda_C\tau(P_uR_C)$ by averaging over
an orthonormal basis of the range of $P_u$. Sum over $W$, use
$S_W\preceq I$, and observe $\tau(R_C)=t-|C|$. The bound measures
how much of each other clique is missing at each root. Orthogonal roots share the same unused dimensions,
so their contributions add before taking the bound.

### One whole cover of roots

Take $W$ to be a cover of size $m$ and the three other covers to have
weights $a_j/M$ with $M=\sum_j a_j>0$. Suppose at each root in $W$
the unnormalized score is at most $b$. The bound becomes
$$
 \boxed{\displaystyle D/r\ge m(2-b/M).}
$$
This only requires a bound on **one** of the four covers. With equal
weights one may set $b/M=\vartheta(G[N_H(u)])/3$ when the local theta
values are constant in that cover. A neighbourhood that is a six-cycle
in $H$ splits into two orthogonal sets, so $b/M\le2/3$. For Shrikhande
this gives $D/r\ge16/3$. The [matching constructions](orthogonal_rank.md)
give $D=\lceil16r/3\rceil$. The historical size-six skeleton also has bipartite neighbourhoods,
giving $D/r\ge8$. A clique and a coordinate colouring give 8 directly.

For the two prime-field examples the new bounds use **unequal** weights.
The weights are in cover order $0,1,2,3$ with zero at the root cover.

| $m$ | $a$ | $b$ | Certified $D/r$ |
|---|---|---:|---:|
| 41 | (0, 25812852, 47526458, 26660990) | 92185764 | $1105102069/25000075$ |
| 137 | (50000100, 0, 25000100, 25000100) | 87501377 | $15412393551/100000300$ |

Both have $M=100000300$. For comparison, using the equal-weight upper
estimates 2.79253 and 2.67248 from §5.8 in the formula would give
integer bounds 44 and 152.

**How to verify the local score.** At a root take the vector list
$\psi,(P_v\psi)_{v\in N_H(u)}$. The integer matrix $Q$ in the
[certificate](dimension_weights.json) has $Q_{00}=b$,
$Q_{0v}=-a_v$, $Q_{vv}=a_v$, and $Q_{vw}=0$ on edges of $H$,
using $a_v$ here for the unnormalized weight of the part of $v$.
All other off-diagonal entries multiply orthogonal vectors.
Its inner product with the real Gram matrix of the list is exactly
$b-\sum a_v\|P_v\psi\|^2$.
The checker verifies positive definiteness by integer elimination.
Translation takes the root to every other vertex of its part as a graph
automorphism. No symmetry of the projectors is assumed.

**Limitation.** With only the three other covers, one nonorthogonal
transversal through a root attains the full local score in the graph
relaxation. Both Route B graphs have this property everywhere. Internal
cliques or consistency across neighbourhoods are essential here.

### Route B with internal cliques

Use exactly the same bound, but weight internal cliques too. Count the
two clones of each group of the size-16 graph as a projection of rank
two. Both underlying graphs have four covering cliques of size eight.
The following choices give the indicated rational lower bounds.

| Pattern | Root cover (zero-based) | Weights on eight-group cliques | Certified $D/r$ |
|---|---:|---|---:|
| First | 1 | Six cliques with weights $(2,2,2,2,1,2)/11$ | $7769438/859375 >9.0408$ |
| Second | 3 | Nine cliques with equal weights $1/9$ | $390950123/45000000 >8.6877$ |

The lists are given by the function **mixed_parameters** in the
[checker](dimension_bounds.py). At each of the eight roots $u$, the
incidence weight $a_u$ of the root itself contributes in full.
Use the same positive matrix as above on its neighbours with positive
weight. The incidence weights of the neighbours replace the earlier
part weights. Sum the eight upper bounds, including the root terms,
and subtract from $8+8=16$. This gives the last column. Rounding
after multiplication by $r=1,2$ gives **10 and 18**, attained by
[explicit colourings](route_b_examples.py).

For a general graph one can search for the clique weights in a single
semidefinite program. Fix $W$, let the $\lambda_C$ vary in the simplex,
and impose one local positive matrix per root. Minimize the sum of the
root score bounds when all tested cliques have the same size. With
different sizes, subtract the weighted average clique size from the
objective. All constraints are affine in the weights and matrix entries
apart from positive semidefiniteness. The saved certificates use simple
rational weights and only require an integer check.

### A limit of the weighted bound at size 97

For a fixed root, equality of the local score to one with **positive**
weight on every full clique is equivalent to simultaneous saturation of
every full clique by a single point in the local theta body. This follows
by compactness and the upper bound one on each clique separately.
Weights can improve quantitative bounds, but cannot distinguish these
points when they exist.

The [size-97 example](cayley4_candidate_p97.json) has such points at
**every** root. The following exact construction is useful because
[longer projector products](multiplier_moments.md) nevertheless exclude
dimension 97.

At a root there are three blocks of 24 neighbours. The checker builds a
real symmetric matrix $M$ with diagonal 12, zeros at all required
orthogonal pairs, and entries between zero and four elsewhere.
Every row sums to 12 in each of the three blocks. The two differences
of block indicators are in the kernel. Deleting a coordinate in each
of the last two blocks leaves a positive definite principal submatrix,
which proves $M\succeq0$ on the whole space. The verifier checks this for
one root in each part. Translations cover all roots.

Realize $M/(12\cdot24)$ as the Gram matrix of vectors $f_v$.
The sum over any block gives the same unit vector $\psi$ by the kernel
relations. Each $f_v$ is the projection of $\psi$ on its own line,
with squared norm $1/24$. Give the root itself weight one and all its
prescribed orthogonal neighbours weight zero. This yields a feasible
local theta point with row $u$ of
$$
 X=I+A_H/24 ,
$$
where $A_H$ is the adjacency matrix of the allowed graph. For every
97-clique $C$ of $G$ one has $\sum_{v\in C}X_{uv}\le1$ by Bessel.
Every column sums to four, so summing over the 388 roots forces equality
at every root. This proves simultaneous saturation for every possible
choice of full cliques. By symmetry of $X$, if $W$ itself is a
97-clique, even including smaller cliques in the weighted family cannot
raise the local theta bound above 97.

One numerical detail matters. The uniform matrix with diagonal $1/72$
and allowed edge entries $1/360$ is **not** positive semidefinite.
Multiplication by 360 gives $5I+A_{H[N(u)]}$. For a root in the first
part the verifier gives an integer vector with quadratic form $-4$.
The nonuniform entries above repair that witness while retaining uniform
probabilities and the overlap cap of $1/3$. These are separate local
models. They need not arise from one common family of projections.

## A lower bound from intersections of spans

Pick $k\ge2$ orthogonal cliques $C_i$, of any sizes. If the graph
constraints forbid a common nonzero vector in all $k$ spans, then
$$
 \boxed{\displaystyle \frac{D}{r}\ge\frac{\sum_i|C_i|}{k-1}.}
$$
This follows by adding the codimensions $D-r|C_i|$.
More generally, if it is impossible to have such a vector also orthogonal
to the projections on $U$, subtract $|U|$ in the numerator. The extra
conditions cost at most $r|U|$ dimensions.

There is a cheap test that the required common vector is impossible.
If $\psi$ were a common unit vector, set $f_i=P_i\psi$ and
$z_{ij}=\operatorname{Re}\langle f_i,f_j\rangle$. For every chosen
clique $C$ and every vertex $j$,
$$
 \sum_{i\in C}z_{ii}=1,\qquad
 \sum_{i\in C}z_{ij}=z_{jj},\qquad z_{ij}=0\quad(ij\in E(G)).
$$
The second identity holds since $\sum_{i\in C} f_i=\psi$.
A vertex orthogonal to the entire first clique has $f_i=0$.
Infeasibility of these **linear** equations suffices, even without
positive semidefiniteness. The checker performs integer row elimination.

* For the first Route B graph a clique of six groups and six cliques
  of eight groups give $t\ge(6+6\cdot8)/6=9$.
* For the second, a clique of six and eight cliques of eight give
  $t\ge(6+8\cdot8)/8=35/4$. The proposed size-16 graph uses two
  copies per group, so $D\ge \lceil 35/2\rceil=18$.

This principle also transfers three-context results. Take a nonempty
subset $W$ of one cover and the other three full covers of size $m$.
If their allowed contacts with $W$ are triangle-free and total at most
30 vertices, a common vector would give a three-context GHZ paradox.
Indeed its nonzero projections in each of the three covers sum to the
state and can be normalized to rays, with all prescribed zeros retained.
By Corollary 1.18 such a paradox needs at least 31 events. Therefore
$t\ge m+|W|/3$. For example, a single low-degree root on Route A suffices
whether or not its neighbourhood is perfect.

## Excluding equality with short trace identities

For a pair of cliques $C,F$, use the nonnegativity of the trace of a
product of projections. With $x_{uv}=\tau(P_uP_v)$ this gives
$$
 \begin{aligned}
 \tau(P_uR_C)&=1-\sum_{v\in C} x_{uv}\ge0,\\
 \tau(R_CR_F)&=t-|C\cup F|+
 \sum_{u\in C\setminus F,\ v\in F\setminus C} x_{uv}\ge0.
 \end{aligned}
$$
Here $x_{uu}=1$ and prescribed orthogonalities have $x_{uv}=0$.
The resulting linear program is a graph-only lower bound on $t$.
At equality each term used with positive coefficient in an optimal
certificate must vanish. A zero trace product of two projections forces
the **operator product** to vanish, since $\operatorname{tr}(QT)=
\|QT\|_{\rm HS}^2$. Multiplying those equations by another projection
and taking real traces gives another linear test.

For the first Route B graph, put $\delta=t-9$. Two lists in the
[checker](dimension_bounds.py), FIRST and SECOND, give the identities
$$
 \sum_i m_i e_i=4\delta,\qquad
 \sum_{\ell=1}^{5}e'_\ell+
 \sum_{i\in J}\operatorname{Re}\tau(Q_iT_i S_{B_i})
 =3\delta-1.
$$
Here $e_i=\tau(Q_i T_i)$, and each primed term has the same form.
All $Q_i,T_i$ are projections of the two kinds displayed above.
The ten terms in $J$ have $m_i\ge1$. Each $B_i$ is a clique, so
$S_{B_i}$ is a projection. The checker expands both sums using
cyclicity, reversal of real traces, and the prescribed zeros. Every
pair and triangle coefficient cancels exactly.

The first identity gives $\delta\ge0$. At zero, all ten products
$Q_i T_i$ vanish, making the second identity impossible. Thus $D>9r$,
already giving $D\ge10$ for the original graph.

**Quantitative version.** Write $a_i=\min(\tau Q_i,\tau T_i)$.
Applying trace Cauchy–Schwarz with the unitary reflection $2S_{B_i}-I$
gives
$$
 2\operatorname{Re}\tau(Q_iT_iS_{B_i})
 \ge e_i-\sqrt{a_i e_i}.
$$
Indeed for a unitary $U$ use $\tau(QTU)=\tau(QTUQ)$ to bound its
modulus by $\sqrt{\tau(QT)\tau(Q)}$, and similarly with $T$ by
adjunction and cyclicity. Here eight terms have a single-vertex factor,
and the two other pairs have largest clique sizes eight and six, so
$\sum_{i\in J}a_i\le 8+(t-8)+(t-6)=12+2\delta$. Hence, with
$z=\sum_{i\in J}e_i$,
$$
 6\delta-2\ge z-\sqrt{(12+2\delta)z},\qquad 0\le z\le4\delta .
$$
For $\delta\le1/3$ the right side is decreasing on this interval.
Substitution gives $(1-\delta)^2\le(12+2\delta)\delta$ and thus
$t\ge 2+5\sqrt2$. Larger $\delta$ already gives that bound.
The [full moment certificate](orthogonal_rank.md) sharpens it to $28/3$.

## Why fractional colouring alone cannot give the desired bound

For any graph with a KS realization one has $\chi_f(G)>d$. Otherwise
a fractional colouring of total weight $d$ must hit every basis with
every positive-weight colour class. It is tempting to try proving
$\xi(G)\ge\chi_f(G)$ for all four-cover graphs, since the minima in our
small examples equal the rounded fractional chromatic numbers.

The repository's own **H33 completion** rules out that shortcut. Take the
three completed bases in dimension 20 and a fourth containing the GHZ
state $\psi$, with the covers disjoint. The first three bases and $\psi$
give 61 vertices. An independent set takes at most three of these
vertices. Taking four would require a compatible triple in the H33
neighbourhood of $\psi$. Consequently
$$
 \xi(G)=20,\qquad \chi_f(G)\ge 61/3>20.
$$
The same argument gives $d+1/3$ for any such disjoint completion of a
three-context GHZ paradox. By Theorem 5.32 the H33 union here is
KS-colourable. A single obstructed root can prohibit uniform marginals
while leaving colourings elsewhere. This example does not refute a
bound restricted to graphs where every transversal is blocked.

A weaker universal inequality is $D/r\ge3\chi_f(G)/4$ for a graph
covered by four cliques. Any three parts have projective rank at least
their fractional chromatic number by the
[perfect-neighbourhood argument](orthogonal_rank.md), since the
neighbourhoods in their allowed graph are bipartite. Combine the four
fractional colourings omitting one part each with weight $1/3$. Every
vertex gets coverage at least one, proving the bound.

## A size bound when no covers are specified

For completeness the two-clique upper bound has a refinement for
arbitrary KS sets of $n$ distinct rays, including sets with overlapping
bases. Put $k=2$ in general, or $k=3$ if $d\le19$. Then
$$
 n\ge 2d-k+2\sqrt{kd},
 \qquad
 d\le\frac{(\sqrt{2n+3k}-\sqrt{k})^2}{4}.
$$
For a four-cover KS set the exact relation $n=4d$ is stronger.

**Proof.** Discard rays in no basis. Any colouring of what remains
extends by zero. Choose two contained bases $A,B$ maximizing
$m=|A\setminus B|>0$. Let $R$ be the remaining rays, outside $A\cup B$.
They span by the argument above. Write $L:\mathbb C^R\to\mathbb C^d$
for the matrix with these unit rays as columns.

For $w\in A\cap B$, let $N_w$ be the rays of $R$ seeing $w$. Restrict
each basis missing $w$ to its nonzero coordinates in state $w$.
Every resulting set $S$ lies in $N_w$, and its indicator is sent
to $w$ by the matrix with columns $P_vw$ for $v\in N_w$.
The indicators have rank at least three. Otherwise we could hit a
generating family of at most two such sets with a pairwise nonorthogonal
selection. Two sets admit a compatible pair because both expand $w$.
Every other indicator is a linear combination whose coefficients sum to
one, by applying the matrix. The selection therefore hits every set
exactly once and, together with $w$, gives a colouring.

If the rank is three, choose three generating sets. If two intersect,
select a common ray and a ray in the third seeing it, using the expansion
of $w$. This again gives a colouring. Three disjoint sets must have no
compatible triple, giving a GHZ paradox in dimension $d$. This is
impossible for $d\le19$ by Corollary 1.18. Thus the rank is at least
$k+1$. Taking differences of the independent indicators gives at least
$k$ independent kernel vectors supported on $N_w$. This holds for $L$
as well, since the nonzero factors relating the columns $P_vw$ to the
unit vectors are invertible on $N_w$.

Let $E$ be the orthogonal projection onto $\ker L$. Its diagonal sums
to at least $k$ on each $N_w$, by the supported kernel vectors. Each
$r\in R$ is in some basis meeting $A$ in at least $d-m$ rays, so it
sees at most $m$ rays of $A$. Summing over $w\in A\cap B$ gives
$$
 k(d-m)\le m\,\operatorname{tr}E
 =m(|R|-d)\le m(n-2d-m).
$$
Hence $n\ge 2d-k+m+kd/m$. Minimize over positive $m$ and solve the
quadratic inequality for $\sqrt d$ to obtain the claim.

## Reproduction and scope

Run the following from the repository root with Python 3.10 or later
and assertions enabled. Both use only the standard library.

~~~sh
python3 ks/dimension_bounds.py
python3 ks/route_b_exact.py
~~~

To search on other graphs, supply the allowed-overlap adjacency sets,
an orthogonal set of roots, and a list of orthogonal cliques. For example,
from the ks directory the following reoptimizes the first Route B example.

~~~python
from dimension_bounds import mixed_parameters
from dimension_weights_search import optimize_weights

adj, roots, chosen = mixed_parameters(8)
estimate, weights = optimize_weights(adj, roots, [C for _, C in chosen])
~~~

These estimates are numerical. The [optional weight search](dimension_weights_search.py) uses
NumPy, CVXPY and SCS. Its command-line mode takes an unused filename
for regenerated certificate data. The proof uses the saved
integer data. Its validity is independent of the optimizer's accuracy.

These are sufficient tests for a strict dimension gap on a given graph.
No general proof that all uncolourable four-cover graphs have a strict gap
is known here. A useful next test on Route B is to select a small number
of internal cliques, eliminate the common-state equations, and then apply
the trace identities to any tight dimension left by that calculation.
