# Bases avoiding the neighbours of a ray

Let $G$ be the orthogonality graph of a KS set in dimension three. Fix a ray $x$ of the set.
Call its neighbours **poles**, and let $h_x$ count the complete bases containing no pole.
These are exactly the bases in which all three overlaps with $x$ are nonzero.

**Theorem 12.1 (real rays).** At **every** $x$ we have $h_x\ge4$. Equality forces the four
bases to be pairwise disjoint and related by quarter-turns about $x$. Their twelve rays
project onto three perpendicular pairs of lines in $x^\perp$, and **all six lines must be
present** as rays of the set. In particular $x$ lies in at least three bases. The bound is
sharp in the stored 31-ray set.

**Theorem 12.2 (complex rays).** We have $h_x\ge1$ at every order and $h_x\ge2$ through
**45 rays**. If $h_x=1$, at least seven bases contain $x$, and both poles in each of these
seven bases occur in further bases.

Here are graph tests. Write $b$ for the number of triangles and $m_v$ for the number through
$v$. Every triangle through $x$ contains two poles, and every other triangle contains at most
one by uniqueness of the common perpendicular. Thus

$$
h_x=b+m_x-\sum_{v\in N(x)}m_v.
$$

For real rays put $c_x=5$ when $m_x<3$ or two pole-free triangles intersect, and $c_x=4$
otherwise. For complex rays through order 45 put $c_x=2$. Then

$$
\sum_{v\in N(x)}m_v\le b+m_x-c_x,\qquad
\sum_v m_v(\deg v-1)\le nb-\sum_x c_x .
$$

At real equality $h_x=4$ the graph must also contain all twelve contacts from the four
triangles to the three pole pairs, two contacts per pole and one per pair in each triangle.
These tests use the actual orthogonality graph including edges outside triangles.

## Real proof by rotating a quadrant

Orient every nonhorizontal ray towards $x$, and project it into the horizontal plane $x^\perp$.
Take a generic open quadrant $Q$ there. Select the nonhorizontal rays other than $x$ whose
oriented projections are in $Q$, and all poles with a representative in $Q$. Leave $x$ at zero.
This is an independent set. Its representatives have positive horizontal dot products and
nonnegative vertical products.

* Every basis through $x$ has exactly one pole in the quadrant, as unoriented lines.
* In a basis with a single pole, the other two projections point in opposite directions on
  the perpendicular line. Exactly one ray of the basis is selected.
* For a pole-free basis, the three horizontal dot products between distinct projected
  vectors are strictly negative, since they cancel strictly positive vertical products.
  No two of the three directions can lie in $Q$. Each is in $Q$ for a quarter of all rotations.
  Therefore the basis is missed for exactly one quarter of a turn.

Fewer than four pole-free bases can be hit simultaneously by the union bound. If there are four,
every generic quadrant misses **exactly one** of them. The twelve projected directions counted
with multiplicity must therefore place exactly three occurrences in each generic quadrant.
As the quadrant rotates past any endpoint, equally many occurrences leave and enter. The
multiset is invariant under rotation by $\pi/2$.

Each of the four bases uses three different orbits of this rotation. Its directions are
pairwise obtuse and no two can be antipodal, since that leaves no direction obtuse to both.
There are twelve occurrences, so there are exactly three orbits, with no repetitions. In
particular the bases are disjoint. A **closed** quadrant with endpoints at two consecutive
members of one orbit now contains four occurrences, necessarily one per basis. The same
selection rule works at this boundary, with the following convention. Among horizontal rays
select only poles strictly inside the quadrant. This covers every basis with a single pole,
including a boundary pole, by the same perpendicular-line rule. A basis through $x$ can fail
only if it consists of $x$ and the two boundary lines. Thus both lines must occur. Applying
this to each orbit proves the assertion about the poles.

To see why the whole bases rotate together, take the three orbit angles modulo $\pi/2$ in
increasing order. The three cyclic gaps of any projected basis are strictly between $\pi/2$
and $\pi$. Their excesses over $\pi/2$ sum to $\pi/2$, so the three angles must be visited
in that cyclic order modulo $\pi/2$, making just one turn there. This fixes the three directions
up to a common quarter-turn. Write the rays as $r_i+\rho_i x$, with horizontal unit vectors
$r_i$ and $\rho_i>0$. The three equations $\rho_i\rho_j=-r_i\cdot r_j$ determine all three
heights uniquely. This proves Theorem 12.1.

## The resulting 19-ray construction template

Choose $a,b,c>0$ with $a+b+c=\pi/2$. In the horizontal plane take unit directions at angles

$$
0,\qquad \pi/2+a,\qquad \pi+a+b.
$$

The products $\rho_1\rho_2,\rho_2\rho_3,\rho_3\rho_1$ are $\sin a,\sin b,\sin c$.
Use the resulting basis, its three quarter-turns, the six horizontal lines and $x$.
This parametrizes **every** equality core, with two free real parameters. Additional
orthogonalities can impose further restrictions. For instance, if any $\rho_i>1$, all
four copies of that ray have squared overlap above $1/2$ with $x$. Selecting $x$ and
every ray above that threshold, breaking ties within pairs as in the next section, would
meet every basis. Thus
$\sin a\sin b\le\sin c$ and its cyclic permutations are necessary.

In a vertex-critical example each extra nonhorizontal ray must be in a basis at a pole,
since there are already four pole-free bases. It is the orthogonal mate of a core ray in a
plane through $x$, or belongs to a new pair in such a plane. There is a budget of **eleven**
extra rays, including any extra poles, to reach order 30. A particularly restrictive case
is a gap parameter equal to $\pi/4$ and one height equal to 1. The height cannot be the one
opposite that gap since the product of the other two sines is smaller than $\sin(\pi/4)$.
Up to relabelling take $a=\pi/4$ and $\rho_1=1$. Then $\sin b=\sin c/\sqrt2$ and
$b+c=\pi/4$, so $\tan b=1/3$. The squared overlaps with $x$ are $1/2,1/3,1/6$.
This is precisely the core at $x=(0,0,1)$ of [the stored example](found_sets.json).
A different shape requires dropping at least one of those two coincidences.

## Complex proof by implications

Try to colour $x$ one and its neighbours zero. Each triangle meeting $N(x)$ away from $x$
now leaves a pair of alternatives $u,\bar u$, exactly one of which must be one. These pairs
are disjoint. Indeed a ray outside $\{x\}\cup N(x)$ has at most one neighbour in $N(x)$,
and two members of a triangle determine the third.
Their two-dimensional spans all contain $x$. Use unit representatives and set
$p(u)=|\langle x,u\rangle|^2$. Thus $p(u)+p(\bar u)=1$.

For any ray $v$ outside $\{x\}\cup N(x)$ there is an implication $v\to u$ if $v\perp\bar u$,
ignoring $v=u$. It strictly increases $p$. In fact $p(v)\le1-p(\bar u)=p(u)$, with equality
only if $v$ is the direction of the projection of $x$ onto $\bar u^\perp$, namely $u$.
Implications between pairs occur with their contrapositives. In particular the directed
graph on the alternatives is acyclic.

If $h_x=0$, take the higher-scoring member of each pair, resolving ties arbitrarily, and set
everything else outside $x$ to zero. Two selected members from distinct pairs cannot be
orthogonal, since one would imply the lower-scoring mate of the other by a strict increase.

Now let $h_x=1$, with remaining triangle $F$. Choose $q\in F$ of highest score, so
$p(q)\ge1/3$. We can instead put **$x$ at zero**. Select one pole in each orthogonal pole pair,
and every otherwise unpaired pole. There is just one exception to this freedom. If a pole
is perpendicular to $q$, keep it at zero, even when unpaired. At most one such pole exists.

Delete from consideration all alternative pairs belonging to selected poles, putting both
alternatives to zero. This meets their bases. Every surviving alternative is compatible with
all selected poles, as it has only its own pole as a neighbour in $N(x)$. The same is true
of $q$ by construction, whether or not it is an alternative. With implications restricted to
the surviving pairs, there must be a sequence

$$
v_0=q\ \longrightarrow v_1\longrightarrow\cdots\longrightarrow v_{L-1},
\qquad v_{L-1}\perp v_0 . \tag{1}
$$

Otherwise close $q$ under implications. If two reached rays are perpendicular, concatenate
the path to the first, the implication to the mate of the second, and the contrapositives
back along the second path, ending at a ray perpendicular to $q$. If the two reached rays
are mates, the first is already that mate, so omit the intervening implication. If one is
$q$ itself the path to the other suffices. This proves that in the absence of (1) the closure
is independent. Choose the higher-scoring member of each still undecided pair. A conflict
with the closure would have forced its mate, and conflicts among the new choices are
impossible as above. Assign zero elsewhere. This colours the set, a contradiction.

## A length and direction bound

**Lemma 12.3.** In (1), let $k$ count the distinct projective directions of the projections
of the $v_i$ onto $x^\perp$. Then $k\ge3$ and

$$
\frac{p(v_0)}{1-p(v_0)}\ \le\ \cos^k(\pi/k).
$$

*Proof.* Write each ray as $r_v+\rho_v x$, with $r_v$ a unit horizontal vector, and
$\rho_v=\sqrt{p(v)/(1-p(v))}>0$. The mate can be represented as
$-r_v+\rho_v^{-1}x$. Each implication gives
$\langle r_{v_i},r_{v_{i+1}}\rangle=\rho_{v_i}/\rho_{v_{i+1}}$.
Closing the walk gives $\langle r_{v_{L-1}},r_{v_0}\rangle=-\rho_{v_{L-1}}\rho_{v_0}$.
The cyclic product is therefore **negative**, with modulus $\rho_{v_0}^2$.
This cyclic product is a Bargmann invariant. For the general range problem at a fixed
length see [Numerical ranges of Bargmann invariants](https://arxiv.org/abs/2506.13266).
Here the needed bound is in terms of **distinct directions**, even for a longer walk.

Here is why repeated directions, even with complex phases, cannot improve the bound.
Split the cyclic walk at repeated projective directions into simple cycles. Their cyclic
products multiply to the original product because phases of representatives cancel.
Cycles of lengths one and two have positive products of modulus at most one.

For a simple cycle of length $m\ge3$ let $\theta\in[-\pi,\pi]$ be the argument of its product
$P$. Rephase the representatives so each successive inner product has phase $\theta/m$.
Their mean belongs to the convex hull of the $m$th roots of unity. Indeed it is the Rayleigh
quotient of the cyclic shift on the stack of the $m$ unit vectors, acting on the index only.
Intersecting the ray at angle $\theta/m$ with the edge of that regular polygon next to 1,
then applying the arithmetic–geometric mean inequality to the moduli, gives

$$
|P|\le\left(\frac{\cos(\pi/m)}{\cos((\pi-|\theta|)/m)}\right)^m
 \le \big[\cos^m(\pi/m)\big]^{|\theta|/\pi}.
$$

For the second inequality the logarithm of the middle expression is convex in $|\theta|$,
so lies below its endpoint chord. The quantity $\cos^m(\pi/m)$ increases with $m\ge3$
by concavity of $\log\cos$ on $[0,\pi/2)$. Each simple cycle has $m\le k$ and the sum of
absolute arguments is at least $\pi$. Multiplication proves the lemma.

## Counting both choices of pole

Take a shortest sequence (1). Its terminal ray cannot be the mate of $q$, since then the
preceding ray was already perpendicular to $q$. Thus $p(v_{L-1})<1-p(q)$ by the projection
argument. Every internal alternative lies in a pair **both** of whose members score strictly
above $p(q)$, by the strict increases. In particular these pairs avoid $F$.

Call a pole marked if it has such a pair. The two members of any pair project to one line,
the horizontal perpendicular to the pole. Lemma 12.3 gives at least eight different directions
since $\cos^7(\pi/7)<1/2\le p(q)/(1-p(q))$. For example, the alternating Taylor bound
through degree four at $0.448<\pi/7$ gives $\cos(\pi/7)<0.902$ and $0.902^7<1/2$.
Thus **at least seven** unselected marked poles must supply directions different from the
projection of $q$.

In any pole pair with an unmarked member we can select the marked member. Unpaired poles
are already selected. The only possible override is the pole perpendicular to $q$,
which supplies exactly the projection line of $q$ and therefore cannot contribute to the
seven. In its pair the other pole is selected. Consequently at least seven pole pairs
must be marked at **both** ends. Counting $x$, fourteen poles, fourteen disjoint pairs of
alternatives and $F$ gives

$$
n\ \ge\ 1+14+28+3=46 .
$$

This proves Theorem 12.2. The argument for the stronger real bound uses an ordered quadrant
and does not transfer directly to complex phases.

## A forest inside every basis decomposition

**Proposition 12.4.** For any basis $T$ in either field use the partition $D_i,U$ of
[§10](corners.md). Keep on $U$ only the edges in triangles with a third vertex in some $D_i$,
labelling such an edge by $i$. They form a forest, with different labels incident at each vertex.
In particular there are at most $|U|-1$ of these mixed triangles if $U$ is nonempty.

*Proof.* The projection of a ray $u$ onto the plane normal to axis $i$ fixes its only possible
contact in $D_i$ and hence its only possible partner. Across a retained edge of label $i$
the probabilities at axis $i$ sum to one. Orient towards the endpoint of probability at
least $1/2$, resolving ties arbitrarily. No vertex can have two incoming edges since all
three probabilities are positive. An undirected cycle would thus be directed. When arriving
at $u$ on label $i$ and leaving on label $j$, the next endpoint's probability at $j$ is
$1-p_j(u)>p_i(u)$. These strict increases cannot close a cycle.

In particular the mixed bases of a smaller construction cannot form a loop on their own.
This complements [Theorem 8.3](phase-grids.md), which forces either a mixed basis or an
induced three-vertex path outside every chosen basis through 32 rays.
