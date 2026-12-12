# Can one compress Conway–Kochen by moving the remaining rays?

**Theorem 11.1 (rigidity after any single deletion).** Let $G$ be the orthogonality graph of
the [31 stored integer rays](found_sets.json). For every vertex $v$, **every** representation
of $G-v$ by 30 distinct rays in complex dimension three, imposing just the edges, is the stored
one up to a unitary and individual ray scalings.

Consequently one cannot delete a ray, keep all surviving edges, and add an orthogonality to
recover the contradiction. Nor can one identify two vertices of $G$ and realize the resulting
30-vertex graph. The rest of the graph after omitting one member of the pair is already rigid,
and merging adds a constraint unless the vertices were foldable in the original graph. Such a
fold would pull back a colouring, contradicting criticality.

The distinction from rigidity of the full 31-ray set matters. Deleting a ray also deletes its
constraints. The proof below treats even deletion of a coordinate axis. Trandafir and Cabello
establish rigidity for the full set. Kernaghan's exploratory work discusses graph perturbation
and vertex identification. The present conclusion covers arbitrary complex coordinates for
the one-deletion graph. [Trandafir and Cabello](https://doi.org/10.1103/PhysRevA.111.052204) ·
[Kernaghan's project notes](https://github.com/michaelkernaghan/contextuality/blob/main/wiki/papers/sub31-overview.md)

## Coordinates and a reconstruction rule

Use the [description in §10](corners.md). The 13-ray part consists of the three coordinate axes,
the pair of directions of slopes $\pm1$ in each coordinate plane and the four sign corners.
The other rays are eight leaves and ten tilted plane rays. Each corner has a type 3 leaf and,
according as its coordinate ratio $s_2/s_1$ is positive or negative, a type 2 or type 1 leaf.

Whenever two distinct rays are known, any common neighbour is determined by their unique common
perpendicular. Starting with the surviving members of the 13-ray part, iterating this rule
recovers **every remaining ray** for all 31 deletions. The small incidence check is included
in [check_structure.py](check_structure.py). Thus it suffices to determine the surviving core.

Name the coordinates $x,y,z$, allowing permutations. Use $x$ for a missing axis or the normal
to a plane missing a balanced ray. If the $x$-axis was deleted, take its reference direction to
be the common normal to the two remaining axes. Both planes $xy,xz$ still have their two
orthogonal balanced rays. Neither pair can include a coordinate axis. Even if the $x$-axis is
missing, its mate would be a surviving axis, violating distinctness. A diagonal unitary therefore
puts the possible corner coordinates, from the two required plane contacts, in the form

$$
(1,Y,Z),\quad Y\in\{a,-1/a\},\quad Z\in\{b,-1/b\},\qquad a,b>0 .
$$

The two labels in either set can be exchanged by a phase change and reparametrization. The
labels give a two-by-two array. The two diagonal corners share one perpendicular in the $yz$
pair and the two off-diagonal ones share the other. In these coordinates the remaining work is
real even if the original representation was complex.

### Both the axes and all six balanced rays survive

At least three corners remain. Label them $(a,b),(a,-1/b),(-1/a,b)$ in the array. Their
$z/y$ ratios are $b/a,-1/(ab),-ab$. The last two ratios agree by their common contact in
$yz$, and their shared direction is perpendicular to the first. Thus $ab=1$ and $b/a=1$.
This fixes all present corners and all balanced rays, since each balanced ray has at least one
surviving corner contact and its normal axis.

### One balanced ray is missing

Arrange that the **surviving** balanced ray in $yz$ is perpendicular to the two diagonal
corners. Their equal ratios give $b/a=a/b$, hence $a=b$. Those two corners have leaves of a
common type in $\{y,z\}$. If $x$ is axis 1 or 2 use type 3. If $x$ is axis 3 the diagonal
corners have the same original sign ratio in $yz$, and hence the same second leaf type.
Interchange $y,z$ to name this type $y$.

The leaf is forced by its corner and the balanced ray in $xz$, giving
$(1,-(1+Z^2)/Y,Z)$. The two diagonal leaves share a perpendicular in the tilted $yz$ pair
from the original graph. That plane is fixed by the $x$-axis. Their $z/y$ ratios must agree,
so $-a^2/(1+a^2)=-1/(1+a^2)$ and $a=1$.

### One axis is missing

The two balanced rays formerly in $yz$ are still the normals to the two opposite corner
pairs, although they need not yet lie in $yz$. For any present type $x$ leaf, the leaf
lies in the span of its corner $r=(1,Y,Z)$ and the opposite corner
$r'=(1,-1/Y,-1/Z)$, since it is perpendicular to their common normal. As
$\langle r,r'\rangle=-1$, it is forced to be

$$
X(Y,Z)=r+\|r\|^2r'
       =\left(2+Y^2+Z^2,-\frac{1+Z^2}{Y},-\frac{1+Y^2}{Z}\right).
$$

Whenever the two type $x$ leaves at a fixed $Y$ occur, their projections into $xy$ must
be parallel. They share a tilted neighbour perpendicular to the surviving $z$-axis.
But the ratio $-(1+Z^2)/[Y(2+Y^2+Z^2)]$ is injective in $Z^2$ for fixed nonzero $Y$.
Thus $b^2=b^{-2}$ and $b=1$. The same reasoning at fixed $Z$ gives $a=1$.

* If axis 3 is missing, all four type $x$ leaves occur, giving both conclusions immediately.
* If axis 1 or 2 is missing, let $y$ be the other of these two axes and $z$ axis 3.
  The two type $x$ leaves have the same $Y$ and opposite $Z$ labels, giving $b=1$.
  Choose the $Y$ labels so these two leaves have $Y=-1/a$. The other two corners have
  type $y$ leaves. In particular $(1,a,1)$ has leaf $(1,-2/a,1)$, forced by the corner
  and its contact in $xz$. Its projection in $xy$ is perpendicular to that of
  $X(-1/a,1)$, since they contact opposite members of the same tilted pair there. Thus
  $(3+1/a^2)+(2a)(-2/a)=0$, giving $a=1$.

In both cases $a=b=1$. The missing-axis case is complete, proving Theorem 11.1.

## Arbitrary additions to the height-two grid

**Proposition 11.2.** A KS set of at most 30 rays in $\mathbb C^3$ must contain at least
**three** rays outside *every* unitary copy of the real height-two integer grid. This result
uses the existing finite height-four exclusion as an input. It applies even when the outside
rays have arbitrary complex coordinates and the retained subset of the grid is unknown.

*Proof.* Write $V$ for the 49 projective points of the height-two grid. Pass to a
vertex-minimal KS subset. Each vertex is in a basis and has degree at least three. In degree
two one can extend a colouring by selecting the vertex exactly if its two neighbours form an
edge and neither is selected.

Two facts about directions in $V$ suffice. Both are small integer cross-product computations,
checking the local geometry of one fixed grid. The [verifier](check_structure.py) also checks
the numbers for each orbit representative.

1. Completing orthogonal pairs of $V$ adds 60 possible directions, the signed permutation
   orbits of $(1,1,4),(1,2,5),(2,4,5)$. Each has just its defining two neighbours in $V$,
   and the 60 form an independent set.
2. For $x\in V$ define $P_x=\{x\times y:y\in V,\ y\ne x\}\setminus V$ projectively.
   The following table gives the perpendicular pairs in $P_x$ up to the signed permutations
   taking $x$ to the listed representative.

| $x$ | size of $P_x$ | unordered perpendicular pairs |
|---|---:|---|
| $(1,0,0)$ | 0 | none |
| $(1,1,0)$ | 6 | none |
| $(1,2,0)$ | 14 | none |
| $(1,1,1)$ | 12 | none |
| $(1,1,2)$ | 18 | $(1,3,-2),(4,-2,-1)$ and the swap of coordinates 1 and 2 |
| $(2,2,1)$ | 19 | none |

Suppose there are at most two outside rays. An outside ray completing two old rays would
need the other outside ray as a third neighbour. That other ray cannot itself complete two
old rays by fact 1. Nor can the two new rays form a basis with an old ray, since the first
ray's only old neighbours already have their unique completion. So this case is impossible.

Thus if there are any outside rays, they form a basis together with an old ray $x$. Each
needs a further old neighbour, so both belong to $P_x$, even over $\mathbb C$. Fact 2 places
both in the real height-four grid. The exclusion at height four in §4 now applies to the whole
set. An independent certificate for that finite input is reported by
[Donahue](https://github.com/0thernes/kochen-specker-extremal-lab/blob/main/paper/ks-minimum.md).

## What three arbitrary replacements can do

**Proposition 11.3.** A vertex-critical KS set of at most 30 rays with at most three rays
outside a unitary copy of Conway–Kochen has **real rational** coordinates in that frame.
In particular, a genuinely complex improvement requires at least four outside rays.

Here we use one small colouring fact. For any proper subset of the 31 rays, at most **one**
ray is selected in every colouring. It suffices to give witnesses on single deletions, since
all such colourings restrict to every smaller subset. For 19 deletions the
[verifier](check_structure.py) finds colourings whose selected sets have empty intersection.
For the other 12 it finds colourings whose intersection has size one. Only the exhibited
colourings are needed for the upper bound. Each is checked on every pair and basis.

Call the retained subset old. A new ray with two old neighbours is forced to be rational
by their cross product. If the new rays induce no triangle, all but at most one have at
most one new neighbour, hence at least two old ones by minimum degree three. The remaining
ray is then fixed by the same rule.

If the three new rays form a basis, each has an old neighbour. Suppose each has just one.
Any colouring of the old set extends if at least one of these neighbours is zero, by
selecting the corresponding new ray. No further mixed basis is possible. Thus every such
neighbour is forced to be one. They cannot all be the same ray since nothing is orthogonal
to a basis. This contradicts the colouring fact. Hence some new ray has two old neighbours
and is rational. The other two are now each fixed by it and their own old neighbour.

## A construction target beyond deletion

The last argument also suggests a way to **build** a contradiction. Seek a colourable set of
at most 27 rays forcing three different rays $a,b,c$ to one in every colouring. If there is
an orthonormal basis with its successive members perpendicular to $a,b,c$ respectively, adding
it makes a KS set on at most 30 rays. This is projective antidistinguishability, related to the
compatibility criterion of [Caves, Fuchs and Schack](https://arxiv.org/abs/quant-ph/0206110).

Here is an explicit sufficient target. Write $A,B,C$ for the squared overlaps of unit
representatives of $(a,b),(b,c),(c,a)$ respectively. Arrange

$$
A=(1-u)v,\qquad B=(1-v)w,\qquad C=(1-w)u,\qquad 0<u,v,w<1 .
$$

Indeed take rows with squared moduli $(0,u,1-u),(1-v,0,v),(w,1-w,0)$.
Each inner product uses just one coordinate, so its phase or real sign can be matched
independently. The equal Gram matrices give an isometry, and the coordinate basis does
the job. The simple target $A=B=C=1/4$ uses $u=v=w=1/2$. This gives a precise geometric
specification for the three outputs of a forcing construction. No such small core is
established here, and the colouring witnesses exclude every proper Conway–Kochen subset
as that core.
