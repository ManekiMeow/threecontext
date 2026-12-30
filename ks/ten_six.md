# A four-cover KS example in dimension ten needs support four or five

**Proposition.** Suppose four disjoint bases in dimension ten have
at least six contacts per ray into every other cover. Then three
contained bases meeting in a ray cannot be three rows of a shortest
list of blockers. The proof of this proposition is geometric.

The [five-row theorem](hit/five.md) requires at least six blockers,
and [the multiplicity-two argument](hit/six.md) forces some three
rows to meet. Thus these four covers admit a colouring. Together with
[the lower bound on support](support10/README.md), this leaves only
**four or five** for the minimum support of a four-cover KS set in
dimension ten. Here support counts actual nonzero inner products, and
we use the disjoint-cover reduction of [§5.1](../RESULTS.md).

## Three rows with a common ray

Suppose the three rows occur. Each is a mixed basis. It has at most
four rays in any cover, by looking from a ray in another piece. A ray
in the span of at most five rays of one cover must be one of them
if it belongs to our union. Otherwise it would have at most five
contacts there. This observation will also be used for small subspaces.

Write $T$ for the triple intersection, $t=|T|>0$, and $D_i$ for the
rays in the two rows other than $i$ and absent from row $i$. Write
$S_i$ for the singles in row $i$ within these three rows. The rays
of $T$ and the three $D_i$ form an orthogonal family since any two
share a row. Its orthogonal complement $E$ has dimension $e\ge1$
by [the replacement lemma](nine.md). Write $b_i=|D_i|$. Subtract
the common pieces from each row to get
$$
 \operatorname{span} S_i=E\oplus\operatorname{span}D_i,\qquad
 |S_i|=e+b_i,\qquad t+e+\sum b_i=10 .
$$
The union of the three rows has size $20+e-t$. Contacts between
different $S_i$ are exactly the contacts between their projections
onto $E$.

### When the common rays are in one cover

Let that cover be $A$ and let $a$ be its contribution to the union.
A common ray forces at most four rays in the union in each other
cover. Thus $a\ge8+e-t\ge9-t$.

If every pair of rows shared a ray outside $A$, each pairwise union
in $A$ would have size at most four. Adding the three sizes counts
each element of the union in $A$ at least twice and each common ray
three times. Hence $2a+t\le12$, which together with $a\ge9-t$
would require $t\ge6$, impossible.

Choose rows 1 and 2 sharing rays only in $A$. Each has at least six
rays outside $A$. Together these already fill the maximum twelve, so
each has four in $A$, say the sets $X,Y$. Row 3 uses outside $A$
only rays of the first two. Every ray of $X\cap Y$ therefore belongs
to row 3, since otherwise it is perpendicular to that entire row.
Thus $T=X\cap Y$. Every outside ray of row 1 sees all of $A\setminus X$
and similarly for row 2. Row 3 must use outside rays from both, since
using just one row forces equality with it. Its piece in $A$ is
therefore exactly $T$.

If $X\ne Y$, take a ray in $Y\setminus X$. Its expansion in row 3
uses only outside rays from row 1. But its expansion in row 1 uses
all six outside rays there. By uniqueness all six are in row 3.
Interchanging rows forces all twelve, impossible. If $X=Y$, every
ray in row 3 occurs at least twice, contrary to $e\ge1$.

### When the common rays occupy several covers

Now the entire union has at most four members per cover. Hence
$20+e-t\le16$, or $t\ge4+e$. This leaves
$$
 1\le e\le3,\qquad \sum b_i\le6-2e.
$$

## A common line, $e=1$

In any cover, the rays having nonzero projection onto $E$ can come
from at most one of the three sets $S_i$, since their projections
from different sets must be orthogonal.

If some $b_i=0$, then $S_i$ consists of the line $E$. It expands
in each other $S_j$ using at least two covers by the small-subspace
observation, since $|S_j|\le5$. This needs at least five covers.
Otherwise at least two of the $b_i$ are one since $\sum b_i\le4$.
For each such $i$ the two rays of $S_i$ both project nontrivially
onto $E$, since neither can be the distinct ray of $D_i$. They
occupy different covers or the latter ray would lie in the span
of two rays of a single cover. This uses all four covers before the
third set has contributed to $E$, again impossible.

## Three small bases, $e=3$

All $b_i=0$. Thus the $S_i$ are three disjoint bases of a three-space.
If one uses at most two covers, every other basis must avoid those
covers when there are two, and one alone is impossible. The other
two bases would then have to use the same two remaining covers,
also impossible. So two of the bases use three covers each and
share at least two covers. Their transition matrix has at least
two zeros. This is impossible for a $3\times3$ unitary without
a row or column of support one. Two zeros in distinct rows and
columns would leave those rows with exactly one common nonzero
position. We use this fact again below.

## A common plane, $e=2$

Here $\sum b_i\le2$. First suppose $b_1=b_2=0$. The pairs $S_1,S_2$
are disjoint bases of $E$. Every cross inner product is nonzero.
Each pair uses two covers and the two pairs together use all four.
Each ray in $S_3$ projects onto $E$ either as zero or along the
partner of the ray of $S_1\cup S_2$ in its cover.

The projected rays from $S_3$ resolve the identity on $E$.
For either pair the total squared coefficients along its two rays
must agree. Indeed in the coordinates of the other pair the two
off-diagonal contributions must cancel, and the two changes of
coordinate have no zero entry. If just one pair carried all the
mass, one of its rays would expand in $S_3$ using just a single
cover, impossible. Thus $S_3$ uses every cover, so $b_3=2$ and it
has one ray per cover.

Choose $y\in D_3$. Let $z$ be the ray of $S_3$ in its cover and
$z'$ the one in the partner cover of the same pair. The two
$E$-projections of $z,z'$ are orthogonal. Their components in
$\operatorname{span}D_3$ are nonzero and orthogonal as well.
Indeed a zero component would mean the ray is already the partner
ray. Since $y\perp z$, the component of $z'$ in this two-plane is
along $y$. Its other component is along the member of the pair in
the cover of $y$. This places $z'$ in the span of two rays of one
other cover, impossible.

### The remaining plane case

After relabelling, $b_1=0$ and $b_2=b_3=1$. Denote the rays of
$D_2,D_3$ by $y,z$. The triples $S_2,S_3$ are bases of
$E\oplus\mathbb C y$ and $E\oplus\mathbb C z$. All their members
have nonzero $E$-projection. In a cover containing rays from both
triples, each triple contributes just one ray. Otherwise two rays
of one triple would have collinear projections onto $E$, and their
span would contain $y$ or $z$, impossible within one cover.

In the transition from $S_1\cup\{y\}$ to $S_2$ there is at most
one zero by the three-space argument. The same holds for
$S_1\cup\{z\}$ and $S_3$. Each triple uses two or three covers.
If it uses just two, the corresponding opposite basis must avoid
both covers by the small-subspace observation.

* Suppose the two rays $a,b$ of $S_1$ occupy different covers.
  Each triple has at most one ray in those covers. If $S_2$ used
  just two covers, both would be outside the covers of $a,b$. One
  of them has two rays of $S_2$, hence none of $S_3$, and the other
  has room for at most one ray of $S_3$ by the shared-cover rule.
  This is impossible. So $S_2$ uses three covers. It shares a cover
  with $a$, say, and avoids the cover of $b$. The one allowed zero
  is used, so $y$ must be in the cover of $b$. The ray of $S_2$ in
  the cover of $a$ now lies in the span of $b,y$, a contradiction.
* Suppose $a,b$ occupy the same cover. Both triples avoid it.
  Also $y$ is outside it, or $S_2$ would lie in the span of three
  rays of one cover. A member of $S_2$ in the cover of $y$ would be
  in $E$ and hence in the span of $a,b$. Thus $S_2$ uses exactly
  the two remaining covers, and analogously for $S_3$. Within the
  three available covers these pairs intersect only in a cover
  contributing one ray to each triple. Call these rays $u,v$,
  respectively. The other two members of $S_2$ are in the cover
  of $z$ because $S_3$ avoids that cover. But $v\perp u$, and
  $v$ is in the span of $S_2\cup\{z\}$. This puts $v$ in the span
  of three rays in the cover of $z$, the last contradiction. $\square$

## Scope of the geometric argument

More generally let $d\ge10$ and bound zeros in each other cover by
$s$ with $4s-d\le6$. Then $5s\le2d$ and $d-s\ge6$.
The same reasoning excludes three rows with a common member in a
shortest obstruction. If $T$ occurs in one cover, the two inequalities
in the first case become $a\ge 2d+e-t-3s$ and $2a+t\le3s$.
They would force $t\ge4d+2e-9s>s$. A pair meeting just in this cover
requires $2(d-s)\le3s$, hence equality. The argument using $X,Y$
works with $d-s$ in place of six. In the case of several covers,
$2d+e-t\le4s$ gives $\sum b_i\le4s-d-2e\le6-2e$,
so the same three small subspace arguments apply.

In particular at $(d,s)=(11,4)$ or $(14,5)$ there can be at most
**four** blockers in a shortest obstruction. A meeting of two rows
cannot be in just one cover, as $5s<2d$. Thus each meeting has at
least $2d-4s>d/2$ rays. With no triple, each row meets at most one
other. A selection of one row per connected component gives pairwise
disjoint blockers, so there are at most two components. The [four-row result in dimension
eleven](hit/eleven/four.md) thus also excludes $(11,4)$. A KS example
in dimension eleven must have minimum support four, five or six.
