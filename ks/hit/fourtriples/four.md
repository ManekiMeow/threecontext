# At least four triply used vertices

Consider the [six-row setting](../complement/triple10.md) at arbitrary
rank in dimension $dr$ with $d\le10$. If no pairwise contacting
transversal hits all six rows, then **at least four vertices carry
three labels**. The argument allows crossings between any two
triples of rows.

Use trace divided by $r$. Write $O,L,D,T$ for the sums of projections
at vertices carrying zero, one, two or three labels, and put
$t=\operatorname{tr} T$. As before
$$
 D=2I+O-2T,\qquad L=2I+T-2O.
$$
Assume $t\le3$. On the triply used vertices draw the edges of contact.
This graph is nonempty by the complementary-pair theorem. Edges join
only complementary label sets, so there is either one edge (**pair**)
or a two-edge path (**wedge**). In **pair** there may be an isolated
third vertex.

## Local operators

Choose a uniformly random directed edge and use its first endpoint $x$
as root. Put $W=P_x$. Retain vertices in the three other covers in
contact with $x$, grouping them within each cover by membership count
0, 1, 2 or 3. Let $B,S,H,J$ sum the twelve group projections by count.
All retained labels lie among the three missing labels. Hence $H+J$
is a projection and $S$ is orthogonal to $J$. A triple of distinct
retained groups with counts summing to at least three has zero product
trace as in the complementary-pair test. Each retained cover sum
$M$ satisfies $WM=W$, and
$$
 W(L-S)=W(D-H)=0,\qquad WB=W(H+2J).
$$
Indeed $WT=W(I+J)$, $WD=WH$ and $WO=WB$.
The verifier multiplies each equation by up to two letters and traces.

Each retained triply used vertex $y$ satisfies $\|WP_y\|\le1/3$
by the [reflection argument](../hidden.md). Indeed a transversal
through both vertices would hit all rows. For $p=1$ in **pair**
or $p=2$ in **wedge**, the nonzero spectrum of $T$ lies in
$[1-\sqrt p/3,1+\sqrt p/3]$. To see this, concatenate isometric
frames for the triply used vertices. Their Gram matrix is identity
plus two adjoint off-diagonal blocks between the two sides of the
contact graph. The rectangular block has at most $p$ nonzero
subblocks with norm at most $1/3$, all in one block row. Its norm
is at most $\sqrt p/3$. In particular the Gram matrix is invertible,
the support projection $Z$ of $T$ satisfies $\operatorname{tr}Z=t$,
and
$$
 Z/2\preceq T\preceq 3Z/2,\qquad
 T(pI-9(T-I)^2)\succeq0.
$$
In **pair** the two bounds improve to $2Z/3,4Z/3$ respectively.
In either case $WJW\preceq pW/9$ and $JWJ\preceq pJ/9$.
Thus we can use $W\succeq cWJW$ and $J\succeq cJWJ$ with
$c=9$ in **pair** or $c=4$ in **wedge**.

The support projection $P$ of $O$ satisfies $\operatorname{tr}P\le
\operatorname{tr}O$ and $O\preceq 7P/4$, by $2O\preceq2I+T$.
At a retained doubly used vertex $y$ use the same common-neighbour
sums $U,V$ as in the complementary-pair proof. Here
$U+4V/7$ is a positive contraction, giving
$\|WP_y\|\le7/15$. Consequently for a retained group $A$ of
count two or three respectively,
$$
 49\operatorname{tr}A\ge225\operatorname{tr}(WA),\qquad
 \operatorname{tr}A\ge9\operatorname{tr}(WA).
$$

## The three rows containing the root

Call these rows $F$. Let $T_F$ sum the projections at vertices
in all three and $Q_F$ those at vertices in at least two of the
three. Both are projections. The sum over all vertices missing $F$
is $I+Q_F+T_F$, by subtracting the three row resolutions from the
four cover resolutions and adding back the repeated vertices with
their excess multiplicities. This includes every omitted vertex
and all retained vertices. Since $T_F\preceq T-J$, we obtain
$$
 O+S+H+J\preceq2I+T-J.
$$
This step does not require the two unions of rows to be disjoint.

## Comparing the endpoints

Let $f(A)=\operatorname{tr}(A^2-A)$ and $C=f(T)$. Each directed edge
has a second endpoint $y$. Its retained singleton, double and triple
lists are disjoint from the corresponding lists for $x$, since the
allowed label sets are disjoint. The shared omitted vertices are
mutually orthogonal, since any contact among them would complete
$x,y$ to a forbidden transversal. There is at least one such vertex in
each of the two remaining covers by expanding $WP_y$ in either cover.
Moreover the retained omitted vertices at either root cannot all be
mutually orthogonal by the [six-row argument](../six.md). That argument
works at arbitrary rank by using $W$ and normalized traces in place of
a unit vector. Each endpoint therefore has a private omitted neighbour.
It follows that
$$
 \operatorname{tr} B\ge3,\quad \operatorname{tr} O\ge
 \operatorname{tr} B+1,\quad \operatorname{tr}J\ge1.
$$
In the following inequalities read the scalar quantities as averages
over the directed edge. Expanding in ordered pairs of distinct
vertices gives
$$
 f(O)\ge2f(B),\quad f(L)\ge2f(S).
$$
The list comparisons give $\operatorname{tr}L\ge2\operatorname{tr}S$,
$\operatorname{tr}D\ge2\operatorname{tr}H$ and
$\operatorname{tr}T\ge2\operatorname{tr}J$. Similarly
$$
 \operatorname{tr}OL\ge2\operatorname{tr}BS,\quad
 \operatorname{tr}OD\ge2\operatorname{tr}BH,\quad
 \operatorname{tr}OT\ge2\operatorname{tr}BJ,\quad
 \operatorname{tr}LD\ge2\operatorname{tr}SH .
$$

## Global identities

For every triply used vertex $x$, including an isolated one, the
local identities give $WOW=W(H+2J)W$ and
$WO^2W=W(H+4J)W$. For distinct triply used vertices $x,y$,
$$
 P_x O P_y=2P_xP_y
$$
whenever the labels are complementary. This follows by expanding in
the two covers missing both, since a common neighbour can have no
label. The graph on these vertices has no triangles. Expanding sums
thus gives
$$
 \operatorname{tr} T(O^2-O)=2C,\quad
 \operatorname{tr}(T^2-T)O=2C,\quad
 \operatorname{tr}(T^3-3T^2+2T)=0 .
$$
Also $2\operatorname{tr}(WJ)\le C\le2p/9$. In **pair** the residual
$R=T-W-J$ consists only of isolated vertices, hence
$\operatorname{tr}(RO)\le\operatorname{tr}R$.
For any integer $j$ the nonnegative diagonal squares
$\operatorname{tr}(10P_xOP_x-jP_x)^2$ and the off-diagonal terms
from the edges yield
$$
 100\operatorname{tr}(TOTO)\ge400 C+20j\operatorname{tr}(TO)-j^2t.
$$

Write $\tau$ for the averaged real trace. For words $Y$ in $T,O,P,Z$
we have the following identities, used through total length four.

| Case | $\tau(J)$ | First identity | Second identity |
|---|---:|---|---|
| pair | $1$ | $\tau(WY)=\tau(JY)$ | $\tau((T^2-T)Y)=\tau((WJ+JW)Y)$ |
| wedge | $3/2$ | $\tau(TY)=2\tau(JY)$ | $3\tau((T^2-T)Y)=4\tau((WJ+JW)Y)$ |

In the wedge, the root is the centre with probability $1/2$ and
each leaf with probability $1/4$. Thus $J$ includes each vertex with
probability $1/2$ and the root is incident to each edge with
probability $3/4$.

## Exact verification

Run `python3 -I check.py` in this directory. The verifier uses the same
trace and Gram rules as the complementary-pair verifier. Average also
over permutations of the three other covers. The letters are $W,I-P$,
$(O-B)/2,R$, the twelve local groups and $I-Z$. They are projections
except for the positive contraction $(O-B)/2$. In particular $R$
is a projection orthogonal to $W$, and also to $J$ in **pair**.

Exterior Gram operators are the letters, $I$, $I-M,M-W$,
$H,J,H+J$ and their complements, $2P-O$, $I-(O-B)/2$,
$I-R,I-R-W,2I-T,L-S,D-H,L,D,O$, the linear bounds above on
$T,O,O+S+H+J$, and $4I-2B-S,3I-2H-S-3J$. The last two are
positive by the identity for $L$ and the three retained missing
rows respectively. The polynomial and compression bounds involving
$T,W,J$ are traced against positive operators from the same lists
or the support projections. Scalar tests include
$f(A)\ge0$, $\operatorname{tr}A(A-I)^2\ge0$ for the sums of vertex
projections $O-B,L-S,D-H,O,D,L,T$, and nonnegativity of four-letter
words with opposite equal letters.

Both integer combinations give negative upper bounds after allowing
ten times the sum of absolute rounding coefficients, proving the claim.
