# Five surviving bases must be connected

**Theorem 30.1.** Let $x$ be a ray of a real three-dimensional KS set
with at most 30 rays. If five bases avoid all neighbours of $x$, their
graph $G_x$ of [§23](survivor-components.md) is **connected**.
The same conclusion holds with just an uncolourable family of required
bases, retaining every orthogonality constraint.

In particular, four distinct pairs of bases forming a spanning tree
must satisfy the nonidentical product equations of
[§22](angular-products.md), regardless of the number of bases through
$x$. This concerns the incidence of the equations. They need not be
algebraically independent.

## The last possible split

Assume disconnection. By [§25](no-isolated.md) and §23 the components
are a half-turn pair $F,F'$ and three bases $A,B,C$. Sections
[26](half-turn-contacts.md)–[28](half-turn-shapes.md) force four
free pairs, each projecting onto one of the lines $R_i$ perpendicular
to the projection lines $P_i$ of $F$. All three gaps are strictly
below $\pi/4$. By [§29](three-survivors.md) and Lemma 26.2 there
is **exactly one** repeated ray among the survivors.

Say $A,B$ share $s$. Its class $d$ contains all five bases. On $P_d$
are the two opposite copies of group $d$. On $R_d$ are $s$ counted
twice and a member $t$ of $C$ with the opposite projected direction.
Use orthogonal coordinates along $R_d,P_d,x$ and representatives

$$
s=(1,0,S),\qquad t=(-1,0,T),\qquad S,T>0.
$$

The count $1+6+14+8=29$ leaves room for at most one more ray.

## Two contacts forced by the limiting quadrants

Consider the horizontal quadrant with boundary lines $R_d,P_d$,
perturbed so that $P_d$ is inside and $R_d$ is outside. There are
two such limiting choices modulo a half-turn, one approaching each
of the two complementary quadrants. Both are in intervals $J_i$
with $i\ne d$. Indeed of the other two $P$ lines just one belongs
to each limiting quadrant, since together with $P_d$ their directions
are those of a projected basis, with all three line gaps below $\pi/2$.

On either side each of $A,B,C$ now has just one eligible member,
different on the two sides. In $A,B$ the remaining rays have form
$(-S,w,1)$ and within each basis the two parameters multiply to
$-(1+S^2)$. In $C$ the remaining rays are $(T,z,1)$ with product
$-(1+T^2)$. Thus all these parameters are nonzero, and the two
choices pick opposite signs.

Every active pair containing a member of $A,B,C$ has that member
eligible, so the three forced choices automatically meet those pairs.
By Lemma 29.2 the choices must conflict. The members of $A,B$
other than $s$ have no mutual contacts across these bases. Hence
each of the two remaining members of $C$ must contact a member of
$A$ or $B$ other than $s$. There is at most one edge from $C$ to
each disjoint basis. Thus **one edge goes to each**, and in
particular $s,t$ are not perpendicular.

## How the last ray would have to be used

In $J_d$ try selecting $s,t$. This hits the three bases independently.
Any active pair on $R_d$ involving $A,B,C$ is already met, since
their only rays there are $s,t$. On $P_j,P_k$ with $j,k\ne d$
there is no pair internal to $A,B,C$ by §29. A new pole could not
support such a pair either, since two survivor occurrences would
require **two** new poles by §18.

Thus by Lemma 29.2 there must be one extra ray $y$ acting as the
mate of a ray $v$ of $A,B,C$ on a line $P_j$ with $j\ne d$. It is
the only extra ray, so its pole must be original. Since $v$ is
deselected, $y$ must be incompatible with $s$ or $t$, or selecting
$y$ extends the choice. It cannot be perpendicular to the same one
as $v$ is, since then it would already be the third member of that
surviving basis.

If $v\in C$, then $y$ is the unique common perpendicular of $s,v$.
But $v$ already has a contact in $A$ or $B$ perpendicular to $s$,
contradicting that $y$ is extra. Hence take $v\in A$ by relabelling.
Now $y\perp t$.

## A missing perpendicular direction

Reflect the second coordinate if needed and put
$v=(-S,w,1)$, $w=S r>0$. The angle between $R_d$ and $P_j$ is
one of the gaps in §28, so $0<r<1$. Since $y$ has opposite horizontal
direction to $v$ and is perpendicular to $t$, it has representative
$(T,-Tr,1)$. Orthogonality of the pair gives

$$
ST=\frac{1}{1+r^2},\qquad K=1-ST=\frac{r^2}{1+r^2}.
$$

We now account for every possible contact with $C$. Two rays
$(-S,u,1),(T,z,1)$ are perpendicular exactly when $uz=-K$.
The contact from $A$ cannot be at $v$, since its common perpendicular
with $t$ is the extra ray $y$. It is at the other parameter
$u=-(1+S^2)/w$. Thus the contacted member of $C$ has parameter

$$
z=\frac{Kw}{1+S^2}>0.
$$

The second member has parameter $-(1+T^2)/z$ and must contact the
member of $B$ with parameter $u_B=Kz/(1+T^2)$. In particular
$0<u_B<z<w$.

There can be **no** occurrence on $R_j$, the line perpendicular to
$P_j$. Indeed for a member of $A,B$ this would require parameter
$-S/r$. The negative parameters in both bases have magnitude at
least $(1+S^2)/w>S/r$. In $C$ it would require $T/r$, but

$$
\frac{z}{T/r}=\frac{S^2r^4}{1+S^2}<1 .
$$

This contradicts the multiplicity table of [§18](frame.md).
The two opposite copies on $P_j$ alone already require an occurrence
on $R_j$. This eliminates the last split and proves Theorem 30.1.
