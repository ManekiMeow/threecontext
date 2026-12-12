# The three other survivors cannot be disjoint

**Theorem 29.1.** If $G_x$ is disconnected at five surviving bases
in a real KS set of at most 30 rays, the three survivors outside the
half-turn pair have a repeated ray.

The proof uses an angular obstruction for three bases. The relevant
directions belong to rays with **no** contacts to the other two bases.

## The complementary test intervals

Use [§28](half-turn-shapes.md). The half-turn component consists of
$F,F'$. Denote the other three bases by $A,B,C$. The horizontal
projection lines of $F$ are $P_i$, with perpendiculars $R_i$.
Rotate the pair of opposite quadrants modulo $\pi$ as in
[§21](quadrant-implications.md). Write $q=\pi/2$. Call a line
eligible when it has a representative in the open quadrant.

At a generic angle either one or two of the $P$ lines are eligible.
Write $I_i$ for the interval with just $P_i$, and $J_i$ for that
with just $P_j,P_k$ where $\{i,j,k\}=\{1,2,3\}$. These alternate.
Indeed the six boundary events are distinct and each changes the count
by one. The $I_i$ are the three tests in §26, of lengths $b,c,a$,
all below $q/2$ and summing to $q$. The $J_i$ are their quarter-turn
translates. The eligible original lines in $J_i$ are

$$
R_i,\ P_j,\ P_k .
$$

**Lemma 29.2.** On $J_i$ there cannot be independent eligible choices
meeting $A,B,C$ that can be extended to the active pairs containing
a member of $A,B,C$. Here one can ignore all four free pairs, and
all pairs containing a ray of $F,F'$.

*Proof.* Choose representatives of $F,F'$ in the same quadrant,
possible since both have two eligible members of opposite signs.
The chain test of §21 must link two imposed survivor choices. The
endpoints cannot be in different components, and the two choices
from $F,F'$ have the same sign. So both endpoints are from $A,B,C$.

An internal pair containing a member of $F,F'$ gives a partial chain
to that member from one of the two ends, as in §23. Likewise, an
active free pair is on $R_i$, and has a contact with a member of
$F,F'$ projecting to $P_j$ or $P_k$ by §28. This member is eligible.
If the pair occurs internally, follow the chain up to the member
with that contact, starting at the appropriate end by contraposition,
then take the contact. This again links the two components.
Thus only the indicated pairs can occur internally. A chain using
just these is impossible if the choices already extend to them.

For later use, no two of $A,B,C$ can have distinct rays forming
an alternative pair on a $P$ line. The two opposite copies in $F,F'$
already occupy that line, and the multiplicity table of
[§18](frame.md) permits at most three occurrences there. On $R_i$
there is room for at most one pair between $A,B,C$.

## Three disjoint bases

Suppose $A,B,C$ are disjoint. We have already spent all 30 rays,
on $x$, six poles, fifteen survivor rays and eight free-pair members.
Thus the only active obligation left in Lemma 29.2 is a possible
pair on $R_i$ between two of $A,B,C$. In particular there is no
additional mate outside those bases to consider.

Between two disjoint bases there is at most one orthogonality.
In their orthogonal transition matrix two zeros in a row or column
would give a shared ray. Two zeros in distinct rows and columns,
with no shared ray, would leave one nonzero term in the inner product
of those rows. In each of $A,B,C$ choose a ray having no contact to
the other two bases. Call these three rays private in this proof.

**At most one private ray is eligible on each $J_i$.** Suppose the
private rays in $A,B$ are eligible. With no pair obligation take
both and any choice from $C$. A required pair involving $C$ is met
by taking its $C$ member together with both private rays. For a
required pair between $A,B$, first pick any eligible member of $C$.
It is compatible with at least one end of the pair, since the only
common perpendicular is horizontal. Take that end and the private ray
of the other basis. All choices contradict Lemma 29.2.

## The three private directions are determined

For two projective lines at distance $d\in[0,q]$ the set of orientations
where both are eligible is an interval of length $q-d$ on the circle
of length $\pi$. For any two private lines this interval must lie in
a single $I_i$, up to endpoints, so $d>q/2$.

The three gaps between successive private lines on this circle all
exceed $q/2$. Each is therefore less than $q$ and equals the corresponding
pair distance. No quadrant contains all three lines. Their three
pairwise eligibility intervals hence have disjoint interiors and sum
to length $3q-\pi=q$. They exhaust the $I_i$. Thus the private count
on $I_i$ is two and on $J_i$ it is one, since eligibility reverses
after a quarter-turn.

Whenever a $P$ line enters, a private line must leave at that very
instant. It can only be its perpendicular. So the private lines
are **exactly $R_1,R_2,R_3$**. Label their bases $A_1,A_2,A_3$
accordingly.

## Inconsistent signs

On $J_i$ take the private member of $A_i$. Any remaining pair
obligation on $R_i$ must be between $A_j,A_k$ since $A_i$ has
just one ray projecting there, its private ray. Then $A_j,A_k$
must each have just one eligible member, and these two members
must be orthogonal. Indeed, with no pair obligation only their
unique possible contact can obstruct a choice. With a pair obligation,
an alternative choice in either basis works with the opposite end
of the pair, again by uniqueness of the contact.

Orient all projections towards $x$ as before. Let $u_i$ be the
quarter-turn of the projected unit direction of member $i$ of $F$.
Thus $u_i\cdot u_j<0$ for $i\ne j$. Write the private directions
as $\sigma_i u_i$ with $\sigma_i\in\{1,-1\}$.

The forced member of $A_j$ is constant throughout $J_i$. Changing
it would require two simultaneous crossings in one basis, which
has three different classes modulo $q$. Its projection line thus
lies in the closed interval between $P_j$ and $P_k$ through $R_i$,
the intersection of all these quadrants on the line circle. On
orienting this interval around $u_i$, the dot product with $u_j$
is negative except at the endpoint $P_j$, where it vanishes.
The actual direction must have negative dot product with the
private direction $\sigma_j u_j$ in its basis. Consequently its
sign relative to the quadrant containing $u_i$ is $\sigma_j$.
Likewise the other forced sign is $\sigma_k$.

Orthogonality requires $\sigma_j\sigma_k=-1$. This must hold for
all three complementary pairs. Multiplication gives $1=-1$,
proving Theorem 29.1.
