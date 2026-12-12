# Binary implications at any number of surviving bases

Fix a ray $x$ of a real configuration. The required bases may be a subfamily,
as in [§19](minimal-family.md). Put $x$ at zero and call its neighbours
poles. Orient each nonhorizontal ray towards $x$ and write it as
$r_v+\rho_v x$, with $r_v$ a horizontal unit vector and $\rho_v>0$.
Choose an open horizontal quadrant $Q$ with no directions on its boundaries.

**Theorem 21.1.** There is an explicit family of restricted colourings,
one problem for each generic $Q$ modulo a half-turn, whose feasibility is
decided exactly by directed reachability. If the set is KS, **every** problem
has a directed path from a survivor with its sole eligible ray in $Q$ to a
survivor with its sole eligible ray in $-Q$.

This is a necessary test for KS. Failure of all these restricted colourings
does not rule out a different colouring.

### Fix the poles

* For a perpendicular pair of poles, select the one with its unoriented
  line in $Q\cup(-Q)$. A basis through $x$ is then hit exactly once.
* Select every unpaired pole that has no contact to any survivor. For all
  other unpaired poles use the same sign rule as for a pair.
* A perpendicular pair of poles with no survivor contacts and alternatives
  at only one end can instead always be settled by selecting that end.

The alternatives at a pole are the two other members of any required basis
there away from $x$. Distinct pairs are disjoint by uniqueness of the pole
neighbour. When the pole is selected both alternatives are set to zero.
Otherwise they project in opposite directions, one in $Q$ and one in $-Q$.

Restrict eligible nonhorizontal choices to projections in $Q\cup(-Q)$.
Their only possible pole neighbour, if any, is on the perpendicular line.
The overrides above never affect a survivor. In each survivor the three
oriented projections are pairwise obtuse. They lie in three different
quadrants, so **exactly one or two** are eligible. With two, their signs
are opposite. All alternatives in active pairs are also eligible.

### The directed graph

For each eligible ray in a survivor or active pair make a node. Interpret
node value one as selecting a positive ray (in $Q$) or **omitting** a
negative ray (in $-Q$). Use just one node per actual ray.

1. A sole eligible ray in a survivor forces its node to one if positive,
   zero if negative.
2. A required pair of opposite signs, including the two eligible members
   of a survivor, gives equal node values. Join the nodes both ways.
3. Every perpendicular pair among the nodes has opposite signs, since
   same-sign projections have positive dot product. Add an arc from the
   positive to the negative node. This encodes the inequality that the
   first node value is at most the second.

A directed path from a forced one to a forced zero is an obstruction.
Otherwise assign one to the nodes reachable from forced ones and zero to
all others. The resulting selection meets every obligation and respects
every edge. This proves Theorem 21.1. The graphs change only at the
finitely many boundary angles of projected lines.

### A constraint independent of coordinates

As the quadrant rotates modulo $\pi$, a given survivor has a sole eligible
ray for exactly half the time. For a graph-only consequence, take **all**
survivor occurrences as endpoints, keeping their basis labels. Allow an
endpoint pair from different bases if there is an orthogonality edge between
them, or a chain using pairs at poles as follows.

$$
v=v_0\to v_1\to\cdots\to v_{m-1},\qquad v_{m-1}\perp w,
\qquad v_{i-1}\perp\bar v_i .
$$

Here $v_i,\bar v_i$ for $i>0$ are the alternatives at a pole. The case $m=1$
is a direct edge. We can demand distinct internal pairs, each distinct
from the pairs of the endpoints if the latter are paired.

**Proposition 21.2.** At any ray of a real KS set, at least three different
pairs of survivor occurrences from different bases must be linked in this
way. Moreover they must pass the product and angular tests in
[§22](angular-products.md).

*Proof.* For fixed $Q$ choose one eligible occurrence in each survivor,
independently. Try to impose all these choices and complete the active
pairs. No further survivor obligation is needed. A conflict either is direct
or gives a chain as above from one imposed choice to another, by closing under
implications as in [§12](rooted-bases.md). In this argument every implication
preserves the sign of a projection and a terminal perpendicular contact
reverses it. Thus the endpoints are different choices of opposite signs.
There is no possible conflict within a single starting choice.

For completeness, if the closure is independent each undecided pair can
be completed by taking its higher member, with ties arbitrary. No new
conflict with the closure is possible because that would have forced the
other member. A conflict among new choices is impossible by strict increase
of height under an implication. Indeed
$r_{v_{i-1}}\cdot r_{v_i}=\rho_{v_{i-1}}/\rho_{v_i}$, with equality to 1
only for the same ray. Thus repeated positions may be dropped. A chain
cannot use both members of an internal pair since they have opposite signs.
If the last position is the mate of $w$, shorten the chain by one step.
An earlier appearance of this mate likewise gives a shorter chain.

Take the quadrant uniformly modulo $\pi$, then choose the eligible member
uniformly in each survivor. Each fixed occurrence is eligible for half of
the angles, and shares eligibility with another for a positive interval
since its projection line differs from both others. Thus its selection
probability is **strictly below** $1/2$. Every trial must contain a linked
pair among the imposed choices. Two pairs cannot cover the trials by the
union bound. The sharper numerical form is in §22.

The reachability test uses all forced values and implications at once.
Proposition 21.2 serves a different purpose. A path between two chosen
occurrences uses only the pairs at poles internally, making it possible to
eliminate every internal height from the obstruction.
