# Five survivors have no isolated vertex through order 30

**Theorem 25.1.** In a real KS set of at most 30 rays with $h_x=5$,
the graph $G_x$ of [§23](survivor-components.md) has no isolated vertex.
Thus a disconnected graph must split as **three plus two**. This holds
also with a minimal family of required bases and all pair constraints.

There is a subtlety in applying the four-basis proof here. Deleting a
fifth obligation might make the set colourable at $x=1$. We use only
tests at $x=0$, allow heights above one, and pay for individual new
poles even when their perpendicular partners are absent.

## Restricting the obstruction

Suppose a survivor $F$ is isolated. The other four survivors must be a
quarter-turn orbit by §23. The six horizontal poles of their three
classes are present by [§18](frame.md). Also $F$ shares no ray with
the orbit. A shared member would have a direct edge to another member
of its other basis, and their obtuse projections are eligible with
opposite signs for an open interval of angles. Thus the 19-ray core and
$F$ leave at most **eight** more rays.

Fix a generic quadrant and the pole decisions of
[§21](quadrant-implications.md). Impose any one eligible choice per
orbit basis and one eligible choice in $F$. A contradiction must link
two orbit choices by a direct edge or a chain of active pairs. Indeed a
single choice cannot contradict itself, and a link to $F$ is forbidden.
Moreover, no internal pair of a shortest chain can contain a member
of $F$. Following the chain from the appropriate end up to the contact
with this member gives a link to $F$, using contraposition if necessary.
Thus **even after ignoring all pairs containing a member of $F$** the
four choices must fail to extend to the remaining active pairs.

We can therefore use the rotated tests of [§14](quarter-turn-count.md).
Each test takes three copies in the quadrant and one opposite copy.
It suffices to make those four compatible and extend them to the
remaining active pairs. In particular try the quadrant member in every
such pair, switching to the opposite copy when that copy is imposed.
Only contact with the added copy can spoil this attempt. No obligation
to hit $F$ enters this last calculation.

Outside the six original poles, count **each** new pole with $r\ge1$
remaining pairs at cost $1+2r$. Neither end can be an orbit ray.
There are at most two such poles. For each tested group use one quadrant
and its three rotations. Each pole can stop at most two rotations per
group, one in each orientation of its alternative line. Both require
the same height. A pair of unequal heights can stop at most one rotation
per group. These bounds still hold when a pole is disabled by §21.

## Neither a unit height nor a gap of $\pi/4$

All twelve tests apply. Use the weights of §14, totalling twelve.
The original poles cost at least the weight stopped, by the product and
reciprocity argument there. That calculation needs no upper bound on the
three heights. Each new pole stops weight at most **one more** than its
cost, as follows.

* For $r\ge2$ even the full weight available at one pole is only six.
* For $r=1$, unequal heights stop at most three units of weight.
  A unit pair with ordinary weights stops at most four unless all three
  requirements are 1. We can avoid that coincidence at all new poles at
  once. In the notation of [§15](quarter-turn-poles.md), the two bordering
  requirements $A=B=1$ force the gap $a>\pi/4$ and fix the position
  $\theta$ uniquely inside it. There is at most one such gap. For the
  third group's tests use the larger of $C,D$ at this position. It
  exceeds one since $H_k^2=\sin b\sin c/\sin a<1/2$. The choice works
  for either pole with this residue.
* In the exceptional weighted shape take quadrants centred on the tested
  direction. All three gaps are less than $\pi/4$. The two light groups
  have height $M$ with $M^2=1/\sqrt5<1/2$, so their required blocking
  heights are above one. A unit pair can stop only the heavy group,
  of weight at most four at this pole. Ties on quadrant boundaries can
  be resolved by an arbitrarily small perturbation.

The total available weight is at most $8+2<12$.

## A unit height, with no gap of $\pi/4$

Use the eight tests of [§16](unit-height.md), with heights $1,M,L$.
On old lines each test costs at least one extra ray. In fact a test of
group 2 costs two with no sharing unless the two adjacent gaps at group
1 are equal, by the table and product calculation in §16.

For group 3 centre its quadrant on the tested direction, possible since
$b<c<\pi/4$. Then $L=\sin c<1/\sqrt2$ and every new blocking height
for this group exceeds one. Again a small generic perturbation suffices.
At a new pole a unit pair can stop only group 2, and an unequal pair
stops at most one of each. Thus every new pole costs strictly more than
the tests it stops. There is room for none.

Equality on old lines requires equal adjacent gaps and all four pairs
to stop two tests each. They are on group 1 lines with heights
$\sqrt2,1/\sqrt2$. In a group 2 test choose all active low members.
They are compatible with each other and the core choices, as in the
equal-angle calculation of §16. Indeed the active pairs are on just
one line, and the contact heights there are $1,\sqrt2,1$ for groups
1, 2, 3 respectively.

## A gap of $\pi/4$, even if the largest height exceeds one

Write $H\ge M$, $L$ and $b,c$ as in
[§17](four-basis-minimum.md). Thus $HM=1/\sqrt2$, $ML=\sin b$,
$HL=\sin c$, $b+c=\pi/4$, $L<1/2$. Centre the four tests of group 3
on its direction, with a small generic perturbation. Each blocking
height exceeds one. On an original line the low mate has height
$L/\cos b$ or $L/\cos c$, strictly below the corresponding $M$ or $H$,
since

$$
\frac{L}{M\cos b}=1-\tan b,\qquad
\frac{L}{H\cos c}=1-\tan c .
$$

Thus each test costs two extra rays. There is no place for any new
pole, and the four blocking pairs exhaust the budget. Choose all
active low members. On their own line the strict inequalities just
proved exclude contact with the chosen copy there, since its height
times the low height is $\tan b$ or $\tan c$, below one. Across
the two lines the products with the other group's height are
$(1-\tan b)/\sqrt2$ or $(1-\tan c)/\sqrt2$, strictly below the
absolute horizontal dot product $1/\sqrt2$. The low heights are
below $1/\sqrt2$ and hence safe with each other and both group 3
copies. This extends the four choices, the final contradiction.
