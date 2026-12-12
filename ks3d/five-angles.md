# Angular obstructions with five surviving bases

Use the [required family](minimal-family.md) of real bases, or the full family
where specified. Fix $x$, orient each nonhorizontal ray towards $x$, and write
it as $r+\rho x$ with $r$ a horizontal unit vector. Its probability at $x$ is
$p=\rho^2/(1+\rho^2)$. A survivor is a required basis disjoint from $N(x)$.

## Extending a quadrant past a right angle

**Lemma 20.1.** Suppose a collection $W$ of nonhorizontal rays other than $x$
meets every survivor at $x$. Suppose its horizontal directions lie in an arc
of length $\pi/2+\epsilon$ with $0\le\epsilon<\pi/2$, and no required basis
through $x$ has **both** poles perpendicular to members of $W$. If the set
is KS with respect to the required bases, then

$$
\min_{w\in W}\rho_w^2\le\sin\epsilon .
$$

*Proof.* Suppose the inequality fails. The rays of $W$ are independent,
since a negative horizontal inner product in the arc has magnitude at
most $\sin\epsilon$. Put $x$ at zero. For each perpendicular pair of poles
select one of them so that the horizontal line of the still active
alternatives lies in the arc. Here a line lies in the arc if it has a
representative there. The alternatives at the zero pole project onto the
line of the selected pole. At least one line works since the arc spans a
right angle. If $W$ forces a pole to zero, use its mate, whose line contains
the projection of the forcing ray. When both poles are forced to zero their
basis is not required by hypothesis, and both lines lie in the arc. Select
every unpaired pole unless forced to zero.

Thus every active alternative pair can be represented by one horizontal
direction in the arc and its opposite. If $W$ cannot be extended, the
[implication argument of §12](rooted-bases.md) gives a chain from one member
of $W$ to a ray perpendicular to a member of $W$. These members may be the
same. In the actual orientations, successive horizontal inner products
along the chain are positive and the final one is negative. Their product
is $-\rho_v\rho_w$ for the endpoints $v,w\in W$ by telescoping. Reorient
all internal directions into the arc. Each sign occurs twice in the product,
so some factor is still negative. Its magnitude is at most $\sin\epsilon$,
and the others have magnitude at most one. This contradicts the hypothesis.

An equivalent direct colouring avoids the implication graph. Choose a number
$s$ strictly between $\sqrt{\sin\epsilon}$ and the smallest height in $W$,
with $s<1$. For each active pair, take the member pointing into the arc
if its height is at least $s$ and its mate otherwise. A member taken outside
the arc has height greater than $1/s$, so it is safe with every selection.
Two members inside the arc have height product greater than $\sin\epsilon$.
This procedure respects any choice already fixed by $W$.

## A circle of fifteen positions

At five survivors use the fifteen arguments of their projections, including
multiplicity, in increasing order
$\theta_0,\ldots,\theta_{14}$, with $\theta_{i+15}=\theta_i+2\pi$.
Each generic quadrant contains three or four occurrences, by
[Proposition 18.2](frame.md). Hence

$$
\theta_{i+3}-\theta_i\le\pi/2,\qquad
\epsilon_i=\theta_{i+4}-\theta_i-\pi/2\ge0,\qquad
\sum_{i=0}^{14}\epsilon_i=\pi/2.
$$

The second assertion follows since five occurrences cannot fit in a generic
quadrant. For the first, any larger gap would leave a quadrant containing at
most two. The sum follows by telescoping. **These are exactly the spacings
of the classes modulo a quarter-turn**, with repetitions contributing zero.
Indeed addition of 4 visits all fifteen indices cyclically, and the residues
advance by the nonnegative $\epsilon_i$, making one circuit in total.

**Theorem 20.2.** Suppose each class has at most three occurrences. Write
$d$ for the number of different classes, and $p_i$ for the probabilities
of the ordered occurrences. For every $i$ with $\epsilon_i>0$,

$$
\min_{i\le j\le i+4}p_j\le
\frac{\sin\epsilon_i}{1+\sin\epsilon_i}.
$$

In particular there is an overlap satisfying

$$
\min_j p_j\le\frac{\sin(\pi/(2d))}{1+\sin(\pi/(2d))},
\qquad d\ge\max(5,15-2m_x).
$$

At $d=5$ this is $\sqrt5-2$. At $m_x=1$ the bound is below $0.108$.

*Proof.* The five successive occurrences in the window have distinct
directions by the table in §18. No two project perpendicularly. Indeed
two consecutive occupied directions of one class, a quarter-turn apart,
are **four** positions apart in the angular order. To see this, rotate
four quadrants past the class. The unique quadrant with three entries
before the rotation is the one gaining an entry. Thus a quadrant between
two occupied successive directions had four before the crossing, one at
its left boundary and three strictly between. This uses the assumption
of at most three occurrences in the class. In our window the two positions
four apart span strictly more than a quarter-turn. Also the span is less
than $\pi$, since at least five distinct classes occur.

Any two entries other than the two ends are separated by at most $\pi/2$,
as is each end from every interior entry. If the ends are in the same basis
or are otherwise perpendicular their height product is exactly $\sin\epsilon_i$,
which gives the bound. Otherwise all five are from different bases. They
are independent and meet every survivor, and Lemma 20.1 applies since
there is no perpendicular pair of projections. Take the smallest positive
spacing to get the second inequality. At most two repetitions beyond the
first occur per class and each repeated class needs a basis through $x$.

### A local cost in rays

**Proposition 20.3.** Keep the same hypotheses and take the inclusion-minimal
family of §19. Put $r=m_x$, and write $r_3$ for the number of classes
of size three. Let $D$ be the number of positive spacings
whose two ends are **not** perpendicular in three-space. Then

$$
n\ge16+2r+D+\left\lceil\frac{\max(0,D-2r_3)}2\right\rceil .
$$

More precisely, such a spacing needs a ray outside the fifteen occurrences
and outside the poles, projecting into one of the two end intervals of
width $\epsilon_i$. A projection strictly inside a spacing modulo $\pi/2$
can pay only for that spacing.

*Proof.* For the five choices in the proof of Theorem 20.2 use the same
pole decisions as in Lemma 20.1, then choose the member pointing into
the arc in every remaining active pair. This agrees with any preselected
member, as the opposite direction is outside. All bases are met. Some two
selected rays must be perpendicular. Their angular difference must exceed
$\pi/2$. Consequently they lie at opposite ends of the arc, in

$$
[\theta_i,\theta_i+\epsilon_i]\quad\text{and}\quad
[\theta_i+\pi/2,\theta_i+\pi/2+\epsilon_i].
$$

At least one is outside the fifteen, since exactly the five occurrences
in the window project into the arc and those five are independent. The two
intervals reduce to one closed spacing modulo a quarter-turn. Assign the
spacing to the class of one such extra ray. The baseline count $16+2r$
includes $x$, the $2r$ mandatory poles and the fifteen distinct occurrences.

Now count the cost outside the baseline for each class that receives a charge.
Every extra nonhorizontal ray has a required mate at its unique pole, by §19.
The ray, mate and pole all have the same angle modulo a quarter-turn, so costs
in different classes are disjoint.

* With no occurrence, the charge is interior to one spacing and costs at
  least three rays. Neither member of the pair nor its pole is in the baseline.
* In a singleton class at most two spacings can charge. At such a boundary
  the charged ray must point exactly as the occurrence does. Both ends of
  the offending perpendicularity have angular separation **strictly** greater
  than $\pi/2$, so an endpoint of a spacing can supply only the outermost
  direction on that side. The opposite mate therefore lies outside the fifteen.
  The pole is also outside the baseline by Theorem 19.3. Again the cost is at
  least three.
* For a class of size two the two possible charges must use its two different
  oriented directions. Indeed the consecutive occurrences at the same residue
  in the step-four order are respectively the right endpoint of the incoming
  positive spacing and the left endpoint of the outgoing one. The two
  directions differ by a quarter-turn. Their mates therefore lie outside the
  fifteen and the two pairs are disjoint. Each charge costs two.
* In a class of size three the corresponding outer directions are opposite.
  Each charge still costs its own ray. At most $2r_3$ charges can have this
  reduced cost.

This gives one ray per charge and at least another half for each charge
beyond $2r_3$, proving the integer bound.

This is a necessary cost only. A perpendicular pair at a spacing can also
be part of a longer implication chain. The angular bound and this incidence
bound hold simultaneously.
