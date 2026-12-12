# What the eleven extra rays must do

Take the real equality case $h_x=4$ of [Theorem 12.1](rooted-bases.md). The 19 mandatory
rays are $x$, three perpendicular pairs of poles, and the twelve rays $q_i^s$ obtained by
rotating a basis $q_1^0,q_2^0,q_3^0$ about $x$ through $s$ quarter-turns, $s=0,1,2,3$.
Call the four copies of $i$ a group. Use the same gap parameters $a,b,c$ and heights
$\rho_i$ as in §12, and take $x$ unit.

**Theorem 13.1.** If the whole KS set has at most 30 rays, at least one of the following
coincidences is necessary.

1. One gap parameter equals $\pi/4$, or one height equals 1.
2. Take two rays in **different groups and different bases** among the twelve, with common
   normal $y$. For some such pair, at least one of these conditions holds.
   * The squared overlap of $y$ with $x$ is $1/2$.
   * $y$ or its mate in the plane $\operatorname{span}(x,y)$ is perpendicular to a ray of
     the third group.

These are restrictions purely on the **starting basis and axis**. They allow extra poles in
arbitrary directions and arbitrarily tilted pairs. Up to the quarter-turn, there are only
three choices of two groups and three relative rotations to test in part 2. In particular
almost every choice of the two shape parameters is excluded.

## Twelve attempts to extend a colouring

Suppose part 1 fails. Ignore rays in no triangle, which can always receive zero.
For each group $i$, first put one of its directions at angle zero. Label the next and
previous groups $j,k$ in cyclic order modulo $\pi/2$, and relabel the gap parameters
cyclically. Representatives of the three groups have horizontal angles
$0,\pi/2+a,\pi+a+b$ and heights $\rho_i,\rho_j,\rho_k$. In particular

$$
\rho_i\rho_j=\sin a,\qquad \rho_j\rho_k=\sin b,\qquad \rho_k\rho_i=\sin c .
$$

Take a generic quadrant containing the angles $-c,0,a$ in its interior, possible since
$a+c<\pi/2$. Apply the open-quadrant rule of §12. These three angles hit three bases,
at quarter-turns $1,0,3$ respectively. Try to meet the missing basis by adding the copy
of $i$ at angle $\pi$. Repeat this test at all four rotations of the **same** quadrant.
Doing this for each group gives twelve tests.

The added ray is compatible with every selected pole, since its horizontal line lies in
the quadrant. It is compatible with the selected copy at angle zero because $\rho_i\ne1$.
Contact to the selected ray at $a$ would require $\rho_i\rho_j=\cos a$, hence $a=\pi/4$.
The same applies at $-c$. If its own orthogonal mate in the plane through $x$ is selected,
deselect that mate. It is outside the twelve rays, and any basis containing it must use
its unique pole and the newly added ray. Thus this exchange loses no basis.

Each test must therefore be stopped by a **selected extra ray** $y$ with horizontal
projection on a different line from the added ray. In particular $y$ is nonhorizontal.
It lies in a basis at its unique pole, since the four pole-free bases have already been
specified. Count how many of the twelve tests these extra rays can stop.

## Charging tests to extra rays

For any fixed oriented horizontal direction, exactly one of the four rotated quadrants
of each group contains it. For a test with that direction, orthogonality to the added
ray determines a unique required height. Reversing the orientation meets the opposite
test with the **same** required height. In particular any ray can stop at most one test
per group.

Suppose part 2 fails. A ray stopping two tests is perpendicular to two rays of the
twelve in different groups. Those two cannot be in the same basis since then the
blocker would itself be in the core. It cannot stop a third test.

* If the blocker has a core mate at its pole, that mate must be in the third group.
  Indeed for a group used in the two tests the blocker's projection line differs from
  the group's line at the test, and cannot be perpendicular to it either. Contact to
  the third group contradicts the failure of part 2.
* Otherwise the blocker belongs to a pair of extra rays. Its mate cannot stop a test
  of either of the same groups. That would require equal heights in opposite orientations,
  hence height 1 by reciprocity. Nor can it stop a test of the third group, again by part 2.

Thus each pair of extra rays stops at most two tests, and an extra ray paired with a core
ray stops at most one. Additional poles stop none. We need at least twelve extra
nonhorizontal rays, giving $n\ge31$. This proves Theorem 13.1.

## How to use the reduction

For a fixed orthogonal basis $e_1,e_2,e_3$ let $x$ vary in its positive octant. Its squared
coordinates are exactly the three squared overlaps $p_i=\rho_i^2/(1+\rho_i^2)$. The
quarter-turn is $R(v)=x\times v+(x\cdot v)x$. Given two copies $u,v$, put

$$
y=u\times v,\qquad z=\|y\|^2 x-(x\cdot y)y .
$$

The three tests in part 2 are $2(x\cdot y)^2=\|y\|^2$, $y\cdot w=0$, $z\cdot w=0$
with $w$ in the third group. These are polynomial equations on the unit sphere.
Part 1 also has algebraic tests. A gap of
$\pi/4$ corresponds to $\rho_i^2\rho_j^2=1/2$, and unit height to $p_i=1/2$.
None of these equations holds identically. The single choice $x=(4,5,6)/\sqrt{77}$
misses all of them, as checked [exactly](check_structure.py). Thus the remaining shapes
lie on a finite union of curves and points.

The Conway–Kochen point $(1/2,1/3,1/6)$ survives. The stored construction uses precisely
twelve extra rays. The later [Theorem 17.1](four-basis-minimum.md) rules out
eleven even on the exceptional shapes. Configurations with $h_x\ge5$ at every
ray require a different argument.

## The equally spaced case

**Corollary 13.2.** If the four pole-free bases have $p_1=p_2=p_3=1/3$, a real KS set
requires **at least 33 rays**.

*Proof.* The gaps are all $\pi/6$. Neither part of Theorem 13.1 holds, as the same
exact check with $x=(1,1,1)/\sqrt3$ verifies. The counting proof requires twelve
extra nonhorizontal rays. At order at most 32 there could be one additional pole.
It would be unpaired among the poles and would have no contacts to the core outside
$x$. In every quadrant test we could select this pole and discard both alternatives
in each pair at it. This preserves all bases and independence prior to adding the
missing ray, which is also compatible with that pole. The twelve extra rays would then
be needed at the original six poles alone. Consequently no additional pole can have
alternatives.

Now put $x$ at one and select the four copies of group 1. They are mutually compatible,
with horizontal angles differing by multiples of $\pi/2$ and squared height $1/2$.
This hits all four pole-free bases. If these choices could not extend to the pairs
at the poles, the implication argument of §12 would give a chain from a selected
copy to a ray perpendicular to a selected copy, possibly a different one. Indeed
the same closure argument concatenates paths from two starting rays.

Multiplying the absolute horizontal inner products along that chain, including the
last perpendicular contact, gives exactly $1/2$ by telescoping the heights. There
are at least two factors since the initial choices are compatible. All factors are
strictly between zero and one. For the last factor, a value of one would mean
the last ray is the mate of the target copy, and we can end one step earlier.
The only available horizontal lines are spaced by $\pi/6$. Thus each factor is
$1/2$ or $\sqrt3/2$. No product of two or more of these factors is $1/2$. This
contradiction proves the corollary.

## A 25-ray construction attempt on an exceptional curve

Take $a=\pi/4,\tan b=3/8,\tan c=5/11$. The three squared overlaps with $x$ are
$5/11,3/8,15/88$. This moves off the Conway–Kochen point while keeping the extra
orthogonalities associated with the $45^\circ$ gap. To construct the set, use $x=e_3$
and four horizontal unit vectors

$$
r_1=(1,0),\quad r_2=(-1,1)/\sqrt2,\quad r_3=(-5,-11)/\sqrt{146},\quad
r_4=(\sqrt5,1)/\sqrt6 .
$$

Take these lines and their horizontal perpendiculars as eight poles. For each $i$
take $r_i+\rho_i x$ and its three quarter-turns, with

$$
(\rho_1^2,\rho_2^2,\rho_3^2,\rho_4^2)=(5/6,3/5,15/73,1).
$$

The [exact check](check_structure.py) gives 25 rays, 50 edges, ten bases and minimum
degree three. The first three groups supply our four pole-free bases. The point of
group 4 is to block the natural choice of $x$ and all four highest-scoring rays in
group 1. Its two opposite copies are orthogonal and meet opposite copies of group 1,
since $r_1\cdot r_4=\rho_1$. With $x$ selected their pole is zero, so they cannot both
be blocked. The rotated pair works the same way.

**Proposition 13.3.** Every real extension to at most 30 rays with still just four
pole-free bases is colourable. Thus to turn this seed into a record one must introduce
a fifth pole-free basis.

*Proof.* Put $x$ at zero. Select copies $0,2$ of group 2 and copies $1,3$ of group 3.
These are compatible, since the absolute horizontal dot product between groups is
$\cos b\ne\sin b=\rho_2\rho_3$ and neither height is one. Leave their respective
perpendicular poles at zero, selecting the other pole of each pair. The other original
pole pairs can be decided either way.

Select every additional unpaired pole. In an additional pole pair choose a pole with no
alternatives to be zero. This is possible since two new poles both with alternative pairs
would cost at least six new rays. The original nonhorizontal rays already have their
unique poles. Consequently every pair still requiring a decision projects onto one of
the original eight horizontal lines.

As in Corollary 13.2, an obstruction would require a product of at least two absolute
horizontal inner products strictly between zero and one equal to one of

$$
\rho_2^2=3/5,\qquad \rho_3^2=15/73,\qquad \rho_2\rho_3=3/\sqrt{73}.
$$

Square the equation. For the first six lines the available squared factors are

$$
1/2,\quad 9/73,\quad 64/73,\quad 25/146,\quad 121/146 .
$$

For the fourth pair of lines against the others they are

$$
1/6,\quad 5/6,\quad (3\pm\sqrt5)/6,\quad
(11+5\sqrt5)^2/876,\quad (11\sqrt5-5)^2/876 .
$$

The squared target $9/25$ is impossible since none of the factors has a denominator
divisible by five, even after taking field norms in $\mathbb Q(\sqrt5)$.
For the other targets count the exponent of three in the field norm. It is four in
both squared targets, four for $9/73$, zero for the other old factors and negative
for all new factors. Two factors $9/73$ already make the product too small.
Hence exactly one must occur, and no new factor can occur. This leaves no room for
a second factor for target $9/73$. For target $(15/73)^2$ we would also need $25/146$
to supply a five, and $(9/73)(25/146)<(15/73)^2$. This proves the proposition.

The general lesson is that closing one assignment at $x=1$ can leave a provably
unobstructed choice at $x=0$. The product test uses only the available directions.
It permits unrestricted heights for all further alternatives on those lines.
