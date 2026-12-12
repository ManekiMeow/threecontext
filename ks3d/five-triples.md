# Five triple classes give a pentagon identity

**Theorem 35.1.** In the repeated word of [§31](fifteen-tests.md)
suppose there are five triple classes. In a real KS set **at most
three** of the five positive spacings can have perpendicular endpoints.
In fact one of the five oriented inner products must be strictly positive
and another strictly negative. This part has no order cutoff.

The equality calculation is rigid. Four direct contacts would already
force the regular spacing $\pi/10$. The middle member of each class
would then have squared overlap above $1/2$, giving a colouring.

## The five equations

As in §20, order the fifteen occurrences by adding four to the angular
index, so their residues advance once around the circle of length
$\pi/2$. Start the order at the first member of a triple. For
$i\in\mathbb Z/5$ the slots $3i,3i+1,3i+2$ give the three directions
in a class, with heights $L_i,M_i,R_i$ respectively. Let $a_i>0$
be the spacing after this class. Put

$$
X_i=\sin a_i,\qquad Y_i=\sin(a_i+a_{i+1}),\qquad
\sum_i a_i=\pi/2.
$$

The next occurrence in the same basis is five slots further on,
since $4\cdot5\equiv5\pmod {15}$ and the word repeats. The actual angular
gap is a right angle plus the sum of the five intervening spacings,
by telescoping §20. For the three starting slots in class $i$ the
sines of these excesses are respectively $X_i,Y_i,Y_i$. The three
height product equations in each basis therefore give

$$
L_i^2=\frac{X_iY_{i+3}}{Y_{i+1}},\qquad
M_i^2=\frac{Y_iY_{i+3}}{X_{i+2}},\qquad
R_i^2=\frac{Y_iX_{i-1}}{Y_{i+2}} .
$$

At spacing $a_i$ the contact condition is $R_iL_{i+1}=X_i$. Define

$$
W_i=\frac{X_iY_{i+2}}{Y_{i-1}Y_i}.
$$

Substituting the heights yields the cyclic identity

$$
\boxed{\left(\frac{R_iL_{i+1}}{X_i}\right)^2
=\frac{X_{i-1}X_{i+1}Y_{i-1}Y_i}{X_i^2Y_{i+2}^2}
=\frac{W_{i-1}W_{i+1}}{W_i^2}.}
$$

In particular the product of the five ratios is one. Unless all
contacts occur, there are strict inequalities of both signs as
claimed. If all occur, take a maximum of $W_i$. Its two neighbours
must have the same value, and hence all five values coincide.

## Rigidity of equal $W_i$

For five consecutive gaps $A,B,C,D,E$, equality of the first two
$W$ values gives

$$
\sin A\sin(C+D)\sin(B+C)=\sin B\sin(D+E)\sin(E+A).
$$

Subtract $\sin B\sin(A+C)\sin(C+D)$ on each side. The difference
of the two sine products on the right uses
$A+C+D+E=\pi/2-B$, giving

$$
\sin(A-B)\sin C\sin(C+D)=\sin B\cos B\sin(E-C).
$$

Take $A$ maximal, reversing the cyclic order if necessary so
$C\ge D$. Reversal preserves the $W$ at each gap by its formula.
Starting the last identity at $B$ gives

$$
\sin(B-C)\sin D\sin(D+E)=\sin C\cos C\sin(A-D).
$$

If $A>D$ then $B>C$ and $B-C\le A-D$. But $\sin D\le\sin C$
and $\sin(D+E)<\cos C$, impossible. Hence $A=C=D$, and the same
identity gives $B=C$. The preceding identity then gives $E=C$.
All five gaps equal $\pi/10$.

## The colouring at equality

Now every basis contains one middle member with

$$
M_i^2=\frac{\sin^2(\pi/5)}{\sin(\pi/10)}=\frac{\sqrt5}{2}>1 .
$$

Select $x$ and all rays of squared overlap with $x$ above $1/2$.
These are independent and hit the five survivors. The other required
bases are through $x$ or have a pair of alternatives at a pole with
probabilities summing to one. Resolve ties in those pairs arbitrarily.
Two tied selections in distinct pairs cannot be perpendicular, since
then their span would contain $x$, making them each other's mates.
This yields the contradiction.

The [fixed check](check_five_survivors.py) uses the regular spacing
and the fifteen heights above, together with $x$ and its ten poles.
It finds 50 edges and ten bases on these 26 rays. In angular order
starting with $L_0$ at index zero, the five selected rays besides
$x$ are at positions $1,4,7,10,13$. The script also verifies the
cyclic ratio and sine identities symbolically.

Below order 31 both strict signs therefore need charges in §20,
with only four places outside $x$, its ten mandatory poles and the
fifteen survivors. A negative inner product needs a higher replacement
if the other endpoint is unchanged. A positive one needs a lower
replacement. The case of two or more missing contacts remains open.
