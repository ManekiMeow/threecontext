# Four different variables for four available members

Consider [§107](two-full-bases.md) with the same disjointness
and common reference $x$. Write $p_y=|\langle x,y\rangle|^2$
as in [§106](ranked-returns.md). This note works over both fields.

**Theorem 108.1.** Suppose no value of a pair is forced by
the other pairs. Suppose each of $U,V$ has two available
members and one unavailable member. If the four available
members contact four different pairs, the six obligations
have an independent transversal.

Suppose otherwise. Each available member must contact some
pair, since it cannot contact both available members across
from it. An unavailable member requires contacts with at
least two pairs, since no value is forced. Each basis has
only four contacts to spend. Thus the available members have
one contact each, the unavailable member two.

Write the single requests of $U_1,U_2,V_1,V_2$ as
$a,b,c,d$, with respective probabilities $A,B,C,D$.
Use $U_0,V_0$ for the remaining members, and put
$u=p_{U_0},v=p_{V_0}$. The requests of $U_0$ are one
literal on each of the variables of $c,d$. The reverse
holds for $V_0$. We will use
$$
 p_{U_1}< A,\quad p_{U_2}< B,\quad
 p_{V_1}< C,\quad p_{V_2}< D,\qquad
 u,v\le B_5<7/27 .
$$
These follow from strict increase along implications
and Lemma 12.3, with $B_5$ from §106.

## Inclusions among the four requests

Regard a literal as the set of compatible binary assignments
in which it holds. All literals are nonempty and proper.
Inclusion is implication by directed reachability, by §107.
In particular two literals of different variables cannot
be identical, even after complementation, by acyclicity.

Across $a,b$ versus $c,d$ there can be at most one
nonempty intersection. It would need a direct contact
between the corresponding full members. Name this possible
exception $a,c$. Thus
$$
 A+D\le1,\quad B+C\le1,\qquad B+D>1-u-v. \tag{1}
$$
The first two follow by a chain or equivalently by monotone
implication to the complement. The last follows from
$p_{U_1}+p_{V_1}\le1$, whether the conflict is direct or
through the pairs.

No two of the four positive requests cover the whole
assignment set. For the two on one side there is a request
on the other side incompatible with both. For incompatible
requests it follows since they cannot be complements. For
the exceptional $a,c$, an implication $\neg a\to c$
could not pass through $b$ or $\neg b$. Indeed $b$ is
disjoint from $c$, and $\neg b\subset c$ would make $b$
the complement of $c$. Passage through $d$ or $\neg d$
is excluded by contraposition. A direct contact between
$\neg a,\neg c$ would give a square with $U_1,V_1$.

Consequently no implication path can go from a negative
to a positive request. A strict inclusion of positives
with no positive intermediate must be a direct implication.
Disjoint maximal positive requests must be directly
perpendicular, since an indirect conflict would need a
larger positive request on one end.

On each side the two requests are either disjoint or one
contains the other. Indeed the unavailable member on the
other side needs one impossible combination of these
variables, and their union is not the whole set. There
is only one impossible combination since neither variable
is fixed and they are neither equal nor complementary.
When this incompatibility is direct, Lemma 12.3 bounds
the unavailable probability by $B_3=1/9$. The conflict
uses just the two pairs.

## Ruling out a cross inclusion

Suppose $a\subset c$, exchanging the bases if needed.
Then $a,b$ are disjoint and $c$ is maximal. Also $b$ is
maximal and perpendicular to $c$. Either $c,d$ are disjoint
or $d\subset c$. Both relations are direct, so $u\le1/9$.

In the first case $b,c,d$ are disjoint maximal requests,
hence an orthogonal basis. In the second case $a,d$ each
imply $c$ directly and are perpendicular to one another.
Indeed their only possible larger request is $c$, which
meets both, so no indirect conflict is possible. Then
$a,d,\neg c$ are an orthogonal basis. In either case
$$
 A+B+D\le1 .
$$
Thus $D<u$ since $A+B>1-u$. But $C+D>1-v$ and $B+C\le1$
give $B<D+v$, hence $B+D<2u+v<1-u-v$ by the bounds on
$u,v$. This contradicts (1).

## A short estimate for an ordered pair

Without a cross inclusion all within-side relations are
direct. For an inclusion there is no positive intermediate.
For a disjoint pair neither member has any larger request.
Therefore $u,v\le1/9$. Both sides cannot be disjoint pairs.
Then all four requests would be maximal and the four
contacts between $\{a,c\}$ and $\{b,d\}$ would give a square.
So take $d\subset c$, exchanging bases or renaming within
one side as necessary. If $a,c$ intersect, $c\subset d$
is already impossible since $a,d$ are disjoint.

By (1) we have
$$
 C-D<2/9,\qquad C+D<10/9 ,
$$
using $A+B>8/9$ for the second inequality. In particular
$C<2/3$, $1-C>D-1/9$, and
$$
 r^2=|\langle\bar c,\bar d\rangle|^2
     =\frac{1-C}{1-D}\ge3/5 .
$$
Bars denote mates. The equality follows from $d\perp\bar c$
and $x\in\operatorname{span}(d,\bar d)$. For the inequality
use $1-C\ge1/3$ when $D\ge4/9$ and $C-D<2/9$ otherwise.

Now $\bar c\perp V_1,\ \bar d\perp V_2$, so their inner
product comes entirely from the $V_0$ coordinate. Write
$X=|\langle V_0,\bar d\rangle|^2$. Then $X\ge r^2$ and
$$
 |\langle V_0,d\rangle|^2
 =\frac{(X-r^2)(1-X)}{X(1-r^2)}
 \le\frac{1-r}{1+r}.
$$
Indeed $d$ is the common normal of $\bar c,\bar d$.
Its squared $V_0$ component is the squared two-by-two
minor on $V_1,V_2$ divided by $1-r^2$. The two nonzero
factors in that squared minor are $1-X,1-r^2/X$.
The inequality follows from $X+r^2/X\ge2r$.

Resolve $x$ in the pair $d,\bar d$. Since $r>10/13$,
$$
 \sqrt v\ \ge\
 \sqrt{(1-D)X}-\sqrt{D(1-r)/(1+r)}
 \ >\ \sqrt{1-C}-\tfrac4{11}\sqrt D
 \ \ge\ \frac1{\sqrt3}-\frac8{33}>\frac13 .
$$
For $D\le4/9$ the penultimate step uses $C\le2/3$.
For $D\ge4/9$ use that $\sqrt{D-1/9}-(4/11)\sqrt D$
increases. This contradicts $v\le1/9$ and proves the theorem.
