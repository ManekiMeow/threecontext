# The intersection between two triples of bases

Suppose six contained bases form a shortest list that no transversal
hits in a KS union of four disjoint bases in dimension ten. Split the
six labels into two triples $A,B$. Suppose both triples have a common
ray, meaning $T_A$ and $T_B$ are both nonempty. This is possible
by the [complementary-pair theorem](complement/triple10.md).
Call a ray used on both sides a **crossing**. We first prove
that at least three crossings are necessary. The
[three-crossing argument](threecross.md) increases this to four,
and the [four-crossing exclusion](mixed.md) to **at least five**.

Write $T_A,D_i,S_i,E_A$ as in the
[common-subspace argument](disjoint.md), with $t_A,e_A$ the ranks
of $T_A,E_A$ and similarly on the other side. Let $R$ be the sum of
projections at the crossings and let $P$ project onto their span.
No ray occurs four times by the [two-basis theorem](hidden.md), so
$PT_A=PT_B=0$. The projection sum over rays missing all six rows is
$$
 O=T_A+T_B+R-E_A-E_B\succeq0.                              \tag{1}
$$
This follows by subtracting the two union sums from $4I$ and
correcting the double subtraction at the crossings.

## Two independent directions on each side

The [residual line argument](line.md) gives $e_A,e_B\ge2$.
Also $t_A,t_B\le6$. For example, if $t_B\ge7$ then
$e_B+\sum_i |D_i^B|\le3$. If $e_B=3$ this gives three disjoint
orthonormal bases of the same three-space. If $e_B=2$ then two
single groups form bases of the same plane and the third single
group has size at most three. Both cases are impossible by
[the small-subspace arguments](../ten_six.md). For clarity, those
steps only need the fact that a ray of the union in the span of at
most three rays of one cover is one of them. This follows here from
[minimum support four](../support10/README.md).

* In a three-space, two disjoint bases have a transition with at
  most one zero. A row or column with two zeros would identify
  a ray, and zeros in distinct rows and columns would leave a
  one-term orthogonality equation. A basis in one cover is impossible by the small-subspace fact applied
  to a ray of another basis. A basis using exactly two covers forces
  the others to avoid both. A ray sharing one of its covers would
  expand on at most two vectors in the other cover. This would require the other
  two bases to share two covers. If each uses at least three covers
  then any two likewise share two covers. Both situations force two
  zeros.
* In a plane each of the two pairs must occupy two covers, and
  together the pairs use all four since every cross contact is
  nonzero. A ray of the third group projects onto the plane along
  the partner of the ray in its cover, or to zero. These projections
  resolve the plane. The total weights along the two directions of
  either pair are equal, by taking the off-diagonal entry in the
  other pair. Since at most three rays contribute, only one pair
  can carry weight. A member of it would then expand on at most three
  rays of one cover, a contradiction.

We claim
$$
 \operatorname{rank}(PE_A)\ge2,\qquad
 \operatorname{rank}(PE_B)\ge2.                                  \tag{2}
$$
Otherwise suppose the first rank is at most one. On
$\operatorname{ran} E_A\cap\ker P$ the inequality (1) forces
expectation one on $T_B$ at every unit vector. This subspace has
dimension at least $e_A-1$. Consequently among the $t_B\le6$ rays of
$T_B$ some $y$ satisfies
$$
 q=\|E_A y\|^2\ge(e_A-1)/6 .
$$
For $e_A=2$ the [plane bound](plane.md) gives $q\le1/9$.
At $e_A=3$ the [sign argument](sign3.md) gives $q<1/3$.
For $4\le e_A\le7$ use the [three-factor inequality](disjoint.md).
Indeed the three active families cannot have a contact triangle,
even with crossings, since their rays together with $y$ would hit
all six rows. The compressed product has trace zero. In dimension
$e_A$ the negative eigenvalue count in that argument gives the
lower bound
$$
 \operatorname{Re}\operatorname{tr}(C_1 C_2 C_3)
 \ \ge\ \frac{5p+b}4-\frac{2+\lfloor e_A/2\rfloor}{8},
 \qquad
 p=\prod_i (1+x_i)^{-1},\qquad b=\prod_i\frac{x_i}{1+x_i}.
$$
Here $\sum_i x_i\le 1/q-1$. For $e_A=4,5$ we have $q\ge1/2$,
so $p\ge(3/4)^3>2/5$. For $e_A=6,7$ we have $q\ge5/6$,
so $p\ge(15/16)^3>1/2$. Either way the trace is strictly positive.
Larger $e_A$ would require $q>1$. This proves (2).

## At least three crossings

On the image of $PE_A$ the quadratic form of $R-I$ is nonnegative.
Indeed for $u\in\operatorname{ran}E_A$, (1) gives
$$
 \langle Pu,(R-I)Pu\rangle
 \ge \|E_B u\|^2+\|(I-P-T_B)u\|^2.                          \tag{3}
$$
The analogous statement holds on the image of $PE_B$. Moreover if
both images contain some $w$ with $\langle w,(R-I)w\rangle=0$,
write $w=Pu=Pv$ with $u\in\operatorname{ran}E_A$,
$v\in\operatorname{ran}E_B$. Equality forces $u\perp E_B$
and $v=w+T_Av$. Thus $0=\langle u,v\rangle=\|w\|^2$.

By (2) there are at least two crossings. If there are exactly two,
both images are the entire plane $\operatorname{ran}P$. On that
plane $R-I$ is positive semidefinite with trace zero. This contradicts
the conclusion of (3).
