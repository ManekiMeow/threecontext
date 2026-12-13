# Two short returns cannot complete the shared requests

Retain [Theorem 109.1](shared-requests.md). The two
unavailable members are $U_0,V_0$ and we have $U_2\perp V_1$.
Write
$$
 x_1=p_{U_1},\quad y=p_{U_2},\quad z=p_{V_1},\quad
 w=p_{V_2},\quad u=p_{U_0},\quad v=p_{V_0},\quad A=p_a.
$$
In particular $x_1<A<1/2$ and $z<1-A$.

**Proposition 110.1.** At least one of $u,v$ exceeds $1/9$.
Its returning conflict must use at least three different
pairs. In particular the two incompatible combinations
for $U_0,V_0$ cannot both be direct contacts between the
requested literals.

The incompatibility of the requests $b,d$ gives $y+w<1$.
Hence
$$
 x_1+z>1-u-v . \tag{1}
$$
The key is the path $U_1,\bar a,a,V_1$. Set
$L=|\langle U_1,V_1\rangle|$. Since $U_1\perp\bar a$ and
$V_1\perp a$, their only common coordinate in the frame of
$a,\bar a$ is the third one. Its squared contribution gives
$$
 L^2=(1-x_1/A)(1-z/(1-A)).
$$
This is [Lemma 9.1](path-obstructions.md) with the overlap
on $x$ used to determine the other two coordinates.
Since $V_1\perp U_2$,
$$
 \sqrt z\le\sqrt u +\sqrt{x_1}L
 \le\sqrt u+\tfrac12\sqrt{A(1-z/(1-A))}
 \le\sqrt u+(1-\sqrt z)/2 . \tag{2}
$$
The middle step maximizes $x_1(1-x_1/A)$, and the last
uses $(1-A)+z/(1-A)\ge2\sqrt z$.

If $u,v\le1/9$ then (2) gives $z\le25/81$. By (1) we
have $x_1>38/81$ and $z>5/18$. But
$$
 x_1L^2\le A-x_1<1/2-38/81=5/162,
 \qquad
 \sqrt z<1/3+\sqrt{5/162}<\sqrt{5/18},
$$
a contradiction. Lemma 12.3 now gives the return length.

There is a useful asymmetry here. If $u\le1/9$ then
$v>1/9$ and (2) also forces $p_{V_1}\le25/81$.
If $v\le1/9$ the analogous bound after exchanging the
labels need not hold, since the direct contact is fixed
at $U_2,V_1$.
