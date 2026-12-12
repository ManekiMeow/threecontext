# An overlap sign rule for interlaced bases

Orient all rays of a surviving basis towards the real centre $x$.
We give a sign restriction that complements the zero patterns of
[§31](fifteen-tests.md).

**Lemma 32.1.** Let $U=(u_1,u_2,u_3)$ and $V=(v_1,v_2,v_3)$ be
disjoint surviving bases, in positive cyclic projection order.
Suppose the horizontal direction of $v_i$ is in the closed sector
from that of $u_i$ to that of $u_{i+1}$, cyclically, for each $i$.
Then **at most one** of the three inner products
$u_i\cdot v_i$ is nonpositive.

*Proof.* Take unit representatives. Use the positively oriented
orthonormal frame $(u_2,u_3,u_1)$ and write the first two columns
of $V$ in that frame as

$$
v_1=(d,g,a),\qquad v_2=(e,h,b),\qquad
x=(X,Y,Z),\quad X,Y,Z>0.
$$

By cyclic symmetry, any two nonpositive products would give
$a\le0$ and $e\le0$. The projection of $v_1$ reaches $u_2$ from
the preceding side, so $x\cdot(u_2\times v_1)=gZ-aY\le0$.
Thus $g\le aY/Z\le0$. Equality $g=0$ would give $a=0$ and a shared
ray. Moreover $d>0$ because $x\cdot v_1>0$. Applying the same
argument to $v_2$ gives $h>0$ and $b<0$. Now

$$
0<x\cdot v_2=eX+hY+bZ\quad\Longrightarrow\quad
|b|< hY/Z,\qquad |a|\le |g|Z/Y.
$$

It follows that $de+gh+ab<0$, contradicting orthogonality.
The frame orientation follows from the cyclic order, since each
successive projected angle is between $\pi/2$ and $\pi$ and the
basis has positive heights.

## Consequence for a repeated word

Assume the hypotheses of §31, with $r=m_x=1$ and the basis names
in the circular order consisting of a word of length five repeated
three times. We use $n\le30$ and an inclusion-minimal family.
By §31 there is a single triple class and the twelve remaining
occurrences are singletons. Each of the five neighbouring pairs of
bases in the word has exactly one direct orthogonality at index
distance four.

**Proposition 32.2.** The two occurrences on the same line of the
triple class have squared overlaps with $x$ summing to **more than one**.
In particular at least one exceeds $1/2$. Neither a direct edge nor
a chain of alternatives in §22 can link these two occurrences.
There are exactly five poles at $x$.

*Proof.* For any fixed pair of bases at distance four, the three
pairs of positions $(i,i+4)$ between them are aligned as in the lemma,
since $i+4$ precedes the next occurrence $i+5$ of the first basis.
One of the three inner products vanishes. Both others are strictly
positive. Thus for each charged positive spacing in §20, of angular
length $\epsilon$, the end heights $H,K$ satisfy

$$
HK>\sin\epsilon .
$$

There are thirteen positive spacings, five direct and eight charged.
The budget outside $x$, the two mandatory poles and fifteen survivor
rays is twelve. Each charged singleton class costs at least three
and can pay at most two charges. A class interior to a spacing costs
at least three for just one charge. The triple class costs at least
one per charge and can receive at most two.

Consequently **every** assignment of the eight charges to offending
extra rays must use the triple twice and three singletons twice
each. Indeed without two charges at the triple the cost is at least
thirteen, and even with two, a fourth additional class would cost
too much. The three charged singleton classes use one new pole
and at least one extra pair each. No other new pole can occur,
since it would need at least one alternative pair with at most one
survivor member, costing at least two more rays. This proves the
pole count.

Each of the two charges at the triple comes from an extra ray
perpendicular to an **original occurrence** at the other end.
Otherwise one could assign that charge to the other extra ray
instead, contradicting the forced allocation. Here the two ends
of a positive spacing are distinct classes, and the two offending
directions, separated by strictly more than a quarter-turn, cannot
coincide modulo a quarter-turn.

The two charged rays at the triple point respectively in the two
opposite outer directions of the class, by Proposition 20.3.
Write $H_+,H_-$ for the corresponding survivor heights, and
$Y_+,Y_-$ for the extra heights. The strict sign inequality gives
$Y_+<H_+$ and $Y_-<H_-$ by comparing the contact to the opposite
end of each spacing. There are at most three extra rays at the
triple, so the two charged rays are mates of each other or at
least one has a survivor mate. In the first case $Y_+Y_-=1$.
In the second, say $Y_+H_-=1$, since the mate projects in the
opposite direction. Either way $H_+H_->1$. This is equivalent to
the claimed sum of squared overlaps. Every chain product has
modulus at most one, proving the remaining assertion.
