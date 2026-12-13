# Splits on both copies of one interval

Retain $E\le6$ and [§80](two-interior-cuts.md), now with
the two splits concerning the same survivor $j$. Set
$$
 d=d_j,\quad w=\sec d,\quad A=\tan d,\quad t=(1+w)/2 .
$$
In particular $w\le T\le t^2$ by §§77–78.

**Proposition 81.1.** Consider the split on the middle copy.
Suppose it is on the line of $M_j$ **or** the two splits
are translates of one another by $\pi/2$. Its alternative
pointing in the orientation of §80 has no perpendicular
contact with any middle member.

## A contact would constrain the split

Use $i=j\pm2$ and $s,\theta$ from §80. Write $u=\tan s$
and $z=\tan\theta$. The split contributes the factor
$$
 F=\frac{\cos s\cos(d-s)}{\cos d}=\frac{1+Au}{1+u^2}.
$$
Since $d_i<\pi/2-d$,
$$
 \frac{H_{M_i}^2}{\sin^2(s+\theta)}
 =\frac{(1+u^2)z(\tan d_i-z)}{(u+z)^2}
 <\frac{1+u^2}{4Au(1+Au)} .
$$
The last inequality uses
$(u+z)^2-4u(1+Au)z(1-Az)=(u-(1+2Au)z)^2$.
Thus a contact would require
$$
 4AuF < T \le tF .
$$

## When the split is on the line of the middle member

First we show $w\le3$. Otherwise force the single choice $M_j$
in its survivor, retaining the other four pairs and the pairs
at poles at $x=1$. Include its line as a cut. The two copies
of the $j$ interval still contain just one cut each, by
Lemma 80.1. On the full remaining pair list with that extra cut
the ratio of gap product to squared pair product is at most
$$
 \frac{\cos^4(d/2)}{\sin^2 d}
 =\frac{w+1}{4(w-1)}<1/2 .
$$
Indeed the numerator bounds the contribution from the two
copies even after inserting their endpoints, and
$\prod_{i\ne j}\cos d_i\ge\cos(\sum_{i\ne j}d_i)\ge\sin d$.

The remaining pair list is soluble by §77. Failure on adding a
single forced choice $q$ would require $H_q^2$ no larger than
the same ratio. To see this, add a fresh Boolean variable
with literal $q$ and a dummy complement, with only the clauses
forbidding contacts with $q$. Before forcing $q$ this is still
soluble. If $q$ cannot be set true, the implication graph has a
path from $q$ to its complement by the 2-SAT criterion. A simple
such path has the odd walk of §77, starting and ending at $q$,
using only the other pairs internally. The product proof gives
the stated bound, with $q$'s line included and no factor for a
pair at $q$.

Here $q=M_j$ has $1+H_q^2=F$ by the angle addition formula.
As $w\le tF$, this gives $H_q^2\ge(w-1)/(w+1)>1/2$.
Thus the forced choice extends, a contradiction. This proves
$w\le3$.

Now $s=a_j$ or $b_j$, so $u\ge A/(1+T)$ by §80. A contact
would give
$$
 4(w^2-1)<t(1+t^2),\qquad 16(t-1)<1+t^2 .
$$
Since $1<t\le2$, this forces $t<6/5$. Hence $T<36/25$.
Also $T\le t^2\le (1+w)(1+T)/4$, so the last calculation of
§80 gives $u>5X/6$, contradicting Lemma 80.2.

## When the two split lines are perpendicular

Now $T\le F^2$. A contact requires $4Au<F$, so $U=Au<1/3$.
In fact $T<3/2$. Otherwise $A^2=w^2-1\le T^2-1$ gives
$$
 \sqrt T\le F\le\frac{1+U}{1+U^2/(T^2-1)}
 \le\frac{4/3}{1+1/(9(T^2-1))}.
$$
The fraction increases up to $U=1/3$ in this range. But
$\sqrt T(1+1/(9(T^2-1)))$ is greater than $4/3$ at $3/2$
and increasing thereafter. Its derivative has the sign of
$9(T^2-1)^2-3T^2-1$, positive there.

It remains to show $u\ge3X/5$, with $X$ from §80. Otherwise
$$
 \sqrt T\le F\le
 \frac{1+\sqrt{T^2-1}\,u}{1+u^2}
 \le \frac{1+(3/5)(T-1)}{1+(9/25)X^2}<\sqrt T .
$$
Indeed the middle function is increasing up to $u=X$.
For the last inequality put $v=T-1\in(0,1/2)$. After squaring,
the difference
$$
 T(2+v+9v/25)^2-(1+3v/5)^2(2+v)^2
 =v(400+31v-494v^2-225v^3)/625
$$
is positive. Lemma 80.2 again contradicts a contact.
