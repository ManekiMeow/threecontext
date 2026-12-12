# Only two shapes can block the half-turn pair

Use the hypotheses and notation of [§26](half-turn-contacts.md).
Write $P_i$ for the projection line of group $i$ and $R_i$ for its
perpendicular in the horizontal plane. All six lines occur as poles.

**Theorem 28.1.** A disconnected $G_x$ at five survivors through
order 30 requires one of the following squared **height** triples.
Squared overlaps are obtained by $s\mapsto s/(1+s)$.

| heights squared | parameter |
|---|---|
| $(t,t,(1-t)/(2t))$ | $t=(\sqrt5-1)/2$ |
| $((1-t)/(2t),t,t)$ | $t=\sqrt2-1$ |

In both cases all gaps $a,b,c$ are strictly below $\pi/4$. There
are exactly four free pairs. **Each projects onto some $R_i$ and
has a member perpendicular to a copy in a group $j\ne i$.**

The conclusion on the lines is important for the three other survivors.
It does not assume symmetry of any rays beyond the half-turn pair.

## Rules for the three chains

Sections [26](half-turn-contacts.md) and [27](half-turn-unit.md)
give $1>H\ge M\ge L$, with a tie. Each chain needs two contacts.
There are three or four free pairs. If there are four, at most one
new pole occurs. Choose each test to exclude its optional new line,
if any. All lines used in the chains are now permanent. In test $i$
these are $P_i$, the other two $R$ lines, and possibly a new line
strictly between those two. The line $P_i$ cannot supply an end
contact. A new line can participate in just one of the three tests
after these choices.

If there are three pairs, equality must hold throughout Lemma 26.3.
Each pair is either a unit pair giving both contacts to one group
permanently, or it supplies one contact each to two equal groups on
their shared original line. Any intermediate step must reuse a pair
already counted for contacts in another test.

Two end contacts on the same line need another line between them,
unless a single unit pair gives both contacts. If there is just one
intervening pair it must be a unit pair. Indeed the two end contacts
have the same height, so their mates have equal heights. The two
members of the intervening pair must therefore have equal heights too.

If $H=M=L$, all squared heights are $1/2$ and all gaps $\pi/6$.
At least one test can use only original lines, also when there are
three pairs since no permanent unit contact is possible. The squared
product would be $1/4$, made of factors $3/4,1/4$ with the first
factor $3/4$. This is impossible.

## The two larger heights coincide

Let $H=M>L$ and put $t=H^2=\sin a>1/2$. Then $b=c$,
$\cos^2 b=(1+t)/2>t$ and $L^2=(1-t)/(2t)$. Three pairs cannot
suffice since group 3 has no equal partner and cannot get a permanent
unit contact.

With four pairs, group 3 needs two exclusively for its end contacts.
Their contact heights exceed one. Of the two remaining pairs, either
each is a unit pair serving a different high group, or both must serve
both high groups on $R_3$. In the latter case each high test needs
a pair on a different line between these two contacts. Each of the
two low contact pairs can participate in at most one high test, being
on $R_1,R_2$ or a new line. This would give exactly one intervening
pair per high test, impossible since neither is a unit pair.

Thus both high groups require unit contacts. At most one of these
can be on a new line. The only original possibility is $H=\cos a$,
since $\cos b>H$. This gives $t^2+t=1$. Both contacts must now be
on original lines, at the farthest end of each test interval.

The low test can use at most one of the two unit pairs internally.
A shortest chain strictly increases the successive heights, and both
end contacts already require the two nonunit pairs. Therefore

$$
L^2\ge\cos^2 b\sin^2 a.
$$

The two sides agree at $t^2+t=1$. Equality requires three pairs,
with both intervening cosines between their lines equal to $\sin a$.
So those lines alternate between $R_1$ and $R_2$. This proves the
claimed incidence conclusion. Also $t<1/\sqrt2$, so $a<\pi/4$.

## The two smaller heights coincide

Let $H>M=L$ and put $t=M^2=\sin b$. Now

$$
1/3<t<1/2,\qquad H^2=(1-t)/(2t),\qquad
a=c<\pi/4,\qquad \cos^2 a=(1+t)/2.
$$

The two low tests have permanent chains by Lemma 27.2. All their
end contacts require heights above one. The only pairs able to give
permanent contacts in both tests lie on $R_1$ at contact height
$\cos a/M$. There are at most two, one for each orientation.

With just three pairs these two shared pairs and a unit pair for
group 1 would be necessary. Each low chain would need the unit pair
as an intermediate step on a line other than $R_1$. It cannot be
permanent for both low tests. Hence there are four pairs.

Suppose both shared pairs occur. Each low test still needs a pair
away from $R_1$. The only other line permanent in both low tests
would have to be simultaneously in their original lists
$\{P_2,R_1,R_3\}$ and $\{P_3,R_1,R_2\}$, which is impossible.
Thus the remaining pairs supply one per test. If neither is a unit
pair, both must supply group 1 and neither can give a low end contact
by §26. Both would then be sole intervening pairs, a contradiction.
Otherwise one of them is a unit pair supplying group 1. It must be
on $R_2$ or $R_3$ to participate in a low test too. In that low test
the two shared contacts and the intervening unit pair give

$$
t=\cos^2 a\,\sin^2 a\le1/4,
$$

again impossible.

This leaves exactly one shared pair, as with none four low contacts
would leave no pair for group 1. There must be one more end pair
for each low test and a unit pair for group 1. At least one low test
has only original lines. It uses the shared pair and its own pair
on the two different $R$ lines. The unit pair for group 1, if present
in this test, lies on the same line as the latter and cannot intervene.
Consequently

$$
t=\cos a\cos b\sin a=\frac{1-t^2}{2},
\qquad t=\sqrt2-1.
$$

Thus $H=\cos a$, so its unit pair must be on an original $R$ line.
The second low test cannot use a new line either. Put the shared
line at $-a$ in that test. For an end pair on an interior line of
angle $\theta\in(-a,b)$ a two-pair chain would require

$$
t=\cos a\cos\theta\cos(a+\theta).
$$

The right side is strictly larger in the interior, by strict
concavity of its logarithm and the endpoint values $\cos^2 a>t$
and $t$. To intervene, the unit pair would have to be at $b$.
Contact with the mate at $-a$ would require
$M/\cos a=\cos(a+b)=\sin a$, impossible since $M>1/2$.
This proves Theorem 28.1.
