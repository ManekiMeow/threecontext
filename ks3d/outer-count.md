# Ten targets in the five-triple case

Continue [§37](outer-tests.md), with the five-letter repeated order,
five triple classes and at most 30 real rays. There are ten outer
occurrences, two per class. This note gives a constraint on their
direct contacts. All sign comparisons use representatives oriented
towards $x$.

* Let $P,N$ be the numbers of positive and negative spacings,
  respectively, meaning $D_i>1$ and $D_i<1$ in §36. Both are positive
  by §35. Put $g=P+N$.
* Let $B$ count direct contacts between middle members. By §37
  these use distinct positive spacings and $B\ge1$.
* At each missing spacing fix one offending edge in the test of §20.
  Let $J$ count the **negative** spacings where the chosen edge
  replaces both endpoints. Minimize $J$ over these choices.
* Let $A$ count outer occurrences in **direct** contacts at circular
  index distance seven. There are two possible types of such contacts.
  A middle and an outer member contribute one, and the opposite outer
  members of a single class contribute two.

**Theorem 38.1.** Every such configuration satisfies

$$
g+J\le4,\qquad A\ge 2+N+2B-J.
$$

Let $e$ count classes with $K_i=L_i R_i=1$, and $h$ classes with
$K_i>1$. Then

$$
N+2B+h\le3+e+J .
$$

**Corollary 38.2.** Some two opposite outer members are perpendicular
or there is an alternative pair of **two extra rays** on an outer line.
In particular the remaining gap equations cannot all be paid for by
adding mates of survivor rays when no opposite pair is perpendicular.

## Counting the ten possible targets

For each outer target $v$ use the window $v+6,\ldots,v+9$ of
[§33](repeated-word.md). Put $x=0$, select the pole in the quadrant
at each of the five original frames and choose the member in the quadrant
in each active pair, overriding this choice for the target if paired.
As in §36 extra poles can be disabled. Conflict must arise with $v$.

For clarity, the angular index of the first member of class $i$ is
$-3i$ modulo 15, the other two are four and eight steps later.
Thus for target $L_i$ the window consists of $L_{i-2},M_{i-1},R_i,
L_{i+2}$. For $R_i$ it is $R_{i-2},L_i,M_{i+1},R_{i+2}$.
There is no place for an extra ray to block on the same projection
line as the target, since its only possible perpendicular there is
its mate. Each other extra on an outer line points as one of the
two same-type members at distance six, whenever selected in this
window. An extra on the middle line, if present, is a single mate
by §37. It points in the missing direction of that class, blocking
at most two targets as in §33.

Each of the $g$ missing spacings needs its own extra ray on the outer
lines. A given oriented outer direction can pay only at one spacing,
by Proposition 20.3. At a positive spacing assign the charge to an
endpoint replaced by a **lower** ray, which must exist since the
required height product decreases. At a negative spacing with one
replacement charge that ray. With two, assign one and leave the other
unassigned. This proves $g+J\le4$.

Count first the distance-six conflicts that use either original
occurrences or lower replacements. Their original inner product is
nonnegative. By the signs in §37 there is room for just one such
outer pair at each positive spacing without a direct middle contact.
Thus at most $2(P-B)$ targets are covered this way.

At a negative spacing with just one replacement, the extra already
contacts the other end, so cannot contact its basis mate in one of
the two possible distance-six positions. For instance a replacement
at $R_i$ contacting $L_{i+1}$ cannot contact $R_{i+2}$. Such an
extra covers at most one target. Allow both targets for the assigned
ray in a two-replacement negative spacing. These contributions are
at most $N+J$ altogether. Allow two targets for each of at most $4-g$
unassigned extra rays, including a possible spare on a middle line.

Including distance seven now gives

$$
10\le A+2(P-B)+N+J+2(4-g).
$$

This proves the first bound on $A$. For its upper bound, each of
the five non-neighbouring pairs of bases has at most one nonnegative
distance-seven inner product by Lemma 33.2. Each contains exactly
one opposite outer pair, since the two outer letters of a class
are two steps apart in the five-letter word and the five classes
give distinct pairs. The $h$ positive opposite pairs preclude any
direct contact there. The $e$ perpendicular ones contribute two
instead of one. Hence $A\le5+e-h$, as claimed.

## Proof of the corollary

Assume $e=0$ and there is no outer pair of two extras. Each charged
ray is then a survivor mate. Replacing both ends by survivor mates
is impossible by §36, giving $J=0$. Also each positive spacing needs
a lower mate, hence a class with $K_i=D_j>1$ for the corresponding
spacing $j$. Thus $h\ge1$. But $N,B\ge1$ give $N+2B+h\ge4$, a
contradiction.

More generally if $e=J=0$, the inequalities force $N=B=1$, $h=0$
and $A=5$. Each non-neighbouring basis pair then needs a direct
contact between a middle and an outer member. A useful next question
is whether these five contacts can coexist with the required direct
middle contact and the spacing equations.
