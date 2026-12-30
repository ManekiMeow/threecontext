# A transversal through a given ray hitting one more basis

**Proposition.** Suppose four disjoint bases cover the rays, and $x$ is
a ray of the first cover. Let $S$ be an orthogonal set of rays from
the other covers, all seeing $x$ and together spanning $x$.
If $|S|\le9$ and $S$ uses at least two covers, then some transversal
through $x$ meets $S$. This holds in every complex dimension.

In particular in dimension nine, **for any ray and any contained
basis**, a transversal exists hitting both. A ray lies on a transversal
since it has at most 27 neighbours and otherwise its neighbourhood
would be a three-context paradox on fewer than 31 events.
For a basis missing the ray take $S$ to be its positive part at $x$.
If all of $S$ is in one cover, every transversal through $x$ meets it
by uniqueness of the expansion in that cover.

## The equality case

Suppose no such transversal exists. For each $y\in S$, the rays
seeing both $x,y$ in the two remaining covers form an orthogonal
set $N_y$, since a contact between these two sides would extend the
pair to a transversal. Write $R_y$ for its span projection. Choose
unit representatives such that $\langle x,y\rangle=s_y>0$.
Expansion in the two covers gives $\langle x,R_y y\rangle=2s_y$.
Consequently
$$
 2s_y\le (\|R_y x\|^2+\|R_y y\|^2)/2\le1-s_y ,
$$
by applying Cauchy–Schwarz also to the complementary projection.
Thus $s_y\le1/3$. Since $\sum_{y\in S}s_y^2=1$, there must be exactly
nine members and equality throughout. In particular
$$
 R_y x=R_y y=(x+y)/2.
$$
Write $p_z=|\langle z,x\rangle|^2$. On each side of $N_y$ the
total $p$-mass is $1/3$ by the expansion of $\langle x,y\rangle$
in that cover. For every $z\in N_y$ we have
$\langle z,y\rangle=\langle z,x\rangle$.

No member of $S$ is in $N_y$. For any two different members $y,y'$
of $S$, the equality above gives
$$
 \sum_{z\in N_y\cap N_{y'}}p_z
 =\langle y',R_y x\rangle=1/6 .
$$
Indeed, a $z\in N_y$ seeing $y'$ automatically belongs to $N_{y'}$.
Moreover every ray $z$ outside $S$ in the three other covers with
$p_z>0$ sees exactly three members of $S$. Expand $x=\sum_{y\in S} y/3$
against $z$. Each nonzero term contributes $\langle z,x\rangle/3$.

Let $a\ge b\ge c$ count the members of $S$ by cover, with $b>0$.
Fix a member of the second group. Its common sets with the $a$
members of the first group lie entirely in the third cover, and
each ray of its common neighbourhood there belongs to at most two
of these sets. Thus $a/6\le2/3$, giving $a\le4$. Hence $b\ge3$.
Now sum over all $ab$ cross pairs. Any third-cover ray contributes
to at most two of these pairs, since it sees exactly three members
of $S$ when it contributes. The third cover has mass $1-c/9$
outside $S$, so
$$
 ab/6\le 2(1-c/9)=2(a+b)/9 .
$$
This requires $1/a+1/b\ge3/4$, impossible since $a,b\ge3$. ∎

## Consequence for short lists

As in the [dimension-eight reduction](eight.md), any minimal list
of contained bases that no transversal meets simultaneously must have
at least four members in dimension nine. In fact no ray belongs to
all but one of the members, and three pairwise disjoint bases have
a complementary basis. Every transversal hits each member of such
a disjoint triple.
