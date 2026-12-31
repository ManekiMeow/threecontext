# Thirteen parity labels in the formal path test

Assume the full fourth-order test and the odd-incidence parity hypothesis
of the [omission argument](omissions_paths.md), with thirteen labels.
The following bounds do not use the ray ranks or repeated-vertex formula.

* At least $d$ vertices have five labels. The total ordered second
  moment between different quintuple vertices is at least $d/4$.
* If every allowed contact has positive second moment, at least seven
  labels must carry singleton vertices. For this part it suffices to
  assume that the set $Z$ below is a graph clique whenever the indicated
  partition into seven and six labels exists.

## The count

The omission bound leaves only singleton, triple and quintuple classes.
Use the sum of their letters $S,P,Q$ respectively. Throughout this note
normalize the moments by $d$ so that $\tau(I)=1$. Put
$q=\tau(Q)$, $\beta=\tau(Q^2-Q)$. All linear resolutions hold inside
words through length four, hence
$$
 S=Q-I/2,\qquad P+2Q=9I/2.
$$
No three different quintuple vertices have pairwise disjoint labels,
so cyclic reduction gives $\tau(Q^3)=q+3\beta$. Nonnegative second
moments and vertex-root positivity give
$$
 0\le\tau(S^2-S)=\beta-q+3/4,\qquad
 0\le\tau(S(S-I)^2)=5q/4-\beta/2-9/8.
$$
Thus $q\ge1$ and $\beta\ge1/4$.

## Seven labels without singletons

Suppose seven labels $R$ have no singleton vertices. The remaining six
are $J$. Use the type notation of the [analytic
proof](../parity13_singletons.md). The triple types $A,B,C,D$ use
$0,1,2,3$ labels in $R$ respectively, and the quintuple types $X,Y$
use $3,4$ respectively. As there, among quintuples only $X,Y$ can
have positive pair moment between different vertices.

Here are details on the transfer of that assertion. For disjoint
quintuple classes $F,G$ and their complementary triple $H$, insert
the weighted resolution and the three label resolutions at $j\in H$
to obtain
$$
 Q_F P_H Q_G=Q_F S_j Q_G=Q_F Q_G/2
$$
inside all available traces. Thus a positive contact needs $H\subseteq J$.
A zero second moment kills every word with those vertices adjacent
through length four. Indeed the diagonal for a middle letter $y$
between $x,z$ is nonnegative, and summing over $z$ in a cover gives
$p_{xy}$. Use path Cauchy–Schwarz. If $F$ uses two labels of $R$ then
the only possible neighbour is $G=R\setminus F$. All singleton labels
belong to $F$ or $H$, so $P_H S Q_F=0$. Insert
$S Q_F=Q_F/2+Q_G Q_F$, take the trace, and use the sandwich equalities.
This gives $\tau(P_H Q_F)+\tau(Q_G Q_F)=0$, excluding that contact.

Write $Z=Q-Y$, $x=\tau(X)$, $y=\tau(Y)$, $e=q-1$ and $h=\tau(XY)$.
Now $\beta=2h$. Both $Z$ and $Y$ reduce as projections inside traces,
and $Z$ is a clique by the stated hypothesis. The third-moment
calculation (3) of the analytic proof applies verbatim because it uses
only resolution insertions and cyclic reductions. In particular
$$
 x-4h=\tau(X(A+C-I/2)^2)\ge0.
$$

## A bound using two remainder tests

Put $L=I-Z$ and $t=\tau(YZYZ)$. Two allowed tests give
$$
 \begin{aligned}
 0&\le18\tau(S(I-2Y/3)L(I-2Y/3))=y-2h+9e-8t,\\
 0&\le16\tau(L(3I/4-Y)L(3I/4-Y))
 =16(t-e)-8(h-e)+(y-e).
 \end{aligned}
$$
In the second line use $\tau(L)=y-e$, $\tau(L(I-Y))=h-e$,
$\tau(L(I-Y)L(I-Y))=t-e$. Twice the first line plus the second yields
$3(y-4h+3e)\ge0$. Consequently
$$
 q\ge x+y\ge 8h-3e\ge4(q-3/4)-3e=q.
$$
Equality gives $\tau(S^2-S)=0$, so different singleton vertices have
zero pair moment. They reduce as mutually orthogonal letters. Then
$\tau(S(S-I)^2)=0$, and the count identities force
$$
 q=1,\quad h=1/8,\quad x=y=\tau(S)=1/2,\quad Q=X+Y.
$$

The type $A$ now reduces as a projection too. Two disjoint triples
of $J$ use up all of $J$, so sandwiching $S=X+Y-I/2$ between them
forces their pair moment to vanish. The vanishing quadratic form at
$X$ gives $A+C=I/2$ in its root space, so
$\tau(XA)+\tau(XC)=x/2$. By the same third-moment table,
$\tau(X(C^2-C))=(\tau(XC)+\tau(XA))/2-h=0$. Thus
$\tau(XC)=\tau(X(I/2-A)^2)=x/4$, and
$$
 \tau(XA)=\tau(XC)=1/8,\qquad \tau(XD)=2\tau(XA)=1/4.
$$

## Integer contradiction

The remaining contradiction is a finite linear combination of fourth
moments. Run `python3 -I parity13_check.py` from this directory. The
[checker](parity13_check.py) and [multipliers](parity13_dual.json)
use only integer arithmetic.

Within each type group letters by their exact subset of $J$. Such
a group is a clique when this subset is nonempty. The one group of
type $D$ is an unrestricted sum. Types $S,A,X,Y$ each reduce as
a projection, including between distinct groups of that type.

A variable sums over words $a b c d$ of the indicated types, with
adjacent $J$-subsets disjoint and fixed opposite intersection sizes
$i,j$. A pair thus has code $(a,c,i)$ or $(b,d,j)$. Cyclic symmetry
and reversal allow swapping the pairs and sorting each pair. With an
identity slot, reduce the word to at most three letters. Remaining
nonempty $J$-subsets are disjoint after collapsing adjacent repeats.
Repeated $D$ is never collapsed. A reduced cyclic triple needs at least
the sum of the indicated $R$ sizes, counting repeated $D$ only once.
All variables are totals, so no averaging or symmetry assumption is
needed.

Fix the first opposite code and middle type $b$. Insert the fourth
letter $d$. For the four-cover sum and the sum of the seven $R$
resolutions the right sides have coefficients $4,7$ less the respective
contributions of the distinct end groups carrying nonempty $J$-subsets.
Those groups are exactly the excluded adjacent coincidences, each of
which reduces the insertion to the identity slot. The $D$ end group
is never excluded. Summing resolutions for labels inside the middle
subset or outside both end subsets gives coefficients $j$ and $|d\cap J|$
on the inserted type, with right sides $|b\cap J|$ and the number of
labels still available. Finally the path inequalities use a middle
sum of all available groups of one type or a sum or difference for
two types, summed over the chosen endpoint code.

The resulting 1751 equalities and 3032 inequalities combine with
integer weights, nonnegative on the inequalities. The constant term
is $-2798880554869$ and the sum of the absolute remaining coefficients
is $6700$. Each variable has magnitude at most $256\cdot20^4$.
Indeed each type allows at most twenty groups. For fixed groups each
word has magnitude at most $256$ by path Cauchy–Schwarz. Each diagonal
$\tau(a b c b)$ is bounded by $16\tau(b^2)$ by extending both endpoint
sums to all four covers, and $\tau(b^2)\le16$ by nonnegative pair
moments. Identity slots satisfy the same bounds. The combination is
strictly negative even with that error allowance, a contradiction.
