# Degree at most seven between the tens at 31 events

**Theorem.** In any positive three-context GHZ realization with two
tens, an event $x$ of one ten $A$ cannot see exactly two events
$q,r$ in $T$ whose lists in the remaining context $B$ are
$\{b_1,b_2\}$ and $\{b_1\}$. This holds whether the other ten is
$B$ or $T$. It holds in every dimension over either field and
in every triangle-free extension.

In $(10,10,11)$ every directed degree **between the tens is at
most seven**. A degree of at least nine is impossible by
[the consecutive-singleton theorem](NO_CONSECUTIVE.md). For
a degree of eight the two-neighbour pattern in the theorem is
the only possibility by
[the singleton followed by a doubleton bound](MIXED_HIGH_LEAF.md).

## Concentration from the reflection bound

For the nine events other than $x$ in $A$, use
[the strict reflection bound](TT_HIGH_STRICT.md) against the
second ten. It gives
$$
3\sum_{i\ne x}\sqrt{p_i}<8.87.
$$
Write $X=p_x$. On the interval $[0,1/9]$ concavity makes the sum
smallest when all but at most one probability are endpoints.
Thus $8+\sqrt{1-9X}<8.87$ and $X>27/1000$.

We also need the stronger implication
$$
X\le553/20000
\quad\Longrightarrow\quad
p_i<9/100\text{ for some }i\ne x\text{ in }A.
$$
Otherwise apply the same argument on $[9/100,1/9]$. The nine
deficits $1-9p_i$ then sum to $9X\in(0.243,0.24885]$, each at
most $0.19$. Concentrating this sum onto two indices gives
$$
3\sum_{i\ne x}\sqrt{p_i}
\ge7+0.9+\sqrt{1-9X+0.19}
\ge7.9+\sqrt{0.94115}>8.87
$$
since $0.97^2=0.9409$.

## Local inequalities

Use [the grouped Gram test](MIXED_HIGH_LEAF.md#the-local-gram-test),
retaining $q$ of mask 3 and adding the second mark $r$ of mask 1.
The four remaining $T$ groups now exclude both. As before we may
connect $x$ to all other $B$ events outside the two columns.
Connect each of $q,r$ to every $A$ event whose mask is disjoint
from its own. This is safe since neither of their $B$ lists has
changed, and $x$ sees only these two in $T$.

The $P_T f_x$ constraint is changed accordingly. This projection
lies in the span of $q,r$. For $A$ groups of masks 1 or 3 both marks
are forbidden by the first bit, so the projection is orthogonal to
the group sum. For mask 0 it is orthogonal to the group's projection
on $B$, since the marks see only the two columns. No analogous
constraint is used for mask 2.

There are 201 ordered counts $(a_0,a_1,a_2,a_3)$ in $A$ with sum
ten, $a_0\ge1$ and $\min(a_1,a_2)+a_3\ge1$. The columns can no
longer be interchanged since $r$ sees only the first. No counts
on $B,T$ are used in the Gram test itself.

* For 199 counts the local test already gives $X<27/1000$.
* For $(3,4,3,0)$ and $(4,3,3,0)$ it gives $X<553/20000$.
  In each case mark a further event $i$ of mass at most $9/100$
  as guaranteed above. Isolate it as its own group in each of
  the three possible nonempty mask classes of $A-\{x\}$.
  All six tests give $X<27/1000$.

These strict bounds follow from
[207 integer contradictions](mixed_high_double.json.gz) obtained by
assuming the opposite weak inequalities. The
[checker](mixed_high_double.py) calls the same
[model and integer residual check](mixed_high_leaf.py) as the
singleton case. The largest Gram order is 25. Run
**python3 -B -S mixed_high_double.py** for verification and optionally
**python3 -B mixed_high_double.py --generate** for regeneration.
