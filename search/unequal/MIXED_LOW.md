# At most one event of either ten misses only three on the third side

**Theorem.** Take any positive three-context GHZ realization with tens
$A,T$ and a third context $C$ of size $n$. In any triangle-free extension
**at most one of the twenty events** in $A\cup T$ has degree at least
$n-3$ into $C$. This holds in every dimension over either field. In
particular, among both tens together, there is at most one degree-eight
event toward the eleven at 31 events, or one degree-nine event toward
the twelve at $(10,10,12)$.

## The cost of reaching only three positions

Put $\delta_i=1-9p_i$. For **any sizes** of $A,T,C$ choose $x\in A$,
write $S=N_T(x)$ and suppose the $C$ neighbors of $S$ together
number at most three. Then
$$
\delta_x+\sum_{y\in S}\delta_y>
\begin{cases}
914/1000&|S|=1,\\
1088/1000&|S|=2.
\end{cases}
$$
This uses no maximality. For the proof use the grouped projection
test below. One may connect $x$ to every member of $C$ outside
$N_C(S)$ without creating a triangle.

* For $S=\{y\}$ group $A$ into $x$, the other neighbors of $y$
  and all others. Group $T$ into $y$ and its remainder. Group $C$
  by adjacency to $y$. The latter list has size at most three.
  Contacts from other $A$ neighbors of $y$ to this list are forbidden.
  Test $9000(p_x+p_y)\ge1086$.
* For $S=\{y,z\}$ keep the three marks separately, and partition
  $A-\{x\}$ and $C$ by their exact subsets of neighbors among $y,z$.
  Put the rest of $T$ into one group. Contacts between the two
  partitions with intersecting subsets are forbidden. In $C$ the
  counts for $y$ alone, $z$ alone and both have sum at most three.
  Up to exchange they are bounded componentwise by one of
  $(0,0,3),(0,1,2),(0,2,1),(1,1,1),(1,2,0)$.
  Test $9000(p_x+p_y+p_z)\ge1912$.

No other group sizes enter. The six [integer tests](mixed_low.json.gz)
give strict contradictions.

## Applying both unit budgets

Now $|A|=|T|=10$. Pass to any maximal extension. An event $x$
of either ten with degree at least $n-3$ into $C$ misses exactly
three there by [the degree bound](MIXED_HIGH_LEAF.md). Its neighbors
in the other ten together see exactly those three positions, by
maximality. There are one or two such neighbors by
[strict expansion](SHIFTED_HALL.md). Two events in the same ten
are impossible by [the two-step pair bound](MIXED_HIGH.md).

Suppose therefore there were such events $x\in A,X\in T$.
They have a common $C$ neighbor since $n\ge9$ and hence are
nonadjacent. Their two costs involve disjoint sets of events.
At least one two-neighbor list would cost with the other above
$(1088+914)/1000>2$, whereas the total deficit is two.

## Two opposite singletons

Suppose $N_T(x)=\{Y\}$ and $N_A(X)=\{v\}$. The three-element
lists $L=N_C(Y)$ and $R=N_C(v)$ are the complements of $N_C(x)$
and $N_C(X)$, respectively. Write $h=|L\cap R|$. By maximality
$Y,v$ are adjacent exactly when $h=0$.

The reverse degrees $i=d_A(Y), j=d_T(v)$ lie in $[2,5]$. Reciprocal
singletons are impossible. If $i\ge6$, put $t$ equal to the mass
of $N_A(Y)$. The [four-sector estimate](../../exclusions/20-single-neighbour.md)
gives $p_x\le t(1-t)/(1+15t)\le5/189$ since $t\ge5/9$. This
contradicts the [reflection floor](TT_HIGH_STRICT.md)
$p_x>27/1000$. The estimate uses the chosen extension as well,
since the only needed contacts are support containments and the
absence of triangles. Likewise for $j$.

Keep $x,v,X,Y$ separate. Split the remaining eight members of
$A$ by adjacency to $Y$ and the remaining eight of $T$ by
adjacency to $v$. The neighbor groups have sizes $i-1-1_{h=0}$
and $j-1-1_{h=0}$ respectively. Split $C$ by membership in $L,R$,
without using the count outside their union. In addition to the
marked lists, forbid contacts of $Y$'s neighbors into $L$ and
of $v$'s neighbors into $R$. Require $1000p_x,1000p_X\ge27$.

Order $i\le j$ by exchange. For $h=3$ the test already contradicts
the constraints with both reverse counts unspecified. For $h=0,1,2$
use $i=2,3,4,5$, leaving $j$ unspecified except at $(h,i)=(1,3)$,
where $j=3,4,5$ are separate tests. These fifteen contradictions
prove the theorem.

## Projection test and verification

For each group $i$ let $f_i$ be its sum of state-weighted vectors
and $p_i=\|f_i\|^2$. Take the real Gram matrix of the state and
$P_H f_i$ for each of the three full context projections, including
the group's own. Impose these identities.

* State products are $p_i$. Every context's group sums add to
  the state, also after each projection.
* Own vectors from distinct groups in the same context, or groups
  with no possible contacts, are orthogonal. Use self-adjointness
  and idempotence when one vector already lies in the projection
  space or the two projections agree.
* Complete contacts imply orthogonal projections to the third
  context. The two opposite projections of a singleton are orthogonal.
  In general each projection is supported on groups possibly in
  contact with its source. Thus projections into a common context
  with disjoint supports pair to zero, as do projections into
  different contexts with no possible contacts between supports.
* For each used upper count $l$ and corresponding sum $F$ of
  squared norm $p$ use $9p\le l$ and
  $8(P_H F,P_K F)\le(l-1)p$ on the two opposite sides. The
  latter is Cauchy applied to the individual reflected vectors
  $2(P_H+P_K)f-f$ of squared norm $\|f\|^2$.
  When a ten's partition is used, apply these also to unions
  with known complementary counts.

Remove one group's three vectors per context from the PSD block,
retaining all linear identities. The [checker](mixed_low.py)
uses only the standard library. Run **python3 -B -S mixed_low.py**
for all 21 cases, or **python3 -B mixed_low.py --generate** for
optional regeneration. Each factored PSD contribution, signed
combination of equations and nonnegative combination of slacks
has negative constant plus sum of absolute residuals. Every free
coordinate is a Gram entry of modulus at most one.
