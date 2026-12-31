# Opposite a six into the eleven, the three lists are incomparable

[Integer checker](six_incomparable.py) · [46 certificates](six_incomparable.json.gz) · [Reconstruction](audit_incomparable.py)

**Theorem.** Take any positive $(10,10,11)$ realization over either
field in any dimension, with a maximal triangle-free extension whose
directed degrees are at least three. In a ten $A$, let $x$ see six
members $W$ of the eleven $B$. Its three neighbors $Y=\{y_1,y_2,y_3\}$
in the other ten $T$ have pairwise incomparable lists in $B$.
Their lists in $A$ are also pairwise incomparable by
[reverse inclusion](CHAIN.md). This removes eleven of the
[134 remaining distributions](SIX_TWINS.md).

## The one comparable pattern

By the [list reduction](SIX_ROLES.md), only the following omissions
in $U=B\setminus W$ allow comparison. Name its positions by bits
$1,2,4,8,16$, and put $c=16$. The three omissions from $U$ are
$$
 M_1=\{1\},\qquad M_2=\{1,2\},\qquad M_3=\{4,8\}.
$$
Write $R=T\setminus Y$. The roles of an event $a$ of $A$ are the masks
of the $y_i$ it sees, with weights $1,2,4$. As in the list reduction,
$a$ sees $y_i$ exactly when $P(a)=N_B(a)\cap U$ is contained in $M_i$.

| Role | Count | Allowed $P(a)$ |
| --- | ---: | --- |
| 7 | $s$ | empty |
| 4 | $m$ | nonempty subset of $\{4,8\}$ |
| 3 | $l$ | $\{1\}$ |
| 2 | $t$ | $\{2\}$ or $\{1,2\}$ |
| 0 | $e$ | any subset contained in none of the $M_i$ |

Write $E$ for role 0. Only $E$ can see $c$, so $e\ge3$.
The $m,l,t$ classes must all be nonempty by incomparability of
$M_3$ with the other masks and strict inclusion $M_1\subset M_2$,
using reverse inclusion of the actual lists. We have $1\le s\le2$
by the [common-neighbor bound](SIX_TWINS.md), and $s+m+l+t+e=10$.
The total degrees
$$
 s+l+4,\qquad s+l+t+3,\qquad s+m+3
$$
are each at most eight, sum to at most 23, and the degrees into $A$
are each at least three. The eleven possibilities are indexed by
their positions in the original [population list](six_roles.py).

| Index | $(s,m,l,t,e)$ | Exceptional refinements |
| --- | --- | --- |
| 0 | 2,3,1,1,3 | |
| 1 | 2,2,2,1,3 | |
| 2 | 2,2,1,2,3 | witnesses at 00 and 01 |
| 3 | 2,2,1,1,4 | witnesses at 11 |
| 6 | 2,1,2,1,4 | direct |
| 8 | 2,1,1,2,4 | direct |
| 9 | 2,1,1,1,5 | direct |
| 10 | 1,3,2,1,3 | mark position 2 at 00 |
| 11 | 1,2,3,1,3 | direct |
| 12 | 1,2,2,2,3 | mark position 2 at 00, simplex at 01 |
| 13 | 1,2,2,1,4 | mark position 2 at 11, simplex at 12 |

## The common position

Four direct tests use the original [grouped system](SIX_ROLES.md#grouped-projection-test).
For each remaining distribution, the code in the last column means
the pair of digits $r,j$ with
$$
 r=|E\setminus N_A(c)|,\qquad J=N_T(c)\setminus Y,\qquad j=|J|.
$$
Use $0\le r\le e-3$ and $0\le j\le2$ by the
[degree bound at the eleven](SIX_ORIGIN.md). If $r>0$ then $j>0$
because an event of $E$ missing $c$ needs a witness in $J$.
Split $E,R$ by contact to $c$ and use its full lists. Members of
$J$ miss the $E$-neighbors of $c$ by triangle freedom. When $j=1$
the sole member sees every missed member of $E$ by maximality.

The $B$-lists of $y_1,y_2$ differ by one, and their $A$-lists by
$t$. Hence use $p_{y_1}+p_{y_2}\le73/500$ for $t=1$ and
$\le4/25$ otherwise by [the single-difference bound](ONE_STEP.md).
If $s=2$, use $p_x+p_{x'}\le8/45$ for the second member $x'$ of
role 7 by [the chain bound](CHAIN.md) on their $B$-lists.

This gives 25 tests before refinement. Seventeen already give
contradictions. The eight specified in the table are replaced as follows.

## Witnesses and position 2

**Witnesses.** At the indicated cases with $m=2$, each of positions 4
and 8 needs a common neighbor with $y_3$, necessarily in role 4.
Either those two events take one position apiece, or mark one event
seeing both and leave the other free within the original constraints.
Use the exchange of positions 4 and 8 in the first case.

**Position 2 when $J$ is empty.** This position sees $y_1,y_3$
and $K\subseteq R$ with $1\le |K|\le3$. It sees the entire role 2
and $h$ events in $E$. Each member of $K$ misses role 2 and the
$h$ marked events by triangle freedom. It needs a neighbor among
the remaining $E$ events to witness its missing pair with $c$.
Conversely each remaining $E$ event needs a witness in $K$ for
its missing pair with position 2. Thus $3-t\le h\le2$, since $e=3$.
Use every $(h,|K|)$, with the forced contacts whenever either
witness set has size one.

**Position 2 at index 13, code 11.** Write $J=\{w\}$ and
$E=H\cup\{a_0\}$ where $H$ comprises the three neighbors of $c$.
Then $w$ sees $a_0$ and misses $H$. Position 2 sees the one role-2
event, $h$ members of $H$, and possibly $a_0$. Write $\alpha,\beta$
for its contacts to $a_0,w$ respectively, and $K$ for its remaining
neighbors in $R\setminus J$. Then
$$
 2\le h+\alpha\le4,\qquad
 1\le |K|+\beta\le3,\qquad \alpha\beta=0 .
$$
Each member of $K$ must see some member of $H$ missed by position 2
to witness its missing pair with $c$. Conversely every such missed
member of $H$ needs a witness in $K$ for its missing pair with
position 2. Thus $h=3$ exactly when $K$ is empty. This gives
$\beta=1$ and $\alpha=0$ in that case.

* For $(h,\alpha)=(3,0)$ use the exact lists.
* For $(2,0)$ leave all contacts of position 2 in $R$ free.
* For $(1,1)$ and $(2,1)$ use $\beta=0$ and $|K|=1,2,3$.

Whenever the lists are specified, include the absences forced
by triangle freedom and the unique witnesses above. At $(3,0)$
the contact of $w$ with position 2 forces it to miss role 2.

## The two simplex tests

Use [the projected simplex on seven events](SEVEN_LABELS.md#weighted-energies)
on $R$ in the two indicated cases. For a partner event let $d$
be its number of neighbors in $Y$. The bounds on its count inside
$R$ are as follows.

* Omit $x$ and use the exact count $j$ for $c$. For the other
  events of $B$ use $3-d$ through $5-d$.
* For each other event of $A$ use $\max(1,3-d)$ through $6-d$.
  Zero would force the same $T$-list as $x$. If at most two
  positions of $U$ are available, the event sees at least one
  member of $W$. Every member of $W$ has at least three neighbors
  in $R$, which the event must miss. Thus the upper bound is at
  most four. If at most one position is available, at least two
  members of $W$ are needed. Their $T$-lists are distinct by
  merger, so their union has size at least four. Use at most three.

## Verification

Run the following checks from this directory.

```sh
python3 -B -S six_incomparable.py
python3 -B -S audit_incomparable.py
```

The 46 tests consist of four direct, seventeen with the common
position alone, six with the witnesses at 4 and 8, nine marking
position 2 with $J$ empty, eight marking it with $j=1$, and two
with the projected simplex. All use the [grouped Gram](SEVEN_SHADOW.md#verification)
and residual coordinate bound ten. The reconstruction checks the
population and witness splits separately, 764,582 ordered column
pairs, 846 entries of the additional matrices and two integer
expansions. The largest upper bound is $-3000905772313048$.
