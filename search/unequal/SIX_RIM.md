# The two tens around a six starting in the eleven

[Pair filter and arithmetic](six_rim.py) · [Companion theorem](SIX_COMPANION.md) · [Earlier tables](SIX_PROFILES.md)

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. As in the companion theorem, $x$ in the
eleven $A$ sees $Y=\{y_1,y_2,y_3\}$ in $T$ and six positions $W$ in
$B$. Put $R=T\setminus Y$, $U=B\setminus W=\{b_1,b_2,b_3,b_*\}$.
The roles in $A$ are as follows.

| Class | Size | Neighbors in $Y$ | Neighbors in $U$ |
| --- | ---: | --- | --- |
| $x$ | 1 | all | none |
| $x'$ | 1 | all | none |
| $D_i$ | 2 for each $i$ | $y_i$ | $b_i$ |
| $E$ | 3 | none | $b_*$ and possibly some $b_i$ |

Write $K=N_T(x')\setminus Y$, $H=W\setminus N_B(x')$ and
$J=N_T(b_*)\setminus Y$. Recall $K\cap J=\varnothing$, $|J|\le2$,
and $(|K|,|H|)$ belongs to $\{(1,2),(1,3),(2,3)\}$. The list at
$y_i$ in $B$ is $U\setminus\{b_i\}$. Each $b_i$ sees one or two
members of $E$ and at least one member of $R\setminus J$. By
[uniqueness](SIX_INTO_TENS.md), apart from $x$ every directed
degree into either ten is at most five.

## A bound for each of the other nine rows of the eleven

For $a\in D_i$ or $a\in E$ put $t=|N_T(a)\cap R|$ and
$w=|N_B(a)\cap W|$. Then

| Group | $t$ | Possible $w$ before further tests |
| --- | ---: | --- |
| $D_i$ | 2 | 2, 3, 4 |
| $D_i$ | 3 | 2 |
| $E$ | 3 | 0, 1, 2 |
| $E$ | 4 | 0, 1 |
| $E$ | 5 | 0 |

Indeed each of those $w$ neighbors has its $T$-list inside the
$7-t$ remaining positions in $R$. These lists have size at least
three and are distinct by merging. Thus $w\ge1$ forces $t\le4$
and $w\ge2$ forces $t\le3$. If $w\ge3$ and $t=3$ then three
lists have union of size four, impossible since the
[only such triple across both tens](UNIQUE_TRIPLE.md) is $Y$.
This proves the table. In particular every member of any $D_i$
has total degree at most eight.

Each member of $E$ misses $J$ and must also miss a member of
$R\setminus J$. Otherwise it cannot see any $b_i$ since each one
sees a member of $R\setminus J$, or any member of $W$ since each
one needs three positions in $R$. Thus $t\le6-|J|$ in $E$.

## Bounds from the other sides

* Each $r\in R$ sees **one to four** members of $W$. At least one
  is required by maximality on $x,r$. If it sees five, that is its
  entire $B$-list. It then misses $x,x'$ and every $D_i$ since
  each of those events sees at least two members of $W$. It follows
  that $r$ shares no neighbor in either context with any $y_i$.
  The [far-partner bound](FAR_GROUPS.md) forces exactly three far
  partners and $p_r<1/18$. But $p(Y)<.270$ by the companion
  theorem, so $p_r>1-.270-6/9>1/18$.
* A member $u$ of $W$ sees at most two members of $E$. Otherwise
  its $A$-list contains the $A$-list of $b_*$. By maximality its
  $T$-list is then contained in $Y\cup J$, impossible since it
  needs at least three positions in $R$. If $u$ sees two members
  of $E$, their distinct $T$-lists require at least four positions
  in $R$ outside both $J$ and $N_T(u)$. Consequently $d_T(u)=3$
  and $J\subseteq N_T(u)$. Every member of $N_T(u)\setminus J$
  must see the third member of $E$ by maximality at $b_*$.
* If $d_T(u)=5$ then $u$ sees no member of $E$ and at most one
  member of each $D_i$. Only two positions of $R$ remain available
  and a neighbor in $D_i$ would need both of them besides $y_i$.
  Two such neighbors in the same class would have identical lists.
  Thus $d_A(u)\le5$, and even $d_A(u)\le4$ if $u\in H$.

## Positive amplitudes in both directions

For every ordered pair of distinct $r,s\in R$ the **actual**
state-weighted event vectors obey
$$
 \operatorname{Re}\langle P_B f_r,P_A f_s\rangle >
 \frac{34679}{597930000}>0.0000579 .
$$
In particular there is an $r$–$B$–$A$–$s$ path of nonzero overlaps.
This strengthens the path conclusion from incomparability on the
completed graph for these 42 ordered pairs.

Indeed the length-two [chain certificate](CHAIN.md#certificate-proof)
is positive definite. Leave its last product free instead of using a
nested pair. Its coefficient in the list of multipliers is
$-59793/10000$, and all the earlier equations hold for any two
distinct events. Thus
$$
 \frac{59793}{10000}\operatorname{Re}\langle P_B f_r,P_A f_s\rangle
 > p_r+p_s-\frac8{45}.
$$
By the [five-row bound](FIVE_ROW.md) applied to
$R\setminus\{r,s\}$ facing $B$, we have
$9(p_r+p_s)>9-9(.270)-4.96687889=1.60312111$. This gives the
displayed rational bound. If there were no path, expanding the
projections into event lines would give zero.

## Checks

Run `python3 -B -S six_rim.py`. It checks the coefficient, the
positive pivots and the rational margins, then applies the table
for $w,t$, the four-neighbor bound for $R$ and the implication
$d_T(u)=5\Rightarrow d_A(u)\le5$ at both ends of a pair.
These tests leave **3,584** of the previous 3,602 ordered profiles,
or 1,377 up to symmetry. The count is unchanged by the degree
availability check. The [3,602-profile solve](JOINT_SECTORS.md)
uses the earlier tables. No existence assertion follows from
surviving the filters.

The [projected simplex test](SEVEN_LABELS.md) now gives
$|J|\le1$, using the bounds above with $|J|=2$.
