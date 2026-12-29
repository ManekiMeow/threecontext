# A six from the eleven forces a second common neighbor

**Result.** In a positive $(10,10,11)$ three-context GHZ realization
over either field and in any dimension, use a maximal triangle-free
extension with all directed degrees at least three. Let $x$ in the
eleven $A$ see six members of a ten $B$. Its neighbors in the other ten
$T$ form a triple $Y$. At least one other row of $A$ sees all three
members of $Y$. More precisely the only profiles left below are
$$
(s;t_1,t_2,t_3)=(2;1,2,2),(2;1,2,3),(2;2,2,2),(3;1,2,2).
$$
This is necessary only. No realizability is asserted.

## The same four missed columns

Use [the four-column argument](SEVEN_SHADOW.md) with $A$ enlarged by one
and $B$ reduced by one. The reduction to three $y_i$ uses that $T$ has
size ten and sees four available columns in $B$. Their lists in $B$ are
again $U\setminus\{b_i\}$ where $U=\{b_1,b_2,b_3,b_*\}$ is missed by
$x$ and $N_B(x)=W=B\setminus U$. The same proof applies to the groups
$S,D_i,E$ of rows of $A$ seeing all, only the indicated one, and none
of the $y_i$. In particular $S$ misses $U$, and each member of $D_i$
sees exactly $b_i$ there. Only $E$ can see $b_*$.

Thus, writing $s=|S|$, $t_i=|D_i|$ in nondecreasing order,
$$
s\ge1,\qquad t_i\ge\max(1,3-s),\qquad s+\sum_i t_i\le8.
$$
This gives sixteen profiles as follows. In each column the three digits
give the three $t_i$.

| $s$ | Excluded by grouping alone | Excluded by marking witnesses | Open |
| --- | --- | --- | --- |
| 1 | | 222, 223 | |
| 2 | 111, 112, 113, 114 | | 122, 123, 222 |
| 3 | 111, 112, 113 | | 122 |
| 4 | 111, 112 | | |
| 5 | 111 | | |

For the first ten exclusions group $A$ into $x$, $S\setminus\{x\}$,
the $D_i$ and $E$. Use singleton $y_i$ and singleton columns of $U$,
with the remaining events in each ten grouped together. If $|E|=3$,
all three members see $b_*$.

## Mark a minimal cover

For $s=1$, each $b_i$ has only two neighbors in $Y$ and therefore
needs at least one in $T\setminus Y$. For each such witness $z$ of
at least one $b_i$, use a mask giving the exact set $N_B(z)\cap U$
with bits $1,2,4,8$ as in the four-column argument. It misses $x$,
and misses $D_i$ if it sees $b_i$.

First eliminate witnesses seeing $b_*$.

* For $222$, masks $9,11$ suffice up to relabeling. Mask $15$ leaves
  at most one possible neighbor in $A$, since $b_*$ sees at least
  three members of the four-element $E$.
* For $223$, masks $9,12,11$ suffice. A witness seeing $b_*$ misses
  all of $E$. Seeing $b_3$ and another $b_i$ as well would leave at
  most two possible neighbors in $A$.

Each of the five displayed single masks gives an integer contradiction.
These tests do not exclude an event seeing only $b_*$ in $U$, which
would not be a witness.

A witness seeing all three $b_i$ now has mask $7$. It can see only
members of $E$ avoiding all three. Both $b_1,b_2$ need a neighbor in
$E$ since $t_1=t_2=2$. This leaves at most two available for $223$.
For $222$ we must have exactly three available members of $E$.
They all see the witness, and the fourth must see all three $b_i$.
Split $E$ this way to get one more integer contradiction.

Only singleton and doubleton masks on $b_1,b_2,b_3$ remain. Choose
a minimal cover of the three positions by witnesses. If it contains a
doubleton it has exactly two members, since any other mask covering the
missing position already suffices with that doubleton. Otherwise take
three singleton witnesses. Up to the permutations preserving the $t_i$,
the cover lists are precisely

* $222$ with $(3,4),(3,5),(1,2,4)$,
* $223$ with $(3,4),(5,2),(3,5),(5,6),(1,2,4)$.

Mark those witnesses simultaneously and retain the other members of
$T\setminus Y$ as one group. There is no assumption of uniqueness,
or any constraint on the unmarked witnesses beyond the initial grouping.
All eight tests give integer contradictions.

## Verification

Run `python3 -B -S six_from_eleven.py` from this directory. The
[checker](six_from_eleven.py) verifies the
[24 certificates](six_from_eleven.json.gz) using exactly the
[grouped projection identities and residual test](SEVEN_SHADOW.md#verification).
If a marking has no transposition symmetry, it simply retains a principal
submatrix of the full Gram matrix. All groups have size at most seven.
Optional regeneration uses `python3 -B six_from_eleven.py --generate`.

The [next stage](SIX_COMMON.md) removes two of the four profiles
and tightens a third. The [additional check](audit_six.py) covers
both stages.
