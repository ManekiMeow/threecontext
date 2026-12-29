# At most one singleton starting in either ten

**Theorem.** In a positive $(10,10,11)$ realization over either field
in arbitrary dimension, among the forty directed degrees starting in
the two tens, **at most one equals one**. This applies to the actual
support and to every triangle-free extension. Degrees starting in the
eleven and degrees equal to two are outside the claim.

Write $A,B$ for the tens and $C$ for the eleven. Call a directed
degree one a singleton and its unique neighbor its target. Positivity
ensures that every singleton in an extension is present in the
actual support. Each singleton event has probability at most $1/25$
by [the leaf bound](../../exclusions/20-single-neighbour.md), and
each probability in a ten exceeds $3/100$ by [the nine-row floor](AUDIT_HIGH_FLOOR.md).
We use only the weaker consequence $p>1/35$.
Two distinct singleton events cannot belong to one ten. Their
probabilities would sum to at most $2/25$ while the other eight
sum to at most $8/9$.

We show how to group every possible pair of singletons into five
tests of local structure. Only the counts of events through their
targets are required. The projection calculations allow unspecified
contacts elsewhere. The case where the two singletons point into
opposite tens is [already excluded for any third size](MIXED_LOW_OPPOSED.md).

## Counts

If $x$ is the singleton with target $b$ and $y$ the one with target
$c$, write $n+1$ and $r+1$ for the reverse degrees of $b,c$.
When the two sources are one event, use $x$ in place of $y$.
When the targets coincide, $n+1,r+1$ refer to the two reverse
degrees of that one target. By [the width bound](LEAF_WIDTH.md)
we need only $1\le n,r\le3$.

Use $j,u$ for the onward degrees of $b,c$ respectively, toward the
context containing neither the source nor the target of the
corresponding singleton. For reverse degree $i+1$ and onward context
of size $m$ the onward degree lies in
$$
[3,L(i,m)],\qquad
L(i,m)=\begin{cases}m-i-2&i<3,\\m-7&i=3.\end{cases}
$$
Indeed the $i+1$ reverse neighbors see at least $i+2$ members of the
onward context by [strict expansion](SHIFTED_HALL.md), all missed
by the target. For $i=3$ use the width bound, which also gives
the lower limit three in all cases. These restrictions survive
any additions retaining the two singletons.

## The five patterns

In the [checker](outgoing_leaves.py) use letters for marked events
and binary masks for other groups. Bits 1 and 2 mean contact with
$b$ and $c$ respectively. A shared bit forces a noncontact across
contexts by triangle freedom. Whenever a list is completed below,
the new edges require no nonzero overlap.

1. **One source** (`same`). Take $x\in A$, $b\in B$, $c\in C$.
   The targets are nonadjacent. Split $A-\{x\}$ by the masks, with
   $k$ events seeing both, $0\le k\le\min(n,r)$. Thus masks
   $3,1,2,0$ have sizes $k,n-k,r-k,9-n-r+k$. Each remaining
   context has one group outside its marker. No onward count is used.
2. **One target** (`shared`). Take $x\in A,y\in B$ and their common
   target $b\in C$. Complete the $B$-list of $x$ to the complement
   of the $B$-list of $b$ and likewise at $y$. This is safe because
   $x,y$ still see only $b$ in $C$. They miss one another. The
   other $A$- and $B$-events split by contact with $b$ with $n,r$
   additional neighbors respectively. No separate onward count is used.
3. **A chain** (`chain` and `meet`). Up to exchanging the tens let
   $x\in A$ see only $b\in B$ and $y\in B$ see only $c\in C$.
   Then $b\ne y$ by the onward lower bound. Let $m=0$ if $b,c$
   are nonadjacent (`chain`) and $m=1$ otherwise (`meet`). Complete
   $x$ to all members of $C$ missing $b$, and then $y$ to all
   members of $A$ missing $c$ **except $x$**. The first addition
   is safe since $x$ sees only $b$ in $B$. The second is safe since
   $y$ sees only $c$ in $C$ and preserves the singleton at $x$.
   Thus $x$ sees $c$ exactly when $m=0$. No maximality is assumed.

   Take $j,u$ after completion, with upper limits $L(n,11),L(r,10)$.
   In $A-\{x\}$ let $k$ of the $n$ neighbors of $b$ also see
   $c$. If $m=1$, $k=0$ by triangle freedom. The four sizes
   for masks $3,1,2,0$ are
   $$
   k,\quad n-k,\quad u-1-k+m,\quad 10-n-u+k-m .
   $$
   There are $r-m$ events seeing $c$ in $B-\{y,b\}$, and $j-m$
   seeing $b$ in $C-\{c\}$.
4. **Distinct targets in the eleven** (`distinct`). Now $x\in A$
   sees only $b\in C$ and $y\in B$ sees only $c\in C$, with
   $b\ne c$. Complete $x$ to all of $B$ missing $b$ and $y$ to all
   of $A$ missing $c$. In particular $x,y$ become adjacent. Both
   additions are safe for the same reason as in the shared case.

   Take $j\le L(n,10)$ and $u\le L(r,10)$. Let $k,l$ count events
   seeing both targets in $A-\{x\}$ and $B-\{y\}$. Then
   $0\le k\le n,0\le l\le r$. The sizes are
   $$
   \begin{array}{c|rrrr}
   \text{mask}&3&1&2&0\\ \hline
   A-\{x\}&k&n-k&u-k&9-n-u+k\\
   B-\{y\}&l&j-l&r-l&9-r-j+l .
   \end{array}
   $$
   Exchange $A,B$ and $b,c$ together to assume
   $(u,n,k)\le(j,r,l)$ lexicographically.
   If $j=3$, $x$ now has seven neighbors in $B$, including $y$.
   By the [marked-seven inequality](MARKED_SEVEN.md) we may impose
   $9000p_y-282-2250\operatorname{Re}(f_x^*f_y)\ge0$.
   For $u=3$ impose the corresponding inequality with $p_x$.

## Exact checks

| Pattern | Integer count profiles | Certificates |
|---|---:|---:|
| One source | 23 | 1 |
| One target | 9 | 1 |
| Chain, $b,c$ nonadjacent | 344 | 38 |
| Chain, $b,c$ adjacent | 128 | 10 |
| Distinct targets | 349 | 125 |

The 175 certificates test local count ranges. No remaining graph
is completed or enumerated.

Drop negative count profiles. Each test groups some of the remaining
integer profiles by intervals in the six coordinates $n,r,j,u,k,l$,
with unused positions fixed to dummy values. The intervals in the
[certificate file](outgoing_leaves.json.gz) must partition the
profiles regenerated by the checker. A marked-seven inequality is
used only if its hypothesis holds throughout the test.

For each group take its largest size in the selected profiles as
an upper bound and omit groups that are always empty. Apply
[the grouped projection test](SEVEN_SHADOW.md#verification) with
no symmetry reduction. Empty groups have zero sums and projections.
A size upper bound one permits the singleton rules, even for an
empty group. Increasing any size in a trace block adds a nonnegative
top diagonal term. The mass cap and group union inequalities are
also valid with larger sizes. When a union of groups on one side
has a smaller upper bound $m$ than the sum of their individual
bounds, add $9p\le m$ and $8(PF,QF)\le(m-1)p$ for its sum $F$,
mass $p$ and opposite projections $P,Q$.

Run `python3 -B -S outgoing_leaves.py` from this directory. All
coordinates have modulus at most ten, since Gram entries have modulus
at most one and each trace uses at most ten events. Each integer
combination of equations, nonnegative rows and factored PSD
multipliers has constant plus ten times its absolute residual sum
strictly below zero. Optional regeneration for the same partition
uses `python3 -B outgoing_leaves.py --regenerate`.

Run `python3 -B -S audit_leaves.py` for a second construction of
the parameter ranges and a second integer expansion of every one of
the 175 certificates and six width certificates. The two
[arithmetic implementations](audit_five.py) share the generators of
the conditions. Check the marked inequality separately with
`python3 -B -S marked_seven.py`.

For all 853 profiles the second check also derives the forced contacts
from the two singleton lists, the masks and the stated completions.
It closes these contacts under triangle freedom and checks every
specified relation in the grouped test. Run
`python3 -B -S control_leaf_width.py` for six formal examples with
nonuniform rational masses. The [control](control_leaf_width.py)
solves the state sum equations on signed supports and checks all
6,060 generated equations and 4,374 entries of the aggregate Gram.
These examples test identities only. The forms can be indefinite.
