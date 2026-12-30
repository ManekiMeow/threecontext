# The second common neighbor in the eleven

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. Keep the notation of
[the common-neighbor result](SIX_COMMON.md). Suppose $x$ in the
eleven $A$ sees six in a ten $B$. Its neighbors in the remaining
ten $T$ are $Y=\{y_1,y_2,y_3\}$ and there is exactly one other
$x'\in A$ seeing all of $Y$. Then **$x'$ sees at most four in
$B$**. In fact **only partition `2-222` is possible**.
Thus each $y_i$ sees exactly four members of the eleven. The degrees
$(d_T(x'),d_B(x'))$ must be $(4,4),(4,3)$ or $(5,3)$.

Let $W=N_B(x)$ and $U=B\setminus W=\{b_1,b_2,b_3,b_*\}$.
The $B$-list at $y_i$ is $U\setminus\{b_i\}$.
Hence $N_B(x')\subseteq W$. Put
$$
K=N_T(x')\setminus Y,\qquad H=W\setminus N_B(x'),\qquad
k=|K|,\quad h=|H|.
$$
By list distinctness, the [uniqueness of a six into a ten](SIX_INTO_TENS.md)
and the minimum degree, $k=1,2$ and $h=1,2,3$. Every member of $K$
sees a member of $H$, by maximality on its missing pair with $x$.
Conversely all members of $H$ need witnesses in $K$ on their missing
pairs with $x'$. Thus $K,H$ are completely joined when either has
size one.

## The partitions

Besides $x,x'$, the eleven has the classes $D_i$ seeing just $y_i$
in $Y$ and just $b_i$ in $U$, and a class $E$ seeing none of $Y$.
Write the sizes of the three $D_i$ as $(l,2,2)$ for $l=1,2$.
Then $|E|=5-l$. Only $E$ can see $b_*$, so if $l=2$ all of $E$
does. Use these contacts and the two root lists. Separate $K$ from
the rest of $T\setminus Y$, and $H$ from the rest of $W$.

* For $h=1$ the grouped test excludes $(l,k)=(1,1),(1,2),(2,2)$.
* For $(l,k,h)=(2,1,1)$ the sole member of $K$ sees the member of
  $H$ and at least two positions of $U$. It cannot see all four,
  since then it misses every $D_i$ and $E$ and has only $x'$ as a
  possible neighbor in $A$. Mark its exact neighbors in $U$ by
  bits $1,2,4,8$ in the order $b_1,b_2,b_3,b_*$. Up to permutation
  of the first three bits this leaves $3,9,7,11$. Exclude contacts
  to $D_i$ for bit $2^{i-1}$ and to $E$ for the final bit. The four tests
  give contradictions.

This proves $h\ge2$ in both partitions.

## Separating the singleton class

Take $l=1$. The grouped test already excludes $(k,h)=(2,2)$.
For the refinements use [the earlier restrictions](SIX_COMMON.md)
$$
E_1=E\cap N_A(b_1),\qquad Z=(T\setminus Y)\cap N_T(b_1),
\qquad |E_1|=2,\quad |Z|=1,2 .
$$
Separate $E_1$ from the other two members of $E$. Subdivide
$T\setminus Y$ by membership in $K,Z$, dropping empty groups.
Record the exact contacts at $b_1$. Each member of $Z$ misses
$D_1,E_1$ by triangle freedom and misses $b_*$ by the earlier
result. There is no assumption on how the contacts of $K$ to $H$
split when both classes have more than one member.

The complete refinement counts are

| $k$ | $h$ | One member in $Z$ | Two members in $Z$ |
| --- | --- | --- | --- |
| 1 | 2 | 2 | 2 |
| 1 | 3 | 2 | 2 |
| 2 | 3 | 2 | 3 |

Here each count is $1+\min(k,|Z|)$, since the seven positions
outside $Y$ allow every intersection size from zero to the smaller
of the two set sizes. All thirteen refinements give strict
contradictions. This eliminates $l=1$.

## Separating the common position when all three differences have size two

Take $l=2$. Put $J=N_T(b_*)\setminus Y$. The position $b_*$ sees
all of $Y$. It sees at most five in $T$, since $x$ already accounts
for the only six into a ten. Thus $|J|=0,1,2$. Split $T\setminus Y$
by membership in $K,J$, omitting empty groups. Record the exact list
of $b_*$, including all of $E$. Each member of $J$ therefore misses
all of $E$.

For $(k,h)=(2,2)$ this excludes all six possibilities for
$(|J|,|J\cap K|)$. For $(k,h)=(1,2),(1,3),(2,3)$ it excludes
all seven possibilities across the three cases with
$|J\cap K|>0$. Hence $J$ and $K$ are disjoint. Each member of $K$
misses $b_*$ and must see a member of $E$ by maximality, since the
$A$-list of $b_*$ is exactly $E$.

A further consequence is that no $t\in T\setminus Y$ can have a
$B$-list containing the list of any $y_i$. Otherwise it sees $b_*$
and thus misses $x'$ as well as $x$. Its $A$-list lies in
$N_A(y_i)$ by maximality and hence lies in $D_i$. This gives at
most two neighbors in $A$, a contradiction.

## An antichain on the entire ten containing the triple

**No two distinct members of $T$ have comparable lists towards
either context.** In particular each of the two collections of ten
lists is an antichain under inclusion.

It suffices to check lists towards $B$, since inclusion on one side
reverses on the other by maximality. No list properly contained in
a list of a $y_i$ can have size three. The three lists are distinct,
and no outside list can contain one of them by the previous paragraph.
Thus any comparable pair must lie outside $Y$.

The [triple mass certificates](FIVE_ROW.md#application-to-a-six-from-the-eleven)
still give strict contradictions with the threshold reduced from
$.271$ to $.270$. The two integer upper bounds are
$-28374551149355224589$ and $-949697188558720966$.
The pair has mass below $8/45$ by the [chain inequality](CHAIN.md).
This leaves five events of $T$ with scaled mass
$$
9\sum p_i>9-9(.270)-9(8/45)=4.970>4.96687889,
$$
contradicting [the five-row theorem](FIVE_ROW.md) facing $B$.

## Verification

Use the [grouped Gram test](SEVEN_SHADOW.md#verification) with coordinate
bound ten. Average over permutations of the three indices preserving
the sizes and any marked mask. For $l=1$ the first index stays fixed.
No symmetry of the original graph is required.

* Run `python3 -B -S six_companion.py` for the
  [first 21 certificates](six_companion.json.gz), then
  `python3 -B -S audit_companion.py`. The latter reconstructs the
  partitions, contacts and grouped conditions, checks 430,253 ordered
  pairs of columns, and compares two integer expansions. The largest
  upper bound is $-145483135373985362$.
* Run `python3 -B -S six_companion_star.py` for the
  [last 13 certificates](six_companion_star.json.gz), then
  `python3 -B -S audit_companion_star.py`. The second reconstruction
  checks 255,679 column pairs and both expansions. The largest upper
  bound is $-965855025214901499$.

The two primary scripts accept `--generate` for optional numerical
regeneration. None of the three remaining degree pairs asserts
realizability.

## The four positions missed by the six

**All four members of $U$ see at most four members of $A$.**
In fact $b_*$ sees exactly three. Each $b_i$ sees its two
members of $D_i$ and either one or two of the three members of $E$.

To prove this, suppose after relabeling that $b_1$ sees all of $E$.
Its $A$-list contains the $A$-list of $b_*$. By maximality its
$T$-list is contained in the $T$-list of $b_*$. In $Y$ it sees
exactly $y_2,y_3$. Thus
$$
Z=N_T(b_1)\setminus Y\subseteq J,\qquad 1\le |Z|\le 2.
$$
Since $J$ misses $K$, each member of $Z$ misses $x,x'$ as well as
$D_1,E$. It must miss both $b_2,b_3$, because seeing either would
remove another pair $D_i$ and leave at most two neighbors in $A$.
If $|Z|=2$, then $J=Z$.

Use the same grouped projection test, splitting off $K$ and $Z$
in $T\setminus Y$. Impose the displayed contacts and absences
and the exact lists of $b_1$ in both contexts. Leave the contacts
of $b_*$ to the remaining positions of $T$ free when $|Z|=1$.
Average only over the simultaneous exchange of indices two and
three. For each of $(k,h)=(1,2),(1,3),(2,3)$ both sizes of $Z$
give strict contradictions.

Run `python3 -B -S six_companion_full.py` for the
[six integer certificates](six_companion_full.json.gz) and
`python3 -B -S audit_companion_full.py` for a second construction of
the contact conditions and comparison of both arithmetic expansions.
The latter checks 109,356 ordered column pairs. The largest upper
bound is $-7377755390418898478$.

Consequently $b_i$ and $b_*$ have incomparable $A$-lists. The same
holds in $T$. In particular each $b_i$ sees some $t\notin Y\cup J$.
Every such $t$ must see a member of $E\setminus N_A(b_i)$, since it
misses $b_*$ and sees $b_i$. If $b_i$ sees two members of $E$, that
witness is unique.

Distinct $b_i,b_j$ already have incomparable intersections with
$Y$. Hence **the four positions in $U$ also form an antichain
towards both other contexts**.
