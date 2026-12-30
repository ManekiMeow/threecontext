# Four further bases at a ray seeing four coordinates

**Proposition (computer-assisted).** Consider four disjoint covers in
dimension ten with minimum transition support four. A ray $w$ in cover
$D$ sees exactly four rays in cover $A$. Suppose no pairwise contacting
transversal through $w$ hits four specified bases from the union.

* Among the four contacts in $A$, one is omitted by all four bases,
  and the other three belong to one distinct basis apiece. Call the
  remaining basis $T_4$.
* Each of the **three triples containing $T_4$** occurs as the
  exact membership of a contact in $B$ or $C$.

Consequently these restrictions apply to a doubly used $w$ in any
list of six contained bases that no transversal hits, with the four
specified bases taken to be the four missing $w$. The minimum support
condition holds in any [KS example](../support10/README.md) in this
dimension.

## Set-up

Use the notation of the [three-basis test](../hit4/README.md) with
four slots. A positive ray sees $w$. The contacts in $A$ are
$a_1,\ldots,a_4$ and $q_i=P_{a_i}w$ for unit $w$. Each slot $l$ has
label $I_l=\{i:a_i\notin T_l\}$. Every slot is necessary by the
three-basis theorem, so every label is nonempty and every $T_l$
misses $w$. In particular for each slot there is a transversal through
$w$ missing only that slot.

Up to permutations of the slots and coordinates there are 230 label
patterns. The hexadecimal pattern `7bdf` gives the first bullet. In that
case the triple masks containing $T_4$ are `b,d,e`. The test with allowed high masks
`7,b,d,f` excludes every configuration missing at least one such
triple. Indeed the three singleton slots may be permuted freely
with their corresponding coordinates. This explains the second bullet.

## Gram tests

Types $t=(s_t,m_t)$ for positive rays in $B,C$ record the nonempty
support on the four coordinates and the membership among the four
slots. Opposite types must be orthogonal if their masks intersect or
if they share a coordinate $i$ and together hit every slot missing $a_i$.

* **R** uses the positive type sums $b_t=P^B_t w,c_t=P^C_t w$ and
  the $q_i$. Require the two Gram matrices for sums and differences
  in the three-basis test, averaging over exchange of $B,C$. Impose
  the expansions of $w$ in all covers and slots against these vectors.
* **Q** adds the Gram matrices of the four $q_i$ projected onto each
  type, now including zero-weight groups by exact membership. Their
  sums in each cover and slot give $\operatorname{diag}(\|q_i\|^2)$.
  The $D$ root matrix is obtained by subtraction from this diagonal.
* **J** uses all 36 test vectors of the three-basis construction for
  four slots. These are the $q_i$ and the membership sums $\beta_m$,
  $\gamma_m$ of $b_t,c_t$. Require the same projected identities
  and equal sums over the eight bases. Average also over permutations
  preserving the labels and allowed masks.

All tests except **R** use another orthogonality bound. For fixed $i$
let $k$ count the slots missing $a_i$. For $0\le h\le k$ take positive
types seeing $a_i$ with membership count at least $h$ in $B$ and at
least $k-h$ in $C$. Together these form an orthogonal family. Indeed
any contacting pair would have disjoint masks covering the $k$ slots.
The total Gram matrix minus the sum of matrices for this family is
positive semidefinite. Cover exchange allows $h\le k/2$.

## Projections onto different groups

Tests **C** and **S** augment **J**. Split $B,C,D$ into groups by
cover, exact membership and positivity, with $w$ kept alone.
For every such group $g$ and coordinate $i$ form
$$
 v_{g,i}=P_g q_i .
$$
Omit identically zero vectors. Keep the Gram matrix of **all**
these vectors together, again via sums and differences for $B,C$.
In particular the block of sums includes all $D$ vectors and their
mixed inner products.

Entries within a group are already known by summing the corresponding
matrices from **J**. Distinct groups of the same cover are orthogonal,
as are groups sharing a slot. If $g,h$ are positive groups in $B,C$
and their masks hit every slot missing $a_i$, then
$\langle v_{g,i},v_{h,i}\rangle=0$. Indeed all their rays seeing
$a_i$ are orthogonal across the two groups. Impose by taking inner
products with the new vectors
$$
 \sum_{g\text{ in a cover}} v_{g,i}=q_i,\qquad
 \sum_{g\text{ in }T_l} v_{g,i}=q_i\quad(i\in I_l).
$$
In the second sum any $A$ term vanishes by $i\in I_l$. Summing instead
over $i$ gives zero on a zero-weight group. Over the positive groups
of one membership on one side it gives $\beta_m$ or $\gamma_m$.
The inner products with $q_i,\beta_m,\gamma_m$ used here come directly
from **J**.

For **S** split positive groups once more by whether they see $a_1$,
using permutations fixing that coordinate. Opposite groups both seeing
it and covering all the slots are orthogonal. Also
$$
 \sum_{i,j}\langle v_{g,i},v_{h,j}\rangle
 =\sum_{t\subseteq g,\ u\subseteq h}\langle b_t,c_u\rangle
$$
for positive opposite groups, by expanding $w$ on the four coordinates.

## Three or more full labels

Call a label full if its basis contains none of the four positive coordinates.
**At most two labels can be full.**

In this section write $A,B,C$ for the **positive parts** of the
three covers, and set $f_z=P_z w$. Suppose at least three labels are
full. Each of these three labels expands $w$ using only $B,C$. Give
$b\in B$ the three-bit signature of its memberships among those labels,
and $c\in C$ the signature of its nonmemberships. Any contacting pair
has the first signature contained in the second.

For a fixed $k$ write $b_{\ge k},c_{\ge k}$ for the sums of $f_z$
over the two sets of signatures of size at least $k$. The first is
orthogonal to $w-c_{\ge k}$. Hence
$\|b_{\ge k}\|^2=\langle b_{\ge k},c_{\ge k}\rangle\le\|b_{\ge k}\|\|c_{\ge k}\|$.
The sums of squared norms over $k=1,2,3$ agree, since each full label
has equal mass in its $B$ members and $C$ nonmembers. Thus the two
vectors agree for every $k$, including $k=0$ when both are $w$.
Subtract to obtain equality at each exact size. Since different
signatures of the same size give orthogonal classes across the two
covers, the class sums agree for each signature separately.

The witness transversals show at least four distinct signatures occur. For each of three bits there are signatures differing by precisely that bit, from the witness for that label. These differences span three dimensions. Order the signatures by decreasing size, writing the corresponding classes as $B_l,C_l$ and their common sum as $h_l$. Thus $B_i\perp C_j$ whenever $i<j$. Each position contains at least four rays. A singleton on one side requires at least four rays on the other by the transition bound.

After possibly interchanging $B,C$ and reversing the order, every ray of $B_1$ sees every ray of $C_1$. This follows immediately if the first $B$ side or the last $C$ side is a singleton. Otherwise, writing $n$ for the number of positions, the transition bound gives $|C_1|\ge |C|-6$ and $|B_n|\ge |B|-6$. Consequently
$$
4\le |B_1|+|C_n|\le |B|+|C|-8-|C_1|-|B_n|\le4.
$$
Equality means $|C_1|=|C|-6$, so the available neighbours of a ray of $B_1$ in the third positive cover number precisely four. This proves the claimed completeness.

Let $T$ be the remaining specified basis and set $J=A\cap T$. For each $a\in J$, $\langle h_1,f_a\rangle=0$, since otherwise the two expansions of $h_1$ give a ray on each side seeing $a$, and the resulting transversal hits all four bases. Taking the inner product of $h_1$ with the expansion of $w$ in $T$ now gives
$$
 \|h_1\|^2=\sum_{z\in T\cap(B_1\cup C_1)} \|f_z\|^2.
$$
Only one side can occur by completeness, and the total mass forces that entire side to occur. Finally some $a\in A$ satisfies $\langle h_1,f_a\rangle\ne0$, again giving a transversal hitting all four labels. This proves the restriction, including patterns `1fff`, `3fff`, `7fff` and `ffff`.

## Verification

Run `python3 -I check.py` in this directory. The 226 cases use the
[integer residual check](../hit4/README.md#integer-verification),
with every variable the real inner product of two vectors of norm at
most one before averaging. The remaining four patterns are excluded
above. The optional [build.py](build.py) searches using NumPy, SciPy
and SCS.
