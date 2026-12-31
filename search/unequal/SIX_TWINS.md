# The triple at a six into the eleven has at most two common neighbors

[Construction and integer replay](six_twins.py) · [Certificates](six_twins.json.gz) · [Initial partition](SIX_ROLES.md)

Consider a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. Keep the notation of the initial partition.
In the ten $A$, let $x$ see six members $W$ of the eleven $B$. In
the opposite ten $T$ let $Y=N_T(x)$, a triple. Then

* At most one other event of $A$ sees all three members of $Y$.
* Every member of $Y$ has total degree at most eight, and at least
  one has total degree at most seven.

In particular the sum of the six directed degrees at $Y$ is at
most 23. These bounds refer to the extension, which may contain
contacts of zero amplitude.

## Which populations to test

Start with the 179 three-row populations in [the partition proof](SIX_ROLES.md).
Remove the 26 proved impossible there. In the remaining 153 write
$s$ for the number of common neighbors in $A$, including $x$.
This is the size of class 7. The degrees of each $y_i$ are
$$
 a_i=\sum_{S\ni i} n_S,\qquad b_i=5-|M_i|
$$
where $M_i$ is its omission set in $U=B\setminus W$.
There are 16 populations with $s=3$, and six with some $a_i+b_i\ge9$.
Three have both properties. Among the 134 remaining populations
the largest sum of the $a_i+b_i$ is 23, a check using only the two
displayed counts.

Of the 19 selected populations, 17 are excluded by the same grouped
projection test as before. Both others have $s=3$. Their nonzero
class sizes in mask order $7,4,2,1,0$ are

| Omissions | Sizes |
| --- | --- |
| $(3,5,24)$ | $3,2,1,1,3$ |
| $(1,6,24)$ | $3,2,2,1,2$ |

Write the three common neighbors as $x,c,d$. The following
inequalities hold for both populations.
$$
 p(Y)\ge p_x+p_c+p_d,\qquad
 p_x+p_c\le8/45,\qquad p_x+p_d\le8/45 .
$$
For the first inequality use the [heavier triple theorem](THREE_BY_THREE.md).
The event $x$ has no private neighbor in $T$ relative to $c,d$, so
the side containing $x$ cannot be the heavier one. For the other
two inequalities use the [chain bound](CHAIN.md), since $c,d$ both
see every neighbor of $x$ in $T$. When $c,d$ are grouped, use
the sum of the last two inequalities. This suffices for $(3,5,24)$.

## Splitting the two other common neighbors

In the second population put
$$
 K_c=N_T(c)\setminus Y,\qquad H_c=W\setminus N_B(c),
 \qquad k=|K_c|,\quad h=|H_c|
$$
and similarly for $d$. Since the $B$-lists at $Y$ cover $U$, both
$c,d$ have all their $B$-neighbors in $W$. Their lists in each
context differ from the lists of $x$ by [merging](SIX_ACROSS.md#eleven-partitions).
Consequently $1\le k,h\le3$. If $k=3$ then $h=3$ by the
[six between the tens](SIX_ACROSS.md). The case $k=h=1$ is impossible
by the [one-step result](ONE_STEP.md), since there is a second
comparable pair $x,d$ in the same ten.

First mark $c$ with
$$
 (k,h)\in\{(1,2),(1,3),(2,1),(2,2),(3,3)\}.
$$
Separate $K_c$ in $R=T\setminus Y$ and $H_c$ in $W$ and specify
the lists of $c$. No member of $K_c$ can see a member of
$W\setminus H_c$ by triangle freedom. Each must see some member of
$H_c$ by maximality on its missing pair with $x$. Conversely each
member of $H_c$ needs a witness in $K_c$ on its missing pair
with $c$. Thus when one side has size one, all the contacts between
the two sides are present. All five tests give strict contradictions.

It follows that both $c,d$ have $(k,h)=(2,3)$. Split $R$ by membership
in $K_c,K_d$, and $W$ by membership in $H_c,H_d$. In mask order
neither, first, second, both, the sizes are
$$
 (3+i,2-i,2-i,i),\qquad(j,3-j,3-j,j)
$$
where $i=|K_c\cap K_d|$ and $j=|H_c\cap H_d|$.
By list distinctness $0\le i\le1$ and $0\le j\le2$. Each member
of $K_c\cap K_d$ must see a member of $H_c\cap H_d$ by the same
argument at $x$. This rules out $(1,0)$ and prescribes the contact
when $(i,j)=(1,1)$. Specify both sets of lists and forbid contacts
from each $K$ to the complement of the corresponding $H$ in $W$.
All five remaining intersections give contradictions.

## Checks

Use the [grouped projection proof](SEVEN_SHADOW.md#verification)
with the integer residual bound ten. The permutations preserving the
original population still act on the refined groups. In the last
five tests also exchange $c,d$ together with the corresponding
classes in $R,W$. These are relabelings of the test. No symmetry of
a realization is required.

Run `python3 -B -S six_twins.py` for the 28 integer certificates.
The optional numerical generation command is
`python3 -B six_twins.py --generate`. The test with $(k,h)=(1,3)$
uses dense factorization for the proposal because the chordal
proposal lost positivity in rounding. The integer test is unchanged.

The [independent reconstruction](audit_twins.py) expands the ten
events and recovers the 19 selected populations. It marks individual
positions to check the ten refinements, rebuilds the group contacts
and inequalities and compares two expansions of every certificate.
Run `python3 -B -S audit_twins.py`. It checks 568,567 ordered column
pairs. The largest integer upper bound is $-99104041647069310$.
