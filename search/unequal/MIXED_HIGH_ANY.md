# A ten has at most three rows missing at most four columns

**Theorem.** In any positive GHZ realization with a ten-event context
$A$, choose either other context $B$. At most three events of $A$
miss four or fewer events of $B$. This holds in every dimension
over either field and in every triangle-free extension. Both other
sizes are arbitrary.

## How four short complements could meet

Write $S_i=B\setminus N_B(i)$, $m_i=|S_i|$. Each $m_i\ge2$ by
[the consecutive-singleton exclusion](NO_CONSECUTIVE.md).
For a pair of rows with $2\le m\le n\le4$ misses put
$t=|S_i\cap S_j|$. By [the common-list theorem](COMMON.md)
$m+n-t\ge5$. There are twelve possibilities.

For such a pair the following strict bounds hold.
$$
1000(p_i+p_j)<
\begin{cases}
177 & m=n=4,\quad t\in\{1,2\},\\
155 & \text{otherwise}.
\end{cases}
$$
Use the [projection triples](MIXED_HIGH_SIX.md#the-projection-triples)
on two marks and the column cells with contact masks $0,1,2,3$.
Their counts are $(t,n-t,m-t,*)$. The star allows arbitrary size,
including zero. Keep the sum equations, orthogonality and projection
identities there, omitting the size and group Cauchy bounds for that
cell. Its two projections need not be orthogonal. For $(m,n,t)=(4,4,0)$
use the [full partition test](PAIR_FIVE.md), taking sizes $(1,1,8)$
on $A$, $(0,4,4,*)$ on $B$ and four stars on the third side.
Impose the negation of the claimed bound in each test.

Suppose four such rows exist. Their total mass is at least $1/3$
since the other six probabilities are at most $1/9$.
Every pair then has mass greater than $1/3-177/1000>155/1000$.
Thus **each row misses exactly four and every two missed lists
intersect in one or two positions**.

## A target of arbitrary size needs only thirteen labels

All the misses together use at most $4+3+3+3=13$ columns, since each
further list meets the first. Label the union from a set of thirteen
positions. Unused labels count as contacts of all four marks for the
following count only. This does not add actual events.

For the first three marks the contact sets on these labels each
have size nine. Order their pair intersections $i\le j\le k$,
each six or seven. The triple intersection $h$ is at most seven.
The column mask counts at $1,\ldots,7$ are
$$
9-i-j+h,\quad9-i-k+h,\quad i-h,\quad9-j-k+h,\quad
j-h,\quad k-h,\quad h .
$$
Fill mask zero to thirteen and retain nonnegative counts.
Split each mask by contact with the fourth mark to give that mark
nine contacts and pair intersections six or seven. By the
[common-list theorem](COMMON.md) any triple misses at least six
positions collectively and all four miss at least seven. This leaves
**45 profiles** up to relabeling the marks.

Return to the actual groups. Every mask except 15 has the exact size
given by its count above. For mask 15, which contains all unused
labels in the count, discard that count entirely and use a star.
The same projection triples on four marks, their six-row complement
and the column cells give contradictions for all profiles.

Run `python3 -B -S mixed_high_any.py` for the
[checker](mixed_high_any.py) and [57 integer certificates](mixed_high_any.json.gz).
Each certificate combines equality and nonnegative rows with factored
positive semidefinite multipliers. The constant plus ten times the
sum of all absolute nonconstant coefficients is strictly negative.
Products of vectors have modulus at most one. The only other coordinates
are the scaled traces in the single partition test, bounded by the
size of the corresponding group, at most eight.
