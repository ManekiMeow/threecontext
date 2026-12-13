# One saved direction is impossible

**Theorem 75.1.** Under [§74](forced-long-loss.md) the case
$c=1,s=0$ is impossible.

Reflect to put the saved full mark at 2. It must be a mate
of the survivor 0. Each other mark uses a pair of two extras,
leaving exactly one spare ray, a mate of a survivor.

## Both endpoints can be removed

In §74 the positive long pair $S_{13}$ had to lose its endpoint
0. Now discard this pair **entirely**. In fact an original
cannot block either target along this pair. The only saved
ray points as 2 and cannot supply either contact. Nor can
it hit 13 at distance six, since 13 and 2 are not six slots
apart. Thus if 13 is not covered by the other long pair there,
the same pair budgets as in §74 apply to it too.

At most six positions remain in this reduced long-pair allowance.
With $f\le1$ we need
$$
 15\le6+2z+2(Q-p)+f=14+f .
$$
Thus the spare must cover three targets and the other three
long labels each need a nonnegative pair, all three disjoint.
Every budget is tight, including the two residue places per
unsaved charge in §73.

## Locating the spare

By §33 the spare cannot be a middle mate. Suppose it is on the
outer line of the triple starting at $j$. The coplanar-window
calculation of [§48](coplanar-windows.md) leaves only the
following possible nonnegative pairs for three labels, written
by their **starting slots**.

| survivor whose mate is the spare | long starts |
|---|---|
| outgoing $j+2$ | $j-3,j-1,j+1$ |
| incoming $j$ | $j-1,j+1,j+3$ |

For example the outgoing path in §50 has angular vertices
$10,3,11,4$ relative to the outgoing position. Multiplying by
four and translating gives the table. All five labels now have
a nonnegative pair, including $S_0,S_{13}$. Thus both pairs
starting at $j-1,j+1$ must occur, sharing the middle $j+1$.
Neither is $S_0$ since a middle member cannot be an outer
member. So one must be $S_{13}$ or the three retained pairs
would not be disjoint. This gives $j=12$ or 14, with 14
impossible since it would overlap the triple at 0.

At $j=12$ the outgoing option forces $S_9,S_{11}$ which again
intersect. Thus the spare is the mate of incoming 12. It hits
slots $8,1,5$ by §46, one position in each of residues $3,1,0$.

## Two different residues would have to count in z

After removing labels 0 and 13 the three retained long pairs
use two positions of residue 1 and one of residue 3. The
remaining demand is therefore one in residue 1 and two in
residue 3. Start with the places of Lemma 73.2, subtract the
places in residues 1 and 4 for the saved cut at 2, then add
the three targets of the spare. Tightness gives
$$
 1=1+b_0-z_3-1+1,\qquad
 2=1+b_2-z_0+1 .
$$
The triples starting at 0 and 12 give $b_0,b_2\ge1$.
Consequently $z_3=z_0=1$, contradicting $z\le1$.
