# A six between tens has at most two companions

[Checker](six_two_companions.py) · [Certificates](six_two_companions.json.gz) · [Reconstruction](audit_two_companions.py)

**Theorem.** Consider any positive $(10,10,11)$ realization over
either field, in any dimension, and a maximal triangle-free extension
in which every directed degree is at least three. In one ten $A$
let $z$ see six positions $Q$ in the other ten $T$ and three positions
$Z$ in the eleven $B$. At most two other members of $A$ have their
$T$-lists contained in $Q$. Equivalently, $Z$ has at most three common
neighbors in $A$, including $z$.

In addition, **every event of $A$ reaching six in the eleven is
one of those companions**. Their lists in $T$ are triples inside $Q$
and if there are two such triples, they intersect in one or two
positions. The [overlap theorem](SIX_OVERLAP.md) now forces exactly
one in this situation. The case of a sole six between the tens remains open.

## The common setup

The [six-between-tens theorem](SIX_ACROSS.md) gives $|Z|=3$. The
[companion theorem](SIX_BALANCED.md) bounds the number of companions
by three. Suppose there are three, and set $S$ equal to the four
rows including $z$. By maximality these are precisely the rows seeing
all of $Z$. Put $V=T\setminus Q$.

Use the [partition into $S$, the $d_i$ and $E$](SIX_FOUR_POSITIONS.md#labels-and-forced-contacts).
For $\ell=2$ or $3$, the first $\ell$ members $b_i$ of $Z$ see
$V\setminus\{v_i\}$ in $T$, and when $\ell=2$ the third sees $V$.
Each missing pair $b_i,v_i$ is witnessed by exactly one $d_i\in A$,
since the [bound on the eleven](SIX_ORIGIN.md) limits the degree
of $b_i$ toward $A$ to five. In $V$ this $d_i$ sees just $v_i$.
The remaining $6-\ell$ rows $E$ miss $Z$. An unindexed position
of $V$ can see only members of $E$ in $A$.

## Two indexed positions

Distinguish the three companions and the six columns of $Q$ using
the [forced triple pattern](SIX_BALANCED.md). Use one group for
$B\setminus Z$. Specify the contacts above, including the full lists
of $z$ and of each $b_i$. The two unindexed positions have distinct
lists in $E$ and each sees at least three of those four rows.

1. For sizes $(3,4)$, split $E$ into the triple and the fourth event.
   Specify both unindexed lists. Leave the contacts from $E$ to
   the two indexed positions free. Test `zl2` excludes this case.
2. For sizes $(3,3)$, the [four-position reduction](SIX_FOUR_POSITIONS.md#two-indexed-positions)
   uses nine integer certificates to leave five possibilities.
   In each, use singleton groups in $E$ and specify all contacts
   between $V$ and $E$. Each gives a strict contradiction.

Use the [chain inequality](CHAIN.md) $45(p_i+p_j)\le 8$ for
each companion with $z$, and for each indexed $b_i$ with $b_3$.
Indeed the $T$-lists are nested. Add the proved bound $20p(S)\le 7$.

## Three indexed positions

Here the unindexed position sees all three members of $E$. Mark one
companion $a$. Its $T$-list is a triple in $Q$. It sees $Z$ and
$k$ further members $K$ of $B$. We have $1\le k\le 3$ by
distinctness of lists and the [degree bound](SEVEN_SHADOW.md).
The [single-difference theorem](ONE_STEP.md) in $A$ allows at
most one companion with $k=1$. So we can choose $a$ with $k=2$
or $3$.

Use the individual $v_i$, the unindexed position and the individual
$b_i,d_i$. Split $Q$ by contact to $a$ and split $B\setminus Z$
into $K$ and the remaining positions. Keep the two unmarked
companions together and $E$ together. Use the common setup plus
both full lists at $a$ and the forced absences between $K$ and
$N_T(a)$. Impose the chain bound for $z,a$ and its sum over
$z$ paired with each unmarked companion. Both choices of $k$ give
strict contradictions. This part is independent of the optional
three-index cross-check in the four-position reduction.

## Sixes from the same ten

Now drop the assumption of three companions. Let $x\in A$ see a
six $W$ in $B$ and a [triple $Y$](SIX_ROLES.md) in $T$.
If $x$ misses $Z$, then any member of $Y\cap Q$ must see at least
three positions outside $W\cup Z$, where there are only two.
Thus $Y$ misses $Q$ as well, making $x,z$ a
[far pair](FAR_COVER.md) of combined total degree 18, impossible.

If $x$ sees some but not all of $Z$, maximality forces $Y\cap V$
to be a singleton $\{v_i\}$ and $W\cap Z=\{b_i\}$. Both remaining
members of $Y$ belong to $Q$ and can see only the three positions
outside $W\cup Z$. They have identical $B$-lists, contrary to
[merger](../audit30/README.md). Hence $x$ is a companion.
The intersection claim follows from the
[two-companion argument](SIX_BALANCED.md#how-two-companions-can-meet).

## Verification

Beyond the stated inequalities use the
[grouped projection test](SEVEN_SHADOW.md#verification) with
coordinate bound ten. All unspecified cross contacts are left free.
Each permutation preserves all group sizes and prescribed contacts.
Averaging these grouped conditions requires no physical symmetry.
The independent check reconstructs the contacts on individual
events before grouping and verifies the additional scalar inequalities
and both integer expansions.

```sh
python3 -B -S six_balanced.py
python3 -B -S audit_balanced.py
python3 -B -S six_four_positions.py
python3 -B -S audit_four_positions.py
python3 -B -S six_two_companions.py
python3 -B -S audit_two_companions.py
```
