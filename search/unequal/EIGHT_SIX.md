# An eight leaves at most one six

**Theorem.** In sizes $10,10,11$, fix a direction from a ten $A$
to the other ten $B$. Suppose a row $x$ has degree eight toward
$B$. At most one other row $y$ has degree six or more. If present,
it has degree six and satisfies
$$
p_x+2p_y<2/9.
$$
This holds over either field in any dimension, at arbitrary
probabilities and in every triangle-free extension.

Pass to a maximal extension. The [degree bound](NO_CONSECUTIVE.md)
keeps the eight unchanged, and the [two-row bound](TWO_SEVENS.md)
keeps the six unchanged. With the notation of that proof, consider
the common columns $U$, the private counts $a,b$ of $x,y$ and
the number $n$ missed by both. As $4\le|U|\le5$ we have
$(a,b,n)=(4,2,0)$ or $(3,1,1)$. Write $u,v,t$ for the two private
counts and the common count in the eleven $C$. By exactly the
same expansion and maximality arguments,
$$
u,v\ge1,\quad 0\le t\le n,\quad 3\le u+v+t\le a+b+n,
\quad u+t\le2,\quad v+t\le4.
$$

By [the singleton bound on onward contacts](SINGLETON_MASS.md)
some $C$ neighbor of $x$ sees both available columns in $B$.
It is private to $x$ since a common neighbor sees only a neutral
column. Hence for $u=1$ the private mask list is $(3)$.
For $u=2$ the other private mask is a singleton by distinctness.
Take it to be $1$ up to exchange of the two columns when $n=0$.
When $n=1$ take either $1$ or $2$, with $2$ the neutral column.

Use the [two-row Gram test](TWO_SEVENS.md) with these exact masks
at $x$, grouping the private $C$ neighbors of $y$ together first.
Replace the two sector caps by $p_x\le7/135$ and $p_y\le5/54$
since the list masses are at least $7/9,5/9$. When required,
split the private neighbors of $y$, giving their exact masks on
the $a+n=4$ available columns. These are distinct nonempty subsets
covering the $a$ private columns of $x$ by maximality. When $t=0$
they also cover the neutral column if present. For $t=1$ include
both possibilities for coverage of that column. Sort each list
up to permutations of the $a$ private columns.

All cases except the following three give direct contradictions.
All three have $|U|=4$, $n=t=0$, so $x,y$ together see exactly
four members of $C$ in the maximal extension.

| Private masks at $x$ | Private masks at $y$ |
|---|---|
| $3$ | $3,7,12$ |
| $3$ | $3,13,14$ |
| $1,3$ | $3,12$ |

On those three profiles impose also $9p_x+18p_y\ge2$.
All three now give contradictions. If there were two degree-six
rows, averaging the two strict inequalities would bound the
mass of the three rows strictly below $2/9$, contradicting the
cap $1/9$ on the other seven.

Run `python3 -B -S eight_six.py` for the
[checker](eight_six.py) and [102 integer certificates](eight_six.json.gz).
A null entry means the profile is taken to the next test.

## The last three patterns are impossible

**Strengthening.** In $(10,10,11)$, if an event in one ten sees eight
members of the other ten, **every other event on its side sees at
most five**. The same quantifiers as above apply.

In any remaining pattern mark an event $z$ of maximum probability
among the eight events in the first ten besides $x,y$. The strict
mass bound above and $p_x\le7/135$ give
$$
p_x+p_y<37/270,\qquad 8p_z\ge1-p_x-p_y,
\qquad p_z>233/2160>20/189.
$$
Hence $z$ has degree three or four toward $B$. The lower restriction
uses the [leaf](../audit30/input/inputs.md) and [degree-two](SIMPLEX.md)
bounds. At degree at least five the neighbor mass is at least $4/9$,
giving $p_z\le20/189$ by the sector bound. At degree three also use
$p_z\le71/640$ by [the three-neighbor estimate](ROWCAPS.md).

Mark individually the four columns private to $x$ and the two private
to $y$. For the lists in the table, the masks at $x$ are on the
second set and the masks at $y$ on the first. The list of $z$ is
specified by masks on both sets and the number $h$ of hits among
the four common columns. Here $h\le3$ by the
[three-by-four exclusion](THREE_BY_FOUR.md). Split the common
columns by incidence to $z$. Take the least mask on each private
set under permutations preserving its given family of lists.
For each of the four marked events of $C$ its entire list in $B$
is known. By maximality it meets $z$ exactly when this list misses
the list of $z$. Keep the other seven events of $C$ in one group
with contacts to $z$ unspecified.

Use [the same grouped Gram conditions](TWO_SEVENS.md) with the three
marks and the mass inequalities above, allowing equality in
$p_x+2p_y\le2/9$. The rows of the table give 53, 39 and 34 tests
respectively. Run `python3 -B -S eight_six_last.py` for the
[checker](eight_six_last.py) and [126 integer certificates](eight_six_last.json.gz).
