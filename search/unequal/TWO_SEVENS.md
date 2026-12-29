# At most one degree of seven or more from one ten to the other

**Theorem.** In a positive three-context GHZ realization of sizes
$10,10,11$, fix the direction from a ten $A$ to the other ten $B$.
At most one row has degree at least seven. This holds for arbitrary
probabilities in all three contexts, over both fields and in every
dimension, in any triangle-free extension. The same bound applies
separately in the reverse direction.

For example, the [unique possible pair with five common
neighbors](UNIQUE_COMMON.md) must have one endpoint with at most
one private neighbor.

## Seventeen possibilities for two rows

Enlarge the given graph to a maximal triangle-free extension.
Two large degrees persist. Call the rows $x,y$. The [sector
bound](../audit30/input/inputs.md) gives $p_x,p_y\le 2/27$.
Indeed a list of size at least seven in a ten has mass $s\ge2/3$
by the cap $1/9$ on each missed event. Then
$$
1/p\ge 1/s+4/(1-s)\ge 27/2.
$$

Write $U$ for the common columns in $B$. We have
$4\le |U|\le5$ by counting and [the common-list
bound](COMMON.md). Let $a,b,n$ count the columns seen only by $x$,
only by $y$, and by neither. Up to exchange the possibilities are
$(3,3,0),(2,2,1),(3,2,0)$. For the eleven $C$ let $u,v,t$ count
its events seen only by $x$, only by $y$, and by both.

* Each column private to $x$ has a common $C$ neighbor with $y$ by
  maximality. This neighbor must miss $x$. Likewise with the rows
  exchanged, so $u,v\ge1$.
* A common $C$ neighbor sees only columns among the $n$ missed by
  both, hence $t\le n$. Here $n\le1$ and each $C$ event has a
  nonempty $B$ list. No two such lists coincide. Otherwise adding
  the two orthogonal state-weighted vectors and taking the union
  of their $A$ lists would give [a thirty-event
  realization](../audit30/README.md).
* By [strict expansion](SHIFTED_HALL.md) the two rows see at least
  three members of $C$. Also the common columns $U$ see at least
  $|U|+1$ members of $C$, all missing both rows. The same argument
  on the entire $B$ list of each row gives
  $$
  3\le u+v+t\le a+b+n,\quad u+t\le b+n,\quad v+t\le a+n.
  $$

Take $u\le v$ when $a=b$. This leaves seventeen possibilities.

## Local tests

Use the Gram conditions below. Initially divide $A$ into the two
individual marks and their remainder. Take each of the $a+b+n$
columns individually and $U$ together. Group $C$ by its four contact
patterns on $x,y$, omitting empty groups. Impose the specified
incidences of the two marks, and the noncontacts between $B,C$
forced by triangle freedom through either mark. A common $C$
neighbor must see the one neutral column. If a private group
in $C$ is a singleton, it sees every column private to the opposite
mark by maximality as above. Other contacts are left free.

Fourteen tests suffice at this stage. For the other three cases
$$
(a,b,n;u,v,t)=(3,3,0;2,2,0),(3,3,0;2,3,0),(2,2,1;2,2,0)
$$
separate all the private $C$ neighbors. For those of $x$ specify
their exact $B$ lists on the $b+n=3$ available columns. These are
distinct nonempty subsets covering the three columns. Coverage holds
also at a neutral column by maximality since $t=0$. Keep sorted
binary masks up to permutation of the $b$ private columns. The
neutral column, if present, has the highest bit. Do the same for
the $C$ neighbors of $y$ and sort the two mask lists if $u=v$.
This gives $10+36+36=82$ cases. Eighty-one have direct contradictions.

## The remaining pair of paths

There remain $a=b=3$, $u=v=2$, $n=t=0$. On each side the private
$C$ pair has masks $3,5$, the two edges of a path on three columns.
Mark a third row $z$ of maximum probability among the eight other
rows. Thus $8p_z+p_x+p_y\ge1$ and $p_z\ge23/216$. Its degree
toward $B$ is three or four. Indeed a smaller degree violates the
[leaf](../audit30/input/inputs.md) or [simplex](SIMPLEX.md) bound.
Five or more would give $s\ge4/9$ and hence
$p_z\le20/189<23/216$ by the same sector bound. At degree three
also use $p_z\le71/640$ by [the three-neighbor bound](ROWCAPS.md).

On each of the two private triples of columns the mask of $z$ belongs
to $0,1,2,3,6,7$ up to swapping the tips of the path. Sort the two
masks by exchange of $x,y$. Split $U$ into the columns meeting $z$
and the others. The first count is at most three by the
[three-by-four exclusion](THREE_BY_FOUR.md). For each of the four
private $C$ events its whole $B$ list is known, so it meets $z$
exactly when that list misses the $B$ list of $z$, by maximality.
Leave free the contacts of $z$ with the other seven $C$ events.
There are thirty choices of the two masks and the count in $U$
consistent with the degree restriction. All give contradictions.

## Gram conditions and checking

For each group $i$ let $f_i$ be the sum of its state-weighted
vectors, $p_i=\|f_i\|^2$ and $n_i$ its size. Use the real Gram
matrix of the three vectors $P_D f_i$ per group for the three
full context projections $P_D$, taking real parts after projection.
This includes $f_i$ itself in its own context. The rules are as follows.

* The masses sum to one per context and $9p_i\le n_i$.
  Each context's unprojected sum is the state, with product $p_i$
  against each projection of $f_i$.
* Distinct groups of one context and known noncontacts are orthogonal
  before projection. On vectors in the range of $P_D$ the products
  against $P_D f_i$ agree with those against $f_i$. Two groups
  joined by all possible contacts have orthogonal projections to
  the third context by triangle freedom.
* For the opposite projections $P,Q$ use
  $$
  8(Pf_i,Qf_i)\le(n_i-1)p_i,
  \qquad
  8(Pf_i,Qf_i)\le(r_i-9)(1-p_i)+8p_i,
  $$
  where $r_i$ counts events in the same context outside the group.
  The first follows by Cauchy on the sum of $(2P+2Q-I)f$ over
  individual weighted vectors $f$. Each summand has norm $\|f\|$
  because $(Pf,Qf)=0$ for an individual event, imposed as equality
  for singletons. The second follows by applying the first to
  $\psi-f_i$.

Run `python3 -B -S two_sevens.py` for the
[checker](two_sevens.py) and [125 integer
certificates](two_sevens.json.gz). These use the [integer
residual test](MODEL.md) with coordinate bound one since all
variables are Gram entries of vectors of norm at most one.
