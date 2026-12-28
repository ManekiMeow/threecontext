# Degree two in the eleven costs two type-34 events

Assume a positive three-context GHZ realization of sizes $10,10,11$, in
any dimension over either field. Write $A,B$ for the tens and $C$ for
the eleven. Assume $|s p_i-1|\le 1/75$ for each event in a context of
size $s$. Use any triangle-free extension of the nonzero overlaps.
A type $de$ in $A$ has degrees $d,e$ toward $B,C$ respectively.

**Result.** Each $c\in C$ of degree two toward $A$ has neighbors
$x,y\in A$ of type $34$ with disjoint $B$ lists. The pairs $\{x,y\}$ for
distinct such $c$ are disjoint. Neither endpoint can belong to a double
pair, meaning a pair with at least two common neighbors on each side.
The same applies with the tens exchanged.

Thus in a bound which charges a double pair to an incident type-$34$
event at most once per event, the capacity $n_{34}(A)$ can be replaced
by $n_{34}(A)-2|\{c:d_A(c)=2\}|$.

## Proof

Use the [degree bounds](WIDER.md) with the wider interval here. More
explicitly, the [simplex](SIMPLEX.md) and leaf bounds give minimum
degree three from $A$. Two lists in any one direction cannot be nested
by the [chain inequality](CHAIN.md), since $2(74/75)/11>8/45$.
The possible types are contained in $33,34,35,43,44,53$. Indeed, at
each of the minimal excluded types $36,45,54,63$, take
$u=74d/750$, $v=74e/825$. Then $0<1-u-v<\min(u,v)$ and
$$
\frac{74}{750}\left(\frac1u+\frac1v+\frac1{1-u-v}\right)>1.
$$
Increasing either mass only increases the reciprocal sum, contradicting
the sector bound.

If $N_A(c)=\{x,y\}$, then the common $C$ list of $x,y$ is exactly
$\{c\}$ by non-nesting in $C$. Use the [two-root test](WIDER.md),
including the mass intervals for the complementary cells and the state
equation $(f_x+f_y,f_c)=p_c$, with real parts understood. For each
ordered choice of types up to exchange and each common $B$ count from
zero to one below the smaller degree, the two private counts on each
side follow by subtraction. All 69 choices other than two $34$ events
with disjoint $B$ lists give integer contradictions.

Add a third event $z\in A$ of type $de$. Write $a,j$ for the common
counts of $x,z$ in $B,C$ and $b,l$ for those of $y,z$. No event on
either side meets all three. In mask order $x,y,xy,z,xz,yz,xyz$ the
exact cell counts are
$$
(3-a,3-b,0,d-a-b,a,b,0),\qquad
(3-j,3-l,1,e-j-l,j,l,0).
$$
Use the [three-root Gram test](UNIFORM.md) with the same mass bounds
including complementary cells and the same equation at $c$.
Run $0\le b<3$, $0\le l<\min(4,e)$, discarding negative counts
and impossible totals.

* If $x,z$ are a double pair, non-nesting forces $a=2$ and
  $2\le j<\min(4,e)$. All 55 profiles are excluded.
* A second degree-two event cannot have the same endpoints by
  non-nesting. If it has endpoints $x,z$, the first test requires
  $de=34$, $a=0$, $j=1$. The singleton $xz$ cell now consists of
  this second event $c'$. Impose $(f_x+f_z,f_{c'})=p_{c'}$ as well.
  All 12 profiles are excluded.

This proves both claims since $x,y$ may be exchanged. Run
`python3 -B -S c_doubletons.py` to verify [all 136 certificates](c_doubletons.json.gz)
using [integer arithmetic](MODEL.md). The optional command
`python3 -B c_doubletons.py --generate` rebuilds and checks the data.
