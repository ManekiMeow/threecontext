# Degree two in the eleven restricts double pairs in each ten

Assume a positive three-context GHZ realization of sizes $10,10,11$, in
any dimension over either field. Write $A,B$ for the tens and $C$ for
the eleven. Put $R=\max_i |s_i p_i-1|$, where $s_i$ denotes the
size of the context containing event $i$. Use any triangle-free extension
of the nonzero overlaps. A type $de$ in $A$ has degrees $d,e$ toward
$B,C$ respectively.

**Result.** For $R\le 1/50$, each $c\in C$ of degree two toward $A$
has neighbors $x,y\in A$ with disjoint $B$ lists. The pairs $\{x,y\}$
for distinct such $c$ are disjoint. Neither endpoint can belong to a
double pair, meaning a pair with at least two common neighbors on each
side. Neither can belong to a far pair (no common neighbors on either side). The possible endpoint types, up to exchange, are contained in
the following lists.

| Radius bound | Pairs of types |
| --- | --- |
| $1/50$ | $(33,33),(33,34),(34,34)$ |
| $1/61$ | $(33,34),(34,34)$ |
| $1/75$ | $(34,34)$ |

Thus, for $R\le 1/61$, in a bound which charges a double pair to an
incident type-$34$ event at most once per event, the capacity $n_{34}(A)$
can be replaced by $n_{34}(A)-|\{c:d_A(c)=2\}|$. For $R\le 1/75$ the
subtraction can be doubled. All statements apply with the tens exchanged.

## Proof

Use the [degree bounds](WIDER.md) with the wider interval here. More
explicitly, the [simplex](SIMPLEX.md) and leaf bounds give minimum
degree three from $A$. Two lists in any one direction cannot be nested
by the [chain inequality](CHAIN.md), since $2(49/50)/11>8/45$.
The possible types are contained in $33,34,35,43,44,53$. Indeed, at
each of the minimal excluded types $36,45,54,63$, take
$u=49d/500$, $v=49e/550$. Then $0<1-u-v<\min(u,v)$ and
$$
\frac{49}{500}\left(\frac1u+\frac1v+\frac1{1-u-v}\right)>1.
$$
Increasing either mass only increases the reciprocal sum, contradicting
the sector bound.

If $N_A(c)=\{x,y\}$, then the common $C$ list of $x,y$ is exactly
$\{c\}$ by non-nesting in $C$. Use the [two-root test](WIDER.md),
including the mass intervals for the complementary cells and the state
equation $(f_x+f_y,f_c)=p_c$, with real parts understood. For each
choice of types up to exchange and each common $B$ count from zero to
one below the smaller degree, the two private counts on each side follow
by subtraction. At $R\le 1/50$, the test excludes 67 choices, leaving
only the first row of the table with disjoint $B$ lists. Two further
tests at $1/61$ and $1/75$ give the next two rows.

For the rest use $R\le 1/50$. Write $3h,3k$ for the types of $x,y$,
so $h,k\in\{3,4\}$. Add a third event $z\in A$ of type $de$. Write
$a,j$ for the common counts of $x,z$ in $B,C$ and $b,l$ for those of
$y,z$. No event on either side meets all three. In mask order
$x,y,xy,z,xz,yz,xyz$ the exact cell counts are
$$
(3-a,3-b,0,d-a-b,a,b,0),\qquad
(h-1-j,k-1-l,1,e-j-l,j,l,0).
$$
Use the [three-root Gram test](UNIFORM.md) with the same mass bounds
including complementary cells and the same equation at $c$.
Run $0\le b<3$, $0\le l<\min(k,e)$, discarding negative counts
and impossible totals.

* If $x,z$ are a double pair, non-nesting forces $a=2$ and
  $2\le j<\min(h,e)$. All 184 profiles are excluded.
* A second degree-two event cannot have the same endpoints by
  non-nesting. If it has endpoints $x,z$, the first test requires
  $de\in\{33,34\}$, $a=0$, $j=1$. The singleton $xz$ cell now
  consists of this second event $c'$. Impose
  $(f_x+f_z,f_{c'})=p_{c'}$ as well. All 78 profiles are excluded.
* If $x,z$ form a far pair, take $a=j=0$ without a second
  equation. All 219 profiles are excluded.

This proves the claims since $x,y$ may be exchanged. Run
`python3 -B -S c_degree.py` to verify [all 550 certificates](c_degree.json.gz)
using [integer arithmetic](MODEL.md). The optional command
`python3 -B c_degree.py --generate` rebuilds and checks the data.
