# A far pair forces a charge for every 34–43 double

Assume a positive $(10,10,11)$ realization over either field in any
dimension with $|s p_i-1|\le1/50$ for every event in size $s$. Use
any triangle-free extension. Write $A,B$ for the tens and $C$ for the
eleven. A type in $A$ lists degrees toward $B,C$ in that order. For
two rows in $A$, let $m,n$ be their two common counts. Call them
**far** if $m=n=0$ and a **double pair** if $m,n\ge2$.

**Result.** In $A$ there is at most one far pair. It is of type
$33$–$33$ or $33$–$34$. A far pair of the second kind rules out every
$34$–$43$ double pair in $A$, even one sharing the $34$ row.
If $x,y$ form a $33$–$33$ far pair, each $34$–$43$ double pair $z,w$
has the following witness. Some $b\in B,c\in C$ both see $z,w$ and
the same one of $x,y$.

Write $h_{bc}$ for the number of common $A$ neighbors of $b,c$ and
use the [counting slack](WIDER.md)
$$
S_A=\sum_{bc\notin E(B,C)} (h_{bc}-1)(h_{bc}-2)/2.
$$
Whenever $A$ has a far pair, **the number of $34$–$43$ double pairs
in $A$ is at most $S_A$**. Indeed assign one witness to each such
double pair. A witness is a nonedge by triangle freedom. Among its
$h_{bc}$ common neighbors there is a $33$ row from the far pair,
so at most $\binom{h_{bc}-1}{2}$ pairs can be assigned to it.
The same statements apply to $B$.

## Local checks

By [the degree bounds](TEN_FIVE.md) and [the sector test](DOUBLE_CHARGE.md)
the only types in a ten are $33,34,35,43,44$. No two lists toward the
same target are nested by the chain bound, so all common counts are
strictly below the smaller corresponding degree. In particular every
$34$–$43$ double has $m=n=2$. Two far pairs cannot share a row $i$
because the [distance bound](../audit30/input/inputs.md) gives
$9p_i+p_j+p_k\le1$ for its far partners $j,k$, whereas
$11\cdot49/500>1$.

Use the [marked-row Gram test](UNIFORM.md) with relative radius $1/50$
for two, three or four marks in $A$. Take ten times the real Gram matrix
of the state, the marked weighted vectors and each nonempty-mask cell
sum in $B,C$. Each diagonal equals the state product, and the state
diagonal is ten. Distinct groups of one context are orthogonal. Products
between cells with intersecting masks vanish, as do products of a mark
with cells missing its bit. Each mark's products with the cells on
either side sum to its diagonal. For each scaled mass $w$ of $k$ events
in size $s$, use $50|s w-10k|\le10k$, including the undisplayed zero
mask on each side by subtraction.

* **Pair.** Test the thirteen type combinations for a far pair other
  than $33$–$33$ and $33$–$34$. All thirteen are excluded.
* **Triple.** Put $T=33,U=34,V=43$. Mark a far pair $x,y$ of types
  $T,e$ with $e=T,U$ and a third row $z$ of type $f=T,U,V$. Let
  $r,t$ be the pairs of common counts of $z$ with $x,y$ respectively.
  Neither equals $(0,0)$. For one target let $a,b$ be the corresponding
  entries of $r,t$ and $j,k$ the degrees of $y,z$. The seven counts in
  mask order are $(3-a,j-b,0,k-a-b,a,b,0)$. Require nonnegative counts
  fitting the target size. For $e=T$ use $r\le t$ lexicographically
  and restore both orders for the next step. There are 255 tests,
  excluding 231, including all five with $e=U,f=V,t=(2,2)$.
* **Four rows.** Use two retained triples on the same $x,y$ with
  $z,w$ of types $T,T$ or $T,U$ for a second far pair, and $U,V$
  for a double. When both kinds of far pair occur, take the $T,T$
  first. Order the tuples of common counts lexicographically under
  exchanging $x,y$ when $e=T$ and exchanging $z,w$ when both are
  $T$. On each side split the target into the lists of $x,y$ and
  the outside. In each part of size $N$, the counts $p,q$ seeing
  $z,w$ are known. With $i$ seeing both the four counts are
  $N-p-q+i,p-i,q-i,i$. Vary $i$ over nonnegative values giving
  nonnegative counts. The three values of $i$ on a side sum to
  zero for the second far pair or two for the double. For a double
  and $e=T$, skip exactly the patterns with mask $13$ on both sides
  or mask $14$ on both sides, since the witness is then present.
  The bits of $x,y,z,w$ are $1,2,4,8$. The remaining 65 second-far
  and 158 double tests are all excluded.

[far_fifty.py](far_fifty.py) verifies the $13+231+65+158=467$
[integer exclusions](far_fifty.json.gz) by the residual method of
[MODEL.md](MODEL.md), with coordinate bound ten. The 24 unexcluded
triples pass to the four-row step as possibilities only.
Run `python3 -B -S far_fifty.py`.
